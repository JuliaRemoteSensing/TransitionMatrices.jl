# ── VSWF Incident Traces, Surface-to-T Projection & Adaptive SIE Solver ──────
#
# Uses TransitionMatrices.jl's exact Mishchenko (2002) Eqs. (5.16)–(5.17) VSWF
# basis (`vswf_regular` convention) so the resulting TransitionMatrix matches
# bhmie, bhcoat, EBCM, and IITM entry-by-entry.

# Evaluate Mishchenko regular VSWFs (𝐌ₘₙ⁽¹⁾, 𝐍ₘₙ⁽¹⁾) at a batch of Cartesian
# points for all modes (n, m) with n ∈ n_range, m ∈ (-n):n.
function _sie_vswf_regular_batch(positions::Vector{SVector{3, RT}},
        nₘₐₓ::Int, k::Real, modes::Vector{Tuple{Int, Int}}) where {RT <: Real}
    n_pts = length(positions)
    n_modes = length(modes)
    TF = float(promote_type(RT, typeof(k)))
    CT = Complex{TF}
    kT = TF(k)
    M_arr = Matrix{SVector{3, CT}}(undef, n_pts, n_modes)
    N_arr = Matrix{SVector{3, CT}}(undef, n_pts, n_modes)

    # Precompute γₘₙ = (-1)^m √[(2n+1) / (4π n(n+1))]
    γ = OffsetArray(Matrix{Float64}(undef, 2nₘₐₓ + 1, nₘₐₓ), (-nₘₐₓ):nₘₐₓ, 1:nₘₐₓ)
    for n in 1:nₘₐₓ
        base = sqrt((2n + 1) / (4π * n * (n + 1)))
        for m in (-n):n
            γ[m, n] = isodd(m) ? -base : base
        end
    end

    Threads.@threads for i in 1:n_pts
        x = positions[i]
        r = _sie_norm3(x)
        kr = kT * r
        ρ_p = hypot(_sie_primal(x[1]), _sie_primal(x[2]))
        if ρ_p > 1e-14 * _sie_primal(r)
            ρ = hypot(x[1], x[2])
            ϑ = atan(ρ, x[3])
            φ = atan(x[2], x[1])
        else
            ϑ = _sie_primal(x[3]) ≥ 0.0 ? zero(TF) : TF(π)
            φ = zero(TF)
        end
        r̂, ϑ̂, φ̂ = _sph_unit_vectors(ϑ, φ)

        # Radial Riccati-Bessel j_n(kr) = ψ_n(kr)/(kr) and [kr j_n(kr)]'/(kr) = ψ'_n(kr)/(kr)
        nₑₓₜᵣₐ = estimate_riccatibesselj_extra_terms(nₘₐₓ, _sie_primal(kr))
        ψ = zeros(TF, nₘₐₓ)
        ψ′ = zeros(TF, nₘₐₓ)
        z = zeros(TF, nₘₐₓ + nₑₓₜᵣₐ)
        riccatibesselj!(ψ, ψ′, z, nₘₐₓ, nₑₓₜᵣₐ, kr)
        inv_kr = inv(kr)
        jn = ψ .* inv_kr
        djn = ψ′ .* inv_kr

        # Wigner d^n_{0m}(ϑ), πₘₙ, τₘₙ for m ∈ 0:nₘₐₓ (negative m via (-1)^m symmetry)
        d_tab = zeros(TF, nₘₐₓ + 1, nₘₐₓ + 1)
        τ_tab = zeros(TF, nₘₐₓ + 1, nₘₐₓ + 1)
        π_tab = zeros(TF, nₘₐₓ + 1, nₘₐₓ + 1)
        for m in 0:nₘₐₓ
            d_buf = zeros(TF, nₘₐₓ - m + 1)
            τ_buf = zeros(TF, nₘₐₓ - m + 1)
            wigner_d_recursion!(d_buf, 0, m, nₘₐₓ, ϑ; deriv = τ_buf)
            @inbounds for n in max(1, m):nₘₐₓ
                idx = n - m + 1
                dn = d_buf[idx]
                d_tab[n, m + 1] = dn
                τ_tab[n, m + 1] = τ_buf[idx]
                π_tab[n, m + 1] = pi_func(TF, m, n, ϑ; d = dn)
            end
        end

        eimφ = [cis(m * φ) for m in 0:nₘₐₓ]

        @inbounds for (col, (n, m)) in enumerate(modes)
            ma = abs(m)
            sgn_m = (m < 0 && isodd(ma)) ? -1.0 : 1.0
            d_val = sgn_m * d_tab[n, ma + 1]
            τ_val = sgn_m * τ_tab[n, ma + 1]
            π_val = (m < 0 ? -sgn_m : 1.0) * π_tab[n, ma + 1]
            phase = m ≥ 0 ? eimφ[ma + 1] : conj(eimφ[ma + 1])
            pref = γ[m, n] * phase

            # 𝐌ₘₙ = pref * jₙ * (i π ϑ̂ - τ φ̂)
            cM = pref * jn[n]
            M_arr[i, col] = cM * (im * π_val * ϑ̂ - τ_val * φ̂)

            # 𝐍ₘₙ = pref * [ n(n+1)/(kr) jₙ d r̂ + djn * (τ ϑ̂ + i π φ̂) ]
            cNr = pref * (n * (n + 1) * inv_kr * jn[n] * d_val)
            cNt = pref * djn[n]
            N_arr[i, col] = cNr * r̂ + cNt * (τ_val * ϑ̂ + im * π_val * φ̂)
        end
    end
    return M_arr, N_arr
end

# Build incident normalized-Müller RHS columns for the given modal list:
# Each (n, m) produces 2 columns: p=1 (TE / 𝐌 incident) and p=2 (TM / 𝐍 incident).
function _sie_incident_rhs(outer_mesh::_SIEMesh{S, RTM}, nₘₐₓ::Int, k::Real,
        m_shell::Complex, modes::Vector{Tuple{Int, Int}}, total_dim::Int) where {S, RTM}
    n_out = length(outer_mesh.positions)
    n_modes = length(modes)
    RT = float(promote_type(RTM, typeof(k), real(typeof(m_shell))))
    CT = Complex{RT}
    M_arr, N_arr = _sie_vswf_regular_batch(outer_mesh.positions, nₘₐₓ, k, modes)
    rhs = zeros(CT, total_dim, 2 * n_modes)
    ms = CT(m_shell)
    e_scale = 2.0 / (one(CT) + ms * ms)

    @inbounds for (j, _) in enumerate(modes)
        col1 = 2j - 1
        col2 = 2j
        for i in 1:n_out
            n̂ = outer_mesh.normals[i]
            t1 = outer_mesh.t1[i]
            t2 = outer_mesh.t2[i]
            Mv = M_arr[i, j]
            Nv = N_arr[i, j]
            # p = 1: E_inc = M, Z₀ H_inc = -i N
            e1 = _sie_cross3(n̂, Mv)
            h1 = _sie_cross3(n̂, -im * Nv)
            # p = 2: E_inc = N, Z₀ H_inc = -i M
            e2 = _sie_cross3(n̂, Nv)
            h2 = _sie_cross3(n̂, -im * Mv)

            r1, r2, r3, r4 = 4i - 3, 4i - 2, 4i - 1, 4i
            rhs[r1, col1] = e_scale * _sie_dot3(t1, e1)
            rhs[r2, col1] = e_scale * _sie_dot3(t2, e1)
            rhs[r3, col1] = _sie_dot3(t1, h1)
            rhs[r4, col1] = _sie_dot3(t2, h1)

            rhs[r1, col2] = e_scale * _sie_dot3(t1, e2)
            rhs[r2, col2] = e_scale * _sie_dot3(t2, e2)
            rhs[r3, col2] = _sie_dot3(t1, h2)
            rhs[r4, col2] = _sie_dot3(t2, h2)
        end
    end
    return rhs
end

# Build the (2 n_modes × 4 N_out) surface-to-VSWF projection matrix mapping solved
# outer surface traces (e_t, h_t) directly to scattered VSWF coefficients (p, q).
function _sie_projection_matrix(outer_mesh::_SIEMesh{S, RTM}, nₘₐₓ::Int, k::Real,
        modes::Vector{Tuple{Int, Int}}; radiation_order::Int = 10) where {S, RTM}
    pub = _sie_public_rule(outer_mesh, radiation_order)
    n_modes = length(modes)
    n_out = length(outer_mesh.positions)
    n_patches = length(outer_mesh.patches)
    p = outer_mesh.order
    p2 = p * p
    q2 = radiation_order * radiation_order
    basis = pub.basis

    RT = float(promote_type(RTM, typeof(k)))
    CT = Complex{RT}
    kT = RT(k)

    M_arr, N_arr = _sie_vswf_regular_batch(pub.positions, nₘₐₓ, kT, modes)
    P = Matrix{CT}(undef, 2 * n_modes, 4 * n_out)
    k2 = kT * kT

    Threads.@threads for j in 1:n_modes
        row1 = 2j - 1
        row2 = 2j
        z3 = zero(SVector{3, CT})
        acc_M = Vector{SVector{3, CT}}(undef, p2)
        acc_N = Vector{SVector{3, CT}}(undef, p2)

        for pi in 1:n_patches
            fill!(acc_M, z3)
            fill!(acc_N, z3)
            base_q = (pi - 1) * q2
            @inbounds for qi in 1:q2
                sidx = base_q + qi
                ns = pub.normals[sidx]
                ws = pub.weights[sidx]
                # Tangential parts of M and N weighted by surface area measure
                Mv = M_arr[sidx, j]
                Nv = N_arr[sidx, j]
                Mt = (Mv - _sie_dot3(Mv, ns) * ns) * ws
                Nt = (Nv - _sie_dot3(Nv, ns) * ns) * ws
                for lj in 1:p2
                    b = basis[qi, lj]
                    acc_M[lj] += b * Mt
                    acc_N[lj] += b * Nt
                end
            end

            base_node = (pi - 1) * p2
            @inbounds for lj in 1:p2
                sj = base_node + lj
                t1 = outer_mesh.t1[sj]
                t2 = outer_mesh.t2[sj]
                # Conjugated nodal projections onto source tangent frame
                m1 = conj(_sie_dot3(acc_M[lj], t1))
                m2 = conj(_sie_dot3(acc_M[lj], t2))
                n1 = conj(_sie_dot3(acc_N[lj], t1))
                n2 = conj(_sie_dot3(acc_N[lj], t2))

                c1, c2, c3, c4 = 4 * sj - 3, 4 * sj - 2, 4 * sj - 1, 4 * sj
                # p_mn = k² ∫ [ i N* · e_t - M* · h_t ] dS
                P[row1, c1] = k2 * (im * n1)
                P[row1, c2] = k2 * (im * n2)
                P[row1, c3] = k2 * (-m1)
                P[row1, c4] = k2 * (-m2)
                # q_mn = k² ∫ [ i M* · e_t - N* · h_t ] dS
                P[row2, c1] = k2 * (im * m1)
                P[row2, c2] = k2 * (im * m2)
                P[row2, c3] = k2 * (-n1)
                P[row2, c4] = k2 * (-n2)
            end
        end
    end
    return P
end

function _sie_pack_tmatrix(T_dense::Matrix{ComplexF64}, modes::Vector{Tuple{Int, Int}},
        nₘₐₓ::Int)
    𝐓′ = OffsetArray(zeros(ComplexF64, 2nₘₐₓ + 1, nₘₐₓ, 2nₘₐₓ + 1, nₘₐₓ, 2, 2),
        (-nₘₐₓ):nₘₐₓ, 1:nₘₐₓ, (-nₘₐₓ):nₘₐₓ, 1:nₘₐₓ, 1:2, 1:2)
    @inbounds for (j, (n′, m′)) in enumerate(modes)
        c1, c2 = 2j - 1, 2j
        for (i, (n, m)) in enumerate(modes)
            r1, r2 = 2i - 1, 2i
            𝐓′[m, n, m′, n′, 1, 1] = T_dense[r1, c1]
            𝐓′[m, n, m′, n′, 1, 2] = T_dense[r1, c2]
            𝐓′[m, n, m′, n′, 2, 1] = T_dense[r2, c1]
            𝐓′[m, n, m′, n′, 2, 2] = T_dense[r2, c2]
        end
    end
    return TransitionMatrix{ComplexF64, nₘₐₓ, typeof(𝐓′)}(𝐓′)
end

# Verify that every sample point on the inner surface lies strictly inside the
# outer surface so the two-interface normalized Müller formulation is valid.
function _sie_check_strict_nesting(outer::AbstractShape, inner_mesh::_SIEMesh,
        cross_order::Int)
    outer_scale = _sie_primal(rmax(outer))
    tol = 1e-6 * outer_scale
    inner_pub = _sie_public_rule(inner_mesh, cross_order)
    for pts in (inner_mesh.positions, inner_pub.positions)
        for pt in pts
            pt_p = _sie_primal3(pt)
            r_pt = _sie_norm3(pt_p)
            r_pt == 0.0 && continue
            r_out = _sie_primal(radial_value(outer, pt_p / r_pt))
            if r_pt ≥ r_out - tol
                throw(ArgumentError(
                    "CoreShellShape interfaces must be strictly nested (non-touching) for two-interface SurfaceIntegral"))
            end
        end
    end
end

# Reusable prepared SIE operator handle (analogous to `ShPreparation`).
"""
    SIEPreparation

Precomputed surface mesh and prepared normalized Müller operator/factorization
returned by [`prepare_sie`](@ref). Pass `prep` to `transition_matrix(prep, nₘₐₓ)`
to evaluate multiple modal truncation orders without reassembling geometry or
re-uploading buffers to a GPU backend.
"""
struct SIEPreparation{S, M <: _SIEMesh, Op, B <: AbstractComputeBackend}
    shape::S
    λ::Float64
    k::Float64
    outer_mesh::M
    m_shell::ComplexF64
    solver_op::Op
    d_out::Int
    d_tot::Int
    radiation_order::Int
    linear_solver::Symbol
    gmres_tol::Float64
    gmres_restart::Int
    gmres_maxiter::Int
    block_size::Int
    backend::B
end

# Assemble and prepare the normalized Müller linear system once — dense LU
# (`:lu`), mixed-precision LU (`:mixed_lu`), matrix-free direct (`:gmres`), or
# octree MLFMA (`:mlfma`) on either `CPUBackend()` or a `KABackend`.
function _sie_build_and_factor(s::AbstractShape, λ::Real;
        subdivisions::Int = 2, inner_subdivisions::Int = subdivisions,
        node_order::Int = 5, public_order::Int = 8, near_order::Int = 10,
        cross_order::Int = 10, near_factor::Float64 = 1.6,
        linear_solver::Symbol = :lu, mlfma_depth::Int = 3, mlfma_digits::Int = 6,
        backend::AbstractComputeBackend = CPUBackend())
    if backend isa KABackend && linear_solver !== :gmres && linear_solver !== :mlfma
        throw(ArgumentError(
            "KABackend currently supports `linear_solver = :gmres` or `:mlfma` (got `:$linear_solver`); pass `linear_solver = :gmres`/`:mlfma` or `backend = CPUBackend()`"))
    end
    if backend isa KABackend && linear_solver === :mlfma && backend_precision(backend) !== Float64
        throw(ArgumentError(
            "Diagonal plane-wave MLFMA (`:mlfma`) requires `Float64` precision on GPU backends due to Rokhlin Hankel cancellation (got `$(backend_precision(backend))`); use `linear_solver = :gmres` on Float32 GPUs (e.g. Metal), or run `:mlfma` on a Float64 GPU (CUDA/AMDGPU) or `CPUBackend()`"))
    end
    k = 2π / Float64(λ)
    if s isa CoreShellShape
        outer_mesh = _sie_build_mesh(s.outer, subdivisions, node_order)
        c_off = SVector{3, Float64}(Float64(s.center[1]), Float64(s.center[2]),
            Float64(s.center[3]))
        inner_mesh = _sie_build_mesh(s.inner, inner_subdivisions, node_order;
            center_offset = c_off)
        _sie_check_strict_nesting(s.outer, inner_mesh, cross_order)
        m_shell = ComplexF64(s.outer.m)
        m_core = ComplexF64(s.inner.m)
        d0 = 4 * length(outer_mesh.positions)
        d1 = 4 * length(inner_mesh.positions)
        if linear_solver === :lu || linear_solver === :mixed_lu
            A_out = _sie_assemble_self_block(outer_mesh, k, one(ComplexF64), m_shell;
                public_order, near_order, near_factor)
            A_in = _sie_assemble_self_block(inner_mesh, k, m_shell, m_core;
                public_order, near_order, near_factor)
            C_oi = _sie_assemble_cross_block(outer_mesh, inner_mesh, k, m_shell,
                one(ComplexF64), m_shell, -1.0; cross_order)
            C_io = _sie_assemble_cross_block(inner_mesh, outer_mesh, k, m_shell,
                m_shell, m_core, 1.0; cross_order)
            A = Matrix{ComplexF64}(undef, d0 + d1, d0 + d1)
            A[1:d0, 1:d0] .= A_out
            A[1:d0, (d0 + 1):(d0 + d1)] .= C_oi
            A[(d0 + 1):(d0 + d1), 1:d0] .= C_io
            A[(d0 + 1):(d0 + d1), (d0 + 1):(d0 + d1)] .= A_in
            fac = linear_solver === :mixed_lu ? _sie_build_mixed_lu(A) : lu(A)
            return outer_mesh, m_shell, fac, d0, d0 + d1, k
        elseif linear_solver === :gmres
            out_op = _sie_build_matrix_free(outer_mesh, k, one(ComplexF64), m_shell;
                public_order, near_order, near_factor)
            in_op = _sie_build_matrix_free(inner_mesh, k, m_shell, m_core;
                public_order, near_order, near_factor)
            out_cross = _sie_public_rule(outer_mesh, cross_order)
            in_cross = _sie_public_rule(inner_mesh, cross_order)
            if backend isa KABackend
                op = _ka_build_sie_two_interface_action(backend, out_op, in_op,
                    out_cross, in_cross, k, m_shell, m_core, d0)
                return outer_mesh, m_shell, op, d0, d0 + d1, k
            else
                precond = _SIETwoInterfacePrecond(out_op.precond, in_op.precond, d0)
                op = _SIETwoInterfaceAction(out_op, in_op, out_cross, in_cross, k, m_shell,
                    m_core, d0, precond)
                return outer_mesh, m_shell, op, d0, d0 + d1, k
            end
        else
            throw(ArgumentError(
                "linear_solver = :mlfma currently supports single-interface shapes; use :gmres, :mixed_lu, or :lu for CoreShellShape"))
        end
    else
        mesh = _sie_build_mesh(s, subdivisions, node_order)
        m_in = ComplexF64(s.m)
        d0 = 4 * length(mesh.positions)
        if linear_solver === :lu || linear_solver === :mixed_lu
            A = _sie_assemble_self_block(mesh, k, one(ComplexF64), m_in;
                public_order, near_order, near_factor)
            fac = linear_solver === :mixed_lu ? _sie_build_mixed_lu(A) : lu(A)
            return mesh, m_in, fac, d0, d0, k
        elseif linear_solver === :gmres
            cpu_op = _sie_build_matrix_free(mesh, k, one(ComplexF64), m_in;
                public_order, near_order, near_factor)
            if backend isa KABackend
                op = _ka_build_sie_action(backend, cpu_op)
                return mesh, m_in, op, d0, d0, k
            else
                return mesh, m_in, cpu_op, d0, d0, k
            end
        else
            cpu_op = _sie_build_mlfma(mesh, k, one(ComplexF64), m_in;
                public_order, near_order, near_factor, mlfma_depth, mlfma_digits)
            if backend isa KABackend
                op = cpu_op isa _SIEMLFMAAction ?
                     _ka_build_mlfma_action(backend, cpu_op) :
                     _ka_build_sie_action(backend, cpu_op)
                return mesh, m_in, op, d0, d0, k
            else
                return mesh, m_in, cpu_op, d0, d0, k
            end
        end
    end
end

function _sie_validate_gmres_opts(linear_solver::Symbol,
        gmres_tol::Union{Nothing, Float64},
        gmres_restart::Int, gmres_maxiter::Int, block_size::Int,
        mlfma_depth::Int, mlfma_digits::Int,
        backend::AbstractComputeBackend = CPUBackend())
    (linear_solver === :lu || linear_solver === :mixed_lu ||
     linear_solver === :gmres || linear_solver === :mlfma) ||
        throw(ArgumentError(
            "linear_solver must be :lu, :mixed_lu, :gmres, or :mlfma, got :$linear_solver"))
    if backend isa KABackend && linear_solver !== :gmres && linear_solver !== :mlfma
        throw(ArgumentError(
            "KABackend currently supports `linear_solver = :gmres` or `:mlfma` (got `:$linear_solver`); pass `linear_solver = :gmres`/`:mlfma` or `backend = CPUBackend()`"))
    end
    is_fp32 = backend_precision(backend) === Float32
    if backend isa KABackend && linear_solver === :mlfma && is_fp32
        throw(ArgumentError(
            "Diagonal plane-wave MLFMA (`:mlfma`) requires `Float64` precision on GPU backends due to Rokhlin Hankel cancellation (got `Float32`); use `linear_solver = :gmres` on Float32 GPUs (e.g. Metal), or run `:mlfma` on a Float64 GPU (CUDA/AMDGPU) or `CPUBackend()`"))
    end
    eff_tol = if gmres_tol === nothing
        linear_solver === :mixed_lu ? 1e-12 : (is_fp32 ? 1e-5 : 1e-8)
    else
        gmres_tol
    end
    if linear_solver === :mixed_lu || linear_solver === :gmres || linear_solver === :mlfma
        (isfinite(eff_tol) && 0.0 < eff_tol < 1.0) ||
            throw(ArgumentError("gmres_tol must satisfy 0 < gmres_tol < 1"))
        if is_fp32 && gmres_tol !== nothing && eff_tol < 1e-5
            throw(ArgumentError(
                "gmres_tol = $eff_tol is tighter than the 1e-5 precision floor of Float32 backends (e.g. Metal); omit `gmres_tol` for automatic selection, pass `gmres_tol ≥ 1e-5`, or use a Float64 backend"))
        end
    end
    if linear_solver === :gmres || linear_solver === :mlfma
        gmres_restart ≥ 1 || throw(ArgumentError("gmres_restart must be ≥ 1"))
        gmres_maxiter ≥ 1 || throw(ArgumentError("gmres_maxiter must be ≥ 1"))
        block_size ≥ 1 || throw(ArgumentError("block_size must be ≥ 1"))
    end
    if linear_solver === :mlfma
        (2 ≤ mlfma_depth ≤ 8) || throw(ArgumentError("mlfma_depth must be between 2 and 8"))
        (3 ≤ mlfma_digits ≤ 10) || throw(ArgumentError("mlfma_digits must be between 3 and 10"))
    end
    return eff_tol
end

function _sie_solve_from_prep(prep::SIEPreparation, nₘₐₓ::Int;
        dist::AbstractDistribution = SerialDistribution())
    nₘₐₓ ≥ 1 || throw(ArgumentError("nₘₐₓ must be ≥ 1"))
    modes = collect(OrderDegreeIterator(nₘₐₓ))
    n_modes = length(modes)
    K = 2 * n_modes
    P = _sie_projection_matrix(prep.outer_mesh, nₘₐₓ, prep.k, modes;
        radiation_order = prep.radiation_order)

    if dist_size(dist) == 1
        rhs = _sie_incident_rhs(prep.outer_mesh, nₘₐₓ, prep.k, prep.m_shell, modes,
            prep.d_tot)
        sol = _sie_solve_rhs(prep.solver_op, rhs;
            gmres_tol = prep.gmres_tol,
            gmres_restart = prep.gmres_restart,
            gmres_maxiter = prep.gmres_maxiter,
            block_size = prep.block_size)
        T_dense = P * view(sol, 1:prep.d_out, :)
        return _sie_pack_tmatrix(T_dense, modes, nₘₐₓ)
    end

    ranges = dist_partition_all(n_modes, dist)
    my_range = ranges[dist_rank(dist) + 1]
    col_counts = [2 * length(r) for r in ranges]
    T_local = if isempty(my_range)
        Matrix{ComplexF64}(undef, K, 0)
    else
        my_modes = modes[my_range]
        rhs_loc = _sie_incident_rhs(prep.outer_mesh, nₘₐₓ, prep.k, prep.m_shell, my_modes,
            prep.d_tot)
        sol_loc = _sie_solve_rhs(prep.solver_op, rhs_loc;
            gmres_tol = prep.gmres_tol,
            gmres_restart = prep.gmres_restart,
            gmres_maxiter = prep.gmres_maxiter,
            block_size = prep.block_size)
        P * view(sol_loc, 1:prep.d_out, :)
    end
    T_dense = Matrix{ComplexF64}(undef, K, K)
    dist_allgather_cols!(T_dense, T_local, col_counts, dist)
    return _sie_pack_tmatrix(T_dense, modes, nₘₐₓ)
end

function transition_matrix_sie(s::AbstractShape, λ::Real, nₘₐₓ::Int;
        subdivisions::Int = 2, inner_subdivisions::Int = subdivisions,
        node_order::Int = 5, public_order::Int = 8, near_order::Int = 10,
        cross_order::Int = 10, radiation_order::Int = max(public_order, 10),
        near_factor::Float64 = 1.6, linear_solver::Symbol = :lu,
        gmres_tol::Union{Nothing, Float64} = nothing, gmres_restart::Int = 40,
        gmres_maxiter::Int = 200, block_size::Int = 16,
        mlfma_depth::Int = 3, mlfma_digits::Int = 6,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    nₘₐₓ ≥ 1 || throw(ArgumentError("nₘₐₓ must be ≥ 1"))
    eff_tol = _sie_validate_gmres_opts(linear_solver, gmres_tol, gmres_restart,
        gmres_maxiter, block_size, mlfma_depth, mlfma_digits, backend)
    outer_mesh, m_shell, solver_op, d_out, d_tot, k = _sie_build_and_factor(s, λ;
        subdivisions, inner_subdivisions, node_order, public_order, near_order,
        cross_order, near_factor, linear_solver, mlfma_depth, mlfma_digits, backend)
    prep = SIEPreparation(s, Float64(λ), k, outer_mesh, m_shell, solver_op, d_out, d_tot,
        radiation_order, linear_solver, eff_tol, gmres_restart, gmres_maxiter,
        block_size, backend)
    return _sie_solve_from_prep(prep, nₘₐₓ; dist)
end

# Incremental adaptive T-matrix construction (Xu 2026, AdaptiveResponse):
# prepares the Müller surface operator ONCE, then extends modal orders
# n_start < n_start + step < ... <= n_max while reusing all previously solved
# outer surface response columns and previously projected T[:K_old, :K_old].
function transition_matrix_sie_adaptive(s::AbstractShape, λ::Real;
        nₛₜₐᵣₜ::Int = 0, nₘₐₓ::Int = 0, step::Int = 2,
        subdivisions::Int = 2, inner_subdivisions::Int = subdivisions,
        node_order::Int = 5, public_order::Int = 8, near_order::Int = 10,
        cross_order::Int = 10, radiation_order::Int = max(public_order, 10),
        near_factor::Float64 = 1.6,
        rtol_Csca::Float64 = 1e-4, rtol_Cext::Float64 = 1e-4,
        atol_g::Float64 = 1e-4, strict::Bool = false,
        linear_solver::Symbol = :lu, gmres_tol::Union{Nothing, Float64} = nothing,
        gmres_restart::Int = 40, gmres_maxiter::Int = 200, block_size::Int = 16,
        mlfma_depth::Int = 3, mlfma_digits::Int = 6,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    step ≥ 1 || throw(ArgumentError("Adaptive modal step must be ≥ 1"))
    nₛₜₐᵣₜ ≥ 0 || throw(ArgumentError("nₛₜₐᵣₜ must be ≥ 0 (0 = auto)"))
    nₘₐₓ ≥ 0 || throw(ArgumentError("nₘₐₓ must be ≥ 0 (0 = auto)"))
    if nₛₜₐᵣₜ > 0 && nₘₐₓ > 0 && nₛₜₐᵣₜ > nₘₐₓ
        throw(ArgumentError("nₛₜₐᵣₜ ($nₛₜₐᵣₜ) must not exceed nₘₐₓ ($nₘₐₓ)"))
    end
    eff_tol = _sie_validate_gmres_opts(linear_solver, gmres_tol, gmres_restart,
        gmres_maxiter, block_size, mlfma_depth, mlfma_digits, backend)

    k = 2π / Float64(λ)
    kr = k * Float64(rmax(s))
    n_lo_auto = max(4, ceil(Int, kr + 2.0 * cbrt(kr) + 1))
    n_lo = if nₛₜₐᵣₜ > 0
        nₛₜₐᵣₜ
    elseif nₘₐₓ > 0
        min(n_lo_auto, nₘₐₓ)
    else
        n_lo_auto
    end
    n_hi = nₘₐₓ > 0 ? nₘₐₓ : max(n_lo + 4 * step, ceil(Int, kr + 4.5 * cbrt(kr) + 4))

    outer_mesh, m_shell, solver_op, d_out, d_tot, k = _sie_build_and_factor(s, λ;
        subdivisions, inner_subdivisions, node_order, public_order, near_order,
        cross_order, near_factor, linear_solver, mlfma_depth, mlfma_digits, backend)

    modes_all = Tuple{Int, Int}[]
    # Each stage stores `(sol_out_local, col_counts)` so every rank holds only 1/P of columns
    sol_chunks = Tuple{Matrix{ComplexF64}, Vector{Int}}[]
    T_dense = Matrix{ComplexF64}(undef, 0, 0)
    prev_Csca = NaN
    prev_Cext = NaN
    prev_g = NaN
    cur_n = 0
    𝐓_cur = nothing
    converged = false
    is_dist = dist_size(dist) > 1

    order_seq = collect(n_lo:step:n_hi)
    last(order_seq) == n_hi || push!(order_seq, n_hi)

    for ord in order_seq
        new_modes = [(n, m) for n in (cur_n + 1):ord for m in (-n):n]
        old_K = 2 * length(modes_all)
        new_K = 2 * length(new_modes)
        tot_K = old_K + new_K

        ranges = dist_partition_all(length(new_modes), dist)
        my_range = ranges[dist_rank(dist) + 1]
        col_counts = [2 * length(r) for r in ranges]

        sol_out_loc = if isempty(my_range)
            Matrix{ComplexF64}(undef, d_out, 0)
        else
            rhs_new = _sie_incident_rhs(outer_mesh, ord, k, m_shell, new_modes[my_range],
                d_tot)
            sol_new = _sie_solve_rhs(solver_op, rhs_new; gmres_tol = eff_tol, gmres_restart,
                gmres_maxiter, block_size)
            Matrix{ComplexF64}(view(sol_new, 1:d_out, :))
        end
        push!(sol_chunks, (sol_out_loc, col_counts))

        T_next = Matrix{ComplexF64}(undef, tot_K, tot_K)
        if old_K > 0
            T_next[1:old_K, 1:old_K] .= T_dense
            # Project old rows onto newly solved columns (gather across ranks if distributed)
            P_old = _sie_projection_matrix(outer_mesh, cur_n, k, modes_all; radiation_order)
            tr_loc = isempty(my_range) ? Matrix{ComplexF64}(undef, old_K, 0) :
                     P_old * sol_out_loc
            if is_dist
                tr_full = Matrix{ComplexF64}(undef, old_K, new_K)
                dist_allgather_cols!(tr_full, tr_loc, col_counts, dist)
                T_next[1:old_K, (old_K + 1):tot_K] .= tr_full
            else
                T_next[1:old_K, (old_K + 1):tot_K] .= tr_loc
            end
        end

        append!(modes_all, new_modes)
        # Project newly added rows onto ALL solved column chunks (each rank projects its local shard)
        P_new = _sie_projection_matrix(outer_mesh, ord, k, new_modes; radiation_order)
        col_off = 0
        for (chunk_loc, counts_c) in sol_chunks
            nc_tot = sum(counts_c)
            blk_loc = size(chunk_loc, 2) == 0 ? Matrix{ComplexF64}(undef, new_K, 0) :
                      P_new * chunk_loc
            if is_dist
                blk_full = Matrix{ComplexF64}(undef, new_K, nc_tot)
                dist_allgather_cols!(blk_full, blk_loc, counts_c, dist)
                T_next[(old_K + 1):tot_K, (col_off + 1):(col_off + nc_tot)] .= blk_full
            else
                T_next[(old_K + 1):tot_K, (col_off + 1):(col_off + nc_tot)] .= blk_loc
            end
            col_off += nc_tot
        end

        T_dense = T_next
        cur_n = ord
        𝐓_cur = _sie_pack_tmatrix(T_dense, modes_all, ord)

        Csca = Float64(scattering_cross_section(𝐓_cur, λ))
        Cext = Float64(extinction_cross_section(𝐓_cur, λ))
        c_exp = expansion_coefficients(𝐓_cur, λ; dist)
        g_val = c_exp[1][1] / 3.0

        @debug "AdaptiveSurfaceIntegral stage" order=ord Csca=Csca Cext=Cext g=g_val
        if !isnan(prev_Csca)
            dCsca = abs(Csca - prev_Csca) / max(abs(Csca), eps(Float64))
            dCext = abs(Cext - prev_Cext) / max(abs(Cext), eps(Float64))
            dg = abs(g_val - prev_g)
            if dCsca ≤ rtol_Csca && dCext ≤ rtol_Cext && dg ≤ atol_g
                converged = true
                break
            end
        end
        prev_Csca, prev_Cext, prev_g = Csca, Cext, g_val
    end

    if !converged
        msg = "AdaptiveSurfaceIntegral reached nₘₐₓ = $cur_n without verifying convergence tolerances"
        strict ? error(msg) : @warn msg
    end

    return 𝐓_cur
end
