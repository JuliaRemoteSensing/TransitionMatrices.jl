# ── 4. FaSTMM Large-Cluster Plane-Wave Orientation-Averaged Solver ───────────

# Quasi-Monte-Carlo Fibonacci equal-area spherical directions (θ_k, φ_k)
function _fibonacci_sphere_angles(n_orient::Int)
    n_orient ≥ 1 || throw(ArgumentError("n_orientations must be ≥ 1"))
    φ_gold = (1.0 + sqrt(5.0)) / 2.0
    θs = Vector{Float64}(undef, n_orient)
    φs = Vector{Float64}(undef, n_orient)
    @inbounds for k in 1:n_orient
        z = 1.0 - (2.0 * k - 1.0) / n_orient
        θs[k] = acos(clamp(z, -1.0, 1.0))
        φs[k] = mod(2π * (k - 1) / φ_gold, 2π)
    end
    return θs, φs
end

"""
    cluster_scattering_properties(Ts, positions, λ;
                                  θs = 0.0:1.0:180.0,
                                  n_orientations = 32, n_phi_scatter = nothing,
                                  n_theta_quad = nothing,
                                  radii = nothing,
                                  linear_solver = :auto, gmres_tol = nothing,
                                  gmres_restart = 40, gmres_maxiter = 200,
                                  block_size = 16, fmm_leaf_size = 4,
                                  fmm_eta = 1.25, mlfma_digits = 6,
                                  full = false, strict = false,
                                  backend = CPUBackend(),
                                  dist = SerialDistribution())

FaSTMM-style large-cluster orientation-averaged scattering solver that avoids
assembling the full `2M_c × 2M_c` cluster T-matrix. Instead of solving all
`2M_c` spherical incident modes (which can number in the thousands when
`k * R_cluster >> 1`), solves only `2 * n_orientations` plane-wave polarizations
over a quasi-Monte-Carlo Fibonacci sphere, composes with any cluster solver
(`:auto`, `:lu`, `:gmres` [including SMUTHI GPU on Metal/CUDA], `:fmm`,
`:mlfma`), and shards incident orientations across MPI ranks via `dist`.

When `n_theta_quad = nothing` or `n_phi_scatter = nothing` (defaults), sizes
the scattered-direction polar and azimuthal quadrature from both the largest
monomer truncation order and the cluster's electrical bounding diameter `k * D`
so rapid inter-particle interference fringes are resolved. Pass explicit
`n_theta_quad` / `n_phi_scatter` to override or check convergence.

Returns a `NamedTuple` with fields:
- `Cext`, `Csca`, `Cabs`, `albedo`, `g`: orientation-averaged optical scalars
- `F`: `(length(θs), full ? 10 : 6)` orientation-averaged Mueller scattering
  matrix matching [`scattering_matrix`](@ref) column ordering (`[F₁₁, F₁₂, F₂₂,
  F₃₃, F₃₄, F₄₄]`, or `[F₁₁, F₁₂, F₁₃, F₁₄, F₂₂, F₂₃, F₂₄, F₃₃, F₃₄, F₄₄]` when
  `full = true`).
"""
function cluster_scattering_properties(Ts::AbstractVector{<:AbstractTransitionMatrix},
        positions::AbstractVector, λ::Real;
        θs::AbstractVector{<:Real} = 0.0:1.0:180.0,
        n_orientations::Integer = 32,
        n_phi_scatter::Union{Nothing, Integer} = nothing,
        n_theta_quad::Union{Nothing, Integer} = nothing,
        radii::Union{Nothing, AbstractVector{<:Real}} = nothing,
        linear_solver::Symbol = :auto,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        fmm_leaf_size::Integer = 4,
        fmm_eta::Real = 1.25,
        mlfma_digits::Integer = 6,
        full::Bool = false,
        strict::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(Ts)
    Np ≥ 1 || throw(ArgumentError("cluster_scattering_properties requires at least one monomer"))
    length(positions) == Np ||
        throw(ArgumentError("Length of positions ($(length(positions))) must match Ts ($Np)"))
    all(isfinite, θs) ||
        throw(ArgumentError("θs must contain only finite angles"))
    n_or = Int(n_orientations)
    n_or ≥ 1 || throw(ArgumentError("n_orientations must be ≥ 1"))
    linear_solver in (:auto, :lu, :gmres, :fmm, :mlfma) ||
        throw(ArgumentError("linear_solver must be :auto, :lu, :gmres, :fmm, or :mlfma, got :$linear_solver"))
    restart_i = Int(gmres_restart)
    maxiter_i = Int(gmres_maxiter)
    bs_i = Int(block_size)
    leaf_i = Int(fmm_leaf_size)
    digits_i = Int(mlfma_digits)
    restart_i ≥ 1 || throw(ArgumentError("gmres_restart must be ≥ 1"))
    maxiter_i ≥ 1 || throw(ArgumentError("gmres_maxiter must be ≥ 1"))
    bs_i ≥ 1 || throw(ArgumentError("block_size must be ≥ 1"))
    leaf_i ≥ 1 || throw(ArgumentError("fmm_leaf_size must be ≥ 1"))
    digits_i ≥ 2 || throw(ArgumentError("mlfma_digits must be ≥ 2"))
    eta_f = Float64(fmm_eta)
    (isfinite(eta_f) && eta_f ≥ 1.0) ||
        throw(ArgumentError("fmm_eta must be finite and ≥ 1.0"))

    is_fp32 = backend_precision(backend) === Float32
    if backend isa KABackend && linear_solver === :lu
        throw(ArgumentError("KABackend does not support linear_solver = :lu"))
    end
    if backend isa KABackend && linear_solver === :mlfma
        throw(ArgumentError("Cluster linear_solver = :mlfma currently runs on CPUBackend(); use :gmres (SMUTHI GPU) or Float64 :fmm on KABackend"))
    end
    if backend isa KABackend && linear_solver === :fmm && is_fp32
        throw(ArgumentError("Cluster :fmm requires Float64 precision on GPU backends; use :gmres on Float32 GPUs (e.g. Metal)"))
    end
    eff_tol = gmres_tol === nothing ? (is_fp32 ? 1e-5 : 1e-8) : Float64(gmres_tol)
    (isfinite(eff_tol) && 0.0 < eff_tol < 1.0) ||
        throw(ArgumentError("gmres_tol must satisfy 0 < gmres_tol < 1"))
    if is_fp32 && gmres_tol !== nothing && eff_tol < 1e-5
        throw(ArgumentError("gmres_tol = $eff_tol is tighter than the 1e-5 Float32 precision floor"))
    end

    λ_f = Float64(λ)
    k = 2π / λ_f
    (isfinite(λ_f) && λ_f > 0.0 && isfinite(k) && k > 0.0) ||
        throw(ArgumentError("λ must be finite and positive"))
    pos_vec = _validate_cluster_positions(positions)
    rads_vec = if radii !== nothing
        rv = Vector{Float64}(radii)
        length(rv) == Np || throw(ArgumentError("Length of radii must match Ts ($Np)"))
        all(r -> isfinite(r) && r > 0.0, rv) ||
            throw(ArgumentError("All monomer radii must be finite and strictly positive"))
        rv
    else
        nothing
    end
    if (linear_solver === :fmm || linear_solver === :mlfma) && rads_vec === nothing
        throw(ArgumentError("linear_solver = :$linear_solver requires explicit circumscribing monomer `radii`"))
    end

    ops = [_build_monomer_op(T) for T in Ts]
    ranges = Vector{UnitRange{Int}}(undef, Np)
    cur = 0
    for i in 1:Np
        ranges[i] = (cur + 1):(cur + ops[i].dim)
        cur += ops[i].dim
    end
    d_tot = cur
    max_mon_N = maximum(op.N for op in ops)

    # Size default polar & azimuthal quadrature from BOTH monomer order AND cluster extent k*D
    # (computed in O(N_p) from bounding-box diagonal) to resolve inter-monomer interference fringes!
    xmin = minimum(p[1] for p in pos_vec); xmax = maximum(p[1] for p in pos_vec)
    ymin = minimum(p[2] for p in pos_vec); ymax = maximum(p[2] for p in pos_vec)
    zmin = minimum(p[3] for p in pos_vec); zmax = maximum(p[3] for p in pos_vec)
    D_cl = hypot(xmax - xmin, ymax - ymin, zmax - zmin) +
           (rads_vec === nothing ? 0.0 : 2.0 * maximum(rads_vec))
    kD = k * D_cl

    min_tq = max(4, max_mon_N + 1)
    n_tq = n_theta_quad === nothing ? max(32, max_mon_N + 4, ceil(Int, 2.0 * kD + 8.0)) : Int(n_theta_quad)
    n_tq ≥ min_tq || throw(ArgumentError(
        "n_theta_quad ($n_tq) must be ≥ $min_tq to accurately integrate monomer order $max_mon_N"))
    n_psi = n_phi_scatter === nothing ? max(16, ceil(Int, kD + 8.0)) : Int(n_phi_scatter)
    n_psi ≥ 1 || throw(ArgumentError("n_phi_scatter must be ≥ 1"))

    eff_solver = if linear_solver === :auto
        if !(backend isa KABackend) && d_tot ≤ 600
            :lu
        elseif is_fp32 || Np ≤ 80 || rads_vec === nothing
            :gmres
        else
            :fmm
        end
    else
        linear_solver
    end

    # Shard incident orientations across MPI ranks
    θ_inc_all, φ_inc_all = _fibonacci_sphere_angles(n_or)
    or_ranges = dist_partition_all(n_or, dist)
    my_or = or_ranges[dist_rank(dist) + 1]
    n_my_or = length(my_or)
    my_ncols = 2 * n_my_or

    B_loc = zeros(ComplexF64, d_tot, my_ncols)
    if n_my_or > 0
        θ_my = θ_inc_all[my_or]
        φ_my = φ_inc_all[my_or]
        Fθ_inc, Fφ_inc = _vswf_farfield_patterns_pts(max_mon_N, θ_my, φ_my)
        s_inc_my = [SVector(sin(θ_my[a]) * cos(φ_my[a]), sin(θ_my[a]) * sin(φ_my[a]), cos(θ_my[a]))
                    for a in 1:n_my_or]
        Threads.@threads for i in 1:Np
            dim_i = ops[i].dim
            ri = pos_vec[i]
            A_i = Matrix{ComplexF64}(undef, dim_i, my_ncols)
            @inbounds for a in 1:n_my_or
                ph = (-4π * im) * cis(k * dot(s_inc_my[a], ri))
                c1 = 2a - 1
                c2 = 2a
                for r in 1:dim_i
                    A_i[r, c1] = ph * conj(Fθ_inc[a, r])
                    A_i[r, c2] = ph * conj(Fφ_inc[a, r])
                end
            end
            _apply_monomer!(view(B_loc, ranges[i], :), ops[i], A_i)
        end
    end

    # Solve (I - T H) P_loc = B_loc via shared cluster linear solver helper
    P_loc = _cluster_solve_rhs(ops, ranges, pos_vec, rads_vec, k, B_loc, eff_solver;
        eff_tol, restart_i, maxiter_i, bs_i, leaf_i, eta_f, digits_i, strict, backend, dist)

    # Combined polar list: Gauss-Legendre angles (for Csca, g) + user θs (for F)
    xs_q, ws_q = FastGaussQuadrature.gausslegendre(n_tq)
    θ_quad = acos.(xs_q)
    θ_user = deg2rad.(Float64.(θs))
    n_u = length(θ_user)
    θ_all = vcat(θ_quad, θ_user)
    n_θ_all = length(θ_all)
    ψs = [(j - 1) * 2π / n_psi for j in 1:n_psi]

    # Bound per-orientation far-field pattern scratch strictly <= 16 MiB by tiling flattened (iθ, iψ) dirs
    max_dim = 2 * max_mon_N * (max_mon_N + 2)
    n_dir_total = n_θ_all * n_psi
    bytes_per_dir = 2 * max_dim * sizeof(ComplexF64)
    dir_tile = clamp(fld(16 * 1024 * 1024, max(1, bytes_per_dir)), 1, max(1, n_dir_total))

    Cext_sum = 0.0
    Z_sum = zeros(Float64, n_θ_all, 16)
    inv_k = 1.0 / k
    pairs_out = full ?
                ((1, 1), (1, 2), (1, 3), (1, 4), (2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (4, 4)) :
                ((1, 1), (1, 2), (2, 2), (3, 3), (3, 4), (4, 4))

    if n_my_or > 0
        θ_my = θ_inc_all[my_or]
        φ_my = φ_inc_all[my_or]
        Cext_thr = zeros(Float64, n_my_or)
        Z_thr = [zeros(Float64, n_θ_all, 16) for _ in 1:n_my_or]
        Threads.@threads for a in 1:n_my_or
            θi = θ_my[a]
            φi = φ_my[a]
            k̂_inc, eθ_inc, eφ_inc = _sph_unit_vectors(θi, φi)
            P_a = view(P_loc, :, (2a - 1):(2a))

            # 1. Optical theorem at forward direction k̂_inc
            Fθ_fwd, Fφ_fwd = _vswf_farfield_patterns_pts(max_mon_N, [θi], [φi])
            Eθ_fwd_1 = zero(ComplexF64); Eφ_fwd_2 = zero(ComplexF64)
            @inbounds for i in 1:Np
                ph = cis(-k * dot(k̂_inc, pos_vec[i]))
                rg = ranges[i]
                dim_i = ops[i].dim
                s1 = zero(ComplexF64); s2 = zero(ComplexF64)
                for r in 1:dim_i
                    s1 += Fθ_fwd[1, r] * P_a[first(rg) + r - 1, 1]
                    s2 += Fφ_fwd[1, r] * P_a[first(rg) + r - 1, 2]
                end
                Eθ_fwd_1 += ph * s1
                Eφ_fwd_2 += ph * s2
            end
            Cext_thr[a] = (2π / (k * k)) * imag(Eθ_fwd_1 + Eφ_fwd_2)

            # 2. Evaluate scattered directions in strictly <= 16 MiB flattened (iθ, iψ) tiles
            Za = Z_thr[a]
            for d_first in 1:dir_tile:n_dir_total
                d_last = min(d_first + dir_tile - 1, n_dir_total)
                n_dir = d_last - d_first + 1
                θ_sca_v = Vector{Float64}(undef, n_dir)
                φ_sca_v = Vector{Float64}(undef, n_dir)
                k̂_sca_v = Vector{SVector{3, Float64}}(undef, n_dir)
                p_sca_v = Vector{SVector{3, Float64}}(undef, n_dir)
                s_prp_v = Vector{SVector{3, Float64}}(undef, n_dir)
                @inbounds for idx in 1:n_dir
                    gidx = d_first + idx - 1
                    iθ = fld(gidx - 1, n_psi) + 1
                    iψ = mod(gidx - 1, n_psi) + 1
                    st, ct = sincos(θ_all[iθ])
                    sψ, cψ = sincos(ψs[iψ])
                    p_inc = cψ * eθ_inc + sψ * eφ_inc
                    s_prp = -sψ * eθ_inc + cψ * eφ_inc
                    k̂_s = ct * k̂_inc + st * p_inc
                    p_s = -st * k̂_inc + ct * p_inc
                    k̂_sca_v[idx] = k̂_s
                    p_sca_v[idx] = p_s
                    s_prp_v[idx] = s_prp
                    θ_sca_v[idx] = acos(clamp(k̂_s[3], -1.0, 1.0))
                    φ_sca_v[idx] = atan(k̂_s[2], k̂_s[1])
                end
                Fθ_s, Fφ_s = _vswf_farfield_patterns_pts(max_mon_N, θ_sca_v, φ_sca_v)

                Eθ_s = zeros(ComplexF64, n_dir, 2)
                Eφ_s = zeros(ComplexF64, n_dir, 2)
                for i in 1:Np
                    dim_i = ops[i].dim
                    Pi = view(P_a, ranges[i], :)
                    ri = pos_vec[i]
                    tθ = view(Fθ_s, :, 1:dim_i) * Pi
                    tφ = view(Fφ_s, :, 1:dim_i) * Pi
                    @inbounds for idx in 1:n_dir
                        ph = cis(-k * dot(k̂_sca_v[idx], ri))
                        Eθ_s[idx, 1] += ph * tθ[idx, 1]
                        Eθ_s[idx, 2] += ph * tθ[idx, 2]
                        Eφ_s[idx, 1] += ph * tφ[idx, 1]
                        Eφ_s[idx, 2] += ph * tφ[idx, 2]
                    end
                end

                @inbounds for idx in 1:n_dir
                    gidx = d_first + idx - 1
                    iθ = fld(gidx - 1, n_psi) + 1
                    iψ = mod(gidx - 1, n_psi) + 1
                    sψ, cψ = sincos(ψs[iψ])
                    _, eθ_s, eφ_s = _sph_unit_vectors(θ_sca_v[idx], φ_sca_v[idx])
                    p_s = p_sca_v[idx]
                    s_p = s_prp_v[idx]
                    eθ_par = cψ * Eθ_s[idx, 1] + sψ * Eθ_s[idx, 2]
                    eφ_par = cψ * Eφ_s[idx, 1] + sψ * Eφ_s[idx, 2]
                    eθ_prp = -sψ * Eθ_s[idx, 1] + cψ * Eθ_s[idx, 2]
                    eφ_prp = -sψ * Eφ_s[idx, 1] + cψ * Eφ_s[idx, 2]
                    d_pθ = dot(p_s, eθ_s); d_pφ = dot(p_s, eφ_s)
                    d_sθ = dot(s_p, eθ_s); d_sφ = dot(s_p, eφ_s)
                    S_mat = SMatrix{2, 2, ComplexF64}(
                        inv_k * (d_pθ * eθ_par + d_pφ * eφ_par),
                        inv_k * (d_sθ * eθ_par + d_sφ * eφ_par),
                        inv_k * (d_pθ * eθ_prp + d_pφ * eφ_prp),
                        inv_k * (d_sθ * eθ_prp + d_sφ * eφ_prp))
                    Z_loc = phase_matrix(S_mat)
                    for col in 1:4, row in 1:4
                        Za[iθ, (col - 1) * 4 + row] += Z_loc[row, col]
                    end
                end
            end
        end
        Cext_sum = sum(Cext_thr)
        for a in 1:n_my_or
            Z_sum .+= Z_thr[a]
        end
    end

    if dist_size(dist) > 1
        c_buf = Float64[Cext_sum]
        dist_allreduce!(c_buf, +, dist)
        Cext_sum = c_buf[1]
        dist_allreduce!(Z_sum, +, dist)
    end

    Cext = Cext_sum / n_or
    Z_avg = Z_sum ./ (n_or * n_psi)

    Csca = 0.0
    g_num = 0.0
    @inbounds for i in 1:n_tq
        z11 = Z_avg[i, 1]
        Csca += 2π * ws_q[i] * z11
        g_num += 2π * ws_q[i] * xs_q[i] * z11
    end
    Cabs = Cext - Csca
    ω = Cext == 0.0 ? 0.0 : Csca / Cext
    g_asym = Csca == 0.0 ? 0.0 : g_num / Csca

    F = Matrix{Float64}(undef, n_u, length(pairs_out))
    scale_F = Csca == 0.0 ? 0.0 : 4π / Csca
    @inbounds for (k_col, (r_i, c_j)) in enumerate(pairs_out)
        z_idx = (c_j - 1) * 4 + r_i
        for i in 1:n_u
            F[i, k_col] = scale_F * Z_avg[n_tq + i, z_idx]
        end
    end
    return (; Cext, Csca, Cabs, albedo = ω, g = g_asym, F)
end

function cluster_scattering_properties(c::ClusterShape, λ::Real, slv::ClusterTMatrix;
        θs::AbstractVector{<:Real} = 0.0:1.0:180.0,
        n_orientations::Integer = 32,
        n_phi_scatter::Union{Nothing, Integer} = nothing,
        n_theta_quad::Union{Nothing, Integer} = nothing,
        full::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(c.shapes)
    solvers = slv.monomer_solver isa AbstractVector ? slv.monomer_solver :
              fill(slv.monomer_solver, Np)
    length(solvers) == Np ||
        throw(ArgumentError("Length of monomer_solver vector must match number of shapes ($Np)"))
    cache = Dict{Any, AbstractTransitionMatrix}()
    Ts = Vector{AbstractTransitionMatrix}(undef, Np)
    for i in 1:Np
        key = (c.shapes[i], solvers[i])
        Ts[i] = get!(cache, key) do
            mslv = solvers[i]
            if !(backend isa CPUBackend) &&
               (mslv isa IITM || mslv isa ConformalIITM ||
                mslv isa SurfaceIntegral || mslv isa AdaptiveSurfaceIntegral)
                transition_matrix(c.shapes[i], λ, mslv; backend = backend)
            else
                transition_matrix(c.shapes[i], λ, mslv)
            end
        end
    end
    rads = [Float64(rmax(s)) for s in c.shapes]
    return cluster_scattering_properties(Ts, c.positions, λ;
        θs, n_orientations, n_phi_scatter, n_theta_quad, radii = rads,
        linear_solver = slv.linear_solver, gmres_tol = slv.gmres_tol,
        gmres_restart = slv.gmres_restart, gmres_maxiter = slv.gmres_maxiter,
        block_size = slv.block_size, fmm_leaf_size = slv.fmm_leaf_size,
        fmm_eta = slv.fmm_eta, mlfma_digits = slv.mlfma_digits,
        full, strict = slv.strict, backend, dist)
end

