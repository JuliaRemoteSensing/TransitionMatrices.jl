# ── 3. Shared Coupled Cluster Linear-System Solver ───────────────────────────

# O(N_p) finite & distinct monomer-center validation (treats -0.0 and 0.0 as equal)
function _validate_cluster_positions(positions::AbstractVector)
    Np = length(positions)
    pos_vec = Vector{SVector{3, Float64}}(undef, Np)
    seen = Dict{Tuple{Float64, Float64, Float64}, Int}()
    sizehint!(seen, Np)
    @inbounds for i in 1:Np
        p = positions[i]
        x = Float64(p[1]) + 0.0
        y = Float64(p[2]) + 0.0
        z = Float64(p[3]) + 0.0
        (isfinite(x) && isfinite(y) && isfinite(z)) ||
            throw(ArgumentError("Monomer $i has non-finite center coordinates ($x, $y, $z)"))
        key = (x, y, z)
        prev = get(seen, key, 0)
        prev == 0 || throw(ArgumentError("Monomers $prev and $i have coincident center positions"))
        seen[key] = i
        pos_vec[i] = SVector{3, Float64}(x, y, z)
    end
    return pos_vec
end

function _cluster_solve_rhs(ops::Vector{_MonomerOp}, ranges::Vector{UnitRange{Int}},
        pos_vec::Vector{SVector{3, Float64}}, rads_vec::Union{Nothing, Vector{Float64}},
        k::Float64, B_loc::Matrix{ComplexF64}, eff_solver::Symbol;
        eff_tol::Float64, restart_i::Int, maxiter_i::Int, bs_i::Int,
        leaf_i::Int, eta_f::Float64, digits_i::Int, strict::Bool,
        backend::AbstractComputeBackend, dist::AbstractDistribution)
    Np = length(ops)
    d_tot, my_ncols = size(B_loc)
    max_res_loc = 0.0
    local_err = nothing
    P_loc = B_loc

    function _run_local_solve()
        if Np == 1 || my_ncols == 0
            return B_loc
        elseif eff_solver === :lu
            M = Matrix{ComplexF64}(I, d_tot, d_tot)
            pair_list = [(i, j) for i in 1:Np for j in (i + 1):Np]
            pair_trs = Vector{_FactoredTranslator}(undef, length(pair_list))
            Threads.@threads for idx in eachindex(pair_list)
                i, j = pair_list[idx]
                pair_trs[idx] = _build_factored_translator(pos_vec[i] - pos_vec[j], k,
                    ops[i].N, ops[j].N; kind = :outgoing)
            end
            for (idx, (i, j)) in enumerate(pair_list)
                tr = pair_trs[idx]
                d_i, d_j = ops[i].dim, ops[j].dim
                Hij = zeros(ComplexF64, d_i, d_j)
                _apply_factored_translator!(Hij, tr, Matrix{ComplexF64}(I, d_j, d_j); reverse_dir = false)
                _apply_monomer!(view(M, ranges[i], ranges[j]), ops[i], Hij;
                    alpha = -one(ComplexF64), beta = zero(ComplexF64))
                Hji = zeros(ComplexF64, d_j, d_i)
                _apply_factored_translator!(Hji, tr, Matrix{ComplexF64}(I, d_i, d_i); reverse_dir = true)
                _apply_monomer!(view(M, ranges[j], ranges[i]), ops[j], Hji;
                    alpha = -one(ComplexF64), beta = zero(ComplexF64))
            end
            return lu!(M) \ B_loc
        else
            op, precond = if eff_solver === :gmres
                max_mon_N = maximum(op.N for op in ops)
                if backend isa KABackend && max_mon_N ≤ 8 && Np ≥ 3
                    _ka_build_cluster_smuthi_action(backend, ops, ranges, pos_vec, k), identity
                else
                    pair_list = [(i, j) for i in 1:Np for j in (i + 1):Np]
                    pair_entries = Vector{Pair{Tuple{Int, Int}, _FactoredTranslator}}(undef, length(pair_list))
                    Threads.@threads for idx in eachindex(pair_list)
                        i, j = pair_list[idx]
                        pair_entries[idx] = (i, j) => _build_factored_translator(
                            pos_vec[i] - pos_vec[j], k, ops[i].N, ops[j].N; kind = :outgoing)
                    end
                    cpu_act = _ClusterDirectAction(ops, ranges, Dict(pair_entries))
                    (backend isa KABackend ? _ka_build_cluster_direct_action(backend, cpu_act) : cpu_act), identity
                end
            elseif eff_solver === :fmm
                cpu_fmm = _build_cluster_fmm(ops, ranges, pos_vec, rads_vec::Vector{Float64}, k;
                    leaf_size = leaf_i, eta = eta_f)
                fmm_op = backend isa KABackend ? _ka_build_cluster_fmm_action(backend, cpu_fmm) : cpu_fmm
                fmm_op, fmm_op.precond
            else # :mlfma
                mlf_op = _build_cluster_mlfma(ops, ranges, pos_vec, rads_vec::Vector{Float64}, k;
                    leaf_size = leaf_i, eta = eta_f, digits = digits_i)
                mlf_op, mlf_op.precond
            end

            sol = Matrix{ComplexF64}(undef, d_tot, my_ncols)
            for first in 1:bs_i:my_ncols
                last = min(first + bs_i - 1, my_ncols)
                X_blk, _, res_blk = _sie_block_gmres(op, Matrix{ComplexF64}(view(B_loc, :, first:last));
                    precond = precond, restart = restart_i, maxiter = maxiter_i, tol = eff_tol)
                max_res_loc = max(max_res_loc, res_blk)
                sol[:, first:last] .= X_blk
            end
            return sol
        end
    end

    if dist_size(dist) > 1
        try
            P_loc = _run_local_solve()
        catch err
            local_err = err
        end
        # Coordinate rank-local failures across ALL ranks before any collective result gather
        err_flag = Float64[local_err === nothing ? 0.0 : 1.0]
        dist_allreduce!(err_flag, +, dist)
        if err_flag[1] > 0.0
            local_err !== nothing && throw(local_err)
            error("Cluster solve failed on another MPI rank")
        end
    else
        P_loc = _run_local_solve()
    end

    if strict && (eff_solver === :gmres || eff_solver === :fmm || eff_solver === :mlfma) && Np > 1
        fail_flag = Float64[!(max_res_loc ≤ eff_tol) ? 1.0 : 0.0]
        dist_allreduce!(fail_flag, +, dist)
        if fail_flag[1] > 0.0
            error("Cluster Block-GMRES failed to reach gmres_tol = $eff_tol within $maxiter_i iterations (local max residual = $max_res_loc)")
        end
    end
    return P_loc
end


# ── 6. High-Level ClusterShape, ClusterTMatrix, & cluster_transition_matrix ──

"""
    ClusterShape(shapes, positions; check_overlap = true)

Composite multi-particle scatterer consisting of disjoint constituent `shapes`
centered at 3D `positions`. Each constituent can be any `AbstractShape`
(spheres, spheroids, prisms, `GaussianRandomSphere`, `CoreShellShape`, or
heterogeneous mixtures). When `check_overlap = true` (default), verifies that
the circumscribing spheres of all pairs do not overlap.
"""
struct ClusterShape{S <: AbstractVector{<:AbstractShape}, T <: Real, CT} <: AbstractShape{T, CT}
    shapes::S
    positions::Vector{SVector{3, T}}
    center::SVector{3, T}
    radius::T
end

function ClusterShape(shapes::AbstractVector{<:AbstractShape}, positions::AbstractVector;
        check_overlap::Bool = true)
    Np = length(shapes)
    Np ≥ 1 || throw(ArgumentError("ClusterShape requires at least one constituent shape"))
    length(positions) == Np ||
        throw(ArgumentError("Length of positions ($(length(positions))) must match shapes ($Np)"))
    T = float(mapreduce(_shape_real_type, promote_type, shapes; init = Float64))
    CT = promote_type(Complex{T}, mapreduce(_shape_complex_type, promote_type, shapes; init = Complex{T}))
    pos_vec = [SVector{3, T}(T(p[1]), T(p[2]), T(p[3])) for p in positions]
    rads = [T(rmax(s)) for s in shapes]
    if check_overlap
        for i in 1:Np, j in (i + 1):Np
            dist = norm(pos_vec[i] - pos_vec[j])
            min_d = rads[i] + rads[j]
            if dist < min_d * (one(T) - 1e-12)
                throw(ArgumentError(
                    "Constituent circumscribing spheres $i and $j overlap (distance $dist < $(rads[i]) + $(rads[j]))"))
            end
        end
    end
    ctr = sum(pos_vec) / Np
    R_cl = maximum(norm(pos_vec[i] - ctr) + rads[i] for i in 1:Np)
    return ClusterShape{typeof(shapes), T, CT}(shapes, pos_vec, ctr, R_cl)
end

_shape_real_type(::AbstractShape{T, CT}) where {T, CT} = T
_shape_complex_type(::AbstractShape{T, CT}) where {T, CT} = CT
rmax(c::ClusterShape) = c.radius
rmin(c::ClusterShape) = zero(c.radius)
volume(c::ClusterShape) = sum(volume, c.shapes)
volume_equivalent_radius(c::ClusterShape) = cbrt(3 * volume(c) / (4π))

function refractive_index(c::ClusterShape{S, T, CT}, x) where {S, T, CT}
    xv = SVector{3, T}(T(x[1]), T(x[2]), T(x[3]))
    for i in eachindex(c.shapes)
        # Cluster-local origin is at c.center; monomer i sits at c.positions[i] - c.center
        x_loc = xv - (c.positions[i] - c.center)
        if norm(x_loc) ≤ rmax(c.shapes[i])
            m_loc = CT(refractive_index(c.shapes[i], x_loc))
            m_loc != one(CT) && return m_loc
        end
    end
    return one(CT)
end

"""
    ClusterTMatrix(nₘₐₓ, monomer_solver;
                   linear_solver = :auto, gmres_tol = nothing,
                   gmres_restart = 40, gmres_maxiter = 200, block_size = 16,
                   fmm_leaf_size = 4, fmm_eta = 1.25, mlfma_digits = 6,
                   strict = false)

Multi-particle cluster T-matrix solver (MSTM v4-inspired) for [`ClusterShape`](@ref).
Computes each unique constituent monomer T-matrix using `monomer_solver`
(either a single `AbstractSolver` applied to all monomers or a vector of
per-monomer `AbstractSolver` instances), then solves the coupled multiple-scattering
system. For clusters containing individually rotated non-spherical monomers,
solve each monomer T-matrix, apply [`rotate`](@ref), and pass the resulting
matrices directly to [`cluster_transition_matrix`](@ref).

Available `linear_solver` modes:
- `:lu`: exact dense LU factorization of `I - T H` (CPU only)
- `:gmres`: matrix-free `O(N³)` Rotation–Axial–Rotation pairwise action on CPU
  (and SMUTHI-style `O(N_p N²)` VRAM on-the-fly GPU coupling on `KABackend`)
- `:fmm`: MSTM v4 hierarchical octree multilevel multipole translation
  (M2M → M2L → L2L) with leaf Block-Jacobi preconditioned Block-GMRES
  (`O(N_p log N_p)`; CPU and `Float64` GPU `KABackend`)
- `:mlfma`: FaSTMM / MSTM v4 diagonal plane-wave Rokhlin MLFMA with leaf
  Block-Jacobi preconditioned Block-GMRES (`O(L²)` diagonal M2L, controlled by
  `mlfma_digits = 6`; `CPUBackend()` only; `ClusterShape` automatically supplies
  monomer circumscribing radii)
- `:auto` (default): selects `:lu` for small CPU systems (`D ≤ 600`), `:gmres`
  for `Float32` GPUs or `N_p ≤ 80`, and `:fmm` for larger aggregates (does not
  auto-select `:mlfma`).

When `strict = true`, throws an error if any Block-GMRES block fails to reach
`gmres_tol` within `gmres_maxiter` iterations.
"""
struct ClusterTMatrix{MS} <: AbstractFixedSolver
    nₘₐₓ::Int
    monomer_solver::MS
    linear_solver::Symbol
    gmres_tol::Union{Nothing, Float64}
    gmres_restart::Int
    gmres_maxiter::Int
    block_size::Int
    fmm_leaf_size::Int
    fmm_eta::Float64
    mlfma_digits::Int
    strict::Bool
end

function ClusterTMatrix(nₘₐₓ::Integer, monomer_solver;
        linear_solver::Symbol = :auto,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        fmm_leaf_size::Integer = 4,
        fmm_eta::Real = 1.25,
        mlfma_digits::Integer = 6,
        strict::Bool = false)
    nₘₐₓ ≥ 1 || throw(ArgumentError("nₘₐₓ must be ≥ 1"))
    linear_solver in (:auto, :lu, :gmres, :fmm, :mlfma) ||
        throw(ArgumentError("linear_solver must be :auto, :lu, :gmres, :fmm, or :mlfma, got :$linear_solver"))
    gmres_restart ≥ 1 || throw(ArgumentError("gmres_restart must be ≥ 1"))
    gmres_maxiter ≥ 1 || throw(ArgumentError("gmres_maxiter must be ≥ 1"))
    block_size ≥ 1 || throw(ArgumentError("block_size must be ≥ 1"))
    fmm_leaf_size ≥ 1 || throw(ArgumentError("fmm_leaf_size must be ≥ 1"))
    mlfma_digits ≥ 2 || throw(ArgumentError("mlfma_digits must be ≥ 2"))
    eta_f = Float64(fmm_eta)
    (isfinite(eta_f) && eta_f ≥ 1.0) ||
        throw(ArgumentError("fmm_eta must be finite and ≥ 1.0 (got $fmm_eta)"))
    tol = gmres_tol === nothing ? nothing : Float64(gmres_tol)
    if tol !== nothing
        (isfinite(tol) && 0.0 < tol < 1.0) ||
            throw(ArgumentError("gmres_tol must satisfy 0 < gmres_tol < 1"))
    end
    return ClusterTMatrix(Int(nₘₐₓ), monomer_solver, linear_solver,
        tol, Int(gmres_restart), Int(gmres_maxiter),
        Int(block_size), Int(fmm_leaf_size), eta_f, Int(mlfma_digits), Bool(strict))
end

"""
    cluster_transition_matrix(Ts, positions, λ, nₘₐₓ;
                              origin = nothing, radii = nothing,
                              linear_solver = :auto, gmres_tol = nothing,
                              gmres_restart = 40, gmres_maxiter = 200,
                              block_size = 16, fmm_leaf_size = 4, fmm_eta = 1.25,
                              mlfma_digits = 6, strict = false,
                              backend = CPUBackend(),
                              dist = SerialDistribution()) -> TransitionMatrix{ComplexF64, nₘₐₓ}

Compute the coupled multiple-scattering cluster `TransitionMatrix` of modal
order `nₘₐₓ` for a collection of precomputed monomer T-matrices `Ts` (any mix of
`MieTransitionMatrix`, `AxisymmetricTransitionMatrix`, or general
`TransitionMatrix`) located at 3D `positions`, at host-medium wavelength `λ`.

Supports `:lu` (direct exact solve, CPU only), matrix-free `:gmres` (exact
pairwise operator to `gmres_tol`, with SMUTHI-style on-the-fly GPU coupling on
`KABackend`), MSTM v4 octree multilevel multipole `:fmm` (requires explicit
circumscribing `radii`; far pairs use finite-order box expansions controlled by
`fmm_eta` independently of `gmres_tol`), FaSTMM diagonal plane-wave `:mlfma`
(`CPUBackend()` only, requires explicit circumscribing `radii`, bandwidth
controlled by `mlfma_digits = 6`; [`ClusterTMatrix`](@ref) supplies radii
automatically from `rmax.(c.shapes)`), and `:auto` selection (`:lu` on CPU for
`D ≤ 600`; `:fmm` for `N_p > 80` on `Float64` backends when `radii` is provided,
falling back to `:gmres` whenever `radii === nothing` or on `Float32` GPUs;
`:auto` does not select `:mlfma`).
Supports GPU acceleration via `backend = gpu_backend(...)` (`:gmres`, Float64
`:fmm`, `:auto`) and MPI RHS-column parallelism via `dist`. When
`gmres_tol = nothing` (default), automatically selects `1e-8` on `Float64`
backends and `1e-5` on `Float32` backends (e.g. Metal). When `strict = true`,
throws an error if any Block-GMRES block fails to converge within `gmres_maxiter`.
"""
function cluster_transition_matrix(Ts::AbstractVector{<:AbstractTransitionMatrix},
        positions::AbstractVector, λ::Real, nₘₐₓ::Integer;
        origin = nothing,
        radii::Union{Nothing, AbstractVector{<:Real}} = nothing,
        linear_solver::Symbol = :auto,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        fmm_leaf_size::Integer = 4,
        fmm_eta::Real = 1.25,
        mlfma_digits::Integer = 6,
        strict::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(Ts)
    Np ≥ 1 || throw(ArgumentError("cluster_transition_matrix requires at least one monomer"))
    length(positions) == Np ||
        throw(ArgumentError("Length of positions ($(length(positions))) must match Ts ($Np)"))
    n_cl = Int(nₘₐₓ)
    n_cl ≥ 1 || throw(ArgumentError("nₘₐₓ must be ≥ 1"))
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
        throw(ArgumentError("fmm_eta must be finite and ≥ 1.0 (got $fmm_eta)"))
    if backend isa KABackend && linear_solver === :lu
        throw(ArgumentError(
            "KABackend supports `linear_solver = :gmres`, `:fmm` (Float64), or `:auto` for cluster_transition_matrix (got `:lu`)"))
    end
    if backend isa KABackend && linear_solver === :mlfma
        throw(ArgumentError(
            "Cluster `linear_solver = :mlfma` runs on `CPUBackend()`; use `:gmres` (SMUTHI GPU) or Float64 `:fmm` on `KABackend`"))
    end
    is_fp32 = backend_precision(backend) === Float32
    if backend isa KABackend && linear_solver === :fmm && is_fp32
        throw(ArgumentError(
            "Hierarchical octree `:fmm` requires `Float64` precision on GPU backends due to high-order M2L Hankel cancellation (got `Float32`); use `linear_solver = :gmres` on Float32 GPUs (e.g. Metal), or run `:fmm` on a Float64 GPU (CUDA/AMDGPU) or `CPUBackend()`"))
    end
    eff_tol = gmres_tol === nothing ? (is_fp32 ? 1e-5 : 1e-8) : Float64(gmres_tol)
    (isfinite(eff_tol) && 0.0 < eff_tol < 1.0) ||
        throw(ArgumentError("gmres_tol must satisfy 0 < gmres_tol < 1"))
    if is_fp32 && gmres_tol !== nothing && eff_tol < 1e-5
        throw(ArgumentError(
            "gmres_tol = $eff_tol is tighter than the 1e-5 precision floor of Float32 backends; omit `gmres_tol` for automatic selection, pass `gmres_tol ≥ 1e-5`, or use a Float64 backend"))
    end

    λ_f = Float64(λ)
    k = 2π / λ_f
    (isfinite(λ_f) && λ_f > 0.0 && isfinite(k) && k > 0.0) ||
        throw(ArgumentError("λ must be finite and positive, and k = 2π/λ must be finite and positive (got λ = $λ)"))
    pos_vec = _validate_cluster_positions(positions)

    rads_vec = if radii !== nothing
        rv = Vector{Float64}(radii)
        length(rv) == Np ||
            throw(ArgumentError("Length of radii ($(length(rv))) must match Ts ($Np)"))
        all(r -> isfinite(r) && r > 0.0, rv) ||
            throw(ArgumentError("All monomer radii must be finite and strictly positive"))
        rv
    else
        nothing
    end
    if (linear_solver === :fmm || linear_solver === :mlfma) && rads_vec === nothing
        throw(ArgumentError(
            "linear_solver = :$linear_solver requires explicit circumscribing monomer `radii` (or use `ClusterShape` + `ClusterTMatrix`, or pass `linear_solver = :gmres`)"))
    end

    r0 = origin === nothing ? (sum(pos_vec) / Np) :
         SVector{3, Float64}(Float64(origin[1]), Float64(origin[2]), Float64(origin[3]))

    ops = [_build_monomer_op(T) for T in Ts]
    ranges = Vector{UnitRange{Int}}(undef, Np)
    cur = 0
    for i in 1:Np
        ranges[i] = (cur + 1):(cur + ops[i].dim)
        cur += ops[i].dim
    end
    d_tot = cur

    # Choose solver mode based on backend, radii availability, and measured crossover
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

    # Precompute regular translators from cluster origin r0 -> monomer i: J(r_i - r0)
    # Note: J(r_i - r0) maps incident cluster VSWFs -> monomer i (forward),
    # and its reverse J(r0 - r_i) maps outgoing monomer i -> cluster origin r0!
    origin_tr = Vector{_FactoredTranslator}(undef, Np)
    Threads.@threads for i in 1:Np
        origin_tr[i] = _build_factored_translator(pos_vec[i] - r0, k, ops[i].N, n_cl;
            kind = :regular)
    end

    # Shard the 2 * M_c incident cluster RHS columns across MPI ranks
    modes_cl = collect(OrderDegreeIterator(n_cl))
    n_cols = 2 * length(modes_cl)
    col_ranges = dist_partition_all(n_cols, dist)
    my_range = col_ranges[dist_rank(dist) + 1]
    my_ncols = length(my_range)

    # Assemble local incident RHS: B_i = T_i * J(r_i - r0) * E_my_cols
    B_loc = zeros(ComplexF64, d_tot, my_ncols)
    if my_ncols > 0
        E_loc = zeros(ComplexF64, n_cols, my_ncols)
        @inbounds for (j, col) in enumerate(my_range)
            E_loc[col, j] = one(ComplexF64)
        end
        Threads.@threads for i in 1:Np
            A_i = zeros(ComplexF64, ops[i].dim, my_ncols)
            _apply_factored_translator!(A_i, origin_tr[i], E_loc; reverse_dir = false)
            _apply_monomer!(view(B_loc, ranges[i], :), ops[i], A_i)
        end
    end

    # Solve (I - T H) P_loc = B_loc via shared cluster linear solver helper
    P_loc = _cluster_solve_rhs(ops, ranges, pos_vec, rads_vec, k, B_loc, eff_solver;
        eff_tol, restart_i, maxiter_i, bs_i, leaf_i, eta_f, digits_i, strict, backend, dist)

    # Project local scattered monomer coefficients back to cluster origin r0:
    #   T_loc = ∑_i J(r0 - r_i) * P_loc^{(i)}
    T_loc = zeros(ComplexF64, n_cols, my_ncols)
    if my_ncols > 0
        for i in 1:Np
            _apply_factored_translator!(T_loc, origin_tr[i], view(P_loc, ranges[i], :);
                reverse_dir = true)
        end
    end

    T_dense = if dist_size(dist) == 1
        T_loc
    else
        T_all = Matrix{ComplexF64}(undef, n_cols, n_cols)
        dist_allgather_cols!(T_all, T_loc, length.(col_ranges), dist)
        T_all
    end

    return _sie_pack_tmatrix(T_dense, modes_cl, n_cl)
end

function transition_matrix(c::ClusterShape, λ, slv::ClusterTMatrix;
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(c.shapes)
    solvers = slv.monomer_solver isa AbstractVector ? slv.monomer_solver :
              fill(slv.monomer_solver, Np)
    length(solvers) == Np ||
        throw(ArgumentError("Length of monomer_solver vector must match number of shapes ($Np)"))

    # Deduplicate identical (shape, solver) pairs so homogeneous aggregates solve once!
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
    return cluster_transition_matrix(Ts, c.positions, λ, slv.nₘₐₓ;
        origin = c.center, radii = rads,
        linear_solver = slv.linear_solver,
        gmres_tol = slv.gmres_tol,
        gmres_restart = slv.gmres_restart,
        gmres_maxiter = slv.gmres_maxiter,
        block_size = slv.block_size,
        fmm_leaf_size = slv.fmm_leaf_size,
        fmm_eta = slv.fmm_eta,
        mlfma_digits = slv.mlfma_digits,
        strict = slv.strict,
        backend = backend,
        dist = dist)
end

