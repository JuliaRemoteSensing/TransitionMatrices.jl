# ── Distributed Memory Abstraction (Serial & MPI via Weak Extension) ─────────
#
# Zero-dependency core interface: `SerialDistribution()` is a zero-sized
# singleton whose collective primitives inline to no-ops. Multi-node MPI
# execution is activated by `using MPI` via `ext/TransitionMatricesMPIExt.jl`.

"""
    AbstractDistribution

Abstract supertype for distributed-memory execution contexts
([`SerialDistribution`](@ref), [`MPIDistribution`](@ref)). Pass `dist = ...`
to `transition_matrix` (`EBCM`, `IITM`, `SurfaceIntegral`,
`AdaptiveSurfaceIntegral`, or a prepared `transition_matrix(prep, nₘₐₓ; dist)`),
or to [`expansion_coefficients`](@ref).
"""
abstract type AbstractDistribution end

"""
    SerialDistribution() <: AbstractDistribution

Default single-process distribution context (zero overhead; all collectives are
inlined no-ops).
"""
struct SerialDistribution <: AbstractDistribution end

"""
    MPIDistribution{C} <: AbstractDistribution

MPI distributed-memory context wrapping an `MPI.Comm` communicator. Construct
via [`mpi_distribution`](@ref) once `MPI.jl` is loaded (`using MPI`).
"""
struct MPIDistribution{C} <: AbstractDistribution
    comm::C
end

"""
    mpi_distribution(comm) -> MPIDistribution

Wrap an `MPI.Comm` communicator (e.g. `mpi_distribution(MPI.COMM_WORLD)`) as a
`TransitionMatrices` distribution context. Requires `using MPI` to load
`TransitionMatricesMPIExt`.
"""
function mpi_distribution(comm)
    throw(ArgumentError(
        "mpi_distribution expects an MPI.Comm (load `using MPI` first); got $(typeof(comm))"))
end

"""
    dist_rank(d::AbstractDistribution) -> Int

Return the 0-based rank index within distribution context `d` (`0` for `SerialDistribution`).
"""
dist_rank(::SerialDistribution) = 0

"""
    dist_size(d::AbstractDistribution) -> Int

Return the total number of participating ranks in `d` (`1` for `SerialDistribution`).
"""
dist_size(::SerialDistribution) = 1

"""
    dist_partition(n::Int, d::AbstractDistribution) -> UnitRange{Int}

Return the contiguous 1-based range of `1:n` owned by `dist_rank(d)` across
`dist_size(d)` ranks (balanced to within 1 item; empty `1:0` if `dist_rank(d) ≥ n`).
"""
function dist_partition(n::Int, d::AbstractDistribution)
    n ≥ 0 || throw(ArgumentError("Partition count must be non-negative"))
    p = dist_size(d)
    r = dist_rank(d)
    p == 1 && return 1:n
    q, rem = divrem(n, p)
    len = q + (r < rem ? 1 : 0)
    len == 0 && return 1:0
    start = r * q + min(r, rem) + 1
    return start:(start + len - 1)
end

"""
    dist_partition_all(n::Int, d::AbstractDistribution) -> Vector{UnitRange{Int}}

Return the partition ranges of `1:n` for all ranks `0:(dist_size(d) - 1)`.
"""
function dist_partition_all(n::Int, d::AbstractDistribution)
    p = dist_size(d)
    q, rem = divrem(n, p)
    ranges = Vector{UnitRange{Int}}(undef, p)
    pos = 1
    for r in 0:(p - 1)
        len = q + (r < rem ? 1 : 0)
        ranges[r + 1] = len == 0 ? (1:0) : (pos:(pos + len - 1))
        pos += len
    end
    return ranges
end

"""
    dist_cyclic_indices(items::AbstractVector, d::AbstractDistribution) -> Vector

Return the cyclic subset of `items` owned by `dist_rank(d)` (for balancing
non-uniform workloads such as azimuthal modes `m ∈ 0:nₘₐₓ` or `J ∈ 0:2N`).
"""
function dist_cyclic_indices(items::AbstractVector, d::AbstractDistribution)
    p = dist_size(d)
    p == 1 && return collect(items)
    r = dist_rank(d)
    return [items[i] for i in (r + 1):p:length(items)]
end

"""
    dist_allreduce!(buf::AbstractArray, op, d::AbstractDistribution)

In-place all-reduce of `buf` across all ranks in `d` using associative operator `op`.
No-op for `SerialDistribution()`.
"""
dist_allreduce!(buf::AbstractArray, op, ::SerialDistribution) = buf

"""
    dist_allgather_cols!(dst::Matrix, src::Matrix, col_counts::Vector{Int}, d::AbstractDistribution)

Gather column-major matrix shards `src` (with `size(src, 1) == size(dst, 1)` and
`size(src, 2) == col_counts[dist_rank(d) + 1]`) from every rank in `d` into
`dst` (`size(dst, 2) == sum(col_counts)`). For `SerialDistribution()`, copies
`src` into `dst`.
"""
function dist_allgather_cols!(dst::Matrix{T}, src::Matrix{T},
        col_counts::Vector{Int}, ::SerialDistribution) where {T}
    copyto!(dst, src)
    return dst
end

# Reject non-isbitstype element types (e.g. `Arb`/`Acb`/`BigFloat`) before doing
# local work on multi-rank runs, since MPI datatypes require `isbitstype`.
function _check_dist_eltype(::Type{CT}, d::AbstractDistribution) where {CT}
    if dist_size(d) > 1 && !isbitstype(CT)
        throw(ArgumentError(
            "Distributed execution (`dist_size(dist) > 1`) requires an `isbitstype` element type (e.g. ComplexF64, ComplexF32, Complex{Double64}); got $CT"))
    end
    return nothing
end

# Pack a collection of matrix blocks (zeroing unowned entries), perform ONE
# batched `dist_allreduce!`, and unpack back in place (avoids N separate MPI
# round-trips for axisymmetric m-mode blocks).
function dist_allreduce_blocks!(blocks::AbstractVector{Matrix{T}},
        owned::AbstractSet{Int}, indices::AbstractVector{Int},
        d::AbstractDistribution) where {T}
    dist_size(d) == 1 && return blocks
    total = sum(length(blocks[idx]) for idx in indices; init = 0)
    flat = zeros(T, total)
    pos = 1
    for idx in indices
        blk = blocks[idx]
        n = length(blk)
        if idx in owned
            copyto!(flat, pos, blk, 1, n)
        end
        pos += n
    end
    dist_allreduce!(flat, +, d)
    pos = 1
    for idx in indices
        blk = blocks[idx]
        n = length(blk)
        copyto!(blk, 1, flat, pos, n)
        pos += n
    end
    return blocks
end

@testitem "Distributed MPI abstraction: partition helpers and real 3-rank MPI.mpiexec verification" begin
    using MPI
    using TransitionMatrices: SerialDistribution, MPIDistribution, mpi_distribution,
                              dist_rank, dist_size, dist_partition, dist_partition_all,
                              dist_cyclic_indices, dist_allreduce!, dist_allgather_cols!

    # 1. SerialDistribution primitives
    sd = SerialDistribution()
    @test dist_rank(sd) == 0
    @test dist_size(sd) == 1
    @test dist_partition(5, sd) == 1:5
    @test dist_partition_all(5, sd) == [1:5]
    @test dist_cyclic_indices(0:4, sd) == [0, 1, 2, 3, 4]
    @test_throws ArgumentError dist_partition(-1, sd)
    buf = [1.0, 2.0]
    @test dist_allreduce!(buf, +, sd) === buf
    dst = zeros(2, 2)
    src = [1.0 2.0; 3.0 4.0]
    @test dist_allgather_cols!(dst, src, [2], sd) == src

    # 2. Single-rank MPIDistribution fast path & argument validation
    @test_throws ArgumentError mpi_distribution(:not_a_comm)
    MPI.Initialized() || MPI.Init()
    md1 = mpi_distribution(MPI.COMM_WORLD)
    @test md1 isa MPIDistribution
    @test dist_rank(md1) == 0
    @test dist_size(md1) == 1
    @test dist_allreduce!(buf, +, md1) === buf
    @test dist_allgather_cols!(dst, src, [2], md1) == src
    @test_throws DimensionMismatch dist_allgather_cols!(zeros(3, 2), src, [2], md1)

    # 3. Real 2-process MPI end-to-end verification against SerialDistribution
    script = """
    using MPI, Test, Rotations, TransitionMatrices
    using TransitionMatrices: dist_rank, dist_size, dist_partition, dist_partition_all
    MPI.Init()
    d = mpi_distribution(MPI.COMM_WORLD)
    @test dist_size(d) == 2
    r = dist_rank(d)

    # Partition & empty-shard checks across 2 ranks
    r1 = dist_partition(1, d)
    @test (r == 1 ? isempty(r1) : length(r1) == 1)
    @test sum(length, dist_partition_all(9, d)) == 9

    λ = 2π
    sph = Spheroid(1.0, 1.8, 1.5 + 0.02im)

    # A. Axisymmetric EBCM (m-mode cyclic sharding across 2 ranks)
    T_ebcm_d = transition_matrix(sph, λ, EBCM(4, 30); dist = d)
    if r == 0
        T_ebcm_s = transition_matrix(sph, λ, EBCM(4, 30))
        @test maximum(maximum(abs, a .- b) for (a, b) in zip(T_ebcm_d.𝐓, T_ebcm_s.𝐓)) < 1e-13
    end

    # B. Axisymmetric IITM, N-fold Prism IITM, and ConformalIITM across 2 ranks
    T_iitm_d = transition_matrix(sph, λ, IITM(4, 8, 16); dist = d)
    if r == 0
        T_iitm_s = transition_matrix(sph, λ, IITM(4, 8, 16))
        @test maximum(maximum(abs, a .- b) for (a, b) in zip(T_iitm_d.𝐓, T_iitm_s.𝐓)) < 1e-13
    end

    pr6 = Prism(6, 1.0, 2.0, 1.5 + 0.02im)
    T_nf_d = transition_matrix(pr6, λ, IITM(3, 6, 12, 12); dist = d)
    if r == 0
        T_nf_s = transition_matrix(pr6, λ, IITM(3, 6, 12, 12))
        @test maximum(abs, T_nf_d.container .- T_nf_s.container) < 1e-13
    end

    T_cf_d = transition_matrix(sph, λ, ConformalIITM(3, 4, 8); dist = d)
    if r == 0
        T_cf_s = transition_matrix(sph, λ, ConformalIITM(3, 4, 8))
        @test maximum(maximum(abs, a .- b) for (a, b) in zip(T_cf_d.𝐓, T_cf_s.𝐓)) < 1e-13
    end

    T_cfp_d = transition_matrix(pr6, λ, ConformalIITM(3, 4, 8); dist = d)
    if r == 0
        T_cfp_s = transition_matrix(pr6, λ, ConformalIITM(3, 4, 8))
        @test maximum(abs, T_cfp_d.container .- T_cfp_s.container) < 1e-13
    end

    # C. Streaming general expansion_coefficients (J cyclic sharding, full = true)
    T_rot = rotate(T_ebcm_d, RotZYZ(0.3, 0.7, 0.5))
    c_d = expansion_coefficients(T_rot, λ; full = true, dist = d)
    if r == 0
        c_s = expansion_coefficients(T_rot, λ; full = true)
        @test all(isapprox.(c_s, c_d; atol = 1e-12))
    end

    # D. SurfaceIntegral (:gmres) + prepare_sie RHS-column sharding (uneven 3 -> 2,1 split)
    slv_sie = SurfaceIntegral(2; subdivisions = 1, node_order = 3, public_order = 4,
        near_order = 4, radiation_order = 4, linear_solver = :gmres, gmres_tol = 1e-9)
    prep = prepare_sie(sph, λ, slv_sie)
    T_sie_d = transition_matrix(prep, 2; dist = d)
    T_sie1_d = transition_matrix(prep, 1; dist = d)
    if r == 0
        T_sie_s = transition_matrix(prep, 2)
        T_sie1_s = transition_matrix(prep, 1)
        @test maximum(abs, T_sie_d.container .- T_sie_s.container) /
              maximum(abs, T_sie_s.container) < 1e-7
        @test maximum(abs, T_sie1_d.container .- T_sie1_s.container) /
              maximum(abs, T_sie1_s.container) < 1e-7
    end

    # E. AdaptiveSurfaceIntegral on GaussianRandomSphere across 2 ranks
    triplets = [(2, -2, 0.7835), (2, 0, 0.4050), (2, 1, -1.0760)]
    grs = GaussianRandomSphere(1.0, 0.05, triplets, 1.311 + 0.01im)
    slv_ad = AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 2, nₘₐₓ = 3, step = 1, subdivisions = 1,
        node_order = 3, public_order = 4, near_order = 4, radiation_order = 4,
        rtol_Csca = 1e-2, rtol_Cext = 1e-2, atol_g = 1e-2, linear_solver = :lu)
    T_ad_d = transition_matrix(grs, λ, slv_ad; dist = d)
    if r == 0
        T_ad_s = transition_matrix(grs, λ, slv_ad)
        @test maximum(abs, T_ad_d.container .- T_ad_s.container) < 1e-12
    end

    # F. Multi-particle cluster_transition_matrix & cluster_scattering_properties across 2 ranks
    T_m = MieTransitionMatrix{ComplexF64, 3}(0.4, 1.5 + 0.01im)
    pos_cl = [(0.0, 0.0, -0.5), (0.0, 0.0, 0.5)]
    T_cl_d = cluster_transition_matrix([T_m, T_m], pos_cl, λ, 5; linear_solver = :gmres, dist = d)
    pw_d = cluster_scattering_properties([T_m, T_m], pos_cl, λ; θs = [0.0, 90.0, 180.0],
        n_orientations = 7, n_phi_scatter = 8, linear_solver = :gmres, gmres_tol = 1e-12, dist = d)
    if r == 0
        T_cl_s = cluster_transition_matrix([T_m, T_m], pos_cl, λ, 5; linear_solver = :gmres)
        @test maximum(abs, T_cl_d.container .- T_cl_s.container) < 1e-11
        pw_s = cluster_scattering_properties([T_m, T_m], pos_cl, λ; θs = [0.0, 90.0, 180.0],
            n_orientations = 7, n_phi_scatter = 8, linear_solver = :gmres, gmres_tol = 1e-12)
        @test isapprox(pw_d.Cext, pw_s.Cext; rtol = 1e-10)
        @test maximum(abs, pw_d.F .- pw_s.F) < 1e-10
    end

    MPI.Finalize()
    """
    mktempdir() do dir
        path = joinpath(dir, "test_mpi_2ranks.jl")
        write(path, script)
        proj = dirname(Base.active_project())
        cmd = `$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) -t 1 --startup-file=no --code-coverage=none --project=$proj $path`
        @test success(run(cmd))
    end

    # 4. In-process 2-rank MockDistribution (exercises multi-rank branches in parent process for Codecov)
    struct _MockDist <: TransitionMatrices.AbstractDistribution
        rank::Int
        size::Int
    end
    TransitionMatrices.dist_rank(d::_MockDist) = d.rank
    TransitionMatrices.dist_size(d::_MockDist) = d.size
    TransitionMatrices.dist_allreduce!(buf::AbstractArray, op, ::_MockDist) = buf
    function TransitionMatrices.dist_allgather_cols!(dst::Matrix{T}, src::Matrix{T},
            col_counts::Vector{Int}, d::_MockDist) where {T}
        fill!(dst, zero(T))
        off = sum(col_counts[1:d.rank]; init = 0)
        nc = col_counts[d.rank + 1]
        if nc > 0
            dst[:, (off + 1):(off + nc)] .= src
        end
        return dst
    end
    md0 = _MockDist(0, 2)
    md1_mock = _MockDist(1, 2)
    @test dist_partition(1, md1_mock) == 1:0
    @test dist_partition_all(5, md0) == [1:3, 4:5]
    @test dist_cyclic_indices(0:4, md0) == [0, 2, 4]
    @test dist_cyclic_indices(0:4, md1_mock) == [1, 3]

    # Exercise multi-rank solver dispatch paths in-process (EBCM, IITM, SIE, Adaptive SIE)
    using Arblib: Arb, Acb
    using TransitionMatrices: Spheroid, Prism, GaussianRandomSphere, EBCM, IITM,
                              ConformalIITM, SurfaceIntegral, AdaptiveSurfaceIntegral,
                              transition_matrix, prepare_sie, dist_allreduce_blocks!
    @test dist_allreduce_blocks!([zeros(1, 1)], Set([1]), [1], sd) == [zeros(1, 1)]
    sph_m = Spheroid(1.0, 1.5, 1.4 + 0.01im)
    pr_m = Prism(4, 1.0, 1.5, 1.4 + 0.01im)
    grs_m = GaussianRandomSphere(1.0, 0.05, [(2, 0, 0.3)], 1.4 + 0.01im)
    @test transition_matrix(sph_m, 2π, EBCM(3, 24); dist = md0) isa
          TransitionMatrices.AxisymmetricTransitionMatrix
    @test transition_matrix(sph_m, 2π, IITM(3, 8, 16); dist = md0) isa
          TransitionMatrices.AxisymmetricTransitionMatrix
    @test transition_matrix(pr_m, 2π, IITM(3, 6, 12, 12); dist = md0) isa
          TransitionMatrices.TransitionMatrix
    @test transition_matrix(sph_m, 2π, ConformalIITM(3, 4, 8); dist = md0) isa
          TransitionMatrices.AxisymmetricTransitionMatrix
    @test transition_matrix(pr_m, 2π, ConformalIITM(3, 4, 8); dist = md0) isa
          TransitionMatrices.TransitionMatrix
    @test_throws ArgumentError transition_matrix(grs_m, 2π, IITM(3, 6, 12, 12); dist = md0)
    # Non-isbitstype (Arb/Acb) rejected upfront on multi-rank runs
    sph_arb = Spheroid(Arb(1.0), Arb(1.5), Acb(1.4, 0.01))
    @test_throws ArgumentError transition_matrix(sph_arb, Arb(2π), EBCM(3, 24); dist = md0)
    @test_throws ArgumentError transition_matrix(sph_arb, Arb(2π), IITM(3, 6, 12); dist = md0)
    @test_throws ArgumentError transition_matrix(sph_arb, Arb(2π), ConformalIITM(3, 4, 8);
        dist = md0)
    prep_m = prepare_sie(sph_m, 2π, SurfaceIntegral(2; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 4, radiation_order = 4, linear_solver = :lu))
    @test transition_matrix(prep_m, 2; dist = md0) isa TransitionMatrices.TransitionMatrix
    @test transition_matrix(prep_m, 1; dist = _MockDist(3, 4)) isa
          TransitionMatrices.TransitionMatrix
    @test transition_matrix(sph_m, 2π, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 1, nₘₐₓ = 2,
        step = 1, subdivisions = 1, node_order = 3, public_order = 4, near_order = 4,
        radiation_order = 4, linear_solver = :lu); dist = md0) isa
          TransitionMatrices.TransitionMatrix
    @test transition_matrix(sph_m, 2π, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 1, nₘₐₓ = 2,
        step = 1, subdivisions = 1, node_order = 3, public_order = 4, near_order = 4,
        radiation_order = 4, linear_solver = :lu); dist = _MockDist(3, 4)) isa
          TransitionMatrices.TransitionMatrix
end
