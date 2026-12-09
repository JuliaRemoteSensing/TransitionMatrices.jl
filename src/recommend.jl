# ── Transparent Solver Recommendation (recommend_solver) ─────────────────────

function _wiscombe_order(x::Float64, rtol::Float64)
    pad = rtol ≤ 1e-6 ? 4 : (rtol ≤ 1e-4 ? 3 : 2)
    return max(3, ceil(Int, x + 4.05 * cbrt(max(x, 0.1)) + pad))
end

"""
    recommend_solver(shape::AbstractShape, λ::Real;
                     backend::AbstractComputeBackend = CPUBackend(),
                     rtol::Real = 1e-4,
                     nₘₐₓ::Union{Nothing, Integer} = nothing,
                     explain::Bool = false)

Return a concrete, inspectable [`AbstractFixedSolver`](@ref) tailored to
`shape`, host-medium wavelength `λ`, compute `backend`, and target relative
tolerance `rtol`. Pass `explain = true` to return `(; solver, reason)` with a
short explanation of the selection.

Selection summary:
- `Spheroid`: [`EBCM`](@ref) (`stable = true` `F⁺` for aspect ratio `> 2` or
  `x > 20`, classic `EBCM` otherwise).
- `Chebyshev`, `SuperSpheroidRevolved`: [`EBCM`](@ref) (`stable = false`) for
  `x ≤ 15`, and axisymmetric [`IITM`](@ref) for `x > 15`.
- `Cylinder`, `Prism`, `Bullet`: [`ConformalIITM`](@ref) for faceted /
  piecewise-smooth boundaries.
- `GaussianRandomSphere`, `CoreShellShape`: [`SurfaceIntegral`](@ref) with
  backend-aware linear solver (`:lu` / `:gmres` / lossless `:mlfma` on `Float64`).
- `ClusterShape`: [`ClusterTMatrix`](@ref) recursively recommending per-monomer
  solvers and selecting `:lu` (small CPU `D ≤ 600`), `:gmres` (SMUTHI GPU on
  `Float32` / Metal or `N_p ≤ 80`), `:mlfma` (large CPU aggregates), or `:fmm`
  (large `Float64` GPU aggregates).
- Any other `AbstractShape` (including `SuperSpheroid`, `SuperEllipsoid`, or
  external wrappers such as `ParticleModels.jl` inhomogeneous particles):
  [`IITM`](@ref) using only the public `AbstractShape` interface (`rmax`,
  `rmin`, `refractive_index`, `volume_equivalent_radius`, `has_symmetric_plane`).

!!! note "Time-harmonic sign convention"
    All solvers assume the ``e^{-i\\omega t}`` convention of Mishchenko et al.
    (2002), where passive absorbing media have relative refractive index
    ``\\operatorname{Im}(m) \\ge 0``.
"""
function recommend_solver(shape::AbstractShape, λ::Real;
        backend::AbstractComputeBackend = CPUBackend(),
        rtol::Real = 1e-4,
        nₘₐₓ::Union{Nothing, Integer} = nothing,
        explain::Bool = false)
    λ_f = Float64(λ)
    (isfinite(λ_f) && λ_f > 0.0) || throw(ArgumentError("λ must be finite and positive (got $λ)"))
    rtol_f = Float64(rtol)
    (isfinite(rtol_f) && 0.0 < rtol_f < 1.0) ||
        throw(ArgumentError("rtol must satisfy 0 < rtol < 1 (got $rtol)"))
    if nₘₐₓ !== nothing
        Int(nₘₐₓ) ≥ 1 || throw(ArgumentError("nₘₐₓ must be ≥ 1 (got $nₘₐₓ)"))
    end

    R = Float64(rmax(shape))
    (isfinite(R) && R > 0.0) ||
        throw(ArgumentError("rmax(shape) must be finite and positive (got $R)"))
    x = 2π * R / λ_f
    N = nₘₐₓ === nothing ? _wiscombe_order(x, rtol_f) : Int(nₘₐₓ)
    is_gpu = backend isa KABackend
    is_fp32 = backend_precision(backend) === Float32

    solver, reason = if shape isa ClusterShape
        Np = length(shape.shapes)
        cache = Dict{Any, AbstractFixedSolver}()
        mon_solvers = Vector{AbstractFixedSolver}(undef, Np)
        for i in 1:Np
            s_i = shape.shapes[i]
            mon_solvers[i] = get!(cache, s_i) do
                recommend_solver(s_i, λ_f; backend = backend, rtol = rtol_f)
            end
        end
        all_same = all(==(mon_solvers[1]), mon_solvers)
        ms = all_same ? mon_solvers[1] : mon_solvers
        d_tot = sum(s -> 2 * s.nₘₐₓ * (s.nₘₐₓ + 2), mon_solvers)
        lslv, lreason = if !is_gpu && d_tot ≤ 600
            :lu, "small coupled system (D=$d_tot ≤ 600) on CPU"
        elseif is_fp32 || Np ≤ 80
            :gmres, (is_gpu ? "GPU SMUTHI on-the-fly pairwise coupling" : "medium cluster (N_p=$Np ≤ 80)")
        elseif !is_gpu
            :mlfma, "large CPU cluster (N_p=$Np > 80) via O(L²) diagonal plane-wave MLFMA"
        else
            :fmm, "large Float64 GPU cluster (N_p=$Np > 80) via octree multipole FMM"
        end
        ClusterTMatrix(N, ms; linear_solver = lslv),
            "ClusterShape (N_p=$Np, x=$(round(x; digits=2))): ClusterTMatrix(:$lslv — $lreason)"
    elseif shape isa Spheroid
        ar = max(Float64(shape.a) / Float64(shape.c), Float64(shape.c) / Float64(shape.a))
        use_stable = ar > 2.0 || x > 20.0
        Ng = max(24, ceil(Int, 4 * N + 8 * min(ar, 6.0)))
        isodd(Ng) && (Ng += 1)
        EBCM(N, Ng; stable = use_stable),
            "Spheroid (aspect=$(round(ar; digits=2)), x=$(round(x; digits=2))): EBCM(stable=$use_stable)"
    elseif shape isa Chebyshev || shape isa SuperSpheroidRevolved
        if x ≤ 15.0
            Ng = max(32, 5 * N)
            isodd(Ng) && (Ng += 1)
            EBCM(N, Ng; stable = false),
                "Smooth axisymmetric $(nameof(typeof(shape))) (x=$(round(x; digits=2))): EBCM"
        else
            Nr = max(12, ceil(Int, 2.0 * x) + 6)
            Nθ = max(32, 4 * N)
            IITM(N, Nr, Nθ),
                "Large axisymmetric $(nameof(typeof(shape))) (x=$(round(x; digits=2)) > 15): axisymmetric IITM"
        end
    elseif shape isa Cylinder || shape isa Prism || shape isa Bullet
        Nr = max(6, ceil(Int, 1.5 * x) + 4)
        Nt = max(10, ceil(Int, 2.0 * N) + 4)
        ConformalIITM(N, Nr, Nt),
            "Faceted / piecewise-smooth $(nameof(typeof(shape))) (x=$(round(x; digits=2))): ConformalIITM"
    elseif shape isa GaussianRandomSphere || shape isa CoreShellShape
        sub = x > 6.0 ? 3 : (x > 2.5 ? 2 : 1)
        nord = rtol_f ≤ 1e-5 ? 4 : 3
        pord = max(6, nord + 2)
        n_ifaces = shape isa CoreShellShape ? 2 : 1
        n_unk = 4 * n_ifaces * 6 * sub * sub * nord * nord
        lossless_single = (shape isa GaussianRandomSphere) &&
                          real(shape.m) > 0 && iszero(imag(shape.m))
        lslv = if is_gpu
            (lossless_single && !is_fp32 && n_unk ≥ 4000) ? :mlfma : :gmres
        else
            if n_unk ≤ 1600
                :lu
            elseif lossless_single
                :mlfma
            else
                :gmres
            end
        end
        SurfaceIntegral(N; subdivisions = sub, node_order = nord,
            public_order = pord, near_order = pord,
            radiation_order = max(6, ceil(Int, 1.5 * N)), linear_solver = lslv),
            "Smooth 3D $(nameof(typeof(shape))) (x=$(round(x; digits=2)), 4N=$n_unk): SurfaceIntegral(:$lslv)"
    else
        # Generic AbstractShape (SuperSpheroid, SuperEllipsoid, external ParticleModels wrappers)
        Nr = max(10, ceil(Int, 2.0 * x) + 6)
        Nθ = max(20, 3 * N)
        Nφ = max(20, 3 * N)
        r_seed = hasfield(typeof(shape), :m) ? nothing : 0.0
        IITM(N, Nr, Nθ, Nφ; rₘᵢₙ = r_seed),
            "General AbstractShape $(nameof(typeof(shape))) (x=$(round(x; digits=2))): IITM"
    end

    return explain ? (; solver, reason) : solver
end

@testitem "recommend_solver selects concrete executable solvers across all shape families" begin
    using KernelAbstractions
    using TransitionMatrices: SVector, AbstractShape, Spheroid, Chebyshev, Cylinder, Prism,
                              Bullet, SuperEllipsoid, GaussianRandomSphere, CoreShellShape,
                              ClusterShape, EBCM, ConformalIITM, IITM, SurfaceIntegral,
                              ClusterTMatrix, recommend_solver, transition_matrix,
                              gpu_backend, scattering_cross_section,
                              rmax, rmin, volume, volume_equivalent_radius, refractive_index

    λ = 2π
    bk64 = gpu_backend(KernelAbstractions.CPU())
    bk32 = gpu_backend(KernelAbstractions.CPU(); precision = Float32)

    # 1. Spheroid: mild -> classic EBCM, high aspect -> stabilized EBCM
    s_mild = Spheroid(0.8, 1.0, 1.5 + 0.01im)
    s_elong = Spheroid(0.4, 1.4, 1.5 + 0.01im)
    slv_m, r_m = recommend_solver(s_mild, λ; explain = true)
    slv_e = recommend_solver(s_elong, λ)
    @test slv_m isa EBCM && !slv_m.stable && occursin("EBCM", r_m)
    @test slv_e isa EBCM && slv_e.stable
    @test scattering_cross_section(transition_matrix(s_mild, λ, slv_m), λ) > 0.0

    # 2. Chebyshev -> EBCM (x <= 15) / axisymmetric IITM (x > 15); Cylinder / Prism / Bullet -> ConformalIITM
    ch_small = Chebyshev(0.8, 0.1, 4, 1.5 + 0.01im)
    slv_ch_s = recommend_solver(ch_small, λ; nₘₐₓ = 4)
    @test slv_ch_s isa EBCM && !slv_ch_s.stable
    C_ch_ebcm = scattering_cross_section(transition_matrix(ch_small, λ, slv_ch_s), λ)
    C_ch_iitm = scattering_cross_section(transition_matrix(ch_small, λ, IITM(4, 12, 32)), λ)
    @test isapprox(C_ch_iitm, C_ch_ebcm; rtol = 2e-2)
    ch_big = Chebyshev(16.0, 0.05, 4, 1.5 + 0.01im)
    slv_ch_b = recommend_solver(ch_big, λ; nₘₐₓ = 3)
    @test slv_ch_b isa IITM && slv_ch_b.Nφ === nothing
    @test recommend_solver(Cylinder(0.5, 1.0, 1.5 + 0.01im), λ) isa ConformalIITM
    @test recommend_solver(Prism(6, 0.4, 0.8, 1.4 + 0.01im), λ) isa ConformalIITM
    @test recommend_solver(Bullet(6, 0.4, 0.6, 0.4, 1.4 + 0.01im), λ) isa ConformalIITM

    # 3. GaussianRandomSphere & CoreShellShape -> SurfaceIntegral (CPU :lu / :mlfma / :gmres, GPU :gmres)
    grs_lossy = GaussianRandomSphere(0.8, 0.08, [(2, 0, 0.5)], 1.45 + 0.02im)
    grs_big_lossless = GaussianRandomSphere(7.0, 0.05, [(2, 0, 0.5)], 1.45 + 0.0im)
    grs_big_neg_re = GaussianRandomSphere(7.0, 0.0, [(2, 0, 0.5)], -1.45 + 0.0im)
    grs_big_lossy = GaussianRandomSphere(7.0, 0.05, [(2, 0, 0.5)], 1.45 + 0.02im)
    cs = CoreShellShape(Spheroid(0.8, 0.8, 1.4 + 0.01im), Spheroid(0.4, 0.4, 1.6 + 0.02im))
    slv_grs = recommend_solver(grs_lossy, λ; nₘₐₓ = 3)
    @test slv_grs isa SurfaceIntegral && slv_grs.linear_solver === :lu
    @test recommend_solver(grs_lossy, λ; backend = bk32).linear_solver === :gmres
    @test recommend_solver(grs_big_lossless, λ).linear_solver === :mlfma
    @test recommend_solver(grs_big_neg_re, λ).linear_solver === :gmres
    @test recommend_solver(grs_big_lossy, λ).linear_solver === :gmres
    @test recommend_solver(grs_big_lossless, λ; rtol = 1e-6, backend = bk64).linear_solver === :gmres
    @test recommend_solver(cs, λ) isa SurfaceIntegral

    # 4. ClusterShape -> ClusterTMatrix (small CPU :lu, Metal GPU :gmres, large CPU :mlfma, large Float64 GPU :fmm)
    sp = Spheroid(0.3, 0.3, 1.5 + 0.01im)
    cl2 = ClusterShape([sp, sp], [SVector(0.0, 0.0, -0.5), SVector(0.0, 0.0, 0.5)])
    slv_cl2 = recommend_solver(cl2, λ; nₘₐₓ = 4)
    @test slv_cl2 isa ClusterTMatrix && slv_cl2.linear_solver === :lu
    @test scattering_cross_section(transition_matrix(cl2, λ, slv_cl2), λ) > 0.0
    @test recommend_solver(cl2, λ; backend = bk32).linear_solver === :gmres
    pos81 = [SVector(1.2 * ix, 1.2 * iy, 1.2 * iz) for ix in 0:2, iy in 0:2, iz in 0:8][:]
    cl81 = ClusterShape(fill(sp, 81), pos81)
    @test recommend_solver(cl81, λ).linear_solver === :mlfma
    @test recommend_solver(cl81, λ; backend = bk64).linear_solver === :fmm
    @test recommend_solver(cl81, λ; backend = bk32).linear_solver === :gmres

    # 5. SuperEllipsoid & custom external AbstractShape without `.m` -> IITM (rₘᵢₙ = 0 safe for inhomogeneous!)
    @test recommend_solver(SuperEllipsoid(0.6, 0.5, 0.4, 2.0, 2.0, 1.4 + 0.01im), λ) isa IITM
    struct _ExtParticle{S} <: AbstractShape{Float64, ComplexF64}
        inner::S
    end
    TransitionMatrices.rmax(p::_ExtParticle) = rmax(p.inner)
    TransitionMatrices.rmin(p::_ExtParticle) = rmin(p.inner)
    TransitionMatrices.volume(p::_ExtParticle) = volume(p.inner)
    TransitionMatrices.volume_equivalent_radius(p::_ExtParticle) = volume_equivalent_radius(p.inner)
    # Intentionally type x::NTuple{3, Float64} to verify tuple-consistent IITM queries
    TransitionMatrices.refractive_index(p::_ExtParticle, x::NTuple{3, Float64}) = refractive_index(p.inner, x)
    ext_p = _ExtParticle(Spheroid(0.4, 0.5, 1.5 + 0.01im))
    slv_ext = recommend_solver(ext_p, λ; nₘₐₓ = 2)
    @test slv_ext isa IITM && slv_ext.rₘᵢₙ == 0.0
    @test scattering_cross_section(transition_matrix(ext_p, λ, IITM(2, 6, 8, 8)), λ) > 0.0
    # Concentric core-shell wrapped without `.m`: rmin == rmax == 0.8, so rₘᵢₙ = 0 integrates BOTH core & shell!
    ext_cs = _ExtParticle(cs)
    C_cs_ref = scattering_cross_section(transition_matrix(cs, λ, IITM(3, 8, 12, 12)), λ)
    C_cs_wrap = scattering_cross_section(transition_matrix(ext_cs, λ, IITM(3, 12, 12, 12)), λ)
    @test isapprox(C_cs_wrap, C_cs_ref; rtol = 5e-2)
    # Explicit rₘᵢₙ > 0 on tuple-only homogeneous wrapper matches built-in IITM seed identically
    C_hom_seed = scattering_cross_section(transition_matrix(ext_p, λ, IITM(2, 4, 8, 8; rₘᵢₙ = rmin(ext_p))), λ)
    C_hom_ref = scattering_cross_section(transition_matrix(ext_p.inner, λ, IITM(2, 4, 8, 8)), λ)
    @test isapprox(C_hom_seed, C_hom_ref; rtol = 1e-12)

    # 6. Validation errors
    @test_throws ArgumentError recommend_solver(s_mild, 0.0)
    @test_throws ArgumentError recommend_solver(s_mild, λ; rtol = 2.0)
    @test_throws ArgumentError recommend_solver(s_mild, λ; nₘₐₓ = 0)
end
