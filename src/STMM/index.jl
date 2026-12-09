include("translation.jl")
include("octree_fmm.jl")
include("mlfma.jl")
include("solver.jl")
include("plane_wave.jl")

@testitem "Multi-particle Cluster T-matrix (VSWF translation, bisphere, heterogeneous aggregate, MSTM-v4 FMM)" begin
    using Rotations: RotZYZ
    using TransitionMatrices: SVector, norm, I, AbstractShape,
                              Spheroid, Prism, ClusterShape, ClusterTMatrix,
                              EBCM, ConformalIITM, MieTransitionMatrix,
                              transition_matrix, cluster_transition_matrix,
                              vswf_translation_matrix, vswf, rotate,
                              scattering_cross_section, extinction_cross_section,
                              asymmetry_parameter, volume, volume_equivalent_radius,
                              rmax, rmin, refractive_index, wigner_d_recursion!,
                              OrderDegreeIterator, _is_reciprocal,
                              _solver_computation_spec

    λ = 2π
    k = 1.0

    # 1. Exact VSWF translation theorem: pointwise regular/outgoing + group composition + reverse_dir
    r_vec = SVector(0.8, -1.1, 1.3)
    x_dst = SVector(0.25, 0.2, -0.3)
    x_src = x_dst + r_vec
    sph(x) = (norm(x), acos(x[3] / norm(x)), atan(x[2], x[1]))
    r_d, θ_d, φ_d = sph(x_dst)
    r_s, θ_s, φ_s = sph(x_src)
    N_dst, N_src = 20, 3
    modes_d = collect(OrderDegreeIterator(N_dst))
    modes_s = collect(OrderDegreeIterator(N_src))
    for kind in (:regular, :outgoing)
        M_tr = vswf_translation_matrix(r_vec, k, N_dst, N_src; kind)
        j = findfirst(==((2, -1)), modes_s)
        M_t, N_t = vswf(kind, -1, 2, k, r_s, θ_s, φ_s)
        M_rec = zero(SVector{3, ComplexF64})
        N_rec = zero(SVector{3, ComplexF64})
        for (i, (ν, μ)) in enumerate(modes_d)
            Md, Nd = vswf(:regular, μ, ν, k, r_d, θ_d, φ_d)
            M_rec += M_tr[2i - 1, 2j - 1] * Md + M_tr[2i, 2j - 1] * Nd
            N_rec += M_tr[2i - 1, 2j] * Md + M_tr[2i, 2j] * Nd
        end
        tol = kind === :regular ? 1e-13 : 1e-10
        @test norm(M_rec - M_t) / norm(M_t) < tol
        @test norm(N_rec - N_t) / norm(N_t) < tol
    end
    # Zero separation returns identity for :regular and throws for :outgoing
    J0 = vswf_translation_matrix(SVector(0.0, 0.0, 0.0), k, 2, 2; kind = :regular)
    @test norm(J0 - Matrix{ComplexF64}(I, size(J0)...)) < 1e-15
    @test_throws ArgumentError vswf_translation_matrix(SVector(0.0, 0.0, 0.0), k, 2, 2; kind = :outgoing)
    @test_throws ArgumentError vswf_translation_matrix(r_vec, k, 2, 2; kind = :bogus)

    # Group composition J(r2) * J(r1) == J(r1 + r2)
    r1 = SVector(0.6, -0.7, 0.9)
    r2 = SVector(-0.4, 0.7, 0.5)
    J1 = vswf_translation_matrix(r1, k, 16, 3; kind = :regular)
    J2 = vswf_translation_matrix(r2, k, 10, 16; kind = :regular)
    J12 = vswf_translation_matrix(r1 + r2, k, 10, 3; kind = :regular)
    @test norm(J2 * J1 - J12) / norm(J12) < 1e-13

    # 2. Single-particle shift invariance (exact to machine precision)
    T_mie = MieTransitionMatrix{ComplexF64, 4}(1.0, 1.5 + 0.02im)
    T_shift = cluster_transition_matrix([T_mie], [SVector(0.4, -0.5, 0.3)], λ, 10;
        origin = SVector(0.0, 0.0, 0.0))
    @test isapprox(scattering_cross_section(T_shift, λ), scattering_cross_section(T_mie, λ); rtol = 1e-12)
    @test isapprox(extinction_cross_section(T_shift, λ), extinction_cross_section(T_mie, λ); rtol = 1e-12)
    @test isapprox(asymmetry_parameter(T_shift, λ), asymmetry_parameter(T_mie, λ); rtol = 1e-12)

    # 3. Touching lossless bisphere along z-axis (tests is_axial_neg + reverse_dir, reciprocity, energy conservation)
    T_s = MieTransitionMatrix{ComplexF64, 4}(0.5, 1.5 + 0.0im)
    pos2 = [SVector(0.0, 0.0, -0.5), SVector(0.0, 0.0, 0.5)]
    T_bi_lu = cluster_transition_matrix([T_s, T_s], pos2, λ, 7; linear_solver = :lu)
    T_bi_gm = cluster_transition_matrix([T_s, T_s], pos2, λ, 7; linear_solver = :gmres, gmres_tol = 1e-11)
    Csca_bi = scattering_cross_section(T_bi_lu, λ)
    Cext_bi = extinction_cross_section(T_bi_lu, λ)
    @test abs(Cext_bi - Csca_bi) / Cext_bi < 1e-12
    @test norm(T_bi_lu.container .- T_bi_gm.container) / norm(T_bi_lu.container) < 1e-9
    @test _is_reciprocal(T_bi_lu; tol = 1e-11)

    # 4. Heterogeneous non-spherical cluster (Spheroid + Prism + Sphere): ClusterShape + 3D rotation invariance
    s1 = Spheroid(0.4, 0.6, 1.45 + 0.01im)
    s2 = Prism(6, 0.35, 0.5, 1.4 + 0.02im)
    s3 = Spheroid(0.4, 0.4, 1.55 + 0.01im)
    pos3 = [SVector(-0.8, 0.0, 0.0), SVector(0.7, 0.5, -0.2), SVector(0.1, -0.9, 0.4)]
    cl_het = ClusterShape([s1, s2, s3], pos3)
    @test isapprox(volume(cl_het), volume(s1) + volume(s2) + volume(s3); rtol = 1e-12)
    @test volume_equivalent_radius(cl_het) > 0.0
    @test rmax(cl_het) > 1.0 && rmin(cl_het) == 0.0
    slv_het = ClusterTMatrix(7, [EBCM(4, 32), ConformalIITM(4, 6, 10), EBCM(4, 32)]; linear_solver = :auto)
    T_het = transition_matrix(cl_het, λ, slv_het)

    rot = RotZYZ(0.4, 0.9, -0.7)
    T1 = transition_matrix(s1, λ, EBCM(4, 32))
    T2 = transition_matrix(s2, λ, ConformalIITM(4, 6, 10))
    T3 = MieTransitionMatrix{ComplexF64, 4}(0.4, 1.55 + 0.01im)
    T_het_rot = cluster_transition_matrix([rotate(T1, rot), rotate(T2, rot), T3],
        [rot * p for p in pos3], λ, 7; linear_solver = :lu)
    @test isapprox(scattering_cross_section(T_het, λ), scattering_cross_section(T_het_rot, λ); rtol = 1e-10)
    @test isapprox(extinction_cross_section(T_het, λ), extinction_cross_section(T_het_rot, λ); rtol = 1e-10)
    @test isapprox(asymmetry_parameter(T_het, λ), asymmetry_parameter(T_het_rot, λ); rtol = 1e-10)

    # 5. MSTM v4 Octree FMM (:fmm) + leaf Block-Jacobi matches exact :lu on a 12-sphere cluster
    pos12 = [SVector(1.2 * ix, 1.2 * iy, 1.2 * iz) for ix in 0:1, iy in 0:1, iz in 0:2][:]
    sp12 = Spheroid(0.4, 0.4, 1.5 + 0.01im)
    cl12 = ClusterShape(fill(sp12, 12), pos12)
    T12_lu = transition_matrix(cl12, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :lu))
    T12_fmm = transition_matrix(cl12, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :fmm,
        gmres_tol = 1e-8, fmm_leaf_size = 4, fmm_eta = 1.25))
    @test norm(T12_fmm.container .- T12_lu.container) / norm(T12_lu.container) < 2e-5
    @test isapprox(scattering_cross_section(T12_fmm, λ), scattering_cross_section(T12_lu, λ); rtol = 2e-5)

    # 6. GPU / KernelAbstractions backend (:gmres in Float64 & Float32, :fmm in Float64)
    using KernelAbstractions
    bk64 = TransitionMatrices.gpu_backend(KernelAbstractions.CPU())
    bk32 = TransitionMatrices.gpu_backend(KernelAbstractions.CPU(); precision = Float32)
    T_het_ka64 = cluster_transition_matrix([T1, T2, T3], pos3, λ, 7; linear_solver = :gmres, backend = bk64)
    T_het_ka32 = cluster_transition_matrix([T1, T2, T3], pos3, λ, 7; linear_solver = :gmres, backend = bk32)
    @test norm(T_het_ka64.container .- T_het.container) / norm(T_het.container) < 1e-7
    @test norm(T_het_ka32.container .- T_het.container) / norm(T_het.container) < 5e-5
    T12_fmm_ka64 = transition_matrix(cl12, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :fmm);
        backend = bk64)
    @test norm(T12_fmm_ka64.container .- T12_fmm.container) / norm(T12_fmm.container) < 1e-7
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 5;
        linear_solver = :lu, backend = bk64)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 5;
        linear_solver = :gmres, gmres_tol = 1e-7, backend = bk32)

    # 7. High-order Wigner-d (n = 86), nearly-axial tilt, rectangular translation,
    #    refractive_index(::ClusterShape), wrapper without `.m`, SVector radii,
    #    no-far-boxes FMM fast path, strict mode, and validation errors
    d86 = zeros(Float64, 1)
    wigner_d_recursion!(d86, 86, 85, 86, 0.7)
    @test isfinite(d86[1]) && d86[1] != 0.0

    # Nearly-axial (1e-9, 0, 1) retains tilt (non-zero m=0 <-> m=±1 coupling)
    J_tilt = vswf_translation_matrix(SVector(1e-9, 0.0, 1.0), k, 1, 1; kind = :regular)
    @test maximum(abs, J_tilt[1:2, 3:4]) > 1e-11

    # Rectangular translation uses bounded column blocks cleanly
    J_rect = vswf_translation_matrix(r_vec, k, 1, 8; kind = :regular)
    @test size(J_rect) == (6, 2 * 8 * 10) && all(isfinite, J_rect)

    # Spatial refractive_index(c::ClusterShape, x)
    @test refractive_index(cl_het, pos3[1] - cl_het.center) == s1.m
    @test refractive_index(cl_het, pos3[3] - cl_het.center) == s3.m
    @test refractive_index(cl_het, SVector(50.0, 0.0, 0.0)) == one(ComplexF64)

    # Custom AbstractShape wrapper without `.m` field
    struct _NoMShape <: AbstractShape{Float64, ComplexF64}
        inner::Spheroid{Float64, ComplexF64}
    end
    TransitionMatrices.rmax(w::_NoMShape) = rmax(w.inner)
    TransitionMatrices.rmin(w::_NoMShape) = rmin(w.inner)
    TransitionMatrices.volume(w::_NoMShape) = volume(w.inner)
    TransitionMatrices.volume_equivalent_radius(w::_NoMShape) = volume_equivalent_radius(w.inner)
    TransitionMatrices.refractive_index(w::_NoMShape, x) = refractive_index(w.inner, x)
    cl_wrap = ClusterShape([_NoMShape(s1)], [SVector(0.0, 0.0, 0.0)])
    @test refractive_index(cl_wrap, SVector(0.0, 0.0, 0.0)) == s1.m

    # No-far-boxes FMM fast path (2 distant monomers in one leaf: skips huge far Wigner build) + SVector radii
    T_far2 = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 4)
    @test all(isfinite, T_far2.container)
    T_far2_ka = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 4, backend = bk64)
    @test norm(T_far2_ka.container .- T_far2.container) / norm(T_far2.container) < 1e-12

    # Asymmetric 4-sphere tree ({0, 2, 3, 5}, fmm_leaf_size = 1): verifies directed M2L edges (no double counting)
    pos_asym = [SVector(0.0, 0.0, 0.0), SVector(2.0, 0.0, 0.0),
                SVector(3.0, 0.0, 0.0), SVector(5.0, 0.0, 0.0)]
    T_s3 = MieTransitionMatrix{ComplexF64, 3}(0.4, 1.5 + 0.01im)
    T_as_cpu = cluster_transition_matrix(fill(T_s3, 4), pos_asym, λ, 5;
        radii = fill(0.4, 4), linear_solver = :fmm, fmm_leaf_size = 1, fmm_eta = 1.25)
    T_as_ka  = cluster_transition_matrix(fill(T_s3, 4), pos_asym, λ, 5;
        radii = fill(0.4, 4), linear_solver = :fmm, fmm_leaf_size = 1, fmm_eta = 1.25, backend = bk64)
    @test norm(T_as_ka.container .- T_as_cpu.container) / norm(T_as_cpu.container) < 1e-10

    # Distant 2-monomer cluster with fmm_leaf_size = 1: leaves interact directly, root M2M/L2L is pruned!
    T_far_leaf1 = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 1)
    T_far_leaf1_ka = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 1, backend = bk64)
    @test norm(T_far_leaf1_ka.container .- T_far_leaf1.container) / norm(T_far_leaf1.container) < 1e-12

    # Float32 axial overflow detection:
    #   (a) N = 12 close pair exercises Rotation-Axial-Rotation KA fallback
    #   (b) N = 8 very close triple exercises SMUTHI radial Hankel table overflow check
    T_o12 = MieTransitionMatrix{ComplexF64, 12}(0.10, 1.5 + 0.0im)
    @test_throws ArgumentError cluster_transition_matrix([T_o12, T_o12],
        [SVector(0.0, 0.0, 0.0), SVector(0.25, 0.0, 0.0)], λ, 2;
        linear_solver = :gmres, backend = bk32)
    T_o8 = MieTransitionMatrix{ComplexF64, 8}(0.02, 1.5 + 0.0im)
    @test_throws ArgumentError cluster_transition_matrix([T_o8, T_o8, T_o8],
        [SVector(0.0, 0.0, 0.0), SVector(0.04, 0.0, 0.0), SVector(0.02, 0.035, 0.0)], λ, 2;
        linear_solver = :gmres, backend = bk32)

    # Equilateral triangle (d_min == d_max) + mixed monomer orders on SMUTHI KA64 & KA32
    pos_eq = [SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0), SVector(0.5, sqrt(3) / 2, 0.0)]
    Ts_mix = [MieTransitionMatrix{ComplexF64, 3}(0.35, 1.5 + 0.01im),
              MieTransitionMatrix{ComplexF64, 4}(0.38, 1.45 + 0.01im),
              MieTransitionMatrix{ComplexF64, 2}(0.30, 1.55 + 0.01im)]
    T_eq_lu   = cluster_transition_matrix(Ts_mix, pos_eq, λ, 6; linear_solver = :lu)
    T_eq_ka64 = cluster_transition_matrix(Ts_mix, pos_eq, λ, 6; linear_solver = :gmres, backend = bk64)
    T_eq_ka32 = cluster_transition_matrix(Ts_mix, pos_eq, λ, 6; linear_solver = :gmres, backend = bk32)
    @test norm(T_eq_ka64.container .- T_eq_lu.container) / norm(T_eq_lu.container) < 1e-7
    @test norm(T_eq_ka32.container .- T_eq_lu.container) / norm(T_eq_lu.container) < 5e-5

    # Non-finite / non-positive wavelength rejection
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, Inf, 2)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, 0.0, 2)

    # Strict mode rejects unconverged GMRES
    @test_throws ErrorException cluster_transition_matrix([T_s, T_s], pos2, λ, 3;
        linear_solver = :gmres, gmres_tol = 1e-14, gmres_maxiter = 1, strict = true)

    spec = _solver_computation_spec(slv_het, T_het)
    @test occursin("MSTM", spec.method)
    @test_throws ArgumentError ClusterShape([s1, s1], [SVector(0.0, 0.0, 0.0), SVector(0.5, 0.0, 0.0)])
    @test_throws ArgumentError ClusterShape(AbstractShape[], SVector{3, Float64}[])
    @test_throws ArgumentError ClusterTMatrix(0, EBCM(3, 20))
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); linear_solver = :bogus)
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); fmm_eta = 0.5)
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); block_size = 0)
    @test_throws ArgumentError cluster_transition_matrix([T_s], pos2, λ, 4)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4; linear_solver = :fmm)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4;
        radii = [0.5, 0.5], linear_solver = :fmm, fmm_eta = 0.5)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s],
        [SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.0)], λ, 4)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4;
        linear_solver = :gmres, block_size = -1)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4;
        radii = [0.5, 0.5], linear_solver = :fmm, backend = bk32)
end

@testitem "FaSTMM diagonal plane-wave cluster :mlfma and plane-wave orientation averaging" begin
    using KernelAbstractions
    using TransitionMatrices: SVector, norm, Spheroid, ClusterShape, ClusterTMatrix, EBCM,
                              MieTransitionMatrix, transition_matrix,
                              cluster_transition_matrix, cluster_scattering_properties,
                              scattering_cross_section, extinction_cross_section,
                              asymmetry_parameter, scattering_matrix, gpu_backend

    λ = 2π
    mie_T(r, m, n) = MieTransitionMatrix{ComplexF64, n}(r, m)

    # 1. Multilevel (3-level) diagonal plane-wave cluster :mlfma vs exact :lu
    #    32-sphere (2×4×4) cluster with leaf_size = 2 exercises upward M2M & downward L2L resampling!
    pos32 = [SVector(1.6 * ix, 1.6 * iy, 1.6 * iz) for ix in 0:1, iy in 0:3, iz in 0:3][:]
    r32 = fill(0.4, 32)
    T32 = fill(mie_T(0.4, 1.5 + 0.01im, 2), 32)
    T32_gm  = cluster_transition_matrix(T32, pos32, λ, 5; radii = r32, linear_solver = :gmres, gmres_tol = 1e-8)
    T32_mlf = cluster_transition_matrix(T32, pos32, λ, 5; radii = r32, linear_solver = :mlfma,
        mlfma_digits = 5, fmm_leaf_size = 2)
    @test norm(T32_mlf.container .- T32_gm.container) / norm(T32_gm.container) < 5e-5
    @test isapprox(scattering_cross_section(T32_mlf, λ), scattering_cross_section(T32_gm, λ); rtol = 5e-5)

    # Sub-wavelength pairs: (a) kd = 1, order = 5; (b) electrically close dipole pair kd = 1e-5, order = 1
    T_o5 = mie_T(0.3, 1.5 + 0.01im, 5)
    pos_sub = [SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0)]
    T_sub_lu  = cluster_transition_matrix([T_o5, T_o5], pos_sub, λ, 6; linear_solver = :lu)
    T_sub_mlf = cluster_transition_matrix([T_o5, T_o5], pos_sub, λ, 6;
        radii = [0.3, 0.3], linear_solver = :mlfma, fmm_leaf_size = 1)
    @test norm(T_sub_mlf.container .- T_sub_lu.container) / norm(T_sub_lu.container) < 1e-7

    T_dip = mie_T(2.5e-6, 1.5 + 0.01im, 1)
    pos_dip = [SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1e-5)]
    T_dip_lu  = cluster_transition_matrix([T_dip, T_dip], pos_dip, λ, 2; linear_solver = :lu)
    T_dip_mlf = cluster_transition_matrix([T_dip, T_dip], pos_dip, λ, 2;
        radii = [2.5e-6, 2.5e-6], linear_solver = :mlfma, fmm_leaf_size = 1)
    @test norm(T_dip_mlf.container .- T_dip_lu.container) / norm(T_dip_lu.container) < 1e-10

    # Unbalanced tree (5 collinear spheres) exercises level-aligned MLFMA interaction
    pos_unb = [SVector(0.0, 0.0, 0.0), SVector(1.5, 0.0, 0.0), SVector(3.0, 0.0, 0.0),
               SVector(4.5, 0.0, 0.0), SVector(12.0, 0.0, 0.0)]
    T5 = fill(mie_T(0.4, 1.5 + 0.01im, 2), 5)
    T5_lu  = cluster_transition_matrix(T5, pos_unb, λ, 5; linear_solver = :lu)
    T5_mlf = cluster_transition_matrix(T5, pos_unb, λ, 5;
        radii = fill(0.4, 5), linear_solver = :mlfma, fmm_leaf_size = 1)
    @test norm(T5_mlf.container .- T5_lu.container) / norm(T5_lu.container) < 5e-5

    # 2. cluster_scattering_properties (Fibonacci QMC plane-wave) vs exact cluster_transition_matrix
    pos4 = [SVector(0.0, 0.0, 0.0), SVector(0.95, 0.0, 0.0),
            SVector(0.95, 0.95, 0.45), SVector(0.15, 1.05, 1.25)]
    rad4 = [0.38, 0.44, 0.34, 0.41]
    T4 = [mie_T(r, 1.55 + 0.02im, 4) for r in rad4]
    T4_cl = cluster_transition_matrix(T4, pos4, λ, 8; linear_solver = :lu)
    θs = collect(0.0:30.0:180.0)
    F_ref = scattering_matrix(T4_cl, λ, θs; full = true)
    Cext_ref = extinction_cross_section(T4_cl, λ)
    Csca_ref = scattering_cross_section(T4_cl, λ)
    g_ref = asymmetry_parameter(T4_cl, λ)

    res_pw = cluster_scattering_properties(T4, pos4, λ; θs = θs, n_orientations = 64,
        n_phi_scatter = 16, linear_solver = :lu, full = true)
    @test size(res_pw.F) == (length(θs), 10)
    @test isapprox(res_pw.Cext, Cext_ref; rtol = 2e-3)
    @test isapprox(res_pw.Csca, Csca_ref; rtol = 2e-3)
    @test isapprox(res_pw.Cabs, Cext_ref - Csca_ref; rtol = 2e-3)
    @test isapprox(res_pw.albedo, Csca_ref / Cext_ref; rtol = 2e-3)
    @test isapprox(res_pw.g, g_ref; atol = 2e-3)
    @test maximum(abs, res_pw.F[:, 1] .- F_ref[:, 1]) / maximum(abs, F_ref[:, 1]) < 2e-3

    # 3. Composition with ClusterShape, :mlfma, :fmm, and KA GPU (:gmres)
    bk64 = gpu_backend(KernelAbstractions.CPU())
    bk32 = gpu_backend(KernelAbstractions.CPU(); precision = Float32)
    res_ka = cluster_scattering_properties(T4, pos4, λ; θs = θs, n_orientations = 16,
        n_phi_scatter = 8, linear_solver = :gmres, backend = bk64)
    res_cpu = cluster_scattering_properties(T4, pos4, λ; θs = θs, n_orientations = 16,
        n_phi_scatter = 8, linear_solver = :lu)
    @test size(res_ka.F) == (length(θs), 6)
    @test isapprox(res_ka.Cext, res_cpu.Cext; rtol = 1e-7)
    @test isapprox(res_ka.Csca, res_cpu.Csca; rtol = 1e-7)

    pos16 = [SVector(1.5 * ix, 1.5 * iy, 1.5 * iz) for ix in 0:1, iy in 0:1, iz in 0:3][:]
    r16 = fill(0.4, 16)
    T16 = fill(mie_T(0.4, 1.5 + 0.01im, 3), 16)
    res_mlf = cluster_scattering_properties(T16, pos16, λ; θs = [0.0, 90.0, 180.0],
        n_orientations = 8, n_phi_scatter = 8, radii = r16, linear_solver = :mlfma)
    res_fmm = cluster_scattering_properties(T16, pos16, λ; θs = [0.0, 90.0, 180.0],
        n_orientations = 8, n_phi_scatter = 8, radii = r16, linear_solver = :fmm)
    @test isapprox(res_mlf.Cext, res_fmm.Cext; rtol = 1e-4)
    @test isapprox(res_mlf.Csca, res_fmm.Csca; rtol = 1e-4)

    cl4 = ClusterShape([Spheroid(r, r, 1.55 + 0.02im) for r in rad4], pos4)
    res_cl = cluster_scattering_properties(cl4, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :lu);
        θs = [0.0, 90.0, 180.0], n_orientations = 8, n_phi_scatter = 8)
    @test res_cl.Cext > res_cl.Csca > 0.0

    # 4. Unbalanced 3-level MLFMA tree, Np == 1 plane-wave, :auto dispatch (d_tot > 600 & KA),
    #    ClusterShape GPU monomer forwarding, and full validation branch coverage
    pos_unb3 = [SVector(0.0, 0.0, 0.0), SVector(1.2, 0.0, 0.0), SVector(0.0, 1.2, 0.0),
                SVector(1.2, 1.2, 0.0), SVector(0.6, 0.6, 1.2), SVector(10.0, 0.0, 0.0),
                SVector(11.5, 0.0, 0.0), SVector(25.0, 0.0, 0.0)]
    T8_u = fill(mie_T(0.35, 1.5 + 0.01im, 2), 8)
    T8_u_lu  = cluster_transition_matrix(T8_u, pos_unb3, λ, 4; linear_solver = :lu)
    T8_u_mlf = cluster_transition_matrix(T8_u, pos_unb3, λ, 4;
        radii = fill(0.35, 8), linear_solver = :mlfma, fmm_leaf_size = 2)
    T8_u_fmm = cluster_transition_matrix(T8_u, pos_unb3, λ, 4;
        radii = fill(0.35, 8), linear_solver = :fmm, fmm_leaf_size = 2)
    @test norm(T8_u_mlf.container .- T8_u_lu.container) / norm(T8_u_lu.container) < 1e-4
    @test norm(T8_u_fmm.container .- T8_u_lu.container) / norm(T8_u_lu.container) < 1e-4

    # Single-monomer plane-wave averaging (Np == 1) matches Mie cross sections
    res_1 = cluster_scattering_properties([T4[1]], [SVector(0.0, 0.0, 0.0)], λ;
        θs = [0.0, 90.0, 180.0], n_orientations = 4, n_phi_scatter = 4)
    @test isapprox(res_1.Cext, extinction_cross_section(T4[1], λ); rtol = 1e-10)
    @test isapprox(res_1.Csca, scattering_cross_section(T4[1], λ); rtol = 1e-10)

    # :auto routing on KABackend (routes to :gmres) and ClusterShape with ConformalIITM on bk64
    T_auto_ka = cluster_transition_matrix([T4[1], T4[2]], pos4[1:2], λ, 4;
        linear_solver = :auto, backend = bk64)
    @test all(isfinite, T_auto_ka.container)
    res_auto_ka = cluster_scattering_properties([T4[1], T4[2]], pos4[1:2], λ;
        θs = [0.0, 180.0], n_orientations = 2, n_phi_scatter = 4,
        linear_solver = :auto, backend = bk64)
    @test res_auto_ka.Cext > 0.0
    cl2_ka = ClusterShape([Spheroid(0.35, 0.35, 1.5 + 0.01im), Spheroid(0.35, 0.35, 1.5 + 0.01im)],
        [SVector(0.0, 0.0, -0.5), SVector(0.0, 0.0, 0.5)])
    res_cl_ka = cluster_scattering_properties(cl2_ka, λ,
        ClusterTMatrix(4, TransitionMatrices.IITM(2, 4, 8); linear_solver = :gmres);
        θs = [0.0, 180.0], n_orientations = 2, n_phi_scatter = 4, backend = bk64)
    @test res_cl_ka.Cext > 0.0
    T_cl_ka = transition_matrix(cl2_ka, λ,
        ClusterTMatrix(4, TransitionMatrices.IITM(2, 4, 8); linear_solver = :gmres); backend = bk64)
    @test all(isfinite, T_cl_ka.container)

    # :auto on CPU with d_tot > 600 routes to :gmres (without radii)
    T_o7 = mie_T(0.4, 1.5 + 0.01im, 7) # dim = 2 * 7 * 9 = 126 -> 5 monomers = 630 > 600
    pos5_big = [SVector(1.5 * i, 0.0, 0.0) for i in 0:4]
    T5_auto = cluster_transition_matrix(fill(T_o7, 5), pos5_big, λ, 2; linear_solver = :auto)
    @test all(isfinite, T5_auto.container)
    res5_auto = cluster_scattering_properties(fill(T_o7, 5), pos5_big, λ;
        θs = [0.0, 180.0], n_orientations = 2, n_phi_scatter = 4, linear_solver = :auto)
    @test res5_auto.Cext > 0.0

    # Validation errors (including n_theta_quad floor, overflow mlfma_digits, backend guards, strict)
    @test_throws ArgumentError ClusterShape([Spheroid(0.4, 0.4, 1.5 + 0.0im)], pos4[1:2])
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); mlfma_digits = 1)
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); gmres_tol = 2.0)
    @test_throws ArgumentError transition_matrix(cl2_ka, λ, ClusterTMatrix(4, [EBCM(2, 16)]))
    @test_throws ArgumentError cluster_scattering_properties(cl2_ka, λ, ClusterTMatrix(4, [EBCM(2, 16)]))
    @test_throws ArgumentError cluster_transition_matrix(T16, pos16, λ, 4; linear_solver = :mlfma)
    @test_throws ArgumentError cluster_transition_matrix(T16, pos16, λ, 4;
        radii = [0.4], linear_solver = :fmm)
    @test_throws ArgumentError cluster_transition_matrix(T16, pos16, λ, 4;
        radii = fill(-0.4, 16), linear_solver = :fmm)
    @test_throws ArgumentError cluster_transition_matrix(T16, pos16, λ, 4;
        radii = r16, linear_solver = :mlfma, backend = bk64)
    @test_throws InexactError cluster_transition_matrix(T16, pos16, λ, 4;
        radii = r16, linear_solver = :mlfma, mlfma_digits = big(typemax(Int)) + 1)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; n_orientations = 0)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; n_phi_scatter = 0)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; n_theta_quad = 4)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; linear_solver = :bogus)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; linear_solver = :mlfma)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; radii = [0.4], linear_solver = :fmm)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; radii = fill(-0.4, 4), linear_solver = :fmm)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, 0.0)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; θs = [0.0, Inf])
    @test_throws ArgumentError cluster_scattering_properties([T4[1], T4[1]],
        [SVector(-0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.0)], λ)
    @test_throws ArgumentError cluster_scattering_properties([T4[1], T4[1]],
        [SVector(NaN, 0.0, 0.0), SVector(1.0, 0.0, 0.0)], λ)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        radii = rad4, linear_solver = :mlfma, backend = bk64)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        linear_solver = :lu, backend = bk64)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        radii = rad4, linear_solver = :fmm, backend = bk32)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        linear_solver = :gmres, gmres_tol = 1e-7, backend = bk32)
    @test_throws ErrorException cluster_scattering_properties(T4, pos4, λ;
        n_orientations = 2, linear_solver = :gmres, gmres_tol = 1e-14, gmres_maxiter = 1, strict = true)
end
