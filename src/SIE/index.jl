# High-order normalized Müller Surface Integral Equation (SIE) T-matrix module.
#
# Portions of the cubed-sphere discretization, Duffy singular quadrature,
# cancellation-free Müller kernels, two-interface coupling, and adaptive modal
# extension are adapted from:
#   Guanglang Xu (2026), "Adaptive surface-integral T-matrix programs for
#   irregular and internally inhomogeneous dielectric particles",
#   Zenodo, doi:10.5281/zenodo.24000896 (MIT License, Copyright (c) 2026 Guanglang Xu).

include("mesh.jl")
include("kernels.jl")
include("assembly.jl")
include("iterative.jl")
include("mlfma.jl")
include("modal.jl")
include("linearization.jl")

@testitem "SurfaceIntegral matches bhmie, bhcoat, EBCM spheroid, and GaussianRandomSphere IITM" begin
    using TransitionMatrices: Spheroid, Chebyshev, GaussianRandomSphere, CoreShellShape,
                              SurfaceIntegral, AdaptiveSurfaceIntegral, EBCM, IITM,
                              MieTransitionMatrix, transition_matrix,
                              scattering_cross_section, extinction_cross_section,
                              asymmetry_parameter, _is_reciprocal

    λ = 2π
    # 1. Homogeneous sphere: SurfaceIntegral matches exact bhmie
    m_sph = 1.5 + 0.02im
    sph = Spheroid(1.0, 1.0, m_sph)
    𝐓_sie = transition_matrix(sph, λ, SurfaceIntegral(6; subdivisions = 2, node_order = 5,
        public_order = 8, near_order = 10, radiation_order = 10))
    𝐓_mie = MieTransitionMatrix{ComplexF64, 6}(1.0, m_sph)
    @test isapprox(scattering_cross_section(𝐓_sie, λ), scattering_cross_section(𝐓_mie, λ);
        rtol = 1e-4)
    @test isapprox(extinction_cross_section(𝐓_sie, λ), extinction_cross_section(𝐓_mie, λ);
        rtol = 1e-4)
    @test _is_reciprocal(𝐓_sie; tol = 1e-4)

    # 2. Prolate spheroid and Chebyshev particle: SurfaceIntegral matches EBCM
    pro = Spheroid(0.8, 1.2, 1.4 + 0.01im)
    𝐓_pro_sie = transition_matrix(pro, λ, SurfaceIntegral(6; subdivisions = 2, node_order = 4,
        public_order = 6, near_order = 8, radiation_order = 8))
    𝐓_pro_ebcm = transition_matrix(pro, λ, EBCM(6, 40))
    @test isapprox(scattering_cross_section(𝐓_pro_sie, λ),
        scattering_cross_section(𝐓_pro_ebcm, λ); rtol = 3e-3)
    @test isapprox(extinction_cross_section(𝐓_pro_sie, λ),
        extinction_cross_section(𝐓_pro_ebcm, λ); rtol = 3e-3)
    @test isapprox(asymmetry_parameter(𝐓_pro_sie, λ),
        asymmetry_parameter(𝐓_pro_ebcm, λ); atol = 1e-3)

    ch = Chebyshev(1.0, 0.1, 3, 1.4 + 0.01im)
    𝐓_ch_sie = transition_matrix(ch, λ, SurfaceIntegral(6; subdivisions = 2, node_order = 5,
        public_order = 8, near_order = 10, radiation_order = 10))
    𝐓_ch_ebcm = transition_matrix(ch, λ, EBCM(6, 60))
    @test isapprox(scattering_cross_section(𝐓_ch_sie, λ),
        scattering_cross_section(𝐓_ch_ebcm, λ); rtol = 5e-4)

    # 3. Two-interface concentric coated sphere: SurfaceIntegral matches exact bhcoat
    m_core = 1.6 + 0.02im
    m_shell = 1.311 + 0.0im
    cs_sph = CoreShellShape(Spheroid(1.0, 1.0, m_shell), 0.4, m_core)
    𝐓_cs_sie = transition_matrix(cs_sph, λ, SurfaceIntegral(6; subdivisions = 2,
        inner_subdivisions = 1, node_order = 4, public_order = 6, near_order = 8,
        cross_order = 8, radiation_order = 8))
    𝐓_cs_mie = MieTransitionMatrix{ComplexF64, 6}(0.4, 1.0, m_core, m_shell)
    @test isapprox(scattering_cross_section(𝐓_cs_sie, λ),
        scattering_cross_section(𝐓_cs_mie, λ); rtol = 3e-3)
    @test isapprox(extinction_cross_section(𝐓_cs_sie, λ),
        extinction_cross_section(𝐓_cs_mie, λ); rtol = 3e-3)

    # 4. GaussianRandomSphere + AdaptiveSurfaceIntegral matches IITM
    triplets = [
        (2, -2, 0.7835), (2, -1, -0.1205), (2, 0, 0.4050),
        (2, 1, -1.0760), (2, 2, 0.2311), (3, -1, 0.2500), (3, 2, -0.1800),
    ]
    grs = GaussianRandomSphere(1.0, 0.06, triplets, 1.311 + 0.01im)
    𝐓_grs_adapt = transition_matrix(grs, λ, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 4, nₘₐₓ = 8,
        step = 2, subdivisions = 2, node_order = 4, public_order = 6, near_order = 8,
        radiation_order = 8, rtol_Csca = 1e-3, rtol_Cext = 1e-3, atol_g = 1e-3))
    𝐓_grs_iitm = transition_matrix(grs, λ, IITM(6, 16, 24, 24))
    @test isapprox(scattering_cross_section(𝐓_grs_adapt, λ),
        scattering_cross_section(𝐓_grs_iitm, λ); rtol = 5e-3)
    @test isapprox(extinction_cross_section(𝐓_grs_adapt, λ),
        extinction_cross_section(𝐓_grs_iitm, λ); rtol = 5e-3)
    @test _is_reciprocal(𝐓_grs_adapt; tol = 2e-3)

    # 5. Two-interface CoreShellShape(GaussianRandomSphere, absorbing core): SIE vs coated-seeded IITM
    cs_grs = CoreShellShape(GaussianRandomSphere(1.0, 0.06, triplets, m_shell), 0.35, m_core)
    𝐓_csgrs_sie = transition_matrix(cs_grs, λ, SurfaceIntegral(5; subdivisions = 2,
        inner_subdivisions = 1, node_order = 4, public_order = 6, near_order = 8,
        cross_order = 8, radiation_order = 8))
    𝐓_csgrs_iitm = transition_matrix(cs_grs, λ, IITM(5, 14, 24, 24))
    @test isapprox(scattering_cross_section(𝐓_csgrs_sie, λ),
        scattering_cross_section(𝐓_csgrs_iitm, λ); rtol = 2e-2)
    @test isapprox(extinction_cross_section(𝐓_csgrs_sie, λ),
        extinction_cross_section(𝐓_csgrs_iitm, λ); rtol = 2e-2)
end

@testitem "SIE input validation, edge cases, and HDF5 solver metadata" begin
    using HDF5
    using TransitionMatrices: Spheroid, CoreShellShape, SurfaceIntegral,
                              AdaptiveSurfaceIntegral, transition_matrix,
                              export_tmatrix, load_tmatrix, order,
                              _sie_regional_radial_factors

    λ = 2π
    sph = Spheroid(1.0, 1.0, 1.5 + 0.02im)

    # 1. Integer-axis Spheroid works without InexactError
    sph_int = Spheroid(1, 1, 1.5 + 0.02im)
    𝐓_int = transition_matrix(sph_int, λ, SurfaceIntegral(2; subdivisions = 1,
        node_order = 3, public_order = 4, near_order = 4, radiation_order = 4))
    @test order(𝐓_int) == 2

    # 2. Zero-index anchor in regional Müller kernel stays finite
    gw, gd, qid, qrad = _sie_regional_radial_factors(0.5, 1.0, 1.311 + 0.02im, 0.0 + 0.0im)
    @test all(isfinite, (gw, gd, qid, qrad))

    # 3. Invalid orders, steps, near_order, and intersecting CoreShellShape throw ArgumentError
    @test_throws ArgumentError transition_matrix(sph, λ, SurfaceIntegral(0))
    @test_throws ArgumentError transition_matrix(sph, λ, SurfaceIntegral(2; near_order = 0))
    @test_throws ArgumentError transition_matrix(sph, λ,
        AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 6, nₘₐₓ = 4))
    @test_throws ArgumentError transition_matrix(sph, λ,
        AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 2, nₘₐₓ = 4, step = 0))
    @test_throws ArgumentError transition_matrix(sph, λ,
        AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 2, nₘₐₓ = 4, step = -1))
    cs_bad = CoreShellShape(Spheroid(0.8, 1.2, 1.311 + 0.0im), 0.9, 1.6 + 0.02im)
    @test_throws ArgumentError transition_matrix(cs_bad, λ,
        SurfaceIntegral(2; subdivisions = 1, node_order = 3, public_order = 4,
            near_order = 4, cross_order = 4, radiation_order = 4))

    # 4. Adaptive explicit cap honored & strict = true throws when budget exhausted
    @test_throws ErrorException transition_matrix(sph, λ,
        AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 2, nₘₐₓ = 2, subdivisions = 1, node_order = 3,
            public_order = 4, near_order = 4, radiation_order = 4, strict = true))
    𝐓_cap = @test_logs (:warn, r"without verifying convergence") transition_matrix(sph, λ,
        AdaptiveSurfaceIntegral(; nₘₐₓ = 2, subdivisions = 1, node_order = 3,
            public_order = 4, near_order = 4, radiation_order = 4))
    @test order(𝐓_cap) == 2

    # 5. Concurrent adaptive solves do not race on Wigxjpf global tables
    slv_a = AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 2, nₘₐₓ = 4, step = 2, subdivisions = 1,
        node_order = 3, public_order = 4, near_order = 4, radiation_order = 4,
        rtol_Csca = 0.5, rtol_Cext = 0.5, atol_g = 0.5)
    t1 = Threads.@spawn transition_matrix(sph, λ, slv_a)
    t2 = Threads.@spawn transition_matrix(sph, λ, slv_a)
    𝐓1, 𝐓2 = fetch(t1), fetch(t2)
    @test order(𝐓1) == order(𝐓2)

    # 6. .tmat.h5 export retains SIE & AdaptiveSurfaceIntegral solver metadata
    mktempdir() do dir
        p1 = joinpath(dir, "sie.tmat.h5")
        slv1 = SurfaceIntegral(2; subdivisions = 1, node_order = 3, public_order = 4,
            near_order = 4, radiation_order = 4)
        export_tmatrix(p1, 𝐓_int, λ; shape = sph, solver = slv1)
        _, meta1 = load_tmatrix(p1)
        @test meta1.computation["@attrs"]["method"] ==
              "SIE, Normalized Müller Surface Integral Equation"

        p2 = joinpath(dir, "asie.tmat.h5")
        export_tmatrix(p2, 𝐓1, λ; shape = sph, solver = slv_a)
        _, meta2 = load_tmatrix(p2)
        @test meta2.computation["@attrs"]["method"] ==
              "SIE, Adaptive Normalized Müller Surface Integral Equation"
        @test meta2.computation["method_parameters"]["requested_nmax"] == 4
    end
end

@testitem "Matrix-free SIE + Patch-Jacobi + Block-GMRES matches dense LU" begin
    using TransitionMatrices: Spheroid, GaussianRandomSphere, CoreShellShape,
                              SurfaceIntegral, AdaptiveSurfaceIntegral, transition_matrix,
                              order, _sie_build_mesh, _sie_assemble_self_block,
                              _sie_build_matrix_free, _sie_block_gmres, LinearAlgebra

    λ = 2π
    sph = Spheroid(1.0, 1.0, 1.5 + 0.02im)

    # 1. Exact operator identity: matrix-free op(X) == dense A * X to machine epsilon
    mesh = _sie_build_mesh(sph, 1, 3)
    A = _sie_assemble_self_block(mesh, 1.0, 1.0 + 0.0im, 1.5 + 0.02im;
        public_order = 4, near_order = 6)
    op = _sie_build_matrix_free(mesh, 1.0, 1.0 + 0.0im, 1.5 + 0.02im;
        public_order = 4, near_order = 6)
    X_test = [ComplexF64(sin(i + 0.3j), cos(0.7i - j)) for i in 1:size(A, 1), j in 1:4]
    @test LinearAlgebra.norm(op(X_test) - A * X_test) / LinearAlgebra.norm(A * X_test) < 1e-13

    # 2. Rank-deflated Block-GMRES handles dependent and zero RHS columns cleanly
    b1 = A * X_test[:, 1]
    B_dep = hcat(b1, 2.0 .* b1, zeros(ComplexF64, size(A, 1)))
    X_dep, _, rel_dep = _sie_block_gmres(op, B_dep; precond = op.precond, tol = 1e-9)
    @test rel_dep ≤ 1e-9
    @test LinearAlgebra.norm(X_dep[:, 1] - X_test[:, 1]) / LinearAlgebra.norm(X_test[:, 1]) < 1e-8
    @test LinearAlgebra.norm(X_dep[:, 2] - 2.0 .* X_test[:, 1]) / LinearAlgebra.norm(2.0 .* X_test[:, 1]) < 1e-8
    @test LinearAlgebra.norm(X_dep[:, 3]) < 1e-9

    # 3. Single-interface sphere: :gmres matches :lu
    T_lu = transition_matrix(sph, λ, SurfaceIntegral(4; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :lu))
    T_gm = transition_matrix(sph, λ, SurfaceIntegral(4; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :gmres,
        gmres_tol = 1e-9))
    @test maximum(abs, T_gm.container .- T_lu.container) / maximum(abs, T_lu.container) < 1e-7

    # 4. Two-interface CoreShellShape: :gmres matches :lu
    cs = CoreShellShape(Spheroid(1.0, 1.0, 1.311 + 0.0im), 0.4, 1.6 + 0.02im)
    T_cs_lu = transition_matrix(cs, λ, SurfaceIntegral(4; subdivisions = 1,
        inner_subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        cross_order = 6, radiation_order = 6, linear_solver = :lu))
    T_cs_gm = transition_matrix(cs, λ, SurfaceIntegral(4; subdivisions = 1,
        inner_subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        cross_order = 6, radiation_order = 6, linear_solver = :gmres, gmres_tol = 1e-9))
    @test maximum(abs, T_cs_gm.container .- T_cs_lu.container) / maximum(abs, T_cs_lu.container) < 1e-7

    # 5. AdaptiveSurfaceIntegral with :gmres matches :lu on GaussianRandomSphere
    triplets = [(2, -2, 0.7835), (2, 0, 0.4050), (2, 1, -1.0760), (3, -1, 0.2500)]
    grs = GaussianRandomSphere(1.0, 0.06, triplets, 1.311 + 0.01im)
    T_grs_lu = transition_matrix(grs, λ, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 3, nₘₐₓ = 5,
        step = 2, subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        radiation_order = 6, rtol_Csca = 1e-2, rtol_Cext = 1e-2, atol_g = 1e-2,
        linear_solver = :lu))
    T_grs_gm = transition_matrix(grs, λ, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 3, nₘₐₓ = 5,
        step = 2, subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        radiation_order = 6, rtol_Csca = 1e-2, rtol_Cext = 1e-2, atol_g = 1e-2,
        linear_solver = :gmres, gmres_tol = 1e-9))
    @test order(T_grs_gm) == order(T_grs_lu)
    @test maximum(abs, T_grs_gm.container .- T_grs_lu.container) / maximum(abs, T_grs_lu.container) < 1e-7

    # 6. Validation of linear_solver and GMRES parameters
    @test_throws ArgumentError transition_matrix(sph, λ,
        SurfaceIntegral(2; linear_solver = :unknown))
    @test_throws ArgumentError transition_matrix(sph, λ,
        SurfaceIntegral(2; linear_solver = :gmres, gmres_tol = 0.0))
    @test_throws ArgumentError transition_matrix(sph, λ,
        SurfaceIntegral(2; linear_solver = :gmres, block_size = 0))
end

@testitem "CPU Octree MLFMA (:mlfma) matches dense Müller operator and LU T-matrices" begin
    using HDF5
    using TransitionMatrices: Spheroid, GaussianRandomSphere, CoreShellShape,
                              SurfaceIntegral, AdaptiveSurfaceIntegral, transition_matrix,
                              export_tmatrix, load_tmatrix, order, _sie_build_mesh,
                              _sie_assemble_self_block, _sie_build_mlfma,
                              _mlfma_spherical_hankel, LinearAlgebra

    # 1. Multilevel operator accuracy at k = 10 (depth = 2 and depth = 3)
    sph = Spheroid(1.0, 1.0, 1.311 + 0.0im)
    mesh = _sie_build_mesh(sph, 2, 3)
    A = _sie_assemble_self_block(mesh, 10.0, 1.0 + 0.0im, 1.311 + 0.0im;
        public_order = 4, near_order = 6)
    X = [ComplexF64(sin(i + 0.3j), cos(0.7i - j)) for i in 1:size(A, 1), j in 1:3]
    AX = A * X

    op_d2 = _sie_build_mlfma(mesh, 10.0, 1.0 + 0.0im, 1.311 + 0.0im;
        public_order = 4, near_order = 6, mlfma_depth = 2, mlfma_digits = 6)
    @test LinearAlgebra.norm(op_d2(X) - AX) / LinearAlgebra.norm(AX) < 1e-6

    op_d3 = _sie_build_mlfma(mesh, 10.0, 1.0 + 0.0im, 1.311 + 0.0im;
        public_order = 4, near_order = 6, mlfma_depth = 3, mlfma_digits = 6)
    @test LinearAlgebra.norm(op_d3(X) - AX) / LinearAlgebra.norm(AX) < 1e-5

    # 2. Lossless sphere SurfaceIntegral :mlfma vs :lu at k = 3
    λ = 2π / 3.0
    T_lu = transition_matrix(sph, λ, SurfaceIntegral(3; subdivisions = 2, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :lu))
    T_ml = transition_matrix(sph, λ, SurfaceIntegral(3; subdivisions = 2, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :mlfma,
        mlfma_depth = 2, mlfma_digits = 6, gmres_tol = 1e-7))
    @test maximum(abs, T_ml.container .- T_lu.container) / maximum(abs, T_lu.container) < 2e-4

    # 3. Lossless GaussianRandomSphere AdaptiveSurfaceIntegral :mlfma vs :lu
    triplets = [(2, -2, 0.7835), (2, 0, 0.4050), (2, 1, -1.0760), (3, -1, 0.2500)]
    grs = GaussianRandomSphere(1.0, 0.06, triplets, 1.311 + 0.0im)
    T_grs_lu = transition_matrix(grs, λ, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 3, nₘₐₓ = 4,
        step = 1, subdivisions = 2, node_order = 3, public_order = 4, near_order = 6,
        radiation_order = 6, rtol_Csca = 1e-2, rtol_Cext = 1e-2, atol_g = 1e-2,
        linear_solver = :lu))
    T_grs_ml = transition_matrix(grs, λ, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 3, nₘₐₓ = 4,
        step = 1, subdivisions = 2, node_order = 3, public_order = 4, near_order = 6,
        radiation_order = 6, rtol_Csca = 1e-2, rtol_Cext = 1e-2, atol_g = 1e-2,
        linear_solver = :mlfma, mlfma_depth = 2, mlfma_digits = 6, gmres_tol = 1e-7))
    @test order(T_grs_ml) == order(T_grs_lu)
    @test maximum(abs, T_grs_ml.container .- T_grs_lu.container) /
          maximum(abs, T_grs_lu.container) < 2e-4

    # 4. Validation: absorbing medium, CoreShellShape, and invalid depth/digits
    sph_abs = Spheroid(1.0, 1.0, 1.311 + 0.02im)
    @test_throws ArgumentError transition_matrix(sph_abs, λ,
        SurfaceIntegral(2; subdivisions = 1, node_order = 3, public_order = 4,
            near_order = 4, linear_solver = :mlfma))
    cs = CoreShellShape(sph, 0.4, 1.5 + 0.0im)
    @test_throws ArgumentError transition_matrix(cs, λ,
        SurfaceIntegral(2; subdivisions = 1, node_order = 3, public_order = 4,
            near_order = 4, cross_order = 4, linear_solver = :mlfma))
    @test_throws ArgumentError transition_matrix(sph, λ,
        SurfaceIntegral(2; linear_solver = :mlfma, mlfma_depth = 1))
    @test_throws ArgumentError transition_matrix(sph, λ,
        SurfaceIntegral(2; linear_solver = :mlfma, mlfma_digits = 11))

    # 5. Low-frequency (k = 0.001), tiny-index (m = 1e-160), and matched-index (m = 1) safety
    mesh_lf = _sie_build_mesh(Spheroid(1.0, 1.0, 1.311 + 0.0im), 1, 2)
    A_lf = _sie_assemble_self_block(mesh_lf, 1e-3, 1.0 + 0.0im, 1.311 + 0.0im;
        public_order = 2, near_order = 4)
    op_lf = _sie_build_mlfma(mesh_lf, 1e-3, 1.0 + 0.0im, 1.311 + 0.0im;
        public_order = 2, near_order = 4, mlfma_depth = 2, mlfma_digits = 6)
    X_lf = [ComplexF64(sin(i), cos(i)) for i in 1:size(A_lf, 1), j in 1:2]
    @test LinearAlgebra.norm(op_lf(X_lf) - A_lf * X_lf) / LinearAlgebra.norm(A_lf * X_lf) < 1e-13

    op_tiny = _sie_build_mlfma(mesh_lf, 1.0, 1.0 + 0.0im, 1e-160 + 0.0im;
        public_order = 2, near_order = 4, mlfma_depth = 2, mlfma_digits = 6)
    @test all(isfinite, op_tiny(X_lf))

    op_matched = _sie_build_mlfma(mesh_lf, 1000.0, 1.0 + 0.0im, 1.0 + 0.0im;
        public_order = 2, near_order = 4, mlfma_depth = 3, mlfma_digits = 6)
    @test op_matched(X_lf) == X_lf

    # 6. Order-0 Hankel base case and .tmat.h5 metadata export for :mlfma
    h0 = _mlfma_spherical_hankel(0, 1.0)
    @test isapprox(h0[1], ComplexF64(sin(1.0), -cos(1.0)); atol = 1e-15)
    mktempdir() do dir
        p1 = joinpath(dir, "mlfma.tmat.h5")
        slv1 = SurfaceIntegral(5; subdivisions = 2, node_order = 3, public_order = 4,
            near_order = 6, radiation_order = 6, linear_solver = :mlfma,
            mlfma_depth = 2, mlfma_digits = 6)
        export_tmatrix(p1, T_ml, λ; shape = sph, solver = slv1)
        _, meta1 = load_tmatrix(p1)
        @test meta1.computation["method_parameters"]["linear_solver"] == "mlfma"
        @test meta1.computation["method_parameters"]["mlfma_depth"] == 2
        @test meta1.computation["method_parameters"]["mlfma_digits"] == 6

        p2 = joinpath(dir, "amlfma.tmat.h5")
        slv2 = AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 4, nₘₐₓ = 6, step = 2,
            subdivisions = 2, node_order = 3, public_order = 4, near_order = 6,
            radiation_order = 6, linear_solver = :mlfma, mlfma_depth = 2, mlfma_digits = 6)
        export_tmatrix(p2, T_grs_ml, λ; shape = grs, solver = slv2)
        _, meta2 = load_tmatrix(p2)
        @test meta2.computation["method_parameters"]["linear_solver"] == "mlfma"
        @test meta2.computation["method_parameters"]["mlfma_depth"] == 2
        @test meta2.computation["method_parameters"]["mlfma_digits"] == 6
    end
end

@testitem "SIE mixed_lu, prepare_sie, and KernelAbstractions backend (Float64 & Float32)" begin
    using KernelAbstractions
    using TransitionMatrices: Spheroid, GaussianRandomSphere, CoreShellShape,
                              SurfaceIntegral, AdaptiveSurfaceIntegral,
                              CPUBackend, KABackend, gpu_backend, prepare_sie,
                              backend_precision, transition_matrix, order

    λ = 2π
    sph = Spheroid(1.0, 1.0, 1.5 + 0.02im)
    cs = CoreShellShape(Spheroid(1.0, 1.0, 1.311 + 0.0im), 0.4, 1.6 + 0.02im)

    # 1. Mixed-precision LU (:mixed_lu) matches full Float64 :lu to ~1e-13
    T_lu = transition_matrix(sph, λ, SurfaceIntegral(4; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :lu))
    T_mlu = transition_matrix(sph, λ, SurfaceIntegral(4; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :mixed_lu))
    @test maximum(abs, T_mlu.container .- T_lu.container) / maximum(abs, T_lu.container) < 1e-11

    T_cs_lu = transition_matrix(cs, λ, SurfaceIntegral(4; subdivisions = 1,
        inner_subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        cross_order = 6, radiation_order = 6, linear_solver = :lu))
    T_cs_mlu = transition_matrix(cs, λ, SurfaceIntegral(4; subdivisions = 1,
        inner_subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        cross_order = 6, radiation_order = 6, linear_solver = :mixed_lu))
    @test maximum(abs, T_cs_mlu.container .- T_cs_lu.container) /
          maximum(abs, T_cs_lu.container) < 1e-11

    # 2. prepare_sie reuses prepared operator across modal orders
    prep_lu = prepare_sie(sph, λ, SurfaceIntegral(4; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :mixed_lu))
    @test order(transition_matrix(prep_lu, 3)) == 3
    T_p4 = transition_matrix(prep_lu, 4)
    @test maximum(abs, T_p4.container .- T_lu.container) / maximum(abs, T_lu.container) < 1e-11

    # 3. KernelAbstractions backend (Float64): single-interface, two-interface & adaptive
    @test backend_precision(CPUBackend()) === Float64
    bk64 = gpu_backend(KernelAbstractions.CPU())
    @test bk64 isa KABackend && backend_precision(bk64) === Float64
    @test_throws ArgumentError gpu_backend(KernelAbstractions.CPU(); precision = Int)
    @test_throws ArgumentError gpu_backend(KernelAbstractions.CPU(); precision = Float16)
    @test_throws ArgumentError gpu_backend(KernelAbstractions.CPU(); precision = 32)
    @test_throws ArgumentError prepare_sie(sph, λ, SurfaceIntegral(2); backend = bk64)
    @test_throws ArgumentError transition_matrix(sph, λ,
        SurfaceIntegral(2; linear_solver = :mixed_lu, gmres_tol = NaN))

    prep_ka64 = prepare_sie(sph, λ, SurfaceIntegral(4; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :gmres,
        gmres_tol = 1e-9); backend = bk64)
    @test occursin("_KASingleInterfaceAction", string(typeof(prep_ka64.solver_op)))
    @test prep_ka64.solver_op.k isa Float64
    T_ka64 = transition_matrix(prep_ka64, 4)
    @test maximum(abs, T_ka64.container .- T_lu.container) / maximum(abs, T_lu.container) < 1e-7

    prep_cs64 = prepare_sie(cs, λ, SurfaceIntegral(4; subdivisions = 1,
        inner_subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        cross_order = 6, radiation_order = 6, linear_solver = :gmres, gmres_tol = 1e-9);
        backend = bk64)
    @test occursin("_KATwoInterfaceAction", string(typeof(prep_cs64.solver_op)))
    T_cs_ka64 = transition_matrix(prep_cs64, 4)
    @test maximum(abs, T_cs_ka64.container .- T_cs_lu.container) /
          maximum(abs, T_cs_lu.container) < 1e-7

    triplets = [(2, -2, 0.7835), (2, 0, 0.4050), (2, 1, -1.0760), (3, -1, 0.2500)]
    grs = GaussianRandomSphere(1.0, 0.06, triplets, 1.311 + 0.01im)
    T_grs_lu = transition_matrix(grs, λ, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 3, nₘₐₓ = 5,
        step = 2, subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        radiation_order = 6, rtol_Csca = 1e-2, rtol_Cext = 1e-2, atol_g = 1e-2,
        linear_solver = :lu))
    T_grs_ka64 = transition_matrix(grs, λ, AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 3, nₘₐₓ = 5,
        step = 2, subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        radiation_order = 6, rtol_Csca = 1e-2, rtol_Cext = 1e-2, atol_g = 1e-2,
        linear_solver = :gmres, gmres_tol = 1e-9); backend = bk64)
    @test order(T_grs_ka64) == order(T_grs_lu)
    @test maximum(abs, T_grs_ka64.container .- T_grs_lu.container) /
          maximum(abs, T_grs_lu.container) < 1e-7

    # 4. KernelAbstractions Float32 path (auto-selects gmres_tol = 1e-5 with zero warnings)
    bk32 = gpu_backend(KernelAbstractions.CPU(); precision = Float32)
    @test backend_precision(bk32) === Float32
    prep_ka32 = prepare_sie(sph, λ, SurfaceIntegral(4; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 6, radiation_order = 6, linear_solver = :gmres);
        backend = bk32)
    @test occursin("_KASingleInterfaceAction", string(typeof(prep_ka32.solver_op)))
    @test prep_ka32.solver_op.k isa Float32
    @test prep_ka32.gmres_tol == 1e-5
    T_ka32 = transition_matrix(prep_ka32, 4)
    @test maximum(abs, T_ka32.container .- T_lu.container) / maximum(abs, T_lu.container) < 2e-4

    # Explicitly requesting gmres_tol < 1e-5 on Float32 fails fast with ArgumentError
    @test_throws ArgumentError transition_matrix(sph, λ,
        SurfaceIntegral(2; subdivisions = 1, node_order = 3, public_order = 4,
            near_order = 4, radiation_order = 4, linear_solver = :gmres, gmres_tol = 1e-8);
        backend = bk32)

    T_cs_ka32 = transition_matrix(cs, λ, SurfaceIntegral(4; subdivisions = 1,
        inner_subdivisions = 1, node_order = 3, public_order = 4, near_order = 6,
        cross_order = 6, radiation_order = 6, linear_solver = :gmres); backend = bk32)
    @test maximum(abs, T_cs_ka32.container .- T_cs_lu.container) /
          maximum(abs, T_cs_lu.container) < 2e-4

    # 5. Matched-index identity fast path on KA backend matches CPU :lu to machine precision
    sph_id = Spheroid(1.0, 1.0, 1.0 + 0.0im)
    T_id_lu = transition_matrix(sph_id, λ, SurfaceIntegral(2; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 4, radiation_order = 4, linear_solver = :lu))
    T_id = transition_matrix(sph_id, λ, SurfaceIntegral(2; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 4, radiation_order = 4, linear_solver = :gmres);
        backend = bk64)
    @test maximum(abs, T_id.container .- T_id_lu.container) < 1e-13

    # 6. Portable GPU/KA MLFMA (Float64 depth = 2 end-to-end + depth = 3 multilevel operator)
    sph_ml = Spheroid(1.0, 1.0, 1.311 + 0.0im)
    λ_ml2 = 2π / 3.0
    slv_ml2_lu = SurfaceIntegral(2; subdivisions = 2, node_order = 3, public_order = 4,
        near_order = 4, radiation_order = 4, linear_solver = :lu)
    T_ml2_lu = transition_matrix(sph_ml, λ_ml2, slv_ml2_lu)

    prep_ml64 = prepare_sie(sph_ml, λ_ml2, SurfaceIntegral(2; subdivisions = 2, node_order = 3,
        public_order = 4, near_order = 4, radiation_order = 4, linear_solver = :mlfma,
        mlfma_depth = 2, mlfma_digits = 6); backend = bk64)
    @test occursin("_KASIEMLFMAAction", string(typeof(prep_ml64.solver_op)))
    @test prep_ml64.gmres_tol == 1e-8
    T_ml64 = transition_matrix(prep_ml64, 2)
    @test maximum(abs, T_ml64.container .- T_ml2_lu.container) /
          maximum(abs, T_ml2_lu.container) < 1e-4

    # Float32 GPUs (e.g. Metal) fail fast with ArgumentError on :mlfma (use :gmres instead)
    @test_throws ArgumentError prepare_sie(sph_ml, λ_ml2,
        SurfaceIntegral(2; linear_solver = :mlfma, mlfma_depth = 2); backend = bk32)

    # Multilevel depth = 3 upward/downward spherical resampling operator check (Float64)
    λ_hf = 2π / 6.0
    prep_d3_cpu = prepare_sie(sph_ml, λ_hf, SurfaceIntegral(1; subdivisions = 2, node_order = 3,
        public_order = 4, near_order = 4, radiation_order = 4, linear_solver = :mlfma,
        mlfma_depth = 3, mlfma_digits = 6))
    prep_d3_64 = prepare_sie(sph_ml, λ_hf, SurfaceIntegral(1; subdivisions = 2, node_order = 3,
        public_order = 4, near_order = 4, radiation_order = 4, linear_solver = :mlfma,
        mlfma_depth = 3, mlfma_digits = 6); backend = bk64)
    X_d3 = ones(ComplexF64, prep_d3_cpu.d_tot, 1)
    Y_d3_cpu = prep_d3_cpu.solver_op(X_d3)
    Y_d3_64 = prep_d3_64.solver_op(X_d3)
    @test maximum(abs, Y_d3_64 .- Y_d3_cpu) / maximum(abs, Y_d3_cpu) < 1e-9

    # Low-frequency MLFMA falls back seamlessly to _KASingleInterfaceAction on KA backend
    prep_lf = prepare_sie(sph_ml, 200π, SurfaceIntegral(2; subdivisions = 1, node_order = 3,
        public_order = 4, near_order = 4, radiation_order = 4, linear_solver = :mlfma,
        mlfma_depth = 2); backend = bk64)
    @test occursin("_KASingleInterfaceAction", string(typeof(prep_lf.solver_op)))
end

@testitem "SIELinearization implicit adjoint derivatives (Spheroid, GaussianRandomSphere, CoreShellShape)" begin
    using FiniteDifferences: central_fdm
    using TransitionMatrices: Spheroid, Chebyshev, GaussianRandomSphere, CoreShellShape,
                              Prism, SurfaceIntegral, SIELinearization, MieLinearization,
                              LinearizationProblem, supports_linearization,
                              UnsupportedLinearization, linearize_transition_matrix,
                              linearize_observable, derivative, transition_matrix,
                              scattering_cross_section, extinction_cross_section,
                              absorption_cross_section, albedo, asymmetry_parameter

    fdm = central_fdm(5, 1)
    sie_cfg = SurfaceIntegral(3; subdivisions = 1, node_order = 3, public_order = 6,
        near_order = 8, radiation_order = 6)

    # 1. Spheroid: (a, c, mᵣ, mᵢ, λ) T-matrix + all 5 observables vs central finite differences
    x_sph = [1.0, 1.4, 1.35, 0.03, 2π]
    prob_sph = LinearizationProblem(x_sph; variables = (:a, :c, :mᵣ, :mᵢ, :λ)) do p
        (; shape = Spheroid(p[1], p[2], complex(p[3], p[4])), λ = p[5], solver = sie_cfg)
    end
    @test Bool(supports_linearization(prob_sph, SIELinearization()))
    @test Bool(supports_linearization(prob_sph, SIELinearization(); output = :asymmetry_parameter))
    @test !Bool(supports_linearization(prob_sph, SIELinearization(); output = :amplitude_matrix))

    res_T = linearize_transition_matrix(prob_sph, SIELinearization())
    T_ref = transition_matrix(Spheroid(1.0, 1.4, 1.35 + 0.03im), 2π, sie_cfg)
    @test maximum(abs, res_T.value.container .- T_ref.container) < 1e-13

    for (j, var) in enumerate((:a, :c, :mᵣ, :mᵢ, :λ))
        f_j = t -> begin
            p = copy(x_sph); p[j] = t
            transition_matrix(Spheroid(p[1], p[2], complex(p[3], p[4])), p[5], sie_cfg).container
        end
        dT_fd = fdm(f_j, x_sph[j])
        dT_an = derivative(res_T, var).container
        tol = j ≥ 3 ? 1e-10 : 1e-5
        @test maximum(abs, dT_an .- dT_fd) / max(1.0, maximum(abs, dT_fd)) < tol
    end

    for obs in (scattering_cross_section, extinction_cross_section,
                absorption_cross_section, albedo, asymmetry_parameter)
        r_obs = linearize_observable(obs, prob_sph, SIELinearization())
        v_ref = obs === albedo ? obs(T_ref) : obs(T_ref, x_sph[5])
        @test isapprox(r_obs.value, v_ref; rtol = 1e-12)
        for j in eachindex(x_sph)
            f_o = t -> begin
                p = copy(x_sph); p[j] = t
                T_p = transition_matrix(Spheroid(p[1], p[2], complex(p[3], p[4])), p[5], sie_cfg)
                obs === albedo ? obs(T_p) : obs(T_p, p[5])
            end
            tol = j ≥ 3 ? 1e-10 : 1e-4
            atol = j ≥ 3 ? 1e-10 : 5e-5
            @test isapprox(derivative(r_obs, j), fdm(f_o, x_sph[j]); rtol = tol, atol = atol)
        end
    end

    # 2. GaussianRandomSphere: non-axisymmetric shape + roughness σ + harmonic weight c20 + mᵣ, mᵢ
    x_grs = [1.0, 0.06, 0.4050, 1.311, 0.015]
    prob_grs = LinearizationProblem(x_grs; variables = (:r₀, :σ, :c₂₀, :mᵣ, :mᵢ)) do p
        triplets = [(2, -2, 0.7835), (2, 0, p[3]), (2, 1, -1.0760)]
        (; shape = GaussianRandomSphere(p[1], p[2], triplets, complex(p[4], p[5])),
           λ = 2π, solver = sie_cfg)
    end
    res_grs = linearize_observable(scattering_cross_section, prob_grs, SIELinearization())
    for j in eachindex(x_grs)
        f_g = t -> begin
            p = copy(x_grs); p[j] = t
            triplets = [(2, -2, 0.7835), (2, 0, p[3]), (2, 1, -1.0760)]
            T_p = transition_matrix(GaussianRandomSphere(p[1], p[2], triplets,
                complex(p[4], p[5])), 2π, sie_cfg)
            scattering_cross_section(T_p, 2π)
        end
        tol = j ≥ 4 ? 1e-10 : 1e-4
        @test isapprox(derivative(res_grs, j), fdm(f_g, x_grs[j]); rtol = tol, atol = 1e-10)
    end

    # 3. CoreShellShape: eccentric core offset + core radius + shell & core refractive indices
    cs_cfg = SurfaceIntegral(2; subdivisions = 1, inner_subdivisions = 1, node_order = 3,
        public_order = 6, near_order = 8, cross_order = 6, radiation_order = 6)
    x_cs = [0.45, 0.12, 1.33, 1.55, 0.02]
    prob_cs = LinearizationProblem(x_cs; variables = (:r_core, :z_off, :m_shell, :m_core_r, :m_core_i)) do p
        outer = Spheroid(1.0, 1.15, complex(p[3], 0.01))
        inner = Spheroid(p[1], p[1], complex(p[4], p[5]))
        (; shape = CoreShellShape(outer, inner; center = (0.0, 0.0, p[2])),
           λ = 2π, solver = cs_cfg)
    end
    res_cs = linearize_observable(extinction_cross_section, prob_cs, SIELinearization())
    for j in eachindex(x_cs)
        f_c = t -> begin
            p = copy(x_cs); p[j] = t
            outer = Spheroid(1.0, 1.15, complex(p[3], 0.01))
            inner = Spheroid(p[1], p[1], complex(p[4], p[5]))
            T_p = transition_matrix(CoreShellShape(outer, inner; center = (0.0, 0.0, p[2])),
                2π, cs_cfg)
            extinction_cross_section(T_p, 2π)
        end
        tol = j ≥ 3 ? 1e-10 : 1e-4
        @test isapprox(derivative(res_cs, j), fdm(f_c, x_cs[j]); rtol = tol, atol = 1e-10)
    end

    # 4. Single-variable mixed-type Spheroid/Chebyshev, explicit config kwargs, wider-precision forward SIE, and validation boundaries
    prob_1var_sph = LinearizationProblem([1.0]; variables = (:a,)) do p
        (; shape = Spheroid(p[1], 1.4, 1.35 + 0.03im), λ = 2π,
           nₘₐₓ = 2, subdivisions = 1, node_order = 3, public_order = 4,
           near_order = 8, radiation_order = 6)
    end
    r_1sph = linearize_observable(scattering_cross_section, prob_1var_sph, SIELinearization())
    d_1sph_fd = fdm(t -> scattering_cross_section(transition_matrix(
        Spheroid(t, 1.4, 1.35 + 0.03im), 2π, SurfaceIntegral(2; subdivisions = 1,
        node_order = 3, public_order = 4, near_order = 8, radiation_order = 6)), 2π), 1.0)
    @test isapprox(derivative(r_1sph, :a), d_1sph_fd; rtol = 1e-4)

    prob_1var_cheb = LinearizationProblem([0.08, 0.0]; variables = (:ε, :dummy)) do p
        (; shape = Chebyshev(1.0, p[1], 3, 1.4 + 0.01im), λ = 2π, solver = cs_cfg)
    end
    r_cheb_g = linearize_observable(asymmetry_parameter, prob_1var_cheb, SIELinearization())
    @test isfinite(derivative(r_cheb_g, :ε))
    @test derivative(r_cheb_g, :dummy) == 0.0

    # Convenience CoreShellShape(outer, r_core, m_core) with Dual r_core
    prob_cs2 = LinearizationProblem([0.45]; variables = (:r_core,)) do p
        outer = Spheroid(1.0, 1.15, 1.33 + 0.01im)
        (; shape = CoreShellShape(outer, p[1], 1.55 + 0.02im), λ = 2π, solver = cs_cfg)
    end
    @test isfinite(derivative(linearize_observable(scattering_cross_section, prob_cs2, SIELinearization()), :r_core))

    # Forward SIE still handles wider-precision shapes (e.g. BigFloat) cleanly via Float64 mesh
    T_big = transition_matrix(Spheroid(big"1.0", big"1.4", 1.35 + 0.03im), 2π, cs_cfg)
    @test T_big isa TransitionMatrices.TransitionMatrix{ComplexF64, 2}

    # Validation boundaries
    prob_prism = LinearizationProblem([1.0]; variables = (:r,)) do p
        (; shape = Prism(6, p[1], 1.5, 1.4 + 0.0im), λ = 2π, solver = sie_cfg)
    end
    @test !Bool(supports_linearization(prob_prism, SIELinearization()))
    @test_throws UnsupportedLinearization linearize_transition_matrix(prob_prism, SIELinearization())
    @test_throws UnsupportedLinearization linearize_observable(:amplitude_matrix, prob_sph, SIELinearization())
    @test !Bool(supports_linearization(LinearizationProblem(Float64[]; variables = (), rebuild = _ -> (;)), SIELinearization()))
    @test !Bool(supports_linearization(LinearizationProblem([1.0, 2.0]; variables = (:a, :a), rebuild = _ -> (;)), SIELinearization()))
    @test !Bool(supports_linearization(LinearizationProblem([1.0]; variables = (:a,), rebuild = _ -> error("boom")), SIELinearization()))
    @test !Bool(supports_linearization(LinearizationProblem([1.0]; variables = (:a,), rebuild = _ -> (; shape = Spheroid(1.0, 1.0, 1.3 + 0.0im))), SIELinearization()))
    @test !Bool(supports_linearization(LinearizationProblem([1.0]; variables = (:a,), rebuild = _ -> (; shape = Spheroid(1.0, 1.0, 1.3 + 0.0im), λ = 2π, nₘₐₓ = 0)), SIELinearization()))
end
