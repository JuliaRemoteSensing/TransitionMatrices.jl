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
include("modal.jl")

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
