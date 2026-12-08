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
