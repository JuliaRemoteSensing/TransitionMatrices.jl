@testitem "PMM / SVM solvers, diagnostics, and IITM integration" begin
    using TransitionMatrices

    λ = 2π
    m_rel = 1.5 + 0.02im
    angles = collect(0.0:10.0:180.0)

    # Sphere validation against EBCM
    sph = Spheroid(1.0, 1.0, m_rel)
    Tref = transition_matrix(sph, λ, EBCM(4, 80))
    Tsvm = transition_matrix(sph, λ, SVM(4, 48))
    Tpmm = transition_matrix(sph, λ, PMM(4, 48))
    @test Tsvm == svm_tmatrix(sph, λ, 4, 48)
    @test Tpmm == pmm_tmatrix(sph, λ, 4, 48)
    @test mueller_relative_error(Tsvm, Tref, λ, angles) < 1e-10
    @test mueller_relative_error(Tpmm, Tref, λ, angles) < 1e-10
    @test boundary_residual(Tpmm, sph, λ, 4, 48) < 1e-10

    # Regularized & unweighted solver options (Codecov + edge branches)
    Tsvm_unw = transition_matrix(sph, λ, SVM(4, 48; row_weighted = false, regularization = 1e-12))
    Tpmm_reg = transition_matrix(sph, λ, PMM(4, 48; regularization = 1e-12))
    @test mueller_relative_error(Tsvm_unw, Tref, λ, angles) < 1e-8
    @test mueller_relative_error(Tpmm_reg, Tref, λ, angles) < 1e-8

    # Mild spheroid & Chebyshev n=2 EBCM cross-validation (exact γ_n VSWF basis!)
    mild = Spheroid(0.8, 1.2, m_rel)
    Tref_m = transition_matrix(mild, λ, EBCM(6, 160))
    Tsvm_m = transition_matrix(mild, λ, SVM(6, 96))
    Tpmm_m = transition_matrix(mild, λ, PMM(6, 96))
    @test mueller_relative_error(Tsvm_m, Tref_m, λ, angles) < 3e-3
    @test mueller_relative_error(Tpmm_m, Tref_m, λ, angles) < 3e-3
    @test cross_section_relative_errors(Tpmm_m, Tref_m, λ).Cext < 5e-2
    # Higher truncation confirms exponential convergence of off-diagonal normalized VSWF blocks
    Tref_m12 = transition_matrix(mild, λ, EBCM(12, 160))
    Tpmm_m12 = transition_matrix(mild, λ, PMM(12, 120))
    @test relative_tmatrix_error(Tpmm_m12, Tref_m12; nmax = 12) < 1e-3
    @test mueller_relative_error(Tpmm_m12, Tref_m12, λ, angles) < 2e-4

    cheb2 = Chebyshev(1.0, 0.08, 2, m_rel)
    Tref_c = transition_matrix(cheb2, λ, EBCM(6, 160))
    Tpmm_c = transition_matrix(cheb2, λ, PMM(6, 96))
    @test mueller_relative_error(Tpmm_c, Tref_c, λ, angles) < 5e-4
    diag_c = residual_diagnostics(Tpmm_c, cheb2, λ, 6, 96)
    @test isfinite(diag_c.residual) && isfinite(diag_c.projected_residual)

    # PMMGuidedIITM, residual_corrected_iitm (both accepted & step-rejected), auto_tmatrix (:pmm & :iitm), trust_blend
    T_guided = transition_matrix(mild, λ,
        PMMGuidedIITM(4; Nr = 4, Ntheta = 24, ngauss = 48,
                      max_rows_per_column = 4,
                      refined_nmax = 6, refined_ngauss = 72,
                      convergence_tol = 0.3, residual_tol = 1.0,
                      projected_residual_tol = 1.0))
    @test size(T_guided, 2) == 4
    base_iitm = transition_matrix_iitm(mild, λ, 4, 4, 24)
    res_rej = residual_corrected_iitm(base_iitm, mild, λ, 4; ngauss = 48,
                                      step_tol = 0.0, refined_nmax = 6,
                                      refined_ngauss = 72, convergence_tol = 0.3,
                                      residual_tol = 1.0, projected_residual_tol = 1.0)
    @test !res_rej.accepted && res_rej.method == :iitm_base

    sel_pmm = auto_tmatrix(mild, λ, 4; Nr = 4, Ntheta = 24, pmm_ngauss = 48,
                           prefer = :pmm, refined_nmax = 6, refined_ngauss = 72,
                           convergence_tol = 0.3, residual_tol = 1.0,
                           projected_residual_tol = 1.0)
    @test sel_pmm.method == :pmm
    sel_iitm = auto_tmatrix(mild, λ, 4; Nr = 4, Ntheta = 24, pmm_ngauss = 48,
                            prefer = :iitm, refined_nmax = 6, refined_ngauss = 72,
                            convergence_tol = 0.3, residual_tol = 1.0,
                            projected_residual_tol = 1.0)
    @test sel_iitm.method == :iitm
    @test_throws ArgumentError auto_tmatrix(mild, λ, 4; prefer = :bogus)

    T_blend = trust_blend_tmatrix(Tsvm, Tpmm, 0.5)
    @test relative_tmatrix_error(T_blend, Tref) < 1e-10
    @test_throws ArgumentError trust_blend_tmatrix(Tsvm, Tpmm, 1.5)

    # Gate rejects unstable strong-prolate targets; odd ngauss rejected on symmetric shapes; underdetermined D safe
    strong = Spheroid(0.65, 1.35, m_rel)
    gate_s = diagnose_pmm_applicability(strong, λ, 8; ngauss = 96,
                                        refined_nmax = 10, refined_ngauss = 140,
                                        convergence_tol = 5e-3)
    @test !gate_s.accepted
    @test_throws ArgumentError boundary_system_m(sph, λ, 4, 0, 49)
    sys_under = boundary_system_m(sph, λ, 5, 0, 2)
    @test isfinite(projected_boundary_residual(sys_under, zeros(ComplexF64, 10, 10)))

    # Seamless ClusterTMatrix composition with PMM as monomer solver
    sp = Spheroid(0.35, 0.45, m_rel)
    cl = ClusterShape([sp, sp], [(0.0, 0.0, -0.6), (0.0, 0.0, 0.6)])
    T_cl = transition_matrix(cl, λ, ClusterTMatrix(5, PMM(3, 36); linear_solver = :lu))
    @test extinction_cross_section(T_cl, λ) > scattering_cross_section(T_cl, λ) > 0
end
