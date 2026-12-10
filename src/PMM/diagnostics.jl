# ── Boundary-Residual Diagnostics & PMM Applicability Gate ───────────────────

"""
    ResidualDiagnostics

Posterior tangential boundary residual and cross-section diagnostics for a
candidate transition matrix.
"""
struct ResidualDiagnostics
    residual::Float64
    projected_residual::Float64
    csca::Float64
    cext::Float64
    absorption::Float64
end

"""
    PmmApplicability

Self-consistency and applicability gate result for point-matching T-matrix
methods (`PMM`), combining refinement convergence, tangential boundary residual,
projected external residual, and passive-particle energy consistency.
"""
struct PmmApplicability
    accepted::Bool
    status::Symbol
    reasons::Vector{String}
    nmax::Int
    ngauss::Int
    refined_nmax::Int
    refined_ngauss::Int
    convergence_error::Float64
    residual::Float64
    projected_residual::Float64
    energy_violation::Float64
    csca::Float64
    cext::Float64
    T::Any
end

function _pmm_split_blocks(system::BoundarySystemM)
    A, B = _pmm_weighted_blocks(system)
    nn2 = size(B, 2)
    C = view(A, :, 1:nn2)
    D = view(A, :, (nn2 + 1):(2 * nn2))
    return A, B, C, D, nn2
end

function _pmm_external_projector(D)
    k = min(size(D, 1), size(D, 2))
    qmat = Matrix(qr(Matrix(D)).Q)[:, 1:k]
    return v -> v .- qmat * (qmat' * v)
end

"""
    boundary_residual(system::BoundarySystemM, blocked_sca) -> Float64
    boundary_residual(T, shape, λ, nmax, ngauss) -> Float64

Compute the relative tangential E/H boundary-matching residual of a candidate
T-matrix `T` (or single azimuthal block) on axisymmetric `shape`.
"""
function boundary_residual(system::BoundarySystemM, blocked_sca::AbstractMatrix{<:Number})
    _, B, C, D, _ = _pmm_split_blocks(system)
    X = _pmm_interleaved_order(blocked_sca)
    rhs = -(C * X .+ B)
    Y = D \ rhs
    residual = C * X .+ D * Y .+ B
    return norm(residual) / max(norm(B), eps(Float64))
end

"""
    projected_boundary_residual(system::BoundarySystemM, blocked_sca) -> Float64
    projected_boundary_residual(T, shape, λ, nmax, ngauss) -> Float64

Compute the relative boundary residual projected orthogonally to the internal
field basis `D`.
"""
function projected_boundary_residual(system::BoundarySystemM,
                                     blocked_sca::AbstractMatrix{<:Number})
    _, B, C, D, _ = _pmm_split_blocks(system)
    X = _pmm_interleaved_order(blocked_sca)
    project = _pmm_external_projector(D)
    total2 = 0.0
    for col in axes(B, 2)
        r = project(C * view(X, :, col) .+ view(B, :, col))
        total2 += abs2(norm(r))
    end
    return sqrt(total2) / max(norm(B), eps(Float64))
end

function boundary_residual(Tmat, shape, lambda::Real, nmax::Integer, ngauss::Integer)
    total2 = 0.0
    for m in 0:nmax
        system = boundary_system_m(shape, lambda, nmax, m, ngauss)
        block = _pmm_block_from_tmatrix(Tmat, m, nmax)
        total2 += boundary_residual(system, block)^2
    end
    return sqrt(total2)
end

function projected_boundary_residual(Tmat, shape, lambda::Real, nmax::Integer,
                                     ngauss::Integer)
    total2 = 0.0
    for m in 0:nmax
        system = boundary_system_m(shape, lambda, nmax, m, ngauss)
        block = _pmm_block_from_tmatrix(Tmat, m, nmax)
        total2 += projected_boundary_residual(system, block)^2
    end
    return sqrt(total2)
end

"""
    residual_diagnostics(T, shape, λ, nmax, ngauss) -> ResidualDiagnostics

Evaluate boundary residual, projected boundary residual, and orientation-averaged
cross sections for a candidate transition matrix `T`.
"""
function residual_diagnostics(Tmat, shape, lambda::Real, nmax::Integer, ngauss::Integer)
    csca = Float64(scattering_cross_section(Tmat, lambda))
    cext = Float64(extinction_cross_section(Tmat, lambda))
    return ResidualDiagnostics(
        boundary_residual(Tmat, shape, lambda, nmax, ngauss),
        projected_boundary_residual(Tmat, shape, lambda, nmax, ngauss),
        csca,
        cext,
        cext - csca,
    )
end

"""
    relative_tmatrix_error(candidate, reference; nmax) -> Float64

Return the relative Frobenius error between axisymmetric blocks of `candidate`
and `reference` up to multipole order `nmax`.
"""
function relative_tmatrix_error(candidate, reference;
                                nmax::Integer = min(size(candidate, 2), size(reference, 2)))
    num2 = 0.0
    den2 = 0.0
    for m in 0:nmax
        A = _pmm_block_from_tmatrix(candidate, m, nmax)
        B = _pmm_block_from_tmatrix(reference, m, nmax)
        num2 += sum(abs2, A .- B)
        den2 += sum(abs2, B)
    end
    return sqrt(num2) / max(sqrt(den2), eps(Float64))
end

"""
    mueller_relative_error(candidate, reference, λ, angles) -> Float64

Return the relative Frobenius error between Mueller scattering matrices of
`candidate` and `reference` evaluated at `angles`.
"""
function mueller_relative_error(candidate, reference, lambda::Real, angles)
    Fc = scattering_matrix(candidate, lambda, angles)
    Fr = scattering_matrix(reference, lambda, angles)
    return norm(vec(Fc .- Fr)) / max(norm(vec(Fr)), eps(Float64))
end

"""
    cross_section_relative_errors(candidate, reference, λ) -> NamedTuple

Return relative errors `(Csca = ..., Cext = ...)` of `candidate` against `reference`.
"""
function cross_section_relative_errors(candidate, reference, lambda::Real)
    csca = scattering_cross_section(candidate, lambda)
    cext = extinction_cross_section(candidate, lambda)
    csca_ref = scattering_cross_section(reference, lambda)
    cext_ref = extinction_cross_section(reference, lambda)
    return (Csca = abs(csca - csca_ref) / max(abs(csca_ref), eps(Float64)),
            Cext = abs(cext - cext_ref) / max(abs(cext_ref), eps(Float64)))
end

function _pmm_energy_violation(Tmat, lambda::Real)
    csca = Float64(scattering_cross_section(Tmat, lambda))
    cext = Float64(extinction_cross_section(Tmat, lambda))
    return max(0.0, csca - cext) / max(abs(cext), eps(Float64))
end

"""
    diagnose_pmm_applicability(shape, λ, nmax; ngauss=120, ...) -> PmmApplicability

Evaluate whether PMM converges stably and satisfies boundary-residual and
passive-energy gates for `shape` at wavelength `λ`.
"""
function _pmm_next_even(n::Integer)
    ni = Int(n)
    return iseven(ni) ? ni : ni + 1
end

function diagnose_pmm_applicability(shape, lambda::Real, nmax::Integer;
                                    ngauss::Integer = 120,
                                    refined_nmax::Integer = nmax + 2,
                                    refined_ngauss::Integer = _pmm_next_even(max(ngauss + 40, ceil(Int, 1.5 * ngauss))),
                                    regularization::Real = 0.0,
                                    convergence_tol::Real = 5e-3,
                                    residual_tol::Real = 0.5,
                                    projected_residual_tol::Real = 0.5,
                                    energy_tol::Real = 1e-3)
    Tpmm = pmm_tmatrix(shape, lambda, nmax, ngauss; regularization = regularization)
    Trefined = pmm_tmatrix(shape, lambda, refined_nmax, refined_ngauss;
                           regularization = regularization)
    Trefined_trunc = truncate_tmatrix(Trefined, nmax)
    convergence = relative_tmatrix_error(Tpmm, Trefined_trunc; nmax = nmax)
    diag = residual_diagnostics(Tpmm, shape, lambda, nmax, ngauss)
    energy = _pmm_energy_violation(Tpmm, lambda)

    reasons = String[]
    convergence <= convergence_tol ||
        push!(reasons, "PMM T-matrix did not converge under refined nmax/Ng")
    diag.residual <= residual_tol ||
        push!(reasons, "boundary residual is above the requested tolerance")
    diag.projected_residual <= projected_residual_tol ||
        push!(reasons, "projected boundary residual is above the requested tolerance")
    energy <= energy_tol ||
        push!(reasons, "cross sections violate the passive-particle energy gate")

    accepted = isempty(reasons)
    status = accepted ? :accepted : :rejected
    return PmmApplicability(accepted, status, reasons, Int(nmax), Int(ngauss),
                            Int(refined_nmax), Int(refined_ngauss),
                            Float64(convergence), diag.residual,
                            diag.projected_residual, Float64(energy),
                            diag.csca, diag.cext, Tpmm)
end
