# ── PMM-Guided IITM Residual Correction & Automatic Selector ─────────────────

"""
    CorrectionResult

Outcome of PMM-residual-guided correction applied to a baseline IITM T-matrix.
"""
struct CorrectionResult
    T::Any
    base::Any
    proposal::Any
    accepted::Bool
    method::Symbol
    diagnostics::PmmApplicability
    train_residual_before::Float64
    train_residual_after::Float64
    relative_step::Float64
    reasons::Vector{String}
end

"""
    SelectionResult

Outcome of [`auto_tmatrix`](@ref) selecting between PMM and IITM using the
[`diagnose_pmm_applicability`](@ref) gate.
"""
struct SelectionResult
    T::Any
    method::Symbol
    diagnostics::PmmApplicability
    fallback::Any
    reasons::Vector{String}
end

function _pmm_strongest_rows(column::AbstractVector{<:Number}, max_rows::Integer)
    max_rows >= length(column) && return collect(eachindex(column))
    order = sortperm(abs2.(column); rev = true)
    selected = order[1:max_rows]
    sort!(selected)
    return selected
end

function _pmm_residual_correct_block(system::BoundarySystemM,
                                     base_blocked::AbstractMatrix{<:Number};
                                     max_rows_per_column::Integer = 8,
                                     regularization::Real = 1e-4)
    _, B, C, D, nn2 = _pmm_split_blocks(system)
    base = _pmm_interleaved_order(base_blocked)
    corrected = copy(base)
    before2 = 0.0
    after2 = 0.0
    project = _pmm_external_projector(D)

    for col in 1:nn2
        t0 = view(base, :, col)
        b = view(B, :, col)
        r0 = project(C * t0 .+ b)
        before2 += abs2(norm(r0))

        selected = _pmm_strongest_rows(t0, max_rows_per_column)
        G = project(C[:, selected])
        lhs = G' * G + ComplexF64(regularization) * Matrix{ComplexF64}(I, length(selected),
                                                                       length(selected))
        rhs = -(G' * r0)
        delta = lhs \ rhs
        corrected[selected, col] .+= delta

        t1 = view(corrected, :, col)
        r1 = project(C * t1 .+ b)
        after2 += abs2(norm(r1))
    end

    return (block = _pmm_blocked_order(corrected),
            train_residual_before = sqrt(before2) / max(norm(B), eps(Float64)),
            train_residual_after = sqrt(after2) / max(norm(B), eps(Float64)))
end

"""
    pmm_residual_corrected_tmatrix(base, shape, λ, nmax, ngauss;
                                   max_rows_per_column=8, regularization=1e-4)

Apply sparse projected-boundary-residual updates to each azimuthal block of
`base` and return `(T = ..., train_residual_before = ..., train_residual_after = ...)`.
"""
function pmm_residual_corrected_tmatrix(base, shape, lambda::Real, nmax::Integer,
                                        ngauss::Integer;
                                        max_rows_per_column::Integer = 8,
                                        regularization::Real = 1e-4)
    blocks = Matrix{ComplexF64}[]
    before2 = 0.0
    after2 = 0.0
    for m in 0:nmax
        system = boundary_system_m(shape, lambda, nmax, m, ngauss)
        base_block = _pmm_block_from_tmatrix(base, m, nmax)
        corrected = _pmm_residual_correct_block(system, base_block;
                                                max_rows_per_column = max_rows_per_column,
                                                regularization = regularization)
        push!(blocks, corrected.block)
        before2 += corrected.train_residual_before^2
        after2 += corrected.train_residual_after^2
    end

    return (T = _pmm_axisymmetric_from_blocks(blocks, nmax),
            train_residual_before = sqrt(before2),
            train_residual_after = sqrt(after2))
end

"""
    trust_blend_tmatrix(left, right, alpha; nmax) -> AxisymmetricTransitionMatrix

Linearly blend axisymmetric blocks `(1 - alpha) * left + alpha * right` for
`0 <= alpha <= 1`.
"""
function trust_blend_tmatrix(left, right, alpha::Real;
                             nmax::Integer = min(size(left, 2), size(right, 2)))
    0 <= alpha <= 1 || throw(ArgumentError("alpha must lie in [0, 1]"))
    blocks = Matrix{ComplexF64}[]
    for m in 0:nmax
        L = _pmm_block_from_tmatrix(left, m, nmax)
        R = _pmm_block_from_tmatrix(right, m, nmax)
        push!(blocks, (1 - alpha) .* L .+ alpha .* R)
    end
    return _pmm_axisymmetric_from_blocks(blocks, nmax)
end

"""
    residual_corrected_iitm(base, shape, λ, nmax; ngauss=120, ...) -> CorrectionResult

Gate and apply PMM boundary-residual correction to a baseline IITM T-matrix
`base`, falling back to `base` if either the applicability gate or trust-radius
step check fails.
"""
function residual_corrected_iitm(base, shape, lambda::Real, nmax::Integer;
                                 ngauss::Integer = 120,
                                 max_rows_per_column::Integer = 8,
                                 regularization::Real = 1e-4,
                                 gate::Union{Nothing, PmmApplicability} = nothing,
                                 step_tol::Real = 0.75,
                                 gate_kwargs...)
    diagnostics = isnothing(gate) ?
        diagnose_pmm_applicability(shape, lambda, nmax; ngauss = ngauss, gate_kwargs...) :
        gate

    proposal = pmm_residual_corrected_tmatrix(base, shape, lambda, nmax, ngauss;
                                              max_rows_per_column = max_rows_per_column,
                                              regularization = regularization)
    step = relative_tmatrix_error(proposal.T, base; nmax = nmax)
    reasons = copy(diagnostics.reasons)
    step <= step_tol ||
        push!(reasons, "PMM-guided correction step is larger than the trust radius")

    accepted = diagnostics.accepted && step <= step_tol
    Tfinal = accepted ? proposal.T : base
    method = accepted ? :pmm_residual_corrected_iitm : :iitm_base
    return CorrectionResult(Tfinal, base, proposal.T, accepted, method, diagnostics,
                            Float64(proposal.train_residual_before),
                            Float64(proposal.train_residual_after),
                            Float64(step), reasons)
end

"""
    pmm_guided_iitm(shape, λ, nmax; Nr=6, Ntheta=40, ngauss=120, kwargs...) -> CorrectionResult

Compute an axisymmetric IITM baseline T-matrix and refine it via
[`residual_corrected_iitm`](@ref).
"""
function pmm_guided_iitm(shape, lambda::Real, nmax::Integer;
                         Nr::Integer = 6,
                         Ntheta::Integer = 40,
                         ngauss::Integer = 120,
                         kwargs...)
    base = transition_matrix_iitm(shape, lambda, nmax, Nr, Ntheta)
    return residual_corrected_iitm(base, shape, lambda, nmax;
                                   ngauss = ngauss, kwargs...)
end

"""
    auto_tmatrix(shape, λ, nmax; Nr=6, Ntheta=40, pmm_ngauss=120, prefer=:pmm, kwargs...) -> SelectionResult

Select between PMM and axisymmetric IITM using [`diagnose_pmm_applicability`](@ref).
"""
function auto_tmatrix(shape, lambda::Real, nmax::Integer;
                      Nr::Integer = 6,
                      Ntheta::Integer = 40,
                      pmm_ngauss::Integer = 120,
                      prefer::Symbol = :pmm,
                      kwargs...)
    prefer in (:pmm, :iitm) ||
        throw(ArgumentError("prefer must be either :pmm or :iitm"))

    fallback = transition_matrix_iitm(shape, lambda, nmax, Nr, Ntheta)
    diagnostics = diagnose_pmm_applicability(shape, lambda, nmax;
                                             ngauss = pmm_ngauss, kwargs...)

    if prefer == :pmm && diagnostics.accepted
        return SelectionResult(diagnostics.T, :pmm, diagnostics, fallback, String[])
    end

    reasons = diagnostics.accepted ? ["user preference selected IITM fallback"] :
              copy(diagnostics.reasons)
    return SelectionResult(fallback, :iitm, diagnostics, fallback, reasons)
end
