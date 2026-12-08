# ── Implicit Adjoint Linearization for High-Order Normalized Müller SIE ──────
#
# Differentiates A(θ) X(θ) = B(θ), T(θ) = P(θ) X_out(θ) via the implicit
# function theorem and a single adjoint solve:
#   F = lu(A₀),  X₀ = F \ B₀,  Λ = (Fᵀ \ [P₀ᵀ; 0])ᵀ,
#   ∂T_j = ∂P_j X_{0,out} + Λ (∂B_j - ∂A_j X₀).
#
# Parameter tangents (∂A_j, ∂B_j, ∂P_j) are obtained in one forward-tangent
# pass through mesh evaluation, Duffy singular quadrature integrands, Müller
# kernels, and VSWF incident/radiation projections, without ever factorizing
# a Dual-valued matrix.

const _SIE_LINEARIZATION_OUTPUTS = (
    :transition_matrix,
    :scattering_cross_section,
    :extinction_cross_section,
    :absorption_cross_section,
    :albedo,
    :asymmetry_parameter,
)

function _sie_linearization_input(problem::LinearizationProblem, config,
        x = problem.x)
    rebuilt = rebuild(problem, x)
    shape = _linearization_property(config, :shape;
        default = _linearization_property(rebuilt, :shape))
    λ = _linearization_property(config, :λ;
        default = _linearization_property(rebuilt, :λ))
    solver = _linearization_property(config, :solver;
        default = _linearization_property(rebuilt, :solver))

    if solver isa SurfaceIntegral
        nₘₐₓ = _linearization_property(config, :nₘₐₓ; default = solver.nₘₐₓ)
        subdivisions = _linearization_property(config, :subdivisions; default = solver.subdivisions)
        inner_subdivisions = _linearization_property(config, :inner_subdivisions;
            default = solver.inner_subdivisions)
        node_order = _linearization_property(config, :node_order; default = solver.node_order)
        public_order = _linearization_property(config, :public_order; default = solver.public_order)
        near_order = _linearization_property(config, :near_order; default = solver.near_order)
        cross_order = _linearization_property(config, :cross_order; default = solver.cross_order)
        radiation_order = _linearization_property(config, :radiation_order;
            default = solver.radiation_order)
        near_factor = _linearization_property(config, :near_factor; default = solver.near_factor)
    else
        nₘₐₓ = _linearization_property(config, :nₘₐₓ;
            default = _linearization_property(rebuilt, :nₘₐₓ))
        subdivisions = _linearization_property(config, :subdivisions;
            default = _linearization_property(rebuilt, :subdivisions; default = 2))
        inner_subdivisions = _linearization_property(config, :inner_subdivisions;
            default = _linearization_property(rebuilt, :inner_subdivisions; default = subdivisions))
        node_order = _linearization_property(config, :node_order;
            default = _linearization_property(rebuilt, :node_order; default = 5))
        public_order = _linearization_property(config, :public_order;
            default = _linearization_property(rebuilt, :public_order; default = 8))
        near_order = _linearization_property(config, :near_order;
            default = _linearization_property(rebuilt, :near_order; default = 10))
        cross_order = _linearization_property(config, :cross_order;
            default = _linearization_property(rebuilt, :cross_order; default = 10))
        radiation_order = _linearization_property(config, :radiation_order;
            default = _linearization_property(rebuilt, :radiation_order;
                default = max(Int(public_order), 10)))
        near_factor = _linearization_property(config, :near_factor;
            default = _linearization_property(rebuilt, :near_factor; default = 1.6))
    end

    if isnothing(shape) || isnothing(λ) || isnothing(nₘₐₓ)
        return nothing
    end

    return (;
        shape,
        λ,
        nₘₐₓ = Int(nₘₐₓ),
        subdivisions = Int(subdivisions),
        inner_subdivisions = Int(inner_subdivisions),
        node_order = Int(node_order),
        public_order = Int(public_order),
        near_order = Int(near_order),
        cross_order = Int(cross_order),
        radiation_order = Int(radiation_order),
        near_factor = Float64(near_factor),
    )
end

function _sie_shape_supported(s::AbstractShape)
    if s isa CoreShellShape
        return _sie_shape_supported(s.outer) && _sie_shape_supported(s.inner)
    end
    return applicable(radial_value_and_gradient, s, SVector(1.0, 0.0, 0.0))
end

function supports_linearization(problem::LinearizationProblem, ::SIELinearization;
        output::Symbol = :transition_matrix,
        config = nothing)
    output in _SIE_LINEARIZATION_OUTPUTS ||
        return LinearizationSupport(false,
            "SIE linearization supports :transition_matrix, :scattering_cross_section, :extinction_cross_section, :absorption_cross_section, :albedo, and :asymmetry_parameter")

    vars = variables(problem)
    isempty(vars) &&
        return LinearizationSupport(false,
            "SIE linearization requires at least one parameter variable")
    length(Set(vars)) == length(vars) ||
        return LinearizationSupport(false,
            "SIE linearization requires unique variable names")

    input = try
        _sie_linearization_input(problem, config)
    catch err
        return LinearizationSupport(false, "failed to rebuild SIE input: $err")
    end
    isnothing(input) &&
        return LinearizationSupport(false,
            "SIE linearization requires shape, λ, and nₘₐₓ (or solver::SurfaceIntegral)")
    input.nₘₐₓ ≥ 1 ||
        return LinearizationSupport(false, "SIE linearization requires nₘₐₓ ≥ 1")
    _sie_shape_supported(input.shape) ||
        return LinearizationSupport(false,
            "SIE linearization requires a smooth star-shaped geometry implementing radial_value_and_gradient (or CoreShellShape thereof)")

    return LinearizationSupport(true, "")
end

function _checked_sie_linearization_input(problem::LinearizationProblem,
        backend::SIELinearization, config; output::Symbol = :transition_matrix)
    support = supports_linearization(problem, backend; output, config)
    Bool(support) || throw(UnsupportedLinearization(backend, output, support.reason))
    return _sie_linearization_input(problem, config)
end

struct _SIELinearizationTag end

@inline function _sie_complex_val(z::Complex)
    return ComplexF64(ForwardDiff.value(real(z)), ForwardDiff.value(imag(z)))
end

@inline function _sie_complex_part(z::Complex, j::Int)
    return ComplexF64(ForwardDiff.partials(real(z), j), ForwardDiff.partials(imag(z), j))
end

function _sie_extract_primal_and_partials(M::AbstractMatrix{<:Complex}, p::Int)
    nr, nc = size(M)
    M0 = Matrix{ComplexF64}(undef, nr, nc)
    dMs = [Matrix{ComplexF64}(undef, nr, nc) for _ in 1:p]
    @inbounds for col in 1:nc, row in 1:nr
        z = M[row, col]
        M0[row, col] = _sie_complex_val(z)
        for j in 1:p
            dMs[j][row, col] = _sie_complex_part(z, j)
        end
    end
    return M0, dMs
end

# Assemble Dual-valued (A_D, B_D, P_D, d_out, d_tot) for either a single-interface
# scatterer or a two-interface CoreShellShape in one forward-tangent pass.
function _sie_assemble_dual_system(input)
    s = input.shape
    k = 2π / input.λ
    modes = collect(OrderDegreeIterator(input.nₘₐₓ))

    if s isa CoreShellShape
        outer_mesh = _sie_build_mesh(s.outer, input.subdivisions, input.node_order)
        c_off = SVector(s.center[1], s.center[2], s.center[3])
        inner_mesh = _sie_build_mesh(s.inner, input.inner_subdivisions, input.node_order;
            center_offset = c_off)
        _sie_check_strict_nesting(s.outer, inner_mesh, input.cross_order)
        m_shell = complex(s.outer.m)
        m_core = complex(s.inner.m)
        m_one = one(m_shell)

        A_out = _sie_assemble_self_block(outer_mesh, k, m_one, m_shell;
            public_order = input.public_order, near_order = input.near_order,
            near_factor = input.near_factor)
        A_in = _sie_assemble_self_block(inner_mesh, k, m_shell, m_core;
            public_order = input.public_order, near_order = input.near_order,
            near_factor = input.near_factor)
        C_oi = _sie_assemble_cross_block(outer_mesh, inner_mesh, k, m_shell, m_one, m_shell, 1.0;
            cross_order = input.cross_order)
        C_io = _sie_assemble_cross_block(inner_mesh, outer_mesh, k, m_shell, m_shell, m_core, -1.0;
            cross_order = input.cross_order)

        d_out = size(A_out, 1)
        d_in = size(A_in, 1)
        d_tot = d_out + d_in
        CT = promote_type(eltype(A_out), eltype(A_in), eltype(C_oi), eltype(C_io))
        A_D = Matrix{CT}(undef, d_tot, d_tot)
        A_D[1:d_out, 1:d_out] .= A_out
        A_D[1:d_out, (d_out + 1):d_tot] .= C_oi
        A_D[(d_out + 1):d_tot, 1:d_out] .= C_io
        A_D[(d_out + 1):d_tot, (d_out + 1):d_tot] .= A_in

        B_D = _sie_incident_rhs(outer_mesh, input.nₘₐₓ, k, m_shell, modes, d_tot)
        P_D = _sie_projection_matrix(outer_mesh, input.nₘₐₓ, k, modes;
            radiation_order = input.radiation_order)
        return A_D, B_D, P_D, d_out, d_tot, modes
    else
        mesh = _sie_build_mesh(s, input.subdivisions, input.node_order)
        m_in = complex(s.m)
        m_one = one(m_in)
        A_D = _sie_assemble_self_block(mesh, k, m_one, m_in;
            public_order = input.public_order, near_order = input.near_order,
            near_factor = input.near_factor)
        d_out = size(A_D, 1)
        B_D = _sie_incident_rhs(mesh, input.nₘₐₓ, k, m_in, modes, d_out)
        P_D = _sie_projection_matrix(mesh, input.nₘₐₓ, k, modes;
            radiation_order = input.radiation_order)
        return A_D, B_D, P_D, d_out, d_out, modes
    end
end

function _sie_seed_vector(x::AbstractVector)
    p = length(x)
    x64 = Float64.(x)
    return [ForwardDiff.Dual{_SIELinearizationTag}(x64[i],
                ForwardDiff.Partials(ntuple(j -> j == i ? 1.0 : 0.0, Val(p))))
            for i in 1:p]
end

function _sie_transition_linearization_data(problem::LinearizationProblem,
        backend::SIELinearization, config; output::Symbol = :transition_matrix)
    _checked_sie_linearization_input(problem, backend, config; output)
    x_D = _sie_seed_vector(problem.x)
    p = length(x_D)
    input_D = _sie_linearization_input(problem, config, x_D)

    λ0 = Float64(ForwardDiff.value(input_D.λ))
    λ̇ = Float64[ForwardDiff.partials(input_D.λ, j) for j in 1:p]

    A_D, B_D, P_D, d_out, d_tot, modes = _sie_assemble_dual_system(input_D)
    A0, dAs = _sie_extract_primal_and_partials(A_D, p)
    B0, dBs = _sie_extract_primal_and_partials(B_D, p)
    P0, dPs = _sie_extract_primal_and_partials(P_D, p)

    # Single LU factorization + 1 forward solve + 1 adjoint solve:
    #   A₀ X₀ = B₀,  A₀ᵀ Λᵀ = [P₀ᵀ; 0]  ==>  ∂T_j = ∂P_j X_{0,out} + Λ (∂B_j - ∂A_j X₀)
    F = lu(A0)
    X0 = F \ B0
    X0_out = view(X0, 1:d_out, :)

    n_row = size(P0, 1)
    P_full_t = zeros(ComplexF64, d_tot, n_row)
    P_full_t[1:d_out, :] .= transpose(P0)
    Λ = Matrix{ComplexF64}(transpose(transpose(F) \ P_full_t))

    T0_dense = P0 * X0_out
    value = _sie_pack_tmatrix(T0_dense, modes, input_D.nₘₐₓ)
    jacobian = map(1:p) do j
        dT_dense = dPs[j] * X0_out + Λ * (dBs[j] - dAs[j] * X0)
        _sie_pack_tmatrix(dT_dense, modes, input_D.nₘₐₓ)
    end

    result = LinearizationResult(value, jacobian, variables(problem);
        metadata = (; backend = :sie_adjoint,
            λ = λ0,
            nₘₐₓ = input_D.nₘₐₓ,
            subdivisions = input_D.subdivisions,
            node_order = input_D.node_order))
    return result, λ0, λ̇
end

function linearize_transition_matrix(problem::LinearizationProblem,
        backend::SIELinearization; config = nothing)
    result, _, _ = _sie_transition_linearization_data(problem, backend, config;
        output = :transition_matrix)
    return result
end

# ── Observable linearization helpers from (𝐓, ∂𝐓, λ, λ̇) ─────────────────────

function _tmatrix_cross_section_pair_linearization(result::LinearizationResult,
        λ::Float64, λ̇::Vector{Float64})
    𝐓 = result.value
    ∂𝐓s = result.jacobian
    N = order(𝐓)
    p = length(∂𝐓s)

    scale = λ^2 / (2π)
    dscale = (λ / π) .* λ̇

    sca_base = sum(abs2, 𝐓)
    ext_base = zero(Float64)
    @inbounds for n in 1:N, m in (-n):n
        ext_base -= real(𝐓[m, n, m, n, 1, 1] + 𝐓[m, n, m, n, 2, 2])
    end

    sca_jac = Vector{Float64}(undef, p)
    ext_jac = Vector{Float64}(undef, p)
    for j in 1:p
        ∂𝐓 = ∂𝐓s[j]
        # ∂(|T|²) = 2 Re(conj(T) * ∂T)
        dsca_base = 2.0 * real(sum(conj(a) * b for (a, b) in zip(𝐓, ∂𝐓)))
        dext_base = zero(Float64)
        @inbounds for n in 1:N, m in (-n):n
            dext_base -= real(∂𝐓[m, n, m, n, 1, 1] + ∂𝐓[m, n, m, n, 2, 2])
        end
        sca_jac[j] = dscale[j] * sca_base + scale * dsca_base
        ext_jac[j] = dscale[j] * ext_base + scale * dext_base
    end

    return (;
        scattering = sca_base * scale,
        scattering_jacobian = sca_jac,
        extinction = ext_base * scale,
        extinction_jacobian = ext_jac,
    )
end

function linearize_observable(::typeof(scattering_cross_section),
        problem::LinearizationProblem, backend::SIELinearization; config = nothing)
    result, λ, λ̇ = _sie_transition_linearization_data(problem, backend, config;
        output = :scattering_cross_section)
    cs = _tmatrix_cross_section_pair_linearization(result, λ, λ̇)
    return LinearizationResult(cs.scattering, cs.scattering_jacobian, variables(problem);
        metadata = (; backend = :sie_adjoint, observable = :scattering_cross_section))
end

function linearize_observable(::typeof(extinction_cross_section),
        problem::LinearizationProblem, backend::SIELinearization; config = nothing)
    result, λ, λ̇ = _sie_transition_linearization_data(problem, backend, config;
        output = :extinction_cross_section)
    cs = _tmatrix_cross_section_pair_linearization(result, λ, λ̇)
    return LinearizationResult(cs.extinction, cs.extinction_jacobian, variables(problem);
        metadata = (; backend = :sie_adjoint, observable = :extinction_cross_section))
end

function linearize_observable(::typeof(absorption_cross_section),
        problem::LinearizationProblem, backend::SIELinearization; config = nothing)
    result, λ, λ̇ = _sie_transition_linearization_data(problem, backend, config;
        output = :absorption_cross_section)
    cs = _tmatrix_cross_section_pair_linearization(result, λ, λ̇)
    return LinearizationResult(cs.extinction - cs.scattering,
        cs.extinction_jacobian .- cs.scattering_jacobian,
        variables(problem);
        metadata = (; backend = :sie_adjoint, observable = :absorption_cross_section))
end

function linearize_observable(::typeof(albedo),
        problem::LinearizationProblem, backend::SIELinearization; config = nothing)
    result, λ, λ̇ = _sie_transition_linearization_data(problem, backend, config;
        output = :albedo)
    cs = _tmatrix_cross_section_pair_linearization(result, λ, λ̇)
    val = cs.scattering / cs.extinction
    jac = @. (cs.scattering_jacobian * cs.extinction -
              cs.scattering * cs.extinction_jacobian) / cs.extinction^2
    return LinearizationResult(val, jac, variables(problem);
        metadata = (; backend = :sie_adjoint, observable = :albedo))
end

function linearize_observable(::typeof(asymmetry_parameter),
        problem::LinearizationProblem, backend::SIELinearization; config = nothing)
    result, λ, _ = _sie_transition_linearization_data(problem, backend, config;
        output = :asymmetry_parameter)
    𝐓 = result.value
    ∂𝐓s = result.jacobian
    N = order(𝐓)
    p = length(∂𝐓s)

    # q(T) = (∑|T|²) * g(T) is an exact real homogeneous degree-2 quadratic form in T
    # (independent of λ), so the scaled polarization identity
    #   dq(T; dT) = (q(T + α dT) - q(T - α dT)) / (2α),  α = ‖T‖ / ‖dT‖
    # is algebraically exact to machine precision with full BLAS speed.
    s0 = sum(abs2, 𝐓)
    g0 = asymmetry_parameter(𝐓, λ)
    norm_T = sqrt(s0)
    jac = Vector{Float64}(undef, p)
    for j in 1:p
        ∂𝐓 = ∂𝐓s[j]
        norm_dT = sqrt(sum(abs2, ∂𝐓))
        if iszero(norm_dT) || iszero(s0)
            jac[j] = 0.0
            continue
        end
        α = norm_T / norm_dT
        Tp = TransitionMatrix{ComplexF64, N, typeof(𝐓.container)}(𝐓.container .+ α .* ∂𝐓.container)
        Tm = TransitionMatrix{ComplexF64, N, typeof(𝐓.container)}(𝐓.container .- α .* ∂𝐓.container)
        qp = sum(abs2, Tp) * asymmetry_parameter(Tp, λ)
        qm = sum(abs2, Tm) * asymmetry_parameter(Tm, λ)
        dq = (qp - qm) / (2.0 * α)
        ds = 2.0 * real(sum(conj(a) * b for (a, b) in zip(𝐓, ∂𝐓)))
        jac[j] = (dq - g0 * ds) / s0
    end
    return LinearizationResult(g0, jac, variables(problem);
        metadata = (; backend = :sie_adjoint, observable = :asymmetry_parameter))
end
