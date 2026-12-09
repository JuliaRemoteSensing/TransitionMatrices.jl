# ── Standard HDF5 T-matrix data format I/O (.tmat.h5, v1) ────────────────────
#
# Implements conversion to/from the community standard T-matrix HDF5 format:
#   N. Asadova et al., "T-matrix representation of optical scattering response:
#   Suggestion for a data format", J. Quant. Spectrosc. Radiat. Transfer 333,
#   109310 (2025); arXiv:2408.10727v3.
#
# VSWF convention comparison (verified against Appendix C, Eqs. (42)–(46)):
#   M_lm^(std) = i * M_ml^(TM),   N_lm^(std) = i * N_ml^(TM)
# for every degree l >= 1 and order -l <= m <= l. Because the factor `i` is
# global and mode-independent, the T-matrix entries agree 1-to-1:
#   T^(std)_{(l,m,pol_s), (l',m',pol_i)} = T^(TM)[m, l, m', l', p_s, p_i]
# with polarization mapping:
#   "electric" (N / TM) <-> p = 2,   "magnetic" (M / TE) <-> p = 1.
#
# HDF5 I/O itself lives in `ext/TransitionMatricesHDF5Ext.jl` (weakdep `HDF5`).

const _TMAT_FORMAT_VERSION = "v1"
const _TMAT_LENGTH_UNITS = Set((
    "ym", "zm", "am", "fm", "pm", "nm", "um", "µm", "mm", "cm", "dm", "m",
    "dam", "hm", "km", "Mm", "Gm", "Tm", "Pm", "Em", "Zm", "Ym"))

function _standard_modes(N::Integer)
    N >= 1 || throw(ArgumentError("T-matrix order N must be >= 1, got $N"))
    b = 2 * N * (N + 2)
    ls = Vector{Int64}(undef, b)
    ms = Vector{Int64}(undef, b)
    pols = Vector{String}(undef, b)
    idx = 1
    for l in 1:N
        for m in (-l):l
            ls[idx] = l
            ms[idx] = m
            pols[idx] = "electric"
            idx += 1
            ls[idx] = l
            ms[idx] = m
            pols[idx] = "magnetic"
            idx += 1
        end
    end
    return ls, ms, pols
end

@inline function _pol_to_index(pol::AbstractString)
    p = lowercase(strip(pol))
    if p == "electric"
        return 2
    elseif p == "magnetic"
        return 1
    else
        throw(ArgumentError(
            "Unsupported mode polarization \"$pol\". Only parity-basis modes " *
            "(\"electric\" / \"magnetic\") are supported for TransitionMatrix conversion."))
    end
end

"""
Convert an `AbstractTransitionMatrix` to a dense `(b, b)` `Matrix{ComplexF64}`
in the Asadova et al. (2025) standard mode ordering (row = scattered mode,
column = incident mode).
"""
function _to_standard_matrix(𝐓::AbstractTransitionMatrix{CT, N}) where {CT, N}
    ls, ms, pols = _standard_modes(N)
    b = length(ls)
    M = Matrix{ComplexF64}(undef, b, b)
    ps = [_pol_to_index(p) for p in pols]
    @inbounds for j in 1:b
        l′ = ls[j]
        m′ = ms[j]
        p′ = ps[j]
        for i in 1:b
            M[i, j] = ComplexF64(𝐓[ms[i], ls[i], m′, l′, ps[i], p′])
        end
    end
    return M
end

"""
Construct an analytical-zeros boolean mask (`true` = analytically zero by
symmetry) in standard `(b, b)` order (row = scattered, col = incident).
Returns `nothing` for general `TransitionMatrix` where no structural zeros are assumed.
"""
function _analytical_zeros_mask(𝐓::MieTransitionMatrix{CT, N};
        mirror_xy::Bool = false) where {CT, N}
    ls, _, _ = _standard_modes(N)
    b = length(ls)
    mask = trues(b, b)
    @inbounds for i in 1:b
        mask[i, i] = false
    end
    return mask
end

function _analytical_zeros_mask(𝐓::AxisymmetricTransitionMatrix{CT, N};
        mirror_xy::Bool = false) where {CT, N}
    ls, ms, pols = _standard_modes(N)
    b = length(ls)
    ps = [_pol_to_index(p) for p in pols]
    mask = trues(b, b)
    @inbounds for j in 1:b
        l′ = ls[j]
        m′ = ms[j]
        p′ = ps[j]
        for i in 1:b
            if ms[i] == m′
                if !mirror_xy
                    mask[i, j] = false
                else
                    # xy-mirror parity: tau_out * tau_in * (-1)^(l + l' + m + m') == +1
                    # (with m == m', m + m' is even, and tau = -1 for electric (p=2), +1 for magnetic (p=1))
                    same_pol = (ps[i] == p′)
                    even_ll = iseven(ls[i] + l′)
                    if same_pol == even_ll
                        mask[i, j] = false
                    end
                end
            end
        end
    end
    return mask
end

_analytical_zeros_mask(::AbstractTransitionMatrix; mirror_xy::Bool = false) = nothing

"""
Convert a dense `(b_s, b_i)` matrix (row = scattered, col = incident) in the
standard format back into a `TransitionMatrix{ComplexF64, N}`.
"""
function _from_standard_matrix(M::AbstractMatrix, ls_s, ms_s, pols_s,
        ls_i = ls_s, ms_i = ms_s, pols_i = pols_s)
    b_s, b_i = size(M)
    length(ls_s) == length(ms_s) == length(pols_s) == b_s ||
        throw(ArgumentError("Scattered mode arrays do not match row count $b_s"))
    length(ls_i) == length(ms_i) == length(pols_i) == b_i ||
        throw(ArgumentError("Incident mode arrays do not match column count $b_i"))

    ps_s = [_pol_to_index(String(p)) for p in pols_s]
    ps_i = [_pol_to_index(String(p)) for p in pols_i]
    (isempty(ls_s) || isempty(ls_i)) &&
        throw(ArgumentError("Mode arrays must be non-empty"))
    N = max(maximum(Int, ls_s), maximum(Int, ls_i))
    N >= 1 || throw(ArgumentError("Maximum multipole degree N must be >= 1, got $N"))
    for (l, m) in Iterators.flatten((zip(ls_s, ms_s), zip(ls_i, ms_i)))
        li, mi = Int(l), Int(m)
        (1 ≤ li ≤ N && -li ≤ mi ≤ li) ||
            throw(ArgumentError("Mode (l=$li, m=$mi) is outside the valid multipole index range."))
    end

    arr = OffsetArray(zeros(ComplexF64, 2N + 1, N, 2N + 1, N, 2, 2),
        (-N):N, 1:N, (-N):N, 1:N, 1:2, 1:2)
    @inbounds for j in 1:b_i
        l′ = Int(ls_i[j])
        m′ = Int(ms_i[j])
        p′ = ps_i[j]
        for i in 1:b_s
            arr[Int(ms_s[i]), Int(ls_s[i]), m′, l′, ps_s[i], p′] = ComplexF64(M[i, j])
        end
    end
    return TransitionMatrix{ComplexF64, N, typeof(arr)}(arr)
end

function _shape_geometry_spec(s::Spheroid)
    if s.a == s.c
        return (; shape_attr = "sphere", name = "sphere",
            params = Pair{String, Any}["radius" => Float64(s.a)],
            sym_keywords = ["czinfinity", "mirrorxy", "mirrorxz", "mirroryz"])
    end
    return (; shape_attr = "spheroid", name = "spheroid",
        params = Pair{String, Any}["radiusxy" => Float64(s.a), "radiusz" => Float64(s.c)],
        sym_keywords = ["czinfinity", "mirrorxy", "mirrorxz", "mirroryz"])
end

function _shape_geometry_spec(c::Cylinder)
    return (; shape_attr = "cylinder", name = "cylinder",
        params = Pair{String, Any}["radius" => Float64(c.r), "height" => Float64(c.h)],
        sym_keywords = ["czinfinity", "mirrorxy", "mirrorxz", "mirroryz"])
end

function _shape_geometry_spec(p::Prism{N}) where {N}
    _, R_circ = _ngon_radii(N, Float64(p.a))
    return (; shape_attr = "regular_prism", name = "$(N)-fold regular prism",
        params = Pair{String, Any}[
            "n_edges" => Int64(N),
            "radius" => R_circ,
            "height" => Float64(p.h),
            "shift" => 0.0
        ],
        sym_keywords = ["mirrorxy"])
end

function _shape_geometry_spec(s::SuperEllipsoid)
    return (; shape_attr = "superellipsoid", name = "superellipsoid",
        params = Pair{String, Any}[
            "radiusx" => Float64(s.a),
            "radiusy" => Float64(s.b),
            "radiusz" => Float64(s.c),
            "e_parm" => Float64(s.e),
            "n_parm" => Float64(s.n)
        ],
        sym_keywords = ["mirrorxy", "mirrorxz", "mirroryz"])
end

function _shape_geometry_spec(s::Chebyshev)
    return (; shape_attr = nothing, name = "Chebyshev particle",
        params = Pair{String, Any}[
            "r0" => Float64(s.r₀),
            "deformation" => Float64(s.ε),
            "order" => Int64(s.n)
        ],
        sym_keywords = has_symmetric_plane(s) ?
                       ["czinfinity", "mirrorxy", "mirrorxz", "mirroryz"] :
                       ["czinfinity", "mirrorxz", "mirroryz"])
end

function _shape_geometry_spec(s::AbstractShape)
    return (; shape_attr = nothing, name = string(nameof(typeof(s))),
        params = Pair{String, Any}[],
        sym_keywords = has_symmetric_plane(s) ? ["mirrorxy"] : String[])
end

function _shape_geometry_spec(nt::NamedTuple)
    if haskey(nt, :radius) && length(nt) == 1
        return (; shape_attr = "sphere", name = "sphere",
            params = Pair{String, Any}["radius" => Float64(nt.radius)],
            sym_keywords = ["czinfinity", "mirrorxy", "mirrorxz", "mirroryz"])
    end
    params = Pair{String, Any}[String(k) => v for (k, v) in pairs(nt)]
    return (; shape_attr = nothing, name = "custom", params, sym_keywords = String[])
end

function _shape_geometry_spec(::Nothing)
    return (; shape_attr = nothing, name = "", params = Pair{String, Any}[],
        sym_keywords = String[])
end

function _solver_computation_spec(slv::EBCM, ::AbstractTransitionMatrix)
    return (;
        method = slv.stable ?
                 "EBCM, Stabilized Extended Boundary Condition Method" :
                 "EBCM, Extended Boundary Condition Method",
        params = Pair{String, Any}[
            "nmax" => Int64(slv.nₘₐₓ),
            "Ng" => Int64(slv.Ng),
            "stable" => slv.stable
        ])
end

function _solver_computation_spec(slv::IITM, ::AbstractTransitionMatrix)
    params = Pair{String, Any}[
        "nmax" => Int64(slv.nₘₐₓ),
        "Nr" => Int64(slv.Nr),
        "Ntheta" => Int64(slv.Nϑ)
    ]
    slv.Nφ !== nothing && push!(params, "Nphi" => Int64(slv.Nφ))
    return (; method = "IITM, Invariant Imbedding T-Matrix Method", params)
end

function _solver_computation_spec(slv::ConformalIITM, ::AbstractTransitionMatrix)
    params = Pair{String, Any}[
        "nmax" => Int64(slv.nₘₐₓ),
        "Nr" => Int64(slv.Nr),
        "Ntheta" => Int64(slv.Nϑ),
        "radial" => String(slv.radial),
        "sqrt_sub" => slv.sqrt_sub,
        "radial_panels" => slv.radial_panels,
        "radial_sqrt" => slv.radial_sqrt
    ]
    return (;
        method = "ConformalIITM, Boundary-Conformal Invariant Imbedding T-Matrix Method",
        params)
end

function _solver_computation_spec(slv::ShMatrix, ::AbstractTransitionMatrix)
    params = Pair{String, Any}[
        "nmax" => Int64(slv.nₘₐₓ),
        "Ng" => Int64(slv.Ng)
    ]
    slv.B !== nothing && push!(params, "B" => Int64(slv.B))
    return (; method = "ShMatrix, Sh-Matrix Extended Boundary Condition Method", params)
end

function _solver_computation_spec(slv::SurfaceIntegral, ::AbstractTransitionMatrix)
    params = Pair{String, Any}[
        "nmax" => Int64(slv.nₘₐₓ),
        "subdivisions" => Int64(slv.subdivisions),
        "node_order" => Int64(slv.node_order),
        "public_order" => Int64(slv.public_order),
        "near_order" => Int64(slv.near_order),
        "radiation_order" => Int64(slv.radiation_order),
        "linear_solver" => String(slv.linear_solver)
    ]
    if slv.linear_solver === :mlfma
        push!(params, "mlfma_depth" => Int64(slv.mlfma_depth))
        push!(params, "mlfma_digits" => Int64(slv.mlfma_digits))
    end
    return (; method = "SIE, Normalized Müller Surface Integral Equation", params)
end

function _solver_computation_spec(slv::ClusterTMatrix, 𝐓::AbstractTransitionMatrix)
    params = Pair{String, Any}[
        "nmax" => Int64(order(𝐓)),
        "linear_solver" => String(slv.linear_solver),
    ]
    return (; method = "MSTM, Multi-Particle Cluster T-Matrix", params)
end

function _solver_computation_spec(slv::AdaptiveSurfaceIntegral, 𝐓::AbstractTransitionMatrix)
    params = Pair{String, Any}[
        "nmax" => Int64(order(𝐓)),
        "subdivisions" => Int64(slv.subdivisions),
        "node_order" => Int64(slv.node_order),
        "public_order" => Int64(slv.public_order),
        "near_order" => Int64(slv.near_order),
        "radiation_order" => Int64(slv.radiation_order),
        "linear_solver" => String(slv.linear_solver)
    ]
    if slv.linear_solver === :mlfma
        push!(params, "mlfma_depth" => Int64(slv.mlfma_depth))
        push!(params, "mlfma_digits" => Int64(slv.mlfma_digits))
    end
    slv.nₘₐₓ > 0 && push!(params, "requested_nmax" => Int64(slv.nₘₐₓ))
    return (; method = "SIE, Adaptive Normalized Müller Surface Integral Equation", params)
end

function _solver_computation_spec(slv::Iterative{EBCM}, 𝐓::AbstractTransitionMatrix)
    return (;
        method = slv.opts.stable ?
                 "EBCM, Stabilized Extended Boundary Condition Method" :
                 "EBCM, Extended Boundary Condition Method",
        params = Pair{String, Any}[
            "nmax" => Int64(order(𝐓)),
            "stable" => slv.opts.stable,
            "threshold" => Float64(slv.policy.threshold)
        ])
end

function _solver_computation_spec(::Nothing, 𝐓::MieTransitionMatrix)
    return (; method = "Mie, Lorenz-Mie Theory",
        params = Pair{String, Any}["nmax" => Int64(order(𝐓))])
end

function _solver_computation_spec(::Nothing, 𝐓::AxisymmetricTransitionMatrix)
    return (; method = "EBCM, Extended Boundary Condition Method",
        params = Pair{String, Any}["nmax" => Int64(order(𝐓))])
end

function _solver_computation_spec(::Nothing, 𝐓::AbstractTransitionMatrix)
    return (; method = "T-matrix",
        params = Pair{String, Any}["nmax" => Int64(order(𝐓))])
end

_as_complex_iter(x::AbstractArray) = x
_as_complex_iter(x) = (x,)

function _is_lossless_val(z)
    return abs(imag(z)) ≤ 1e-12 * max(1.0, abs(z)) && real(z) > 0
end

function _is_passive_val(z)
    return imag(z) ≥ -1e-12 * max(1.0, abs(z))
end

_is_reciprocal(::MieTransitionMatrix; tol = 1e-3) = true
function _is_reciprocal(𝐓::AbstractTransitionMatrix{CT, N}; tol = 1e-3) where {CT, N}
    diff2 = 0.0
    norm2 = 0.0
    for l in 1:N, m in (-l):l, l′ in 1:N, m′ in (-l′):l′, p in 1:2, p′ in 1:2
        a = ComplexF64(𝐓[m, l, m′, l′, p, p′])
        b = ComplexF64(𝐓[-m′, l′, -m, l, p′, p])
        r = iseven(m + m′) ? b : -b
        diff2 += abs2(a - r)
        norm2 += abs2(a) + abs2(r)
    end
    return norm2 == 0.0 || (0.5 * diff2 / norm2) ≤ tol^2
end

function _default_keywords(𝐓_list::AbstractVector{<:AbstractTransitionMatrix}, shape,
        scatterer_ε, scatterer_μ = 1.0 + 0.0im,
        embedding_ε = 1.0 + 0.0im, embedding_μ = 1.0 + 0.0im)
    kws = String[]
    if all(_is_reciprocal, 𝐓_list)
        push!(kws, "reciprocal")
    end
    if scatterer_ε !== nothing
        constitutive = (scatterer_ε, scatterer_μ, embedding_ε, embedding_μ)
        if all(x -> all(_is_lossless_val, _as_complex_iter(x)), constitutive)
            push!(kws, "lossless")
        elseif all(x -> all(_is_passive_val, _as_complex_iter(x)), constitutive)
            push!(kws, "passive")
        end
    end
    all_mie = all(𝐓 -> 𝐓 isa MieTransitionMatrix, 𝐓_list)
    all_axi = all(𝐓 -> 𝐓 isa Union{MieTransitionMatrix, AxisymmetricTransitionMatrix}, 𝐓_list)
    spec = _shape_geometry_spec(shape)
    if shape === nothing
        if all_mie
            append!(kws, ("czinfinity", "mirrorxy", "mirrorxz", "mirroryz"))
        elseif all_axi
            push!(kws, "czinfinity")
        end
    else
        # If an axisymmetric shape is paired with non-axisymmetric (e.g. rotated)
        # matrices, omit coordinate-aligned shape symmetry keywords conservatively.
        if !(shape isa AbstractAxisymmetricShape && !all_axi)
            for kw in spec.sym_keywords
                if kw == "czinfinity" && !all_axi
                    continue
                end
                push!(kws, kw)
            end
        end
    end
    return join(unique(kws), ", ")
end

# Extension hooks overridden by `ext/TransitionMatricesHDF5Ext.jl` when `HDF5` is loaded.
function _hdf5_export_tmatrix(args...; kwargs...)
    error("HDF5.jl is required for `.tmat.h5` export. Load it first with `using HDF5`.")
end

function _hdf5_load_tmatrix(args...; kwargs...)
    error("HDF5.jl is required for `.tmat.h5` import. Load it first with `using HDF5`.")
end

@doc raw"""
```
export_tmatrix(path::AbstractString, 𝐓::AbstractTransitionMatrix, λ; kwargs...)
export_tmatrix(path::AbstractString, 𝐓s::AbstractVector{<:AbstractTransitionMatrix}, λs::AbstractVector; kwargs...)
```

Export one or more transition matrices to the community-standard HDF5 T-matrix
format (`.tmat.h5`, `storage_format_version = "v1"`, Asadova et al., JQSRT 333,
109310 (2025) / arXiv:2408.10727v3). Requires `using HDF5` (weak dependency).

The VSWFs in `TransitionMatrices.jl` (Mishchenko et al. 2002) differ from the
standard specification only by a global mode-independent factor ``i``, so the
T-matrix values map 1-to-1 with polarization mapping `"electric"` ↔ `p = 2` and
`"magnetic"` ↔ `p = 1`, ordered as `l = 1:N`, `m = -l:l`, alternating
`"electric"` / `"magnetic"`.

# Keyword arguments
- `shape = nothing`: scatterer geometry (`Spheroid`, `Cylinder`, `Prism`,
  `SuperEllipsoid`, `Chebyshev`, or `(; radius = r)` for a sphere). Used to
  populate `/scatterer/geometry`, `/scatterer/material`, and symmetry keywords.
- `euler_angles = nothing`: optional 3-element Z-Y-Z Euler angles (or a
  `Rotation{3}` such as `RotZYZ(α, β, γ)`) written to
  `/scatterer/geometry/euler_angles` when exporting a rotated scatterer.
- `solver = nothing`: solver object (`EBCM`, `IITM`, `ShMatrix`, `Iterative`)
  used to populate `/computation`.
- `embedding_permittivity = 1.0 + 0.0im`: relative permittivity ``\varepsilon_{\text{emb}}``
  of the host medium (scalar or vector matching `λs`).
- `embedding_permeability = 1.0 + 0.0im`: relative permeability ``\mu_{\text{emb}}``
  of the host medium.
- `scatterer_permittivity = nothing`: relative permittivity of the scatterer.
  When `nothing` and `shape` has a field `m`, automatically computed as
  ``m^2 \varepsilon_{\text{emb}}``.
- `scatterer_permeability = 1.0 + 0.0im`: relative permeability of the scatterer.
- `wavelength_is_vacuum::Bool = false`: by default, `λ` is treated as the
  host-medium wavelength passed to `transition_matrix(s, λ)` and converted to
  `/vacuum_wavelength` via ``\lambda_0 = \lambda \operatorname{Re}\sqrt{\varepsilon_{\text{emb}}\mu_{\text{emb}}}``.
  Set `true` if `λ` is already the vacuum wavelength.
- `length_unit::AbstractString = "nm"`: SI length unit string for wavelength and
  geometry parameters (e.g. `"nm"`, `"um"`, `"mm"`, `"m"`).
- `name`, `description`, `keywords`, `embedding_name`, `material_name`: optional
  metadata strings. If `keywords` is empty, symmetry and passivity/reciprocity
  keywords are inferred automatically.
- `computation_keywords::AbstractString = "semi-analytical"`: keywords attribute
  for `/computation` (contains `"semi-analytical"` by default as required for
  mesh-free solvers).
- `computation_parameters = (;)`: extra `NamedTuple` or `Dict` entries stored
  under `/computation/method_parameters`.
- `include_analytical_zeros::Bool = true`: write `/computation/analytical_zeros`
  mask when structural zeros are known (`MieTransitionMatrix`,
  `AxisymmetricTransitionMatrix`).
"""
function export_tmatrix(path::AbstractString, 𝐓::AbstractTransitionMatrix, λ::Real;
        kwargs...)
    return _hdf5_export_tmatrix(path, 𝐓, λ; kwargs...)
end

function export_tmatrix(path::AbstractString,
        𝐓s::AbstractVector{<:AbstractTransitionMatrix},
        λs::AbstractVector{<:Real}; kwargs...)
    return _hdf5_export_tmatrix(path, 𝐓s, λs; kwargs...)
end

@doc raw"""
```
load_tmatrix(path::AbstractString) -> (𝐓, metadata)
```

Read a community-standard `.tmat.h5` file (Asadova et al., JQSRT 333, 109310
(2025) / arXiv:2408.10727v3) into `TransitionMatrices.jl`. Requires `using HDF5`.

Returns `(𝐓, metadata)`:
- For a 2D `/tmatrix` dataset (single frequency/wavelength), `𝐓` is a
  `TransitionMatrix{ComplexF64, N}`.
- For a 3D `/tmatrix` dataset (spectral sweep), `𝐓` is a
  `Vector{TransitionMatrix{ComplexF64, N, ...}}`.
- `metadata` is a `NamedTuple` containing the file attributes, frequency/wavelength
  dataset and unit, modes, embedding, scatterer, and computation metadata.
"""
function load_tmatrix(path::AbstractString)
    return _hdf5_load_tmatrix(path)
end

@testitem "Standard HDF5 .tmat.h5 export and import round-trip" begin
    using HDF5
    using TransitionMatrices
    using TransitionMatrices: _standard_modes, _to_standard_matrix

    mktempdir() do dir
        # 1. Axisymmetric prolate spheroid in water (non-vacuum embedding)
        λ_host = 500.0 / 1.33
        n_emb = 1.33
        ε_emb = n_emb^2
        m_rel = (1.5 + 0.02im) / n_emb
        s = Spheroid{Float64, ComplexF64}(20.0, 40.0, m_rel)
        slv = EBCM(4, 60; stable = true)
        𝐓_sph = transition_matrix(s, λ_host, slv)

        p_sph = joinpath(dir, "spheroid.tmat.h5")
        export_tmatrix(p_sph, 𝐓_sph, λ_host;
            shape = s, solver = slv,
            embedding_permittivity = ε_emb,
            length_unit = "nm",
            name = "Dielectric spheroid in water",
            embedding_name = "H2O, Water",
            material_name = "Test dielectric")

        𝐓_loaded, meta = load_tmatrix(p_sph)
        @test 𝐓_loaded isa TransitionMatrix{ComplexF64, 4}
        @test all(isapprox.(𝐓_loaded, 𝐓_sph; atol = 1e-15))
        @test meta.storage_format_version == "v1"
        @test meta.spectral_quantity == "vacuum_wavelength"
        @test meta.spectral_value ≈ 500.0
        @test meta.spectral_unit == "nm"
        @test meta.scatterer["geometry"]["@attrs"]["shape"] == "spheroid"
        @test meta.scatterer["geometry"]["radiusxy"] == 20.0
        @test meta.scatterer["geometry"]["radiusz"] == 40.0
        @test meta.scatterer["material"]["relative_permittivity"] ≈ (1.5 + 0.02im)^2
        @test occursin("semi-analytical", meta.computation["@attrs"]["keywords"])

        # Verify raw HDF5 structure matches Asadova et al. (2025) / validate.py
        h5open(p_sph, "r") do f
            @test read(HDF5.attributes(f)["storage_format_version"]) == "v1"
            ls = read(f["modes/l"])
            ms = read(f["modes/m"])
            pols = read(f["modes/polarization"])
            b = 2 * 4 * (4 + 2)
            @test length(ls) == b && length(ms) == b && length(pols) == b
            @test all(pols[1:2:end] .== "electric")
            @test all(pols[2:2:end] .== "magnetic")
            # Julia size (b_i, b_s) corresponds to HDF5 C-order (b_s, b_i)
            @test size(f["tmatrix"]) == (b, b)
            @test haskey(f, "computation/analytical_zeros")
            # Verify analytical_zeros mask agrees with actual zero entries
            T_c = transpose(read(f["tmatrix"]))
            az = transpose(read(f["computation/analytical_zeros"]))
            @test all(iszero, T_c[az])
        end

        # 2. Rotated general TransitionMatrix (breaks axisymmetry; verify transpose orientation!)
        𝐓_rot = rotate(𝐓_sph, RotZYZ(0.3, 0.7, 0.5))
        p_rot = joinpath(dir, "rotated.tmat.h5")
        export_tmatrix(p_rot, 𝐓_rot, λ_host;
            embedding_permittivity = ε_emb, length_unit = "nm")
        𝐓_rot_loaded, _ = load_tmatrix(p_rot)
        @test all(isapprox.(𝐓_rot_loaded, 𝐓_rot; atol = 1e-15))

        # Check reciprocity directly on the exported standard matrix:
        # T(l_out,m_out,p_out; l_in,m_in,p_in) = (-1)^(m_out+m_in) T(l_in,-m_in,p_in; l_out,-m_out,p_out)
        M_rot = _to_standard_matrix(𝐓_rot)
        ls, ms, pols = _standard_modes(4)
        idx_map = Dict((ls[i], ms[i], pols[i]) => i for i in eachindex(ls))
        max_recip = 0.0
        for i in eachindex(ls), j in eachindex(ls)
            ii = idx_map[(ls[j], -ms[j], pols[j])]
            jj = idx_map[(ls[i], -ms[i], pols[i])]
            max_recip = max(max_recip,
                abs(M_rot[i, j] - (-1)^(ms[i] + ms[j]) * M_rot[ii, jj]))
        end
        @test max_recip < 1e-3

        # 3. Mie sphere + Cylinder + Prism + SuperEllipsoid geometry metadata
        𝐓_mie = MieTransitionMatrix{ComplexF64, 3}(1.2, 1.5 + 0.0im)
        p_mie = joinpath(dir, "sphere.tmat.h5")
        export_tmatrix(p_mie, 𝐓_mie, 2π; shape = (; radius = 1.2),
            scatterer_permittivity = 1.5^2, length_unit = "um")
        𝐓_mie_loaded, meta_mie = load_tmatrix(p_mie)
        @test all(isapprox.(𝐓_mie_loaded, 𝐓_mie; atol = 1e-15))
        @test meta_mie.scatterer["geometry"]["@attrs"]["shape"] == "sphere"
        @test meta_mie.scatterer["geometry"]["radius"] == 1.2
        @test occursin("lossless", meta_mie.keywords)

        cyl = Cylinder{Float64, ComplexF64}(10.0, 30.0, 1.4 + 0.01im)
        𝐓_cyl = transition_matrix(cyl, 100.0, EBCM(3, 40))
        p_cyl = joinpath(dir, "cyl.tmat.h5")
        export_tmatrix(p_cyl, 𝐓_cyl, 100.0; shape = cyl, solver = EBCM(3, 40))
        _, meta_cyl = load_tmatrix(p_cyl)
        @test meta_cyl.scatterer["geometry"]["@attrs"]["shape"] == "cylinder"
        @test meta_cyl.scatterer["geometry"]["radius"] == 10.0
        @test meta_cyl.scatterer["geometry"]["height"] == 30.0

        prism = Prism(6, 1.0, 2.0, complex(1.31))
        𝐓_prism = transition_matrix(prism, 2π, IITM(2, 10, 16, 16))
        p_prism = joinpath(dir, "prism.tmat.h5")
        export_tmatrix(p_prism, 𝐓_prism, 2π; shape = prism, solver = IITM(2, 10, 16, 16))
        𝐓_prism_loaded, meta_prism = load_tmatrix(p_prism)
        @test all(isapprox.(𝐓_prism_loaded, 𝐓_prism; atol = 1e-15))
        @test meta_prism.scatterer["geometry"]["@attrs"]["shape"] == "regular_prism"
        @test meta_prism.scatterer["geometry"]["n_edges"] == 6

        # 4. Multi-wavelength spectral sweep
        λs = [400.0, 500.0, 600.0]
        m_disp = [1.5 + 0.02im, 1.48 + 0.01im, 1.46 + 0.005im]
        𝐓s = [transition_matrix(Spheroid{Float64, ComplexF64}(20.0, 40.0, mk), λk, EBCM(3, 40))
              for (λk, mk) in zip(λs, m_disp)]
        p_sweep = joinpath(dir, "sweep.tmat.h5")
        export_tmatrix(p_sweep, 𝐓s, λs;
            shape = Spheroid{Float64, ComplexF64}(20.0, 40.0, m_disp[1]),
            scatterer_permittivity = m_disp .^ 2,
            solver = EBCM(3, 40),
            length_unit = "nm")
        𝐓s_loaded, meta_sweep = load_tmatrix(p_sweep)
        @test length(𝐓s_loaded) == 3
        @test meta_sweep.spectral_value == λs
        @test haskey(meta_sweep.modes, :l) && length(meta_sweep.modes.l) == 2 * 3 * (3 + 2)
        for k in 1:3
            @test all(isapprox.(𝐓s_loaded[k], 𝐓s[k]; atol = 1e-15))
        end
        # Sweep analytical_zeros must be 3D matching /tmatrix
        h5open(p_sweep, "r") do f
            @test size(f["computation/analytical_zeros"]) == size(f["tmatrix"])
        end

        # 5. Mie analytical_zeros mask is actually written
        h5open(p_mie, "r") do f
            @test haskey(f, "computation/analytical_zeros")
            T_c = transpose(read(f["tmatrix"]))
            az = transpose(read(f["computation/analytical_zeros"]))
            @test all(iszero, T_c[az])
        end

        # 6. Permeability included in losslessness/passivity; mixed sweep symmetry; incomplete material pair omitted
        p_mag = joinpath(dir, "mag.tmat.h5")
        export_tmatrix(p_mag, 𝐓_mie, 2π;
            shape = Spheroid{Float64, ComplexF64}(1.2, 1.2, complex(1.5)),
            scatterer_permittivity = 2.25 + 0.0im,
            scatterer_permeability = 1.0 + 0.1im,
            wavelength_is_vacuum = true,
            computation_keywords = "custom",
            computation_parameters = (; note = 42))
        _, meta_mag = load_tmatrix(p_mag)
        @test !occursin("lossless", meta_mag.keywords)
        @test occursin("passive", meta_mag.keywords)
        @test occursin("semi-analytical", meta_mag.computation["@attrs"]["keywords"])
        @test meta_mag.computation["method_parameters"]["note"] == 42

        # Mixed axisymmetric + rotated sweep must NOT emit czinfinity or analytical_zeros
        p_mixed = joinpath(dir, "mixed.tmat.h5")
        export_tmatrix(p_mixed, AbstractTransitionMatrix[𝐓_sph, 𝐓_rot], [500.0, 500.0];
            shape = s, embedding_permittivity = [ε_emb, ε_emb],
            embedding_permeability = [1.0 + 0im, 1.0 + 0im],
            scatterer_permeability = [1.0 + 0im, 1.0 + 0im])
        _, meta_mixed = load_tmatrix(p_mixed)
        @test !occursin("czinfinity", meta_mixed.keywords)
        @test !occursin("mirrorxy", meta_mixed.keywords)
        @test !haskey(meta_mixed.computation, "analytical_zeros")
        @test !haskey(get(meta_mixed.scatterer["geometry"], "@attrs", Dict()), "shape")

        # Explicit euler_angles preserves primitive geometry with orientation metadata
        p_rot_euler = joinpath(dir, "rot_euler.tmat.h5")
        export_tmatrix(p_rot_euler, 𝐓_rot, λ_host;
            shape = s, euler_angles = RotZYZ(0.3, 0.7, 0.5),
            embedding_permittivity = ε_emb, length_unit = "nm")
        _, meta_re = load_tmatrix(p_rot_euler)
        @test meta_re.scatterer["geometry"]["@attrs"]["shape"] == "spheroid"
        @test meta_re.scatterer["geometry"]["euler_angles"] ≈ [0.3, 0.7, 0.5]
        p_rot_vec = joinpath(dir, "rot_vec.tmat.h5")
        export_tmatrix(p_rot_vec, 𝐓_rot, λ_host; shape = s, euler_angles = [0.1, 0.2, 0.3])
        _, meta_rv = load_tmatrix(p_rot_vec)
        @test meta_rv.scatterer["geometry"]["euler_angles"] ≈ [0.1, 0.2, 0.3]
        @test_throws ArgumentError export_tmatrix(joinpath(dir, "bad_euler.tmat.h5"),
            𝐓_rot, λ_host; shape = s, euler_angles = [0.1, 0.2])

        # Non-reciprocal matrix must NOT be labeled "reciprocal"
        ls1, ms1, pols1 = _standard_modes(1)
        M_nonrecip = zeros(ComplexF64, length(ls1), length(ls1))
        M_nonrecip[1, 3] = 0.5 + 0.1im
        T_nonrecip = TransitionMatrices._from_standard_matrix(M_nonrecip, ls1, ms1, pols1)
        p_nonrecip = joinpath(dir, "nonrecip.tmat.h5")
        export_tmatrix(p_nonrecip, T_nonrecip, 500.0)
        _, meta_nr = load_tmatrix(p_nonrecip)
        @test !occursin("reciprocal", meta_nr.keywords)

        # Rotated matrix with no shape/permittivity must not write lone permeability
        h5open(p_rot, "r") do f
            @test !haskey(f["scatterer/material"], "relative_permeability")
            @test !haskey(f["scatterer/material"], "relative_permittivity")
        end

        # 7. Additional shape & solver metadata coverage (SuperEllipsoid, Chebyshev, Bullet, NamedTuple, ConformalIITM, ShMatrix, Iterative)
        se = SuperEllipsoid(1.0, 1.2, 1.5, 0.8, 1.1, 1.4 + 0.01im)
        cheb_even = Chebyshev(1.0, 0.1, 4, 1.4 + 0.01im)
        cheb_odd = Chebyshev(1.0, 0.1, 3, 1.4 + 0.01im)
        bul = Bullet(6, 1.0, 1.5, 0.5, 1.4 + 0.01im)
        @test TransitionMatrices._shape_geometry_spec(se).shape_attr == "superellipsoid"
        @test "mirrorxy" in TransitionMatrices._shape_geometry_spec(cheb_even).sym_keywords
        @test !("mirrorxy" in TransitionMatrices._shape_geometry_spec(cheb_odd).sym_keywords)
        @test TransitionMatrices._shape_geometry_spec(bul).name == "Bullet"
        @test TransitionMatrices._shape_geometry_spec((; a = 1.0, b = 2.0)).name == "custom"

        @test occursin("ConformalIITM",
            TransitionMatrices._solver_computation_spec(ConformalIITM(4, 6, 8), 𝐓_sph).method)
        @test occursin("ShMatrix",
            TransitionMatrices._solver_computation_spec(ShMatrix(4, 40; B = 20), 𝐓_sph).method)
        @test occursin("Stabilized",
            TransitionMatrices._solver_computation_spec(Iterative(EBCM; stable = true), 𝐓_sph).method)
        @test occursin("EBCM",
            TransitionMatrices._solver_computation_spec(nothing, 𝐓_sph).method)
        @test occursin("czinfinity",
            TransitionMatrices._default_keywords([𝐓_mie], nothing, 2.25 + 0im))
        @test occursin("czinfinity",
            TransitionMatrices._default_keywords([𝐓_sph], nothing, 2.25 + 0.01im))

        # Export with custom NamedTuple shape (unit attr on non-primitive params) & ConformalIITM
        p_conf = joinpath(dir, "conf.tmat.h5")
        export_tmatrix(p_conf, 𝐓_sph, 500.0; shape = (; a = 20.0, c = 40.0),
            solver = ConformalIITM(4, 6, 8), scatterer_permittivity = 2.25 + 0im)
        _, meta_conf = load_tmatrix(p_conf)
        @test meta_conf.scatterer["geometry"]["a"] == 20.0

        # 8. Split incident/scattered modes reading & mode bounds validation
        p_split = joinpath(dir, "split.tmat.h5")
        ls1, ms1, pols1 = _standard_modes(1)
        h5open(p_split, "w") do f
            f["tmatrix"] = zeros(ComplexF64, length(ls1), length(ls1))
            gm = create_group(f, "modes")
            gm["l_scattered"] = ls1
            gm["m_scattered"] = ms1
            gm["polarization_scattered"] = pols1
            gm["l_incident"] = ls1
            gm["m_incident"] = ms1
            gm["polarization_incident"] = pols1
        end
        T_split, meta_split = load_tmatrix(p_split)
        @test T_split isa TransitionMatrix{ComplexF64, 1}
        @test haskey(meta_split.modes, :l_scattered) && haskey(meta_split.modes, :l_incident)

        # Bounds check rejects out-of-range (l, m) and unsupported polarization
        @test_throws ArgumentError TransitionMatrices._from_standard_matrix(
            zeros(ComplexF64, 1, 1), [1], [2], ["electric"])
        @test_throws ArgumentError TransitionMatrices._from_standard_matrix(
            zeros(ComplexF64, 1, 1), [0], [0], ["electric"])
        @test_throws ArgumentError TransitionMatrices._from_standard_matrix(
            zeros(ComplexF64, 1, 1), [1], [0], ["positive"])
        @test_throws ArgumentError export_tmatrix(joinpath(dir, "bad.tmat.h5"), 𝐓_sph, 500.0;
            length_unit = "parsec")
        @test_throws ArgumentError export_tmatrix(joinpath(dir, "bad_mu.tmat.h5"), 𝐓s, λs;
            shape = s, scatterer_permeability = [1.0 + 0im, 1.0 + 0im])
    end
end
