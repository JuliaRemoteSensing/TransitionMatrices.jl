module TransitionMatricesHDF5Ext

using HDF5
using TransitionMatrices
using TransitionMatrices: AbstractTransitionMatrix, AxisymmetricTransitionMatrix,
                          MieTransitionMatrix, TransitionMatrix, AbstractShape,
                          AbstractAxisymmetricShape, Rotation, RotZYZ,
                          has_symmetric_plane, order,
                          _TMAT_FORMAT_VERSION, _TMAT_LENGTH_UNITS,
                          _standard_modes, _to_standard_matrix, _from_standard_matrix,
                          _analytical_zeros_mask, _shape_geometry_spec,
                          _solver_computation_spec, _default_keywords

function _hdf5_pkg_version()
    v = pkgversion(HDF5)
    return v === nothing ? "unknown" : string(v)
end

function _tm_pkg_version()
    v = pkgversion(TransitionMatrices)
    return v === nothing ? "unknown" : string(v)
end

function _write_ascii_string_array!(parent, name::AbstractString, strs::AbstractVector{<:AbstractString})
    # Write variable-length UTF-8/ASCII strings compatible with h5py (`b"electric"`, etc.).
    parent[name] = collect(String, strs)
end

function _write_vlen_utf8_attr!(obj, key::AbstractString, val::AbstractString)
    # HDF5.jl's default string attribute uses fixed-length ASCII, which h5py reads as
    # `np.bytes_` rather than `str`. Variable-length UTF-8 matches h5py / validate.py.
    dt = HDF5.Datatype(HDF5.API.h5t_copy(HDF5.API.H5T_C_S1))
    HDF5.API.h5t_set_size(dt, HDF5.API.H5T_VARIABLE)
    HDF5.API.h5t_set_cset(dt, HDF5.API.H5T_CSET_UTF8)
    ds = HDF5.Dataspace(HDF5.API.h5s_create(HDF5.API.H5S_SCALAR))
    attr = create_attribute(obj, String(key), dt, ds)
    try
        write_attribute(attr, dt, String(val))
    finally
        close(attr)
        close(ds)
        close(dt)
    end
end

function _write_attr_if_nonempty!(obj, key::AbstractString, val::AbstractString)
    isempty(val) || _write_vlen_utf8_attr!(obj, key, val)
end

function _to_vacuum_wavelength(λ, ε_emb, μ_emb, wavelength_is_vacuum::Bool)
    if wavelength_is_vacuum
        return Float64(λ)
    end
    n_emb = real(sqrt(ComplexF64(ε_emb) * ComplexF64(μ_emb)))
    return Float64(λ) * n_emb
end

function _resolve_scatterer_permittivity(scatterer_permittivity, shape, ε_emb, nfreq::Int)
    if scatterer_permittivity !== nothing
        if scatterer_permittivity isa AbstractVector
            length(scatterer_permittivity) == nfreq ||
                throw(ArgumentError("scatterer_permittivity length $(length(scatterer_permittivity)) != $nfreq"))
            return ComplexF64.(scatterer_permittivity)
        end
        return ComplexF64(scatterer_permittivity)
    end
    if shape isa AbstractShape && hasproperty(shape, :m)
        m2 = ComplexF64(getproperty(shape, :m))^2
        if ε_emb isa AbstractVector
            return m2 .* ComplexF64.(ε_emb)
        end
        return m2 * ComplexF64(ε_emb)
    end
    return nothing
end

function _normalize_euler_angles(euler_angles)
    euler_angles === nothing && return nothing
    if euler_angles isa Rotation{3}
        zyz = RotZYZ(euler_angles)
        return Float64[zyz.theta1, zyz.theta2, zyz.theta3]
    end
    vals = Float64.(collect(euler_angles))
    length(vals) == 3 ||
        throw(ArgumentError("`euler_angles` must have length 3 (Z-Y-Z), got $(length(vals))."))
    return vals
end

function _write_tmat_file(path::AbstractString,
        𝐓_list::AbstractVector{<:AbstractTransitionMatrix},
        λ_list::AbstractVector{<:Real},
        is_sweep::Bool;
        shape = nothing,
        euler_angles = nothing,
        solver = nothing,
        embedding_permittivity = 1.0 + 0.0im,
        embedding_permeability = 1.0 + 0.0im,
        scatterer_permittivity = nothing,
        scatterer_permeability = 1.0 + 0.0im,
        wavelength_is_vacuum::Bool = false,
        length_unit::AbstractString = "nm",
        name::AbstractString = "",
        description::AbstractString = "",
        keywords::AbstractString = "",
        embedding_name::AbstractString = "",
        material_name::AbstractString = "",
        computation_keywords::AbstractString = "semi-analytical",
        computation_parameters = (;),
        include_analytical_zeros::Bool = true)
    length_unit in _TMAT_LENGTH_UNITS ||
        throw(ArgumentError("Unsupported length_unit \"$length_unit\"; expected an SI length unit such as \"nm\", \"um\", \"mm\", or \"m\"."))
    isempty(𝐓_list) && throw(ArgumentError("Cannot export an empty list of transition matrices."))
    length(𝐓_list) == length(λ_list) ||
        throw(ArgumentError("Number of transition matrices ($(length(𝐓_list))) must match number of wavelengths ($(length(λ_list)))."))

    N = order(first(𝐓_list))
    all(𝐓 -> order(𝐓) == N, 𝐓_list) ||
        throw(ArgumentError("All transition matrices in a sweep must share the same truncation order N."))

    nfreq = length(𝐓_list)
    ls, ms, pols = _standard_modes(N)
    b = length(ls)

    # Validate vector-valued constitutive parameters before opening/truncating destination
    for (pname, pval) in (("embedding_permittivity", embedding_permittivity),
        ("embedding_permeability", embedding_permeability),
        ("scatterer_permeability", scatterer_permeability))
        if pval isa AbstractVector
            length(pval) == nfreq ||
                throw(ArgumentError("$pname length $(length(pval)) != $nfreq"))
        end
    end

    # Convert host wavelengths to vacuum wavelengths
    λ0s = Vector{Float64}(undef, nfreq)
    for k in 1:nfreq
        εk = embedding_permittivity isa AbstractVector ? embedding_permittivity[k] : embedding_permittivity
        μk = embedding_permeability isa AbstractVector ? embedding_permeability[k] : embedding_permeability
        λ0s[k] = _to_vacuum_wavelength(λ_list[k], εk, μk, wavelength_is_vacuum)
    end

    ε_scat = _resolve_scatterer_permittivity(scatterer_permittivity, shape, embedding_permittivity, nfreq)
    kw_str = isempty(keywords) ?
             _default_keywords(𝐓_list, shape, ε_scat, scatterer_permeability,
                 embedding_permittivity, embedding_permeability) : String(keywords)

    # Ensure "semi-analytical" keyword is present on /computation for mesh-free solvers
    comp_kw = String(computation_keywords)
    if !occursin("semi-analytical", comp_kw)
        comp_kw = isempty(comp_kw) ? "semi-analytical" : "semi-analytical, " * comp_kw
    end

    euler_vec = _normalize_euler_angles(euler_angles)
    all_axi = all(𝐓 -> 𝐓 isa Union{MieTransitionMatrix, AxisymmetricTransitionMatrix}, 𝐓_list)
    unoriented_rotated_axi = (shape isa AbstractAxisymmetricShape) && !all_axi &&
                             euler_vec === nothing
    geom_spec = unoriented_rotated_axi ? _shape_geometry_spec(nothing) :
                _shape_geometry_spec(shape)
    comp_spec = _solver_computation_spec(solver, first(𝐓_list))

    h5open(path, "w") do f
        # Root attributes
        _write_vlen_utf8_attr!(f, "storage_format_version", _TMAT_FORMAT_VERSION)
        _write_attr_if_nonempty!(f, "name", name)
        _write_attr_if_nonempty!(f, "description", description)
        _write_attr_if_nonempty!(f, "keywords", kw_str)

        # /tmatrix: HDF5 C-order expects (b_s, b_i) or (a, b_s, b_i), which is
        # Julia column-major (b_i, b_s) or (b_i, b_s, a).
        if is_sweep
            T3 = Array{ComplexF64, 3}(undef, b, b, nfreq)
            for k in 1:nfreq
                M = _to_standard_matrix(𝐓_list[k])
                T3[:, :, k] .= transpose(M)
            end
            f["tmatrix"] = T3
            f["vacuum_wavelength"] = λ0s
        else
            M = _to_standard_matrix(first(𝐓_list))
            f["tmatrix"] = Matrix{ComplexF64}(transpose(M))
            f["vacuum_wavelength"] = λ0s[1]
        end
        _write_vlen_utf8_attr!(f["vacuum_wavelength"], "unit", length_unit)

        # /modes
        g_modes = create_group(f, "modes")
        g_modes["l"] = ls
        g_modes["m"] = ms
        _write_ascii_string_array!(g_modes, "polarization", pols)

        # /embedding
        g_emb = create_group(f, "embedding")
        _write_attr_if_nonempty!(g_emb, "name", embedding_name)
        g_emb["relative_permittivity"] = embedding_permittivity isa AbstractVector ?
                                         ComplexF64.(embedding_permittivity) :
                                         ComplexF64(embedding_permittivity)
        g_emb["relative_permeability"] = embedding_permeability isa AbstractVector ?
                                         ComplexF64.(embedding_permeability) :
                                         ComplexF64(embedding_permeability)

        # /scatterer
        g_scat = create_group(f, "scatterer")
        g_mat = create_group(g_scat, "material")
        _write_attr_if_nonempty!(g_mat, "name", material_name)
        if ε_scat !== nothing
            g_mat["relative_permittivity"] = ε_scat
            g_mat["relative_permeability"] = scatterer_permeability isa AbstractVector ?
                                             ComplexF64.(scatterer_permeability) :
                                             ComplexF64(scatterer_permeability)
        end

        g_geom = create_group(g_scat, "geometry")
        _write_attr_if_nonempty!(g_geom, "name", geom_spec.name)
        if geom_spec.shape_attr !== nothing
            _write_vlen_utf8_attr!(g_geom, "shape", geom_spec.shape_attr)
            _write_vlen_utf8_attr!(g_geom, "unit", length_unit)
        elseif !isempty(geom_spec.params)
            _write_vlen_utf8_attr!(g_geom, "unit", length_unit)
        end
        for (k, v) in geom_spec.params
            g_geom[k] = v
        end
        if euler_vec !== nothing
            g_geom["euler_angles"] = euler_vec
        end

        # /computation
        g_comp = create_group(f, "computation")
        _write_vlen_utf8_attr!(g_comp, "software",
            "TransitionMatrices.jl=v$(_tm_pkg_version()), HDF5.jl=v$(_hdf5_pkg_version()), tmatrix_data_format=v1.0.0")
        _write_vlen_utf8_attr!(g_comp, "method", comp_spec.method)
        _write_vlen_utf8_attr!(g_comp, "keywords", comp_kw)

        g_params = create_group(g_comp, "method_parameters")
        for (k, v) in comp_spec.params
            g_params[k] = v
        end
        for (k, v) in pairs(computation_parameters)
            g_params[String(k)] = v
        end

        if include_analytical_zeros
            mirror_xy = shape isa AbstractShape ? has_symmetric_plane(shape) : false
            masks = [_analytical_zeros_mask(𝐓_k; mirror_xy) for 𝐓_k in 𝐓_list]
            if all(!isnothing, masks)
                # Same C-order transpose and dimensionality as /tmatrix
                if is_sweep
                    az3 = Array{Bool, 3}(undef, b, b, nfreq)
                    for k in 1:nfreq
                        az3[:, :, k] .= transpose(masks[k])
                    end
                    g_comp["analytical_zeros"] = az3
                else
                    g_comp["analytical_zeros"] = Matrix{Bool}(transpose(first(masks)))
                end
            end
        end
    end
    return path
end

function TransitionMatrices._hdf5_export_tmatrix(path::AbstractString,
        𝐓::AbstractTransitionMatrix, λ::Real; kwargs...)
    return _write_tmat_file(path, [𝐓], [λ], false; kwargs...)
end

function TransitionMatrices._hdf5_export_tmatrix(path::AbstractString,
        𝐓s::AbstractVector{<:AbstractTransitionMatrix},
        λs::AbstractVector{<:Real}; kwargs...)
    return _write_tmat_file(path, 𝐓s, λs, true; kwargs...)
end

function _read_attrs_dict(obj)
    attrs = Dict{String, Any}()
    for k in keys(HDF5.attributes(obj))
        attrs[String(k)] = read(HDF5.attributes(obj)[k])
    end
    return attrs
end

function _read_group_dict(g)
    d = Dict{String, Any}()
    attrs = _read_attrs_dict(g)
    isempty(attrs) || (d["@attrs"] = attrs)
    for k in keys(g)
        obj = g[k]
        if obj isa HDF5.Group
            d[String(k)] = _read_group_dict(obj)
        else
            d[String(k)] = read(obj)
        end
    end
    return d
end

const _SPECTRAL_KEYS = ("vacuum_wavelength", "vacuum_wavenumber",
    "angular_vacuum_wavenumber", "frequency", "angular_frequency")

function TransitionMatrices._hdf5_load_tmatrix(path::AbstractString)
    return h5open(path, "r") do f
        root_attrs = _read_attrs_dict(f)
        haskey(f, "tmatrix") || throw(ArgumentError("Missing required dataset `/tmatrix` in $path"))
        haskey(f, "modes") || throw(ArgumentError("Missing required group `/modes` in $path"))

        g_modes = f["modes"]
        split_modes = haskey(g_modes, "l_scattered") && haskey(g_modes, "l_incident")
        if split_modes
            ls_s = read(g_modes["l_scattered"])
            ms_s = read(g_modes["m_scattered"])
            pols_s = read(g_modes["polarization_scattered"])
            ls_i = read(g_modes["l_incident"])
            ms_i = read(g_modes["m_incident"])
            pols_i = read(g_modes["polarization_incident"])
            modes_meta = (; l_scattered = ls_s, m_scattered = ms_s,
                polarization_scattered = pols_s, l_incident = ls_i, m_incident = ms_i,
                polarization_incident = pols_i)
        else
            ls_s = read(g_modes["l"])
            ms_s = read(g_modes["m"])
            pols_s = read(g_modes["polarization"])
            ls_i, ms_i, pols_i = ls_s, ms_s, pols_s
            modes_meta = (; l = ls_s, m = ms_s, polarization = pols_s)
        end

        raw_T = read(f["tmatrix"])
        𝐓 = if ndims(raw_T) == 2
            # Undo HDF5 C-order transpose: raw_T is (b_i, b_s), M = transpose(raw_T) is (b_s, b_i)
            _from_standard_matrix(transpose(raw_T), ls_s, ms_s, pols_s, ls_i, ms_i, pols_i)
        elseif ndims(raw_T) == 3
            nfreq = size(raw_T, 3)
            [_from_standard_matrix(transpose(@view(raw_T[:, :, k])),
                ls_s, ms_s, pols_s, ls_i, ms_i, pols_i) for k in 1:nfreq]
        else
            throw(ArgumentError("Expected 2D or 3D `/tmatrix` dataset, got $(ndims(raw_T))D."))
        end

        spectral_key = nothing
        spectral_val = nothing
        spectral_unit = nothing
        for key in _SPECTRAL_KEYS
            if haskey(f, key)
                spectral_key = key
                spectral_val = read(f[key])
                if haskey(HDF5.attributes(f[key]), "unit")
                    spectral_unit = read(HDF5.attributes(f[key])["unit"])
                end
                break
            end
        end

        metadata = (;
            storage_format_version = get(root_attrs, "storage_format_version", nothing),
            name = get(root_attrs, "name", ""),
            description = get(root_attrs, "description", ""),
            keywords = get(root_attrs, "keywords", ""),
            modes = modes_meta,
            spectral_quantity = spectral_key,
            spectral_value = spectral_val,
            spectral_unit = spectral_unit,
            embedding = haskey(f, "embedding") ? _read_group_dict(f["embedding"]) : Dict{String, Any}(),
            scatterer = haskey(f, "scatterer") ? _read_group_dict(f["scatterer"]) : Dict{String, Any}(),
            computation = haskey(f, "computation") ? _read_group_dict(f["computation"]) : Dict{String, Any}()
        )

        return 𝐓, metadata
    end
end

end # module TransitionMatricesHDF5Ext
