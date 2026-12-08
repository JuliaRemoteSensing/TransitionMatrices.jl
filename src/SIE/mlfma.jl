# ── CPU Octree Multilevel Fast Multipole Algorithm (MLFMA) for Müller SIE ────
#
# Diagonal plane-wave MLFMA for lossless (real-index) normalized Müller SIE
# with uniform octree partitioning, FFT + Legendre spherical-harmonic
# resampling, Rokhlin diagonal translators, and exact regional near evaluation.
#
# Adapted from Guanglang Xu (2026), "Adaptive surface-integral T-matrix programs
# for irregular and internally inhomogeneous dielectric particles",
# Zenodo, doi:10.5281/zenodo.24000896 (MIT License, Copyright (c) 2026 Guanglang Xu).

# ── Uniform octree partitioning sources & targets ────────────────────────────

struct _MLFMALevelTree
    coords::Vector{NTuple{3, Int}}
    lookup::Dict{NTuple{3, Int}, Int}
    side::Float64
    centers::Vector{SVector{3, Float64}}
    source_groups::Vector{Vector{Int}}
    target_groups::Vector{Vector{Int}}
    translations::Vector{Tuple{NTuple{3, Int}, Vector{Int}, Vector{Int}}}
end

struct _MLFMATree
    sources::Vector{SVector{3, Float64}}
    targets::Vector{SVector{3, Float64}}
    depth::Int
    origin::SVector{3, Float64}
    side::Float64
    levels::Dict{Int, _MLFMALevelTree}
    near::Vector{Tuple{Vector{Int}, Vector{Int}}}
end

function _mlfma_build_tree(sources::Vector{SVector{3, Float64}},
        targets::Vector{SVector{3, Float64}}, depth::Int)
    (2 ≤ depth ≤ 8) || throw(ArgumentError("mlfma_depth must be between 2 and 8"))
    (!isempty(sources) && !isempty(targets)) ||
        throw(ArgumentError("Nonempty source and target sets required for MLFMA"))

    lo = SVector(Inf, Inf, Inf)
    hi = SVector(-Inf, -Inf, -Inf)
    for pts in (sources, targets)
        for p in pts
            lo = min.(lo, p)
            hi = max.(hi, p)
        end
    end
    center = 0.5 * (lo + hi)
    side = maximum(hi - lo) * (1.0 + 1e-12)
    side > 0.0 || throw(ArgumentError("Nondegenerate bounding box required for MLFMA"))
    origin = center - SVector(0.5 * side, 0.5 * side, 0.5 * side)

    levels = Dict{Int, _MLFMALevelTree}()
    for level in 2:depth
        nboxes = 1 << level
        lside = side / nboxes
        inv_lside = inv(lside)

        src_coords = Vector{NTuple{3, Int}}(undef, length(sources))
        tgt_coords = Vector{NTuple{3, Int}}(undef, length(targets))
        coord_set = Set{NTuple{3, Int}}()
        for (i, p) in enumerate(sources)
            c = (clamp(floor(Int, (p[1] - origin[1]) * inv_lside), 0, nboxes - 1),
                 clamp(floor(Int, (p[2] - origin[2]) * inv_lside), 0, nboxes - 1),
                 clamp(floor(Int, (p[3] - origin[3]) * inv_lside), 0, nboxes - 1))
            src_coords[i] = c
            push!(coord_set, c)
        end
        for (i, p) in enumerate(targets)
            c = (clamp(floor(Int, (p[1] - origin[1]) * inv_lside), 0, nboxes - 1),
                 clamp(floor(Int, (p[2] - origin[2]) * inv_lside), 0, nboxes - 1),
                 clamp(floor(Int, (p[3] - origin[3]) * inv_lside), 0, nboxes - 1))
            tgt_coords[i] = c
            push!(coord_set, c)
        end
        coords = sort!(collect(coord_set))
        lookup = Dict{NTuple{3, Int}, Int}(c => i for (i, c) in enumerate(coords))
        nb = length(coords)
        centers = [origin + SVector((c[1] + 0.5) * lside, (c[2] + 0.5) * lside,
            (c[3] + 0.5) * lside) for c in coords]

        src_groups = [Int[] for _ in 1:nb]
        for (i, c) in enumerate(src_coords)
            push!(src_groups[lookup[c]], i)
        end
        tgt_groups = [Int[] for _ in 1:nb]
        for (i, c) in enumerate(tgt_coords)
            push!(tgt_groups[lookup[c]], i)
        end

        translations = Tuple{NTuple{3, Int}, Vector{Int}, Vector{Int}}[]
        for dz in -3:3, dy in -3:3, dx in -3:3
            max(abs(dx), abs(dy), abs(dz)) ≤ 1 && continue
            s_ids = Int[]
            t_ids = Int[]
            for (tid, tc) in enumerate(coords)
                sc = (tc[1] - dx, tc[2] - dy, tc[3] - dz)
                sid = get(lookup, sc, 0)
                if sid != 0
                    if max(abs(fld(sc[1], 2) - fld(tc[1], 2)),
                           abs(fld(sc[2], 2) - fld(tc[2], 2)),
                           abs(fld(sc[3], 2) - fld(tc[3], 2))) ≤ 1
                        push!(s_ids, sid)
                        push!(t_ids, tid)
                    end
                end
            end
            !isempty(s_ids) && push!(translations, ((dx, dy, dz), s_ids, t_ids))
        end
        levels[level] = _MLFMALevelTree(coords, lookup, lside, centers,
            src_groups, tgt_groups, translations)
    end

    leaf = levels[depth]
    near = Tuple{Vector{Int}, Vector{Int}}[]
    for (tbox, tc) in enumerate(leaf.coords)
        tids = leaf.target_groups[tbox]
        isempty(tids) && continue
        sids = Int[]
        for dz in -1:1, dy in -1:1, dx in -1:1
            sbox = get(leaf.lookup, (tc[1] + dx, tc[2] + dy, tc[3] + dz), 0)
            sbox != 0 && append!(sids, leaf.source_groups[sbox])
        end
        push!(near, (tids, sids))
    end

    return _MLFMATree(sources, targets, depth, origin, side, levels, near)
end

# ── Angular rule, Legendre/FFT spherical resampling & Rokhlin translators ────

function _mlfma_angular_rule(polar::Int, azimuth::Int)
    μ, w_μ = gausslegendre(Float64, polar)
    n_dir = polar * azimuth
    dirs = Vector{SVector{3, Float64}}(undef, n_dir)
    weights = Vector{Float64}(undef, n_dir)
    dφ = 2π / azimuth
    idx = 0
    for ip in 1:polar
        z = μ[ip]
        s = sqrt(max(0.0, 1.0 - z * z))
        wp = w_μ[ip] * dφ
        for ia in 0:(azimuth - 1)
            idx += 1
            sφ, cφ = sincos(ia * dφ)
            dirs[idx] = SVector(s * cφ, s * sφ, z)
            weights[idx] = wp
        end
    end
    return dirs, weights
end

# Orthonormal spherical-harmonic polar projection matrices mapping child polar
# grid -> parent polar grid for each azimuthal mode m ∈ -(child_polar-1):(child_polar-1).
function _mlfma_spherical_matrices(child_polar::Int, parent_polar::Int)
    c_μ, c_w = gausslegendre(Float64, child_polar)
    p_μ, _ = gausslegendre(Float64, parent_polar)
    μ = vcat(c_μ, p_μ)
    n_tot = length(μ)
    sine = sqrt.(max.(0.0, 1.0 .- μ .* μ))
    diag = fill(inv(sqrt(4π)), n_tot)

    pos_mats = Vector{Matrix{Float64}}(undef, child_polar)
    for m in 0:(child_polar - 1)
        if m > 0
            fac = -sqrt((2m + 1) / (2m))
            @. diag *= fac * sine
        end
        rows = child_polar - m
        vals = Matrix{Float64}(undef, rows, n_tot)
        vals[1, :] .= diag
        if rows ≥ 2
            f1 = sqrt(2m + 3)
            @inbounds for j in 1:n_tot
                vals[2, j] = f1 * μ[j] * diag[j]
            end
        end
        for ℓ in (m + 2):(child_polar - 1)
            denom = ℓ * ℓ - m * m
            f1 = sqrt((4 * ℓ * ℓ - 1) / denom)
            f2 = sqrt((2ℓ + 1) * ((ℓ - 1)^2 - m * m) / ((2ℓ - 3) * denom))
            r = ℓ - m + 1
            @inbounds for j in 1:n_tot
                vals[r, j] = f1 * μ[j] * vals[r - 1, j] - f2 * vals[r - 2, j]
            end
        end
        child_v = view(vals, :, 1:child_polar)
        parent_v = view(vals, :, (child_polar + 1):n_tot)
        M = (2π) .* (transpose(parent_v) * child_v)
        @inbounds for j in 1:child_polar
            wj = c_w[j]
            for i in 1:parent_polar
                M[i, j] *= wj
            end
        end
        pos_mats[m + 1] = M
    end

    modes = collect((-(child_polar - 1)):(child_polar - 1))
    mats = [ComplexF64.(pos_mats[abs(m) + 1]) for m in modes]
    return modes, mats
end

# Spherical Hankel h_n^{(1)}(x) = (ψ_n(x) + i χ_n(x)) / x for n = 0..order.
function _mlfma_spherical_hankel(order::Int, x::Float64)
    h = Vector{ComplexF64}(undef, order + 1)
    sx, cx = sincos(x)
    h[1] = ComplexF64(sx, -cx) / x
    order == 0 && return h
    nₑₓₜᵣₐ = estimate_riccatibesselj_extra_terms(order, x)
    ψ = zeros(Float64, order)
    ψ′ = zeros(Float64, order)
    z = zeros(Float64, order + nₑₓₜᵣₐ)
    riccatibesselj!(ψ, ψ′, z, order, nₑₓₜᵣₐ, x)
    χ = zeros(Float64, order)
    χ′ = zeros(Float64, order)
    riccatibessely!(χ, χ′, order, x)
    inv_x = inv(x)
    @inbounds for n in 1:order
        h[n + 1] = ComplexF64(ψ[n], χ[n]) * inv_x
    end
    return h
end

function _mlfma_transfer_row(offset::SVector{3, Float64}, wave::Float64,
        dirs::Vector{SVector{3, Float64}}, weights::Vector{Float64}, order::Int)
    R = _sie_norm3(offset)
    u = offset / R
    h = _mlfma_spherical_hankel(order, wave * R)
    pref = (im * wave) / (16.0 * π * π)
    coeffs = Vector{ComplexF64}(undef, order + 1)
    @inbounds for n in 0:order
        coeffs[n + 1] = pref * (2n + 1) * (im^n) * h[n + 1]
    end
    n_dir = length(dirs)
    row = Vector{ComplexF64}(undef, n_dir)
    @inbounds for q in 1:n_dir
        x = _sie_dot3(dirs[q], u)
        p0 = 1.0
        acc = coeffs[1]
        if order ≥ 1
            p1 = x
            acc += coeffs[2] * p1
            for n in 2:order
                pn = ((2n - 1) * x * p1 - (n - 1) * p0) / n
                acc += coeffs[n + 1] * pn
                p0, p1 = p1, pn
            end
        end
        row[q] = weights[q] * acc
    end
    return row
end

struct _MLFMALevelPlan
    order::Int
    polar::Int
    azimuth::Int
    dirs::Vector{SVector{3, Float64}}
    weights::Vector{Float64}
    transfers::Vector{Vector{ComplexF64}}
    groups::Vector{Tuple{Vector{Int}, Vector{Int}}}
end

struct _MLFMAShiftRel
    child_ids::Vector{Int}
    parent_ids::Vector{Int}
    phase::Vector{ComplexF64}
end

struct _MLFMASpectrumPlan
    tree::_MLFMATree
    wave::Float64
    levels::Dict{Int, _MLFMALevelPlan}
    interp_modes::Dict{Int, Vector{Int}}
    interp_mats::Dict{Int, Vector{Matrix{ComplexF64}}}
    shifts::Dict{Int, Vector{_MLFMAShiftRel}}
    src_phases::Vector{Matrix{ComplexF64}}   # Q_leaf × n_src_box
    tgt_phases::Vector{Matrix{ComplexF64}}   # n_tgt_box × Q_leaf
end

function _mlfma_build_spectrum_plan(tree::_MLFMATree, wave::Float64; digits::Int = 6)
    (isfinite(wave) && wave > 0.0) || throw(ArgumentError("MLFMA requires positive real wavenumber"))
    (3 ≤ digits ≤ 10) || throw(ArgumentError("mlfma_digits must be between 3 and 10"))

    levels = Dict{Int, _MLFMALevelPlan}()
    interp_modes = Dict{Int, Vector{Int}}()
    interp_mats = Dict{Int, Vector{Matrix{ComplexF64}}}()
    shifts = Dict{Int, Vector{_MLFMAShiftRel}}()

    for level in 2:tree.depth
        ldata = tree.levels[level]
        diam = wave * sqrt(3.0) * ldata.side
        ord = ceil(Int, diam + 2.0 * (Float64(digits)^(2 / 3)) * cbrt(diam))
        polar = ord + 6
        azimuth = 2 * polar
        dirs, weights = _mlfma_angular_rule(polar, azimuth)

        transfers = Vector{Vector{ComplexF64}}(undef, length(ldata.translations))
        groups = Vector{Tuple{Vector{Int}, Vector{Int}}}(undef, length(ldata.translations))
        for (idx, (off_i, s_ids, t_ids)) in enumerate(ldata.translations)
            off_v = SVector(off_i[1] * ldata.side, off_i[2] * ldata.side, off_i[3] * ldata.side)
            transfers[idx] = _mlfma_transfer_row(off_v, wave, dirs, weights, ord)
            groups[idx] = (s_ids, t_ids)
        end
        levels[level] = _MLFMALevelPlan(ord, polar, azimuth, dirs, weights, transfers, groups)

        if level > 2
            pdata = tree.levels[level - 1]
            pgrid = levels[level - 1]
            modes, mats = _mlfma_spherical_matrices(polar, pgrid.polar)
            interp_modes[level] = modes
            interp_mats[level] = mats

            rels = _MLFMAShiftRel[]
            for oz in 0:1, oy in 0:1, ox in 0:1
                c_ids = Int[]
                p_ids = Int[]
                for (cid, cc) in enumerate(ldata.coords)
                    if (cc[1] & 1) == ox && (cc[2] & 1) == oy && (cc[3] & 1) == oz
                        push!(c_ids, cid)
                        push!(p_ids, pdata.lookup[(fld(cc[1], 2), fld(cc[2], 2), fld(cc[3], 2))])
                    end
                end
                isempty(c_ids) && continue
                disp = SVector((ox - 0.5) * ldata.side, (oy - 0.5) * ldata.side,
                    (oz - 0.5) * ldata.side)
                phase = [cis(-wave * _sie_dot3(d, disp)) for d in pgrid.dirs]
                push!(rels, _MLFMAShiftRel(c_ids, p_ids, phase))
            end
            shifts[level] = rels
        end
    end

    leaf = tree.levels[tree.depth]
    lgrid = levels[tree.depth]
    nb = length(leaf.coords)
    n_dir = length(lgrid.dirs)
    src_phases = Vector{Matrix{ComplexF64}}(undef, nb)
    tgt_phases = Vector{Matrix{ComplexF64}}(undef, nb)
    for b in 1:nb
        c = leaf.centers[b]
        sids = leaf.source_groups[b]
        sp = Matrix{ComplexF64}(undef, n_dir, length(sids))
        @inbounds for (j, si) in enumerate(sids)
            dx = tree.sources[si] - c
            for q in 1:n_dir
                sp[q, j] = cis(-wave * _sie_dot3(lgrid.dirs[q], dx))
            end
        end
        src_phases[b] = sp

        tids = leaf.target_groups[b]
        tp = Matrix{ComplexF64}(undef, length(tids), n_dir)
        @inbounds for q in 1:n_dir
            dq = lgrid.dirs[q]
            for (i, ti) in enumerate(tids)
                tp[i, q] = cis(wave * _sie_dot3(tree.targets[ti] - c, dq))
            end
        end
        tgt_phases[b] = tp
    end

    return _MLFMASpectrumPlan(tree, wave, levels, interp_modes, interp_mats, shifts,
        src_phases, tgt_phases)
end

# Spherical-harmonic resampling of spectra `vals::Array{ComplexF64, 3}` with
# shape `(Q_src, channels, n_boxes)` between `level` and `level - 1`.
function _mlfma_resample(plan::_MLFMASpectrumPlan, vals::Array{ComplexF64, 3},
        level::Int; transpose_op::Bool = false)
    src = transpose_op ? plan.levels[level - 1] : plan.levels[level]
    dst = transpose_op ? plan.levels[level] : plan.levels[level - 1]
    modes = plan.interp_modes[level]
    mats = plan.interp_mats[level]

    ps, as = src.polar, src.azimuth
    pd, ad = dst.polar, dst.azimuth
    channels = size(vals, 2)
    nboxes = size(vals, 3)

    # vals has Q_src = ps * as with azimuth fastest (`ia` inner, `ip` outer)
    arr = reshape(vals, as, ps, channels, nboxes)
    F_in = FFTW.fft(arr, 1)

    F_out = zeros(ComplexF64, ad, pd, channels, nboxes)
    ncb = channels * nboxes
    @inbounds for (mi, m) in enumerate(modes)
        s_bin = mod(m, as) + 1
        d_bin = mod(m, ad) + 1
        M = transpose_op ? transpose(mats[mi]) : mats[mi]
        # slice: (ps, ncb) -> M * slice: (pd, ncb)
        src_slice = reshape(view(F_in, s_bin, :, :, :), ps, ncb)
        dst_slice = M * src_slice
        F_out[d_bin, :, :, :] .= reshape(dst_slice, pd, channels, nboxes)
    end

    out = FFTW.ifft(F_out, 1)
    if !transpose_op
        out .*= (ad / as)
    end
    return reshape(out, pd * ad, channels, nboxes)
end

# Run one full upward -> translation -> downward MLFMA far-field sweep on
# weighted Cartesian source densities `J::Matrix{SVector{3, ComplexF64}}` (`n_src × ncol`)
# and return `(curl_out, trans_out)` (`n_tgt × ncol` each of `SVector{3, ComplexF64}`).
function _mlfma_apply_far(plan::_MLFMASpectrumPlan,
        J::Matrix{SVector{3, ComplexF64}}, vacuum_k::Float64)
    tree = plan.tree
    depth = tree.depth
    wave = plan.wave
    n_src, ncol = size(J)
    n_tgt = length(tree.targets)
    channels = 3 * ncol

    # Flatten source densities into (n_src, 3 * ncol)
    flat = Matrix{ComplexF64}(undef, n_src, channels)
    @inbounds for c in 1:ncol
        c0 = 3 * (c - 1)
        for i in 1:n_src
            v = J[i, c]
            flat[i, c0 + 1] = v[1]
            flat[i, c0 + 2] = v[2]
            flat[i, c0 + 3] = v[3]
        end
    end

    # 1. Leaf aggregation
    leaf = tree.levels[depth]
    lgrid = plan.levels[depth]
    n_boxes_leaf = length(leaf.coords)
    q_leaf = length(lgrid.dirs)
    spectra = Dict{Int, Array{ComplexF64, 3}}()
    incoming = Dict{Int, Array{ComplexF64, 3}}()
    spec_leaf = zeros(ComplexF64, q_leaf, channels, n_boxes_leaf)
    Threads.@threads for b in 1:n_boxes_leaf
        sids = leaf.source_groups[b]
        isempty(sids) && continue
        spec_leaf[:, :, b] .= plan.src_phases[b] * flat[sids, :]
    end
    spectra[depth] = spec_leaf

    # 2. Upward pass + diagonal translation at each level
    for level in depth:-1:2
        grid = plan.levels[level]
        cur_spec = spectra[level]
        n_q = size(cur_spec, 1)
        n_b = size(cur_spec, 3)

        if level > 2
            pgrid = plan.levels[level - 1]
            n_pb = length(tree.levels[level - 1].coords)
            p_spec = zeros(ComplexF64, length(pgrid.dirs), channels, n_pb)
            for rel in plan.shifts[level]
                child_vals = cur_spec[:, :, rel.child_ids]
                up = _mlfma_resample(plan, child_vals, level; transpose_op = false)
                ph = rel.phase
                @inbounds for (k_idx, pid) in enumerate(rel.parent_ids)
                    for ch in 1:channels, q in eachindex(ph)
                        p_spec[q, ch, pid] += up[q, ch, k_idx] * ph[q]
                    end
                end
            end
            spectra[level - 1] = p_spec
        end

        inc_lvl = zeros(ComplexF64, n_q, channels, n_b)
        for (tr, (s_ids, t_ids)) in zip(grid.transfers, grid.groups)
            @inbounds for (sid, tid) in zip(s_ids, t_ids)
                for ch in 1:channels, q in 1:n_q
                    inc_lvl[q, ch, tid] += cur_spec[q, ch, sid] * tr[q]
                end
            end
        end
        incoming[level] = inc_lvl
        delete!(spectra, level)
    end

    # 3. Downward pass (anterpolation)
    for level in 3:depth
        p_inc = incoming[level - 1]
        c_inc = incoming[level]
        for rel in plan.shifts[level]
            ph = rel.phase
            shifted = Array{ComplexF64, 3}(undef, size(p_inc, 1), channels, length(rel.parent_ids))
            @inbounds for (k_idx, pid) in enumerate(rel.parent_ids)
                for ch in 1:channels, q in eachindex(ph)
                    shifted[q, ch, k_idx] = p_inc[q, ch, pid] * conj(ph[q])
                end
            end
            down = _mlfma_resample(plan, shifted, level; transpose_op = true)
            @inbounds for (k_idx, cid) in enumerate(rel.child_ids)
                c_inc[:, :, cid] .+= view(down, :, :, k_idx)
            end
        end
        delete!(incoming, level - 1)
    end

    # 4. Leaf disaggregation into compact Maxwell (curl, transverse) fields
    inc_leaf = incoming[depth]
    dirs = lgrid.dirs
    n2_ratio = (wave / vacuum_k)^2
    iw = im * wave

    curl_out = Matrix{SVector{3, ComplexF64}}(undef, n_tgt, ncol)
    trans_out = Matrix{SVector{3, ComplexF64}}(undef, n_tgt, ncol)

    Threads.@threads for b in 1:n_boxes_leaf
        tids = leaf.target_groups[b]
        isempty(tids) && continue
        loc = view(inc_leaf, :, :, b)
        # Pack (curl, trans) features: (q_leaf, 6 * ncol)
        feats = Matrix{ComplexF64}(undef, q_leaf, 6 * ncol)
        @inbounds for c in 1:ncol
            c0 = 3 * (c - 1)
            f0 = 6 * (c - 1)
            for q in 1:q_leaf
                dq = dirs[q]
                v = SVector(loc[q, c0 + 1], loc[q, c0 + 2], loc[q, c0 + 3])
                cv = iw * _sie_cross3(dq, v)
                tv = n2_ratio * (v - _sie_dot3(dq, v) * dq)
                feats[q, f0 + 1] = cv[1]; feats[q, f0 + 2] = cv[2]; feats[q, f0 + 3] = cv[3]
                feats[q, f0 + 4] = tv[1]; feats[q, f0 + 5] = tv[2]; feats[q, f0 + 6] = tv[3]
            end
        end
        evals = plan.tgt_phases[b] * feats
        @inbounds for c in 1:ncol
            f0 = 6 * (c - 1)
            for (i, ti) in enumerate(tids)
                curl_out[ti, c] = SVector(evals[i, f0 + 1], evals[i, f0 + 2], evals[i, f0 + 3])
                trans_out[ti, c] = SVector(evals[i, f0 + 4], evals[i, f0 + 5], evals[i, f0 + 6])
            end
        end
    end

    return curl_out, trans_out
end

# ── MLFMA-accelerated Single-Interface Normalized Müller Action ──────────────

struct _SIEMLFMAAction{S}
    mesh::_SIEMesh{S}
    pub::_SIEPublicRule
    k::Float64
    m_out::ComplexF64
    m_in::ComplexF64
    tree::_MLFMATree
    out_plan::_MLFMASpectrumPlan
    in_plan::_MLFMASpectrumPlan
    near_corrs::Vector{Vector{_SIENearCorrection}}
    precond::_SIEPatchJacobi
end

function _sie_build_mlfma(mesh::_SIEMesh, k::Float64,
        m_out::ComplexF64, m_in::ComplexF64;
        public_order::Int = 8, near_order::Int = 10, near_factor::Float64 = 1.6,
        mlfma_depth::Int = 3, mlfma_digits::Int = 6)
    (imag(m_out) == 0.0 && imag(m_in) == 0.0 && real(m_out) > 0.0 && real(m_in) > 0.0) ||
        throw(ArgumentError(
            "linear_solver = :mlfma currently requires strictly positive real (lossless) refractive indices; use :gmres or :lu for absorbing media"))
    (2 ≤ mlfma_depth ≤ 8) || throw(ArgumentError("mlfma_depth must be between 2 and 8"))
    (3 ≤ mlfma_digits ≤ 10) || throw(ArgumentError("mlfma_digits must be between 3 and 10"))

    base = _sie_build_matrix_free(mesh, k, m_out, m_in; public_order, near_order, near_factor)
    # Matched media yield the identity operator; skip octree & spectrum construction.
    m_out == m_in && return base

    tree = _mlfma_build_tree(base.pub.positions, mesh.positions, mlfma_depth)
    leaf_side = tree.side / (1 << mlfma_depth)
    min_elec = k * min(real(m_out), real(m_in)) * leaf_side
    # Diagonal plane-wave MLFMA suffers low-frequency breakdown (and tiny-argument
    # Hankel overflow) when leaf boxes are deeply subwavelength; fall back cleanly
    # to the exact direct matrix-free regional operator in that regime.
    if !isfinite(min_elec) || min_elec < 0.5
        @debug "MLFMA leaf electrical size $min_elec < 0.5; falling back to exact direct regional action"
        return base
    end

    out_plan = _mlfma_build_spectrum_plan(tree, k * real(m_out); digits = mlfma_digits)
    in_plan = _mlfma_build_spectrum_plan(tree, k * real(m_in); digits = mlfma_digits)
    for plan in (out_plan, in_plan)
        for grid in values(plan.levels)
            for row in grid.transfers
                all(isfinite, row) || return base
            end
        end
    end
    return _SIEMLFMAAction(mesh, base.pub, k, m_out, m_in, tree, out_plan, in_plan,
        base.near_corrs, base.precond)
end

function (op::_SIEMLFMAAction)(X::AbstractMatrix{ComplexF64})
    Y = Matrix{ComplexF64}(X)
    op.m_out == op.m_in && return Y

    mesh = op.mesh
    pub = op.pub
    n_nodes = length(mesh.positions)
    nrhs = size(X, 2)
    p2 = mesh.order^2
    w_patch = 4 * p2
    k = op.k
    m_out, m_in = op.m_out, op.m_in
    m_out2, m_in2 = m_out * m_out, m_in * m_in
    denom = m_out2 + m_in2
    c_e1 = 2.0 / denom
    c_e2 = (2.0im * k) / denom
    c_h1 = -im * k

    # 1. Interpolate weighted Cartesian densities Je, Jh at public quadrature points
    #    and project onto each source point's exact tangent plane (matching _sie_point_kernels)
    Je, Jh = _sie_interpolate_weighted_densities(mesh, pub, X)
    n_pub = length(pub.positions)
    J_both = Matrix{SVector{3, ComplexF64}}(undef, n_pub, 2 * nrhs)
    @inbounds for rhs in 1:nrhs
        rh = rhs + nrhs
        for sidx in 1:n_pub
            ns = pub.normals[sidx]
            je = Je[sidx, rhs]
            jh = Jh[sidx, rhs]
            J_both[sidx, rhs] = je - _sie_dot3(je, ns) * ns
            J_both[sidx, rh] = jh - _sie_dot3(jh, ns) * ns
        end
    end
    curl_out, trans_out = _mlfma_apply_far(op.out_plan, J_both, k)
    curl_in, trans_in = _mlfma_apply_far(op.in_plan, J_both, k)

    # 2. Combine MLFMA far-field curl/trans into normalized Müller tangential rows
    #    For right-handed (t1, t2, n_t): t1 · (n_t × v) = -t2 · v, t2 · (n_t × v) = +t1 · v
    Threads.@threads for ti in 1:n_nodes
        t1t = mesh.t1[ti]
        t2t = mesh.t2[ti]
        r1, r2, r3, r4 = 4 * ti - 3, 4 * ti - 2, 4 * ti - 1, 4 * ti
        @inbounds for rhs in 1:nrhs
            rh = rhs + nrhs
            v_ke = m_in2 * curl_in[ti, rhs] - m_out2 * curl_out[ti, rhs]
            v_kd = curl_in[ti, rh] - curl_out[ti, rh]
            v_qe = trans_in[ti, rhs] - trans_out[ti, rhs]
            v_qh = trans_in[ti, rh] - trans_out[ti, rh]

            v_e = c_e1 * v_ke + c_e2 * v_qh
            v_h = c_h1 * v_qe + v_kd

            Y[r1, rhs] += -_sie_dot3(t2t, v_e)
            Y[r2, rhs] += _sie_dot3(t1t, v_e)
            Y[r3, rhs] += -_sie_dot3(t2t, v_h)
            Y[r4, rhs] += _sie_dot3(t1t, v_h)
        end
    end

    # 3. Direct regional evaluation on octree leaf-near pairs
    Threads.@threads for gidx in eachindex(op.tree.near)
        tids, sids = op.tree.near[gidx]
        isempty(sids) && continue
        for ti in tids
            xt = mesh.positions[ti]
            nt = mesh.normals[ti]
            t1t = mesh.t1[ti]
            t2t = mesh.t2[ti]
            r1, r2, r3, r4 = 4 * ti - 3, 4 * ti - 2, 4 * ti - 1, 4 * ti
            acc1 = zeros(ComplexF64, nrhs); acc2 = zeros(ComplexF64, nrhs)
            acc3 = zeros(ComplexF64, nrhs); acc4 = zeros(ComplexF64, nrhs)
            @inbounds for sidx in sids
                xs = pub.positions[sidx]
                r = _sie_norm3(xt - xs)
                r ≤ 1e-14 * mesh.scale_radius && continue
                ns = pub.normals[sidx]
                gw, gd, qid, qrad = _sie_regional_radial_factors(r, k, m_out, m_in)
                k11, k12, k21, k22, q1, q2v = _sie_point_kernels(
                    xt, nt, t1t, t2t, xs, ns, gw, gd, qid, qrad, r)
                for rhs in 1:nrhs
                    je = Je[sidx, rhs]
                    jh = Jh[sidx, rhs]
                    acc1[rhs] += c_e1 * _sie_dot3(k11, je) + c_e2 * _sie_dot3(q1, jh)
                    acc2[rhs] += c_e1 * _sie_dot3(k12, je) + c_e2 * _sie_dot3(q2v, jh)
                    acc3[rhs] += c_h1 * _sie_dot3(q1, je) + _sie_dot3(k21, jh)
                    acc4[rhs] += c_h1 * _sie_dot3(q2v, je) + _sie_dot3(k22, jh)
                end
            end
            @inbounds for rhs in 1:nrhs
                Y[r1, rhs] += acc1[rhs]; Y[r2, rhs] += acc2[rhs]
                Y[r3, rhs] += acc3[rhs]; Y[r4, rhs] += acc4[rhs]
            end
        end
    end

    # 4. Sparse Duffy near/self-patch difference corrections
    Threads.@threads for ti in 1:n_nodes
        r1, r2, r3, r4 = 4 * ti - 3, 4 * ti - 2, 4 * ti - 1, 4 * ti
        @inbounds for corr in op.near_corrs[ti]
            c0 = (corr.patch_idx - 1) * w_patch
            blk = corr.block
            for rhs in 1:nrhs
                s1 = zero(ComplexF64); s2 = zero(ComplexF64)
                s3 = zero(ComplexF64); s4 = zero(ComplexF64)
                for j in 1:w_patch
                    xj = X[c0 + j, rhs]
                    s1 += blk[1, j] * xj; s2 += blk[2, j] * xj
                    s3 += blk[3, j] * xj; s4 += blk[4, j] * xj
                end
                Y[r1, rhs] += s1; Y[r2, rhs] += s2
                Y[r3, rhs] += s3; Y[r4, rhs] += s4
            end
        end
    end

    return Y
end
