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
    e1s = Vector{SVector{3, Float64}}(undef, n_dir)
    e2s = Vector{SVector{3, Float64}}(undef, n_dir)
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
            # Orthonormal right-handed transverse frame: e1 = θ̂, e2 = φ̂, dirs = r̂ (e1 × e2 = r̂)
            e1s[idx] = SVector(z * cφ, z * sφ, -s)
            e2s[idx] = SVector(-sφ, cφ, 0.0)
            weights[idx] = wp
        end
    end
    return dirs, e1s, e2s, weights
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
    e1s::Vector{SVector{3, Float64}}
    e2s::Vector{SVector{3, Float64}}
    weights::Vector{Float64}
    transfers::Vector{Vector{ComplexF64}}
    tgt_translations::Vector{Vector{Tuple{Int, Int}}}   # tid -> [(sid, tr_idx), ...]
    fft_plan::Any
    ifft_plan::Any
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
    interp_mats_t::Dict{Int, Vector{Matrix{ComplexF64}}}
    shifts::Dict{Int, Vector{_MLFMAShiftRel}}
    parent_of_child::Dict{Int, Vector{Tuple{Int, Int}}} # level -> cid -> (pid, rel_idx)
    children_of_parent::Dict{Int, Vector{Vector{Tuple{Int, Int}}}} # level -> pid -> [(cid, rel_idx)]
    src_phases::Vector{Matrix{ComplexF64}}   # Q_leaf × n_src_box
    tgt_phases::Vector{Matrix{ComplexF64}}   # n_tgt_box × Q_leaf
end

function _mlfma_build_spectrum_plan(tree::_MLFMATree, wave::Float64; digits::Int = 6)
    (isfinite(wave) && wave > 0.0) || throw(ArgumentError("MLFMA requires positive real wavenumber"))
    (3 ≤ digits ≤ 10) || throw(ArgumentError("mlfma_digits must be between 3 and 10"))

    levels = Dict{Int, _MLFMALevelPlan}()
    interp_modes = Dict{Int, Vector{Int}}()
    interp_mats = Dict{Int, Vector{Matrix{ComplexF64}}}()
    interp_mats_t = Dict{Int, Vector{Matrix{ComplexF64}}}()
    shifts = Dict{Int, Vector{_MLFMAShiftRel}}()
    parent_of_child = Dict{Int, Vector{Tuple{Int, Int}}}()
    children_of_parent = Dict{Int, Vector{Vector{Tuple{Int, Int}}}}()

    for level in 2:tree.depth
        ldata = tree.levels[level]
        diam = wave * sqrt(3.0) * ldata.side
        ord = ceil(Int, diam + 2.0 * (Float64(digits)^(2 / 3)) * cbrt(diam))
        polar = ord + 6
        azimuth = 2 * polar
        dirs, e1s, e2s, weights = _mlfma_angular_rule(polar, azimuth)

        nb_lvl = length(ldata.coords)
        transfers = Vector{Vector{ComplexF64}}(undef, length(ldata.translations))
        tgt_translations = [Tuple{Int, Int}[] for _ in 1:nb_lvl]
        for (idx, (off_i, s_ids, t_ids)) in enumerate(ldata.translations)
            off_v = SVector(off_i[1] * ldata.side, off_i[2] * ldata.side, off_i[3] * ldata.side)
            transfers[idx] = _mlfma_transfer_row(off_v, wave, dirs, weights, ord)
            for (sid, tid) in zip(s_ids, t_ids)
                push!(tgt_translations[tid], (sid, idx))
            end
        end
        dummy = Matrix{ComplexF64}(undef, azimuth, polar)
        fft_p = FFTW.plan_fft(dummy, 1; num_threads = 1)
        ifft_p = FFTW.plan_ifft(dummy, 1; num_threads = 1)
        levels[level] = _MLFMALevelPlan(ord, polar, azimuth, dirs, e1s, e2s, weights,
            transfers, tgt_translations, fft_p, ifft_p)

        if level > 2
            pdata = tree.levels[level - 1]
            pgrid = levels[level - 1]
            modes, mats = _mlfma_spherical_matrices(polar, pgrid.polar)
            interp_modes[level] = modes
            interp_mats[level] = mats
            interp_mats_t[level] = [Matrix{ComplexF64}(transpose(M)) for M in mats]

            rels = _MLFMAShiftRel[]
            poc = Vector{Tuple{Int, Int}}(undef, nb_lvl)
            cop = [Tuple{Int, Int}[] for _ in 1:length(pdata.coords)]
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
                ridx = length(rels)
                for (cid, pid) in zip(c_ids, p_ids)
                    poc[cid] = (pid, ridx)
                    push!(cop[pid], (cid, ridx))
                end
            end
            shifts[level] = rels
            parent_of_child[level] = poc
            children_of_parent[level] = cop
        end
    end

    leaf = tree.levels[tree.depth]
    lgrid = levels[tree.depth]
    nb = length(leaf.coords)
    n_dir = length(lgrid.dirs)
    src_phases = Vector{Matrix{ComplexF64}}(undef, nb)
    tgt_phases = Vector{Matrix{ComplexF64}}(undef, nb)
    Threads.@threads for b in 1:nb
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

    return _MLFMASpectrumPlan(tree, wave, levels, interp_modes, interp_mats, interp_mats_t,
        shifts, parent_of_child, children_of_parent, src_phases, tgt_phases)
end

# Thread-safe single-box spherical-harmonic resampling (transverse 2-component
# spectrum -> lift to 3D Cartesian -> FFT + Legendre projection + IFFT -> project
# back to destination transverse 2-component frame).
function _mlfma_resample_box!(dst_box::AbstractMatrix{ComplexF64},
        src_box::AbstractMatrix{ComplexF64},
        src::_MLFMALevelPlan, dst::_MLFMALevelPlan,
        modes::Vector{Int}, mats::Vector{Matrix{ComplexF64}},
        phase::Vector{ComplexF64}, ncol::Int;
        transpose_op::Bool,
        buf_in::Matrix{ComplexF64}, buf_fin::Matrix{ComplexF64},
        buf_fout::Matrix{ComplexF64}, buf_out::Matrix{ComplexF64},
        cart_out::Matrix{ComplexF64})
    ps, as = src.polar, src.azimuth
    pd, ad = dst.polar, dst.azimuth
    qs = ps * as
    qd = pd * ad
    scale = transpose_op ? 1.0 : (ad / as)
    se1, se2 = src.e1s, src.e2s
    de1, de2 = dst.e1s, dst.e2s
    fft_p = src.fft_plan
    ifft_p = dst.ifft_plan

    @inbounds for c in 1:ncol
        c2 = 2 * (c - 1)
        # Process each of the 3 Cartesian components using compact per-thread L2 buffers
        for comp in 1:3
            if transpose_op
                # Apply conjugated octant shift on parent before anterpolation
                for q in 1:qs
                    phc = conj(phase[q])
                    v1 = src_box[q, c2 + 1] * phc
                    v2 = src_box[q, c2 + 2] * phc
                    buf_in[q] = se1[q][comp] * v1 + se2[q][comp] * v2
                end
            else
                for q in 1:qs
                    v1 = src_box[q, c2 + 1]
                    v2 = src_box[q, c2 + 2]
                    buf_in[q] = se1[q][comp] * v1 + se2[q][comp] * v2
                end
            end
            mul!(buf_fin, fft_p, buf_in)
            fill!(buf_fout, zero(ComplexF64))
            for (mi, m) in enumerate(modes)
                s_bin = mod(m, as) + 1
                d_bin = mod(m, ad) + 1
                M = mats[mi]
                # Small dense matvec: buf_fout[d_bin, :] = M * buf_fin[s_bin, :]
                for ip in 1:pd
                    acc = zero(ComplexF64)
                    for jp in 1:ps
                        acc += M[ip, jp] * buf_fin[s_bin, jp]
                    end
                    buf_fout[d_bin, ip] = acc
                end
            end
            mul!(buf_out, ifft_p, buf_fout)
            for q in 1:qd
                cart_out[q, comp] = scale * buf_out[q]
            end
        end

        if transpose_op
            for q in 1:qd
                vx, vy, vz = cart_out[q, 1], cart_out[q, 2], cart_out[q, 3]
                e1 = de1[q]; e2 = de2[q]
                dst_box[q, c2 + 1] += e1[1] * vx + e1[2] * vy + e1[3] * vz
                dst_box[q, c2 + 2] += e2[1] * vx + e2[2] * vy + e2[3] * vz
            end
        else
            for q in 1:qd
                ph = phase[q]
                vx, vy, vz = cart_out[q, 1] * ph, cart_out[q, 2] * ph, cart_out[q, 3] * ph
                e1 = de1[q]; e2 = de2[q]
                dst_box[q, c2 + 1] += e1[1] * vx + e1[2] * vy + e1[3] * vz
                dst_box[q, c2 + 2] += e2[1] * vx + e2[2] * vy + e2[3] * vz
            end
        end
    end
end

# Run one full upward -> translation -> downward MLFMA far-field sweep on
# weighted Cartesian source densities `J::Matrix{SVector{3, ComplexF64}}` (`n_src × ncol`)
# using 2-component transverse spectra and fully threaded resampling & translations.
function _mlfma_apply_far(plan::_MLFMASpectrumPlan,
        J::Matrix{SVector{3, ComplexF64}}, vacuum_k::Float64)
    tree = plan.tree
    depth = tree.depth
    wave = plan.wave
    n_src, ncol = size(J)
    n_tgt = length(tree.targets)
    cart_ch = 3 * ncol
    trans_ch = 2 * ncol

    # Flatten source densities into (n_src, 3 * ncol)
    flat = Matrix{ComplexF64}(undef, n_src, cart_ch)
    @inbounds for c in 1:ncol
        c0 = 3 * (c - 1)
        for i in 1:n_src
            v = J[i, c]
            flat[i, c0 + 1] = v[1]
            flat[i, c0 + 2] = v[2]
            flat[i, c0 + 3] = v[3]
        end
    end

    # 1. Leaf aggregation directly into 2-component transverse spectra
    leaf = tree.levels[depth]
    lgrid = plan.levels[depth]
    n_boxes_leaf = length(leaf.coords)
    q_leaf = length(lgrid.dirs)
    spectra = Dict{Int, Array{ComplexF64, 3}}()
    incoming = Dict{Int, Array{ComplexF64, 3}}()
    spec_leaf = zeros(ComplexF64, q_leaf, trans_ch, n_boxes_leaf)
    le1, le2 = lgrid.e1s, lgrid.e2s
    Threads.@threads for b in 1:n_boxes_leaf
        sids = leaf.source_groups[b]
        isempty(sids) && continue
        cart_spec = plan.src_phases[b] * flat[sids, :]
        @inbounds for c in 1:ncol
            c3 = 3 * (c - 1)
            c2 = 2 * (c - 1)
            for q in 1:q_leaf
                vx, vy, vz = cart_spec[q, c3 + 1], cart_spec[q, c3 + 2], cart_spec[q, c3 + 3]
                e1 = le1[q]; e2 = le2[q]
                spec_leaf[q, c2 + 1, b] = e1[1] * vx + e1[2] * vy + e1[3] * vz
                spec_leaf[q, c2 + 2, b] = e2[1] * vx + e2[2] * vy + e2[3] * vz
            end
        end
    end
    spectra[depth] = spec_leaf

    # 2. Upward pass + threaded target-CSR diagonal translations at each level
    for level in depth:-1:2
        grid = plan.levels[level]
        cur_spec = spectra[level]
        n_q = size(cur_spec, 1)
        n_b = size(cur_spec, 3)

        if level > 2
            pgrid = plan.levels[level - 1]
            n_pb = length(tree.levels[level - 1].coords)
            p_spec = zeros(ComplexF64, length(pgrid.dirs), trans_ch, n_pb)
            modes = plan.interp_modes[level]
            mats = plan.interp_mats[level]
            rels = plan.shifts[level]
            cop = plan.children_of_parent[level]
            Threads.@threads for pid in 1:n_pb
                children = cop[pid]
                isempty(children) && continue
                buf_in = Matrix{ComplexF64}(undef, grid.azimuth, grid.polar)
                buf_fin = Matrix{ComplexF64}(undef, grid.azimuth, grid.polar)
                buf_fout = Matrix{ComplexF64}(undef, pgrid.azimuth, pgrid.polar)
                buf_out = Matrix{ComplexF64}(undef, pgrid.azimuth, pgrid.polar)
                cart_out = Matrix{ComplexF64}(undef, length(pgrid.dirs), 3)
                dst_box = view(p_spec, :, :, pid)
                for (cid, ridx) in children
                    _mlfma_resample_box!(dst_box, view(cur_spec, :, :, cid),
                        grid, pgrid, modes, mats, rels[ridx].phase, ncol;
                        transpose_op = false, buf_in, buf_fin, buf_fout, buf_out, cart_out)
                end
            end
            spectra[level - 1] = p_spec
        end

        inc_lvl = zeros(ComplexF64, n_q, trans_ch, n_b)
        tgt_trs = grid.tgt_translations
        trs = grid.transfers
        Threads.@threads for tid in 1:n_b
            pairs = tgt_trs[tid]
            isempty(pairs) && continue
            @inbounds for (sid, tr_idx) in pairs
                tr = trs[tr_idx]
                for ch in 1:trans_ch
                    @simd for q in 1:n_q
                        inc_lvl[q, ch, tid] += cur_spec[q, ch, sid] * tr[q]
                    end
                end
            end
        end
        incoming[level] = inc_lvl
        delete!(spectra, level)
    end

    # 3. Downward pass (threaded per child box)
    for level in 3:depth
        pgrid = plan.levels[level - 1]
        cgrid = plan.levels[level]
        p_inc = incoming[level - 1]
        c_inc = incoming[level]
        n_cb = size(c_inc, 3)
        modes = plan.interp_modes[level]
        mats_t = plan.interp_mats_t[level]
        rels = plan.shifts[level]
        poc = plan.parent_of_child[level]
        Threads.@threads for cid in 1:n_cb
            pid, ridx = poc[cid]
            buf_in = Matrix{ComplexF64}(undef, pgrid.azimuth, pgrid.polar)
            buf_fin = Matrix{ComplexF64}(undef, pgrid.azimuth, pgrid.polar)
            buf_fout = Matrix{ComplexF64}(undef, cgrid.azimuth, cgrid.polar)
            buf_out = Matrix{ComplexF64}(undef, cgrid.azimuth, cgrid.polar)
            cart_out = Matrix{ComplexF64}(undef, length(cgrid.dirs), 3)
            _mlfma_resample_box!(view(c_inc, :, :, cid), view(p_inc, :, :, pid),
                pgrid, cgrid, modes, mats_t, rels[ridx].phase, ncol;
                transpose_op = true, buf_in, buf_fin, buf_fout, buf_out, cart_out)
        end
        delete!(incoming, level - 1)
    end

    # 4. Leaf disaggregation directly from 2-component transverse spectra
    #    For right-handed (e1, e2, d): d × (v1 e1 + v2 e2) = -v2 e1 + v1 e2,
    #    and transverse part of (v1 e1 + v2 e2) is simply (v1 e1 + v2 e2)!
    inc_leaf = incoming[depth]
    n2_ratio = (wave / vacuum_k)^2
    iw = im * wave

    curl_out = Matrix{SVector{3, ComplexF64}}(undef, n_tgt, ncol)
    trans_out = Matrix{SVector{3, ComplexF64}}(undef, n_tgt, ncol)

    Threads.@threads for b in 1:n_boxes_leaf
        tids = leaf.target_groups[b]
        isempty(tids) && continue
        loc = view(inc_leaf, :, :, b)
        feats = Matrix{ComplexF64}(undef, q_leaf, 6 * ncol)
        @inbounds for c in 1:ncol
            c2 = 2 * (c - 1)
            f0 = 6 * (c - 1)
            for q in 1:q_leaf
                v1 = loc[q, c2 + 1]
                v2 = loc[q, c2 + 2]
                e1 = le1[q]; e2 = le2[q]
                # curl = i w (-v2 e1 + v1 e2), trans = (w/k)^2 (v1 e1 + v2 e2)
                c1 = -iw * v2; c2v = iw * v1
                t1 = n2_ratio * v1; t2 = n2_ratio * v2
                feats[q, f0 + 1] = c1 * e1[1] + c2v * e2[1]
                feats[q, f0 + 2] = c1 * e1[2] + c2v * e2[2]
                feats[q, f0 + 3] = c1 * e1[3] + c2v * e2[3]
                feats[q, f0 + 4] = t1 * e1[1] + t2 * e2[1]
                feats[q, f0 + 5] = t1 * e1[2] + t2 * e2[2]
                feats[q, f0 + 6] = t1 * e1[3] + t2 * e2[3]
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
