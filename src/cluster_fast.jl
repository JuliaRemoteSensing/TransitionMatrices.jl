# ── FaSTMM / MSTM v4 Diagonal Plane-Wave Cluster MLFMA & Plane-Wave Averaging ─
#
# 1. `linear_solver = :mlfma`: Diagonal plane-wave MLFMA for multi-particle
#    clusters (Markkanen & Yuffa 2017 FaSTMM / Song & Chew 1995 / MSTM v4 FFT),
#    replacing O(N_B³) multipole M2L with O(L²) Rokhlin diagonal translation on
#    2-component transverse far-field radiation patterns, reusing our octree,
#    leaf Block-Jacobi preconditioner, and SIE spherical-harmonic resampling.
# 2. `cluster_scattering_properties`: FaSTMM-style large-cluster plane-wave
#    orientation-averaged solver (Fibonacci QMC spherical directions × azimuthal
#    scattering planes) avoiding full 2M_c × 2M_c cluster T-matrix assembly when
#    k * R_cluster >> 1. Composes with :lu / :gmres (SMUTHI Metal/CUDA GPU!) /
#    :fmm / :mlfma and MPI `dist` across incident orientations.

# ── 1. Exact Mishchenko Far-Field VSWF Radiation Patterns ────────────────────

# Evaluate far-field patterns (Fθ, Fφ) of size (length(θs)*length(φs)) × (2M)
# on a separable (θs × φs) grid (θ varies slowest, φ varies fastest), matching
# vswf(:outgoing, m, n, k, r, θ, φ) ~ (exp(ikr)/(kr)) * (Fθ θ̂ + Fφ φ̂).
function _vswf_farfield_patterns_grid(N::Int, θs::Vector{Float64}, φs::Vector{Float64})
    modes = collect(OrderDegreeIterator(N))
    M = length(modes)
    Nθ = length(θs)
    Nφ = length(φs)
    Q = Nθ * Nφ
    Fθ = Matrix{ComplexF64}(undef, Q, 2M)
    Fφ = Matrix{ComplexF64}(undef, Q, 2M)

    d_buf = Vector{Float64}(undef, N + 1)
    der_buf = Vector{Float64}(undef, N + 1)
    γ_n = [sqrt(Float64(2n + 1) / (4π * n * (n + 1))) for n in 1:N]
    facM_n = [(-im)^(n + 1) * γ_n[n] for n in 1:N]
    facN_n = [(-im)^n * γ_n[n] for n in 1:N]
    eimφ = [cis(m * φ) for φ in φs, m in (-N):N]

    for (iθ, θ) in enumerate(θs)
        π_vec = Vector{Float64}(undef, M)
        τ_vec = Vector{Float64}(undef, M)
        d_by_m = Vector{Vector{Float64}}(undef, 2N + 1)
        der_by_m = Vector{Vector{Float64}}(undef, 2N + 1)
        for m in (-N):N
            s0 = abs(m)
            len = N - s0 + 1
            wigner_d_recursion!(view(d_buf, 1:len), 0, m, N, θ; deriv = view(der_buf, 1:len))
            d_by_m[m + N + 1] = copy(view(d_buf, 1:len))
            der_by_m[m + N + 1] = copy(view(der_buf, 1:len))
        end
        @inbounds for (j, (n, m)) in enumerate(modes)
            s0 = abs(m)
            idx = n - s0 + 1
            d0m = d_by_m[m + N + 1][idx]
            τ_vec[j] = der_by_m[m + N + 1][idx]
            π_vec[j] = pi_func(Float64, m, n, θ; d = d0m)
        end

        row0 = (iθ - 1) * Nφ
        @inbounds for (j, (n, m)) in enumerate(modes)
            sgn_m = isodd(m) ? -1.0 : 1.0
            fM = sgn_m * facM_n[n]
            fN = sgn_m * facN_n[n]
            p_im = im * π_vec[j]
            t_re = τ_vec[j]
            m_col = m + N + 1
            cM_θ = fM * p_im
            cM_φ = fM * (-t_re)
            cN_θ = fN * t_re
            cN_φ = fN * p_im
            for iφ in 1:Nφ
                e = eimφ[iφ, m_col]
                q = row0 + iφ
                Fθ[q, 2j - 1] = cM_θ * e
                Fφ[q, 2j - 1] = cM_φ * e
                Fθ[q, 2j]     = cN_θ * e
                Fφ[q, 2j]     = cN_φ * e
            end
        end
    end
    return Fθ, Fφ
end

# Evaluate far-field patterns (Fθ, Fφ) at an arbitrary list of directions (θ_k, φ_k)
# (each of length Q), returning Q × (2M) matrices.
function _vswf_farfield_patterns_pts(N::Int, θs::AbstractVector{Float64},
        φs::AbstractVector{Float64})
    modes = collect(OrderDegreeIterator(N))
    M = length(modes)
    Q = length(θs)
    Fθ = Matrix{ComplexF64}(undef, Q, 2M)
    Fφ = Matrix{ComplexF64}(undef, Q, 2M)
    γ_n = [sqrt(Float64(2n + 1) / (4π * n * (n + 1))) for n in 1:N]
    facM_n = [(-im)^(n + 1) * γ_n[n] for n in 1:N]
    facN_n = [(-im)^n * γ_n[n] for n in 1:N]

    d_buf = Vector{Float64}(undef, N + 1)
    der_buf = Vector{Float64}(undef, N + 1)
    for q in 1:Q
        θ = θs[q]
        φ = φs[q]
        d_by_m = Vector{Vector{Float64}}(undef, 2N + 1)
        der_by_m = Vector{Vector{Float64}}(undef, 2N + 1)
        for m in (-N):N
            s0 = abs(m)
            len = N - s0 + 1
            wigner_d_recursion!(view(d_buf, 1:len), 0, m, N, θ; deriv = view(der_buf, 1:len))
            d_by_m[m + N + 1] = copy(view(d_buf, 1:len))
            der_by_m[m + N + 1] = copy(view(der_buf, 1:len))
        end
        eimφ = [cis(m * φ) for m in (-N):N]
        @inbounds for (j, (n, m)) in enumerate(modes)
            s0 = abs(m)
            idx = n - s0 + 1
            d0m = d_by_m[m + N + 1][idx]
            τ_v = der_by_m[m + N + 1][idx]
            π_v = pi_func(Float64, m, n, θ; d = d0m)
            sgn_m = isodd(m) ? -1.0 : 1.0
            e = sgn_m * eimφ[m + N + 1]
            fM = facM_n[n] * e
            fN = facN_n[n] * e
            Fθ[q, 2j - 1] = fM * (im * π_v)
            Fφ[q, 2j - 1] = fM * (-τ_v)
            Fθ[q, 2j]     = fN * τ_v
            Fφ[q, 2j]     = fN * (im * π_v)
        end
    end
    return Fθ, Fφ
end

# ── 2. FaSTMM / MSTM v4 Diagonal Plane-Wave Cluster MLFMA (:mlfma) ───────────

struct _ClusterMLFMALevel
    plan::_MLFMALevelPlan
    θs::Vector{Float64}
    φs::Vector{Float64}
    boxes::Vector{Int}                                 # active box IDs at this level
    m2l_transfers::Dict{Tuple{Int, Int}, Vector{ComplexF64}} # (dst_box, src_box) -> w_q .* T_L
end

struct _ClusterMLFMAAction
    has_far::Bool
    ops::Vector{_MonomerOp}
    ranges::Vector{UnitRange{Int}}
    nodes::Vector{_ClusterOctreeNode}
    root_id::Int
    leaf_ids::Vector{Int}
    depth_of::Vector{Int}
    active_up::BitVector
    active_dn::BitVector
    levels::Dict{Int, _ClusterMLFMALevel}
    interp_modes::Dict{Int, Vector{Int}}               # child level l -> parent level l - 1
    interp_mats::Dict{Int, Vector{Matrix{ComplexF64}}}
    interp_mats_t::Dict{Int, Vector{Matrix{ComplexF64}}}
    leaf_pat_θ::Dict{Int, Matrix{ComplexF64}}          # leaf level -> Fθ (Q_leaf × 2M)
    leaf_pat_φ::Dict{Int, Matrix{ComplexF64}}
    monomer_shift::Vector{Vector{ComplexF64}}          # exp(-i k ŝ · (r_i - c_leaf))
    child_shift::Dict{Int, Vector{ComplexF64}}         # exp(-i k ŝ · (c_child - c_parent))
    near_pairs::Vector{Vector{Int}}
    near_tr::Dict{Tuple{Int, Int}, _FactoredTranslator}
    precond::_ClusterLeafPrecond
end

# Choose Rokhlin bandwidth L for a box of radius R at wavenumber k
function _cluster_mlfma_bandwidth(kR::Float64, max_mon_N::Int, digits::Int)
    d_eff = 2.0 * kR
    L_ex = ceil(Int, d_eff + 1.8 * (Float64(digits)^(2 / 3)) * cbrt(max(d_eff, 0.5)))
    return max(2 * max_mon_N + 2, L_ex, 6)
end

# Maximum stable Rokhlin Hankel degree at electrical separation kd (prevents Hankel explosion)
@inline _rokhlin_max_stable_order(kd::Float64) =
    max(2, floor(Int, kd + 1.8 * cbrt(max(kd, 1.0)) + 6.0))

# Evaluate exact Rokhlin diagonal transfer T_L(kd, ŝ) * weights[q] for all ℓ = 0:L
# (caller guarantees L <= _rokhlin_max_stable_order(kd) via MLFMA admissibility).
function _rokhlin_transfer_vec(d_vec::SVector{3, Float64}, k::Float64, L::Int,
        s_hat::Vector{SVector{3, Float64}}, weights::Vector{Float64})
    d = norm(d_vec)
    d̂ = d_vec / d
    kd = k * d
    ψ, _ = riccatibesselj(L, estimate_riccatibesselj_extra_terms(L, kd), kd)
    χ, _ = riccatibessely(L, kd)
    h_tab = Vector{ComplexF64}(undef, L + 1)
    h_tab[1] = (sin(kd) - im * cos(kd)) / kd
    @inbounds for ℓ in 1:L
        h_tab[ℓ + 1] = (ψ[ℓ] + im * χ[ℓ]) / kd
    end
    Q = length(s_hat)
    T_vec = Vector{ComplexF64}(undef, Q)
    @inbounds for q in 1:Q
        u = dot(s_hat[q], d̂)
        P0 = 1.0
        P1 = u
        acc = h_tab[1] * P0 + im * 3.0 * h_tab[2] * P1
        i_pow = -1.0 + 0.0im
        for ℓ in 2:L
            P2 = ((2ℓ - 1) * u * P1 - (ℓ - 1) * P0) / ℓ
            acc += i_pow * (2ℓ + 1) * h_tab[ℓ + 1] * P2
            P0, P1 = P1, P2
            i_pow *= im
        end
        T_vec[q] = weights[q] * acc
    end
    return T_vec
end

function _build_cluster_mlfma(ops::Vector{_MonomerOp}, ranges::Vector{UnitRange{Int}},
        positions::Vector{SVector{3, Float64}}, radii::Vector{Float64}, k::Float64;
        leaf_size::Int = 4, eta::Float64 = 1.5, digits::Int = 6)
    Np = length(ops)
    orders = [op.N for op in ops]
    max_mon_N = maximum(orders)
    # Diagonal plane-wave MLFMA requires adequate buffer (eta >= 1.5) for Rokhlin convergence
    eta_eff = max(eta, 1.5)
    nodes, root_id = _build_cluster_octree(positions, radii, orders, k;
        leaf_size, eta = eta_eff)
    n_boxes = length(nodes)

    preorder = Int[]
    stack = [root_id]
    while !isempty(stack)
        id = pop!(stack)
        push!(preorder, id)
        for cid in reverse(nodes[id].children)
            push!(stack, cid)
        end
    end
    leaf_ids = [id for id in preorder if isempty(nodes[id].children)]
    depth_of = zeros(Int, n_boxes)
    for id in preorder
        pid = nodes[id].parent
        depth_of[id] = pid == 0 ? 0 : depth_of[pid] + 1
    end

    # Precompute level-wise Rokhlin bandwidths across all depths so admissibility can verify
    # that every MLFMA far pair is BOTH same-level AND stable for its full bandwidth L_lvl!
    max_depth = maximum(depth_of)
    L_by_lvl = Dict{Int, Int}()
    for lvl in max_depth:-1:0
        b_lvl = [id for id in 1:n_boxes if depth_of[id] == lvl]
        isempty(b_lvl) && continue
        R_max_lvl = maximum(nodes[id].radius for id in b_lvl)
        L_lvl = _cluster_mlfma_bandwidth(k * R_max_lvl, max_mon_N, digits)
        if haskey(L_by_lvl, lvl + 1)
            L_lvl = max(L_lvl, L_by_lvl[lvl + 1])
        end
        L_by_lvl[lvl] = L_lvl
    end

    # Re-classify interactions with level-aligned + Rokhlin-stability admissibility:
    #   1. Always split the shallower internal box first (keeps M2L strictly same-level
    #      without expanding unbalanced cross-level pairs into quadratic near-field!).
    #   2. Accept (id1, id2) as a Rokhlin MLFMA far pair ONLY when depth_of[id1] == depth_of[id2],
    #      dist > eta_eff * (R1 + R2), AND L_by_lvl[lvl] <= _rokhlin_max_stable_order(k * dist)
    #      (never dropping required bandwidth terms!).
    for nd in nodes
        empty!(nd.far_boxes)
        empty!(nd.near_leaves)
    end
    function _interact_mlfma(id1::Int, id2::Int)
        n1 = nodes[id1]; n2 = nodes[id2]
        if id1 == id2
            if isempty(n1.children)
                push!(n1.near_leaves, id1)
            else
                for c1 in n1.children, c2 in n1.children
                    _interact_mlfma(c1, c2)
                end
            end
            return
        end
        d1 = depth_of[id1]; d2 = depth_of[id2]
        l1 = isempty(n1.children); l2 = isempty(n2.children)
        if d1 == d2
            dist = norm(n1.center - n2.center)
            if dist > eta_eff * (n1.radius + n2.radius) &&
               L_by_lvl[d1] ≤ _rokhlin_max_stable_order(k * dist)
                push!(n1.far_boxes, id2)
                return
            end
        end
        if l1 && l2
            push!(n1.near_leaves, id2)
        elseif d1 < d2 && !l1
            for c1 in n1.children
                _interact_mlfma(c1, id2)
            end
        elseif d2 < d1 && !l2
            for c2 in n2.children
                _interact_mlfma(id1, c2)
            end
        elseif !l1 && !l2
            for c1 in n1.children, c2 in n2.children
                _interact_mlfma(c1, c2)
            end
        elseif !l1
            for c1 in n1.children
                _interact_mlfma(c1, id2)
            end
        else
            for c2 in n2.children
                _interact_mlfma(id1, c2)
            end
        end
    end
    _interact_mlfma(root_id, root_id)

    active_up = falses(n_boxes)
    active_dn = falses(n_boxes)
    has_far = any(nd -> !isempty(nd.far_boxes), nodes)
    if has_far
        for node in nodes
            isempty(node.far_boxes) && continue
            active_dn[node.id] = true
            for src_id in node.far_boxes
                active_up[src_id] = true
            end
        end
        for id in preorder
            if active_up[id]
                for cid in nodes[id].children
                    active_up[cid] = true
                end
            end
            if active_dn[id]
                for cid in nodes[id].children
                    active_dn[cid] = true
                end
            end
        end
    end

    levels = Dict{Int, _ClusterMLFMALevel}()
    interp_modes = Dict{Int, Vector{Int}}()
    interp_mats = Dict{Int, Vector{Matrix{ComplexF64}}}()
    interp_mats_t = Dict{Int, Vector{Matrix{ComplexF64}}}()
    leaf_pat_θ = Dict{Int, Matrix{ComplexF64}}()
    leaf_pat_φ = Dict{Int, Matrix{ComplexF64}}()
    monomer_shift = [ComplexF64[] for _ in 1:Np]
    child_shift = Dict{Int, Vector{ComplexF64}}()

    if has_far
        active_lvls = sort!(unique([depth_of[id] for id in 1:n_boxes if active_up[id] || active_dn[id]]))
        for lvl in active_lvls
            b_lvl = [id for id in 1:n_boxes if depth_of[id] == lvl && (active_up[id] || active_dn[id])]
            L_lvl = L_by_lvl[lvl]
            polar = L_lvl + 1
            azimuth = 2 * L_lvl + 2
            dirs, e1s, e2s, weights = _mlfma_angular_rule(polar, azimuth)
            μ_gl, _ = FastGaussQuadrature.gausslegendre(polar)
            θs = acos.(μ_gl)
            dφ = 2π / azimuth
            φs = [ia * dφ for ia in 0:(azimuth - 1)]
            fft_p = FFTW.plan_fft(Matrix{ComplexF64}(undef, azimuth, polar), 1)
            ifft_p = FFTW.plan_ifft(Matrix{ComplexF64}(undef, azimuth, polar), 1)
            lplan = _MLFMALevelPlan(L_lvl, polar, azimuth, dirs, e1s, e2s, weights,
                Vector{ComplexF64}[], Vector{Tuple{Int, Int}}[], fft_p, ifft_p)

            m2l_pairs = Tuple{Int, Int}[]
            for dst_id in b_lvl
                for src_id in nodes[dst_id].far_boxes
                    push!(m2l_pairs, (dst_id, src_id))
                end
            end
            tr_list = Vector{Pair{Tuple{Int, Int}, Vector{ComplexF64}}}(undef, length(m2l_pairs))
            Threads.@threads for idx in eachindex(m2l_pairs)
                dst_id, src_id = m2l_pairs[idx]
                d_vec = nodes[dst_id].center - nodes[src_id].center
                tr_list[idx] = (dst_id, src_id) => _rokhlin_transfer_vec(d_vec, k, L_lvl, dirs, weights)
            end
            levels[lvl] = _ClusterMLFMALevel(lplan, θs, φs, b_lvl, Dict(tr_list))
        end

        for idx in 2:length(active_lvls)
            lvl_c = active_lvls[idx]
            lvl_p = active_lvls[idx - 1]
            pc = levels[lvl_c].plan.polar
            pp = levels[lvl_p].plan.polar
            modes_m, mats_m = _mlfma_spherical_matrices(pc, pp)
            interp_modes[lvl_c] = modes_m
            interp_mats[lvl_c] = mats_m
            interp_mats_t[lvl_c] = [Matrix{ComplexF64}(transpose(M)) for M in mats_m]
        end

        leaf_lvls = unique([depth_of[lid] for lid in leaf_ids if active_up[lid] || active_dn[lid]])
        for lvl in leaf_lvls
            lv = levels[lvl]
            Fθ, Fφ = _vswf_farfield_patterns_grid(max_mon_N, lv.θs, lv.φs)
            leaf_pat_θ[lvl] = Fθ
            leaf_pat_φ[lvl] = Fφ
        end

        for lid in leaf_ids
            (active_up[lid] || active_dn[lid]) || continue
            dirs = levels[depth_of[lid]].plan.dirs
            c_leaf = nodes[lid].center
            for i in nodes[lid].monomers
                Δ = positions[i] - c_leaf
                monomer_shift[i] = [cis(-k * dot(s, Δ)) for s in dirs]
            end
        end
        for id in preorder
            pid = nodes[id].parent
            pid == 0 && continue
            ((active_up[id] && active_up[pid]) || (active_dn[id] && active_dn[pid])) || continue
            dirs_p = levels[depth_of[pid]].plan.dirs
            Δ = nodes[id].center - nodes[pid].center
            child_shift[id] = [cis(-k * dot(s, Δ)) for s in dirs_p]
        end
    end

    # Near-field monomer pairs & leaf Block-Jacobi preconditioner
    near_pairs = [Int[] for _ in 1:Np]
    near_pair_set = Set{Tuple{Int, Int}}()
    for lid in leaf_ids
        leaf = nodes[lid]
        for nl_id in unique(leaf.near_leaves)
            nleaf = nodes[nl_id]
            for i in leaf.monomers, j in nleaf.monomers
                i == j && continue
                push!(near_pairs[i], j)
                push!(near_pair_set, minmax(i, j))
            end
        end
    end
    for i in 1:Np
        unique!(near_pairs[i])
    end
    near_pair_vec = collect(near_pair_set)
    near_list = Vector{Pair{Tuple{Int, Int}, _FactoredTranslator}}(undef, length(near_pair_vec))
    Threads.@threads for idx in eachindex(near_pair_vec)
        a, b = near_pair_vec[idx]
        near_list[idx] = (a, b) => _build_factored_translator(
            positions[a] - positions[b], k, ops[a].N, ops[b].N; kind = :outgoing)
    end
    near_tr = Dict{Tuple{Int, Int}, _FactoredTranslator}(near_list)

    leaf_monomers = [nodes[lid].monomers for lid in leaf_ids]
    leaf_lu = Vector{LU{ComplexF64, Matrix{ComplexF64}, Vector{Int}}}(undef, length(leaf_ids))
    Threads.@threads for li in eachindex(leaf_ids)
        mids = leaf_monomers[li]
        loc_offs = Vector{UnitRange{Int}}(undef, length(mids))
        cur = 0
        for (a, mi) in enumerate(mids)
            w = ops[mi].dim
            loc_offs[a] = (cur + 1):(cur + w)
            cur += w
        end
        M_loc = Matrix{ComplexF64}(I, cur, cur)
        for (a, mi) in enumerate(mids), (b, mj) in enumerate(mids)
            a == b && continue
            d_i, d_j = ops[mi].dim, ops[mj].dim
            eye_j = Matrix{ComplexF64}(I, d_j, d_j)
            H_ij = zeros(ComplexF64, d_i, d_j)
            if mi < mj
                _apply_factored_translator!(H_ij, near_tr[(mi, mj)], eye_j; reverse_dir = false)
            else
                _apply_factored_translator!(H_ij, near_tr[(mj, mi)], eye_j; reverse_dir = true)
            end
            _apply_monomer!(view(M_loc, loc_offs[a], loc_offs[b]), ops[mi], H_ij;
                alpha = -one(ComplexF64), beta = zero(ComplexF64))
        end
        leaf_lu[li] = lu!(M_loc)
    end
    precond = _ClusterLeafPrecond(leaf_monomers, ranges, leaf_lu)

    return _ClusterMLFMAAction(has_far, ops, ranges, nodes, root_id, leaf_ids, depth_of,
        active_up, active_dn, levels, interp_modes, interp_mats, interp_mats_t,
        leaf_pat_θ, leaf_pat_φ, monomer_shift, child_shift, near_pairs, near_tr, precond)
end

function (mlf::_ClusterMLFMAAction)(P::AbstractMatrix{ComplexF64})
    K = size(P, 2)
    locals_box = Dict{Int, Matrix{ComplexF64}}()

    if mlf.has_far
        active_lvls = sort!(collect(keys(mlf.levels)))
        mpoles_box = Dict{Int, Matrix{ComplexF64}}()
        for lvl in active_lvls
            Q = length(mlf.levels[lvl].plan.dirs)
            for id in mlf.levels[lvl].boxes
                mlf.active_up[id] && (mpoles_box[id] = zeros(ComplexF64, Q, 2K))
                mlf.active_dn[id] && (locals_box[id] = zeros(ComplexF64, Q, 2K))
            end
        end

        # 1. Leaf aggregation: monomer outgoing VSWFs -> leaf 2-component pattern (Q × 2K)
        Threads.@threads for li in eachindex(mlf.leaf_ids)
            lid = mlf.leaf_ids[li]
            mlf.active_up[lid] || continue
            lvl = mlf.depth_of[lid]
            Fθ_all = mlf.leaf_pat_θ[lvl]
            Fφ_all = mlf.leaf_pat_φ[lvl]
            Mbox = mpoles_box[lid]
            for i in mlf.nodes[lid].monomers
                dim_i = mlf.ops[i].dim
                Pi = view(P, mlf.ranges[i], :)
                sh = mlf.monomer_shift[i]
                tθ = view(Fθ_all, :, 1:dim_i) * Pi
                tφ = view(Fφ_all, :, 1:dim_i) * Pi
                @inbounds for c in 1:K
                    c2 = 2 * (c - 1)
                    for q in axes(Mbox, 1)
                        Mbox[q, c2 + 1] += sh[q] * tθ[q, c]
                        Mbox[q, c2 + 2] += sh[q] * tφ[q, c]
                    end
                end
            end
        end

        # 2. Upward M2M: reuse _mlfma_resample_box! (3D Cartesian lift + FFT/Legendre + shift)
        for idx in length(active_lvls):-1:2
            lvl_c = active_lvls[idx]
            lvl_p = active_lvls[idx - 1]
            src_pl = mlf.levels[lvl_c].plan
            dst_pl = mlf.levels[lvl_p].plan
            modes_m = mlf.interp_modes[lvl_c]
            mats_m = mlf.interp_mats[lvl_c]
            pids = [pid for pid in mlf.levels[lvl_p].boxes if mlf.active_up[pid]]
            Threads.@threads for pid in pids
                M_p = mpoles_box[pid]
                buf_in = Matrix{ComplexF64}(undef, src_pl.azimuth, src_pl.polar)
                buf_fin = Matrix{ComplexF64}(undef, src_pl.azimuth, src_pl.polar)
                buf_fout = Matrix{ComplexF64}(undef, dst_pl.azimuth, dst_pl.polar)
                buf_out = Matrix{ComplexF64}(undef, dst_pl.azimuth, dst_pl.polar)
                cart_out = Matrix{ComplexF64}(undef, dst_pl.azimuth * dst_pl.polar, 3)
                for cid in mlf.nodes[pid].children
                    mlf.active_up[cid] || continue
                    _mlfma_resample_box!(M_p, mpoles_box[cid], src_pl, dst_pl,
                        modes_m, mats_m, mlf.child_shift[cid], K;
                        transpose_op = false,
                        buf_in, buf_fin, buf_fout, buf_out, cart_out)
                end
            end
        end

        # 3. Diagonal M2L: O(L²) elementwise Rokhlin transfer multiplication!
        for lvl in active_lvls
            lv = mlf.levels[lvl]
            Q = length(lv.plan.dirs)
            Threads.@threads for dst_id in lv.boxes
                far = mlf.nodes[dst_id].far_boxes
                isempty(far) && continue
                Lbox = locals_box[dst_id]
                for src_id in far
                    Tv = lv.m2l_transfers[(dst_id, src_id)]
                    Mbox = mpoles_box[src_id]
                    @inbounds for col in 1:(2K), q in 1:Q
                        Lbox[q, col] += Tv[q] * Mbox[q, col]
                    end
                end
            end
        end

        # 4. Downward L2L: reuse _mlfma_resample_box! with transpose_op = true
        for idx in 2:length(active_lvls)
            lvl_c = active_lvls[idx]
            lvl_p = active_lvls[idx - 1]
            src_pl = mlf.levels[lvl_p].plan
            dst_pl = mlf.levels[lvl_c].plan
            modes_m = mlf.interp_modes[lvl_c]
            mats_t = mlf.interp_mats_t[lvl_c]
            cids = [cid for cid in mlf.levels[lvl_c].boxes if mlf.active_dn[cid]]
            Threads.@threads for cid in cids
                pid = mlf.nodes[cid].parent
                (pid != 0 && mlf.active_dn[pid]) || continue
                buf_in = Matrix{ComplexF64}(undef, src_pl.azimuth, src_pl.polar)
                buf_fin = Matrix{ComplexF64}(undef, src_pl.azimuth, src_pl.polar)
                buf_fout = Matrix{ComplexF64}(undef, dst_pl.azimuth, dst_pl.polar)
                buf_out = Matrix{ComplexF64}(undef, dst_pl.azimuth, dst_pl.polar)
                cart_out = Matrix{ComplexF64}(undef, dst_pl.azimuth * dst_pl.polar, 3)
                _mlfma_resample_box!(locals_box[cid], locals_box[pid], src_pl, dst_pl,
                    modes_m, mats_t, mlf.child_shift[cid], K;
                    transpose_op = true,
                    buf_in, buf_fin, buf_fout, buf_out, cart_out)
            end
        end
    end

    # 5. Leaf disaggregation (exact adjoint of aggregation; weights already in M2L) + near + (I - T H)
    Y = Matrix{ComplexF64}(P)
    Threads.@threads for li in eachindex(mlf.leaf_ids)
        lid = mlf.leaf_ids[li]
        has_loc = mlf.has_far && mlf.active_dn[lid]
        lvl = mlf.depth_of[lid]
        for i in mlf.nodes[lid].monomers
            rg_i = mlf.ranges[i]
            dim_i = mlf.ops[i].dim
            H_i = zeros(ComplexF64, dim_i, K)
            if has_loc
                Q = length(mlf.levels[lvl].plan.dirs)
                Lbox = locals_box[lid]
                sh = mlf.monomer_shift[i]
                Wθ = Matrix{ComplexF64}(undef, Q, K)
                Wφ = Matrix{ComplexF64}(undef, Q, K)
                @inbounds for c in 1:K
                    c2 = 2 * (c - 1)
                    for q in 1:Q
                        cs = conj(sh[q])
                        Wθ[q, c] = cs * Lbox[q, c2 + 1]
                        Wφ[q, c] = cs * Lbox[q, c2 + 2]
                    end
                end
                mul!(H_i, adjoint(view(mlf.leaf_pat_θ[lvl], :, 1:dim_i)), Wθ,
                    one(ComplexF64), one(ComplexF64))
                mul!(H_i, adjoint(view(mlf.leaf_pat_φ[lvl], :, 1:dim_i)), Wφ,
                    one(ComplexF64), one(ComplexF64))
            end
            for j in mlf.near_pairs[i]
                rg_j = mlf.ranges[j]
                if i < j
                    _apply_factored_translator!(H_i, mlf.near_tr[(i, j)], view(P, rg_j, :);
                        reverse_dir = false)
                else
                    _apply_factored_translator!(H_i, mlf.near_tr[(j, i)], view(P, rg_j, :);
                        reverse_dir = true)
                end
            end
            _apply_monomer!(view(Y, rg_i, :), mlf.ops[i], H_i;
                alpha = -one(ComplexF64), beta = one(ComplexF64))
        end
    end
    return Y
end

# ── 3. Shared Coupled Cluster Linear-System Solver ───────────────────────────

function _cluster_solve_rhs(ops::Vector{_MonomerOp}, ranges::Vector{UnitRange{Int}},
        pos_vec::Vector{SVector{3, Float64}}, rads_vec::Union{Nothing, Vector{Float64}},
        k::Float64, B_loc::Matrix{ComplexF64}, eff_solver::Symbol;
        eff_tol::Float64, restart_i::Int, maxiter_i::Int, bs_i::Int,
        leaf_i::Int, eta_f::Float64, digits_i::Int, strict::Bool,
        backend::AbstractComputeBackend, dist::AbstractDistribution)
    Np = length(ops)
    d_tot, my_ncols = size(B_loc)
    max_res_loc = 0.0
    P_loc = if Np == 1 || my_ncols == 0
        B_loc
    elseif eff_solver === :lu
        M = Matrix{ComplexF64}(I, d_tot, d_tot)
        pair_list = [(i, j) for i in 1:Np for j in (i + 1):Np]
        pair_trs = Vector{_FactoredTranslator}(undef, length(pair_list))
        Threads.@threads for idx in eachindex(pair_list)
            i, j = pair_list[idx]
            pair_trs[idx] = _build_factored_translator(pos_vec[i] - pos_vec[j], k,
                ops[i].N, ops[j].N; kind = :outgoing)
        end
        for (idx, (i, j)) in enumerate(pair_list)
            tr = pair_trs[idx]
            d_i, d_j = ops[i].dim, ops[j].dim
            Hij = zeros(ComplexF64, d_i, d_j)
            _apply_factored_translator!(Hij, tr, Matrix{ComplexF64}(I, d_j, d_j); reverse_dir = false)
            _apply_monomer!(view(M, ranges[i], ranges[j]), ops[i], Hij;
                alpha = -one(ComplexF64), beta = zero(ComplexF64))
            Hji = zeros(ComplexF64, d_j, d_i)
            _apply_factored_translator!(Hji, tr, Matrix{ComplexF64}(I, d_i, d_i); reverse_dir = true)
            _apply_monomer!(view(M, ranges[j], ranges[i]), ops[j], Hji;
                alpha = -one(ComplexF64), beta = zero(ComplexF64))
        end
        lu!(M) \ B_loc
    else
        op, precond = if eff_solver === :gmres
            max_mon_N = maximum(op.N for op in ops)
            if backend isa KABackend && max_mon_N ≤ 8 && Np ≥ 3
                _ka_build_cluster_smuthi_action(backend, ops, ranges, pos_vec, k), identity
            else
                pair_list = [(i, j) for i in 1:Np for j in (i + 1):Np]
                pair_entries = Vector{Pair{Tuple{Int, Int}, _FactoredTranslator}}(undef, length(pair_list))
                Threads.@threads for idx in eachindex(pair_list)
                    i, j = pair_list[idx]
                    pair_entries[idx] = (i, j) => _build_factored_translator(
                        pos_vec[i] - pos_vec[j], k, ops[i].N, ops[j].N; kind = :outgoing)
                end
                cpu_act = _ClusterDirectAction(ops, ranges, Dict(pair_entries))
                (backend isa KABackend ? _ka_build_cluster_direct_action(backend, cpu_act) : cpu_act), identity
            end
        elseif eff_solver === :fmm
            cpu_fmm = _build_cluster_fmm(ops, ranges, pos_vec, rads_vec::Vector{Float64}, k;
                leaf_size = leaf_i, eta = eta_f)
            fmm_op = backend isa KABackend ? _ka_build_cluster_fmm_action(backend, cpu_fmm) : cpu_fmm
            fmm_op, fmm_op.precond
        else # :mlfma
            mlf_op = _build_cluster_mlfma(ops, ranges, pos_vec, rads_vec::Vector{Float64}, k;
                leaf_size = leaf_i, eta = eta_f, digits = digits_i)
            mlf_op, mlf_op.precond
        end

        sol = Matrix{ComplexF64}(undef, d_tot, my_ncols)
        for first in 1:bs_i:my_ncols
            last = min(first + bs_i - 1, my_ncols)
            X_blk, _, res_blk = _sie_block_gmres(op, Matrix{ComplexF64}(view(B_loc, :, first:last));
                precond = precond, restart = restart_i, maxiter = maxiter_i, tol = eff_tol)
            max_res_loc = max(max_res_loc, res_blk)
            sol[:, first:last] .= X_blk
        end
        sol
    end

    if strict && (eff_solver === :gmres || eff_solver === :fmm || eff_solver === :mlfma) && Np > 1
        fail_flag = Float64[!(max_res_loc ≤ eff_tol) ? 1.0 : 0.0]
        dist_allreduce!(fail_flag, +, dist)
        if fail_flag[1] > 0.0
            error("Cluster Block-GMRES failed to reach gmres_tol = $eff_tol within $maxiter_i iterations (local max residual = $max_res_loc)")
        end
    end
    return P_loc
end

# ── 4. FaSTMM Large-Cluster Plane-Wave Orientation-Averaged Solver ───────────

# Quasi-Monte-Carlo Fibonacci equal-area spherical directions (θ_k, φ_k)
function _fibonacci_sphere_angles(n_orient::Int)
    n_orient ≥ 1 || throw(ArgumentError("n_orientations must be ≥ 1"))
    φ_gold = (1.0 + sqrt(5.0)) / 2.0
    θs = Vector{Float64}(undef, n_orient)
    φs = Vector{Float64}(undef, n_orient)
    @inbounds for k in 1:n_orient
        z = 1.0 - (2.0 * k - 1.0) / n_orient
        θs[k] = acos(clamp(z, -1.0, 1.0))
        φs[k] = mod(2π * (k - 1) / φ_gold, 2π)
    end
    return θs, φs
end

"""
    cluster_scattering_properties(Ts, positions, λ;
                                  θs = 0.0:1.0:180.0,
                                  n_orientations = 32, n_phi_scatter = 16,
                                  n_theta_quad = nothing,
                                  radii = nothing,
                                  linear_solver = :auto, gmres_tol = nothing,
                                  gmres_restart = 40, gmres_maxiter = 200,
                                  block_size = 16, fmm_leaf_size = 4,
                                  fmm_eta = 1.25, mlfma_digits = 6,
                                  full = false, strict = false,
                                  backend = CPUBackend(),
                                  dist = SerialDistribution())

FaSTMM-style large-cluster orientation-averaged scattering solver that avoids
assembling the full `2M_c × 2M_c` cluster T-matrix. Instead of solving all
`2M_c` spherical incident modes (which can number in the thousands when
`k * R_cluster >> 1`), solves only `2 * n_orientations` plane-wave polarizations
over a quasi-Monte-Carlo Fibonacci sphere, composes with any cluster solver
(`:auto`, `:lu`, `:gmres` [including SMUTHI GPU on Metal/CUDA], `:fmm`,
`:mlfma`), and shards incident orientations across MPI ranks via `dist`.

When `n_theta_quad = nothing` (default), selects `max(32, max_monomer_order + 4)`
Gauss–Legendre polar nodes so the `Csca` and `g` integrals accurately resolve
any monomer truncation order.

Returns a `NamedTuple` with fields:
- `Cext`, `Csca`, `Cabs`, `albedo`, `g`: orientation-averaged optical scalars
- `F`: `(length(θs), full ? 10 : 6)` orientation-averaged Mueller scattering
  matrix matching [`scattering_matrix`](@ref) column ordering (`[F₁₁, F₁₂, F₂₂,
  F₃₃, F₃₄, F₄₄]`, or `[F₁₁, F₁₂, F₁₃, F₁₄, F₂₂, F₂₃, F₂₄, F₃₃, F₃₄, F₄₄]` when
  `full = true`).
"""
function cluster_scattering_properties(Ts::AbstractVector{<:AbstractTransitionMatrix},
        positions::AbstractVector, λ::Real;
        θs::AbstractVector{<:Real} = 0.0:1.0:180.0,
        n_orientations::Integer = 32,
        n_phi_scatter::Integer = 16,
        n_theta_quad::Union{Nothing, Integer} = nothing,
        radii::Union{Nothing, AbstractVector{<:Real}} = nothing,
        linear_solver::Symbol = :auto,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        fmm_leaf_size::Integer = 4,
        fmm_eta::Real = 1.25,
        mlfma_digits::Integer = 6,
        full::Bool = false,
        strict::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(Ts)
    Np ≥ 1 || throw(ArgumentError("cluster_scattering_properties requires at least one monomer"))
    length(positions) == Np ||
        throw(ArgumentError("Length of positions ($(length(positions))) must match Ts ($Np)"))
    n_or = Int(n_orientations)
    n_psi = Int(n_phi_scatter)
    n_or ≥ 1 || throw(ArgumentError("n_orientations must be ≥ 1"))
    n_psi ≥ 1 || throw(ArgumentError("n_phi_scatter must be ≥ 1"))
    linear_solver in (:auto, :lu, :gmres, :fmm, :mlfma) ||
        throw(ArgumentError("linear_solver must be :auto, :lu, :gmres, :fmm, or :mlfma, got :$linear_solver"))
    restart_i = Int(gmres_restart)
    maxiter_i = Int(gmres_maxiter)
    bs_i = Int(block_size)
    leaf_i = Int(fmm_leaf_size)
    digits_i = Int(mlfma_digits)
    restart_i ≥ 1 || throw(ArgumentError("gmres_restart must be ≥ 1"))
    maxiter_i ≥ 1 || throw(ArgumentError("gmres_maxiter must be ≥ 1"))
    bs_i ≥ 1 || throw(ArgumentError("block_size must be ≥ 1"))
    leaf_i ≥ 1 || throw(ArgumentError("fmm_leaf_size must be ≥ 1"))
    digits_i ≥ 2 || throw(ArgumentError("mlfma_digits must be ≥ 2"))
    eta_f = Float64(fmm_eta)
    (isfinite(eta_f) && eta_f ≥ 1.0) ||
        throw(ArgumentError("fmm_eta must be finite and ≥ 1.0"))

    is_fp32 = backend_precision(backend) === Float32
    if backend isa KABackend && linear_solver === :lu
        throw(ArgumentError("KABackend does not support linear_solver = :lu"))
    end
    if backend isa KABackend && linear_solver === :mlfma
        throw(ArgumentError("Cluster linear_solver = :mlfma currently runs on CPUBackend(); use :gmres (SMUTHI GPU) or Float64 :fmm on KABackend"))
    end
    if backend isa KABackend && linear_solver === :fmm && is_fp32
        throw(ArgumentError("Cluster :fmm requires Float64 precision on GPU backends; use :gmres on Float32 GPUs (e.g. Metal)"))
    end
    eff_tol = gmres_tol === nothing ? (is_fp32 ? 1e-5 : 1e-8) : Float64(gmres_tol)
    (isfinite(eff_tol) && 0.0 < eff_tol < 1.0) ||
        throw(ArgumentError("gmres_tol must satisfy 0 < gmres_tol < 1"))
    if is_fp32 && gmres_tol !== nothing && eff_tol < 1e-5
        throw(ArgumentError("gmres_tol = $eff_tol is tighter than the 1e-5 Float32 precision floor"))
    end

    λ_f = Float64(λ)
    k = 2π / λ_f
    (isfinite(λ_f) && λ_f > 0.0 && isfinite(k) && k > 0.0) ||
        throw(ArgumentError("λ must be finite and positive"))
    pos_vec = [SVector{3, Float64}(Float64(p[1]), Float64(p[2]), Float64(p[3])) for p in positions]
    for i in 1:Np, j in (i + 1):Np
        norm(pos_vec[i] - pos_vec[j]) > 0.0 ||
            throw(ArgumentError("Monomers $i and $j have coincident center positions"))
    end
    rads_vec = if radii !== nothing
        rv = Vector{Float64}(radii)
        length(rv) == Np || throw(ArgumentError("Length of radii must match Ts ($Np)"))
        all(r -> isfinite(r) && r > 0.0, rv) ||
            throw(ArgumentError("All monomer radii must be finite and strictly positive"))
        rv
    else
        nothing
    end
    if (linear_solver === :fmm || linear_solver === :mlfma) && rads_vec === nothing
        throw(ArgumentError("linear_solver = :$linear_solver requires explicit circumscribing monomer `radii`"))
    end

    ops = [_build_monomer_op(T) for T in Ts]
    ranges = Vector{UnitRange{Int}}(undef, Np)
    cur = 0
    for i in 1:Np
        ranges[i] = (cur + 1):(cur + ops[i].dim)
        cur += ops[i].dim
    end
    d_tot = cur
    max_mon_N = maximum(op.N for op in ops)

    # Ensure polar quadrature resolves at least monomer scattering degree 2 * max_mon_N
    min_tq = max(4, max_mon_N + 1)
    n_tq = n_theta_quad === nothing ? max(32, max_mon_N + 4) : Int(n_theta_quad)
    n_tq ≥ min_tq || throw(ArgumentError(
        "n_theta_quad ($n_tq) must be ≥ $min_tq to accurately integrate monomer order $max_mon_N"))

    eff_solver = if linear_solver === :auto
        if !(backend isa KABackend) && d_tot ≤ 600
            :lu
        elseif is_fp32 || Np ≤ 80 || rads_vec === nothing
            :gmres
        else
            :fmm
        end
    else
        linear_solver
    end

    # Shard incident orientations across MPI ranks
    θ_inc_all, φ_inc_all = _fibonacci_sphere_angles(n_or)
    or_ranges = dist_partition_all(n_or, dist)
    my_or = or_ranges[dist_rank(dist) + 1]
    n_my_or = length(my_or)
    my_ncols = 2 * n_my_or

    B_loc = zeros(ComplexF64, d_tot, my_ncols)
    if n_my_or > 0
        θ_my = θ_inc_all[my_or]
        φ_my = φ_inc_all[my_or]
        Fθ_inc, Fφ_inc = _vswf_farfield_patterns_pts(max_mon_N, θ_my, φ_my)
        s_inc_my = [SVector(sin(θ_my[a]) * cos(φ_my[a]), sin(θ_my[a]) * sin(φ_my[a]), cos(θ_my[a]))
                    for a in 1:n_my_or]
        Threads.@threads for i in 1:Np
            dim_i = ops[i].dim
            ri = pos_vec[i]
            A_i = Matrix{ComplexF64}(undef, dim_i, my_ncols)
            @inbounds for a in 1:n_my_or
                ph = (-4π * im) * cis(k * dot(s_inc_my[a], ri))
                c1 = 2a - 1
                c2 = 2a
                for r in 1:dim_i
                    A_i[r, c1] = ph * conj(Fθ_inc[a, r])
                    A_i[r, c2] = ph * conj(Fφ_inc[a, r])
                end
            end
            _apply_monomer!(view(B_loc, ranges[i], :), ops[i], A_i)
        end
    end

    # Solve (I - T H) P_loc = B_loc via shared cluster linear solver helper
    P_loc = _cluster_solve_rhs(ops, ranges, pos_vec, rads_vec, k, B_loc, eff_solver;
        eff_tol, restart_i, maxiter_i, bs_i, leaf_i, eta_f, digits_i, strict, backend, dist)

    # Combined polar list: Gauss-Legendre angles (for Csca, g) + user θs (for F)
    xs_q, ws_q = FastGaussQuadrature.gausslegendre(n_tq)
    θ_quad = acos.(xs_q)
    θ_user = deg2rad.(Float64.(θs))
    n_u = length(θ_user)
    θ_all = vcat(θ_quad, θ_user)
    n_θ_all = length(θ_all)
    ψs = [(j - 1) * 2π / n_psi for j in 1:n_psi]

    # Bound per-orientation far-field pattern scratch to <= 16 MiB even for high-order monomers
    max_dim = 2 * max_mon_N * (max_mon_N + 2)
    bytes_per_θ = 2 * n_psi * max_dim * sizeof(ComplexF64)
    θ_tile = clamp(fld(16 * 1024 * 1024, max(1, bytes_per_θ)), 1, max(1, n_θ_all))

    Cext_sum = 0.0
    Z_sum = zeros(Float64, n_θ_all, 16)
    inv_k = 1.0 / k
    pairs_out = full ?
                ((1, 1), (1, 2), (1, 3), (1, 4), (2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (4, 4)) :
                ((1, 1), (1, 2), (2, 2), (3, 3), (3, 4), (4, 4))

    if n_my_or > 0
        θ_my = θ_inc_all[my_or]
        φ_my = φ_inc_all[my_or]
        Cext_thr = zeros(Float64, n_my_or)
        Z_thr = [zeros(Float64, n_θ_all, 16) for _ in 1:n_my_or]
        Threads.@threads for a in 1:n_my_or
            θi = θ_my[a]
            φi = φ_my[a]
            k̂_inc, eθ_inc, eφ_inc = _sph_unit_vectors(θi, φi)
            P_a = view(P_loc, :, (2a - 1):(2a))

            # 1. Optical theorem at forward direction k̂_inc
            Fθ_fwd, Fφ_fwd = _vswf_farfield_patterns_pts(max_mon_N, [θi], [φi])
            Eθ_fwd_1 = zero(ComplexF64); Eφ_fwd_2 = zero(ComplexF64)
            @inbounds for i in 1:Np
                ph = cis(-k * dot(k̂_inc, pos_vec[i]))
                rg = ranges[i]
                dim_i = ops[i].dim
                s1 = zero(ComplexF64); s2 = zero(ComplexF64)
                for r in 1:dim_i
                    s1 += Fθ_fwd[1, r] * P_a[first(rg) + r - 1, 1]
                    s2 += Fφ_fwd[1, r] * P_a[first(rg) + r - 1, 2]
                end
                Eθ_fwd_1 += ph * s1
                Eφ_fwd_2 += ph * s2
            end
            Cext_thr[a] = (2π / (k * k)) * imag(Eθ_fwd_1 + Eφ_fwd_2)

            # 2. Evaluate scattered directions in bounded polar tiles (<= 16 MiB scratch)
            Za = Z_thr[a]
            for θ_first in 1:θ_tile:n_θ_all
                θ_last = min(θ_first + θ_tile - 1, n_θ_all)
                n_θ_blk = θ_last - θ_first + 1
                n_dir = n_θ_blk * n_psi
                θ_sca_v = Vector{Float64}(undef, n_dir)
                φ_sca_v = Vector{Float64}(undef, n_dir)
                k̂_sca_v = Vector{SVector{3, Float64}}(undef, n_dir)
                p_sca_v = Vector{SVector{3, Float64}}(undef, n_dir)
                s_prp_v = Vector{SVector{3, Float64}}(undef, n_dir)
                @inbounds for ii in 1:n_θ_blk
                    st, ct = sincos(θ_all[θ_first + ii - 1])
                    for iψ in 1:n_psi
                        sψ, cψ = sincos(ψs[iψ])
                        p_inc = cψ * eθ_inc + sψ * eφ_inc
                        s_prp = -sψ * eθ_inc + cψ * eφ_inc
                        k̂_s = ct * k̂_inc + st * p_inc
                        p_s = -st * k̂_inc + ct * p_inc
                        idx = (ii - 1) * n_psi + iψ
                        k̂_sca_v[idx] = k̂_s
                        p_sca_v[idx] = p_s
                        s_prp_v[idx] = s_prp
                        θ_sca_v[idx] = acos(clamp(k̂_s[3], -1.0, 1.0))
                        φ_sca_v[idx] = atan(k̂_s[2], k̂_s[1])
                    end
                end
                Fθ_s, Fφ_s = _vswf_farfield_patterns_pts(max_mon_N, θ_sca_v, φ_sca_v)

                Eθ_s = zeros(ComplexF64, n_dir, 2)
                Eφ_s = zeros(ComplexF64, n_dir, 2)
                for i in 1:Np
                    dim_i = ops[i].dim
                    Pi = view(P_a, ranges[i], :)
                    ri = pos_vec[i]
                    tθ = view(Fθ_s, :, 1:dim_i) * Pi
                    tφ = view(Fφ_s, :, 1:dim_i) * Pi
                    @inbounds for idx in 1:n_dir
                        ph = cis(-k * dot(k̂_sca_v[idx], ri))
                        Eθ_s[idx, 1] += ph * tθ[idx, 1]
                        Eθ_s[idx, 2] += ph * tθ[idx, 2]
                        Eφ_s[idx, 1] += ph * tφ[idx, 1]
                        Eφ_s[idx, 2] += ph * tφ[idx, 2]
                    end
                end

                @inbounds for ii in 1:n_θ_blk
                    iθ = θ_first + ii - 1
                    for iψ in 1:n_psi
                        idx = (ii - 1) * n_psi + iψ
                        sψ, cψ = sincos(ψs[iψ])
                        _, eθ_s, eφ_s = _sph_unit_vectors(θ_sca_v[idx], φ_sca_v[idx])
                        p_s = p_sca_v[idx]
                        s_p = s_prp_v[idx]
                        eθ_par = cψ * Eθ_s[idx, 1] + sψ * Eθ_s[idx, 2]
                        eφ_par = cψ * Eφ_s[idx, 1] + sψ * Eφ_s[idx, 2]
                        eθ_prp = -sψ * Eθ_s[idx, 1] + cψ * Eθ_s[idx, 2]
                        eφ_prp = -sψ * Eφ_s[idx, 1] + cψ * Eφ_s[idx, 2]
                        d_pθ = dot(p_s, eθ_s); d_pφ = dot(p_s, eφ_s)
                        d_sθ = dot(s_p, eθ_s); d_sφ = dot(s_p, eφ_s)
                        S_mat = SMatrix{2, 2, ComplexF64}(
                            inv_k * (d_pθ * eθ_par + d_pφ * eφ_par),
                            inv_k * (d_sθ * eθ_par + d_sφ * eφ_par),
                            inv_k * (d_pθ * eθ_prp + d_pφ * eφ_prp),
                            inv_k * (d_sθ * eθ_prp + d_sφ * eφ_prp))
                        Z_loc = phase_matrix(S_mat)
                        for col in 1:4, row in 1:4
                            Za[iθ, (col - 1) * 4 + row] += Z_loc[row, col]
                        end
                    end
                end
            end
        end
        Cext_sum = sum(Cext_thr)
        for a in 1:n_my_or
            Z_sum .+= Z_thr[a]
        end
    end

    if dist_size(dist) > 1
        c_buf = Float64[Cext_sum]
        dist_allreduce!(c_buf, +, dist)
        Cext_sum = c_buf[1]
        dist_allreduce!(Z_sum, +, dist)
    end

    Cext = Cext_sum / n_or
    Z_avg = Z_sum ./ (n_or * n_psi)

    Csca = 0.0
    g_num = 0.0
    @inbounds for i in 1:n_tq
        z11 = Z_avg[i, 1]
        Csca += 2π * ws_q[i] * z11
        g_num += 2π * ws_q[i] * xs_q[i] * z11
    end
    Cabs = Cext - Csca
    ω = Cext == 0.0 ? 0.0 : Csca / Cext
    g_asym = Csca == 0.0 ? 0.0 : g_num / Csca

    F = Matrix{Float64}(undef, n_u, length(pairs_out))
    scale_F = Csca == 0.0 ? 0.0 : 4π / Csca
    @inbounds for (k_col, (r_i, c_j)) in enumerate(pairs_out)
        z_idx = (c_j - 1) * 4 + r_i
        for i in 1:n_u
            F[i, k_col] = scale_F * Z_avg[n_tq + i, z_idx]
        end
    end
    return (; Cext, Csca, Cabs, albedo = ω, g = g_asym, F)
end

function cluster_scattering_properties(c::ClusterShape, λ::Real, slv::ClusterTMatrix;
        θs::AbstractVector{<:Real} = 0.0:1.0:180.0,
        n_orientations::Integer = 32,
        n_phi_scatter::Integer = 16,
        n_theta_quad::Union{Nothing, Integer} = nothing,
        full::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(c.shapes)
    solvers = slv.monomer_solver isa AbstractVector ? slv.monomer_solver :
              fill(slv.monomer_solver, Np)
    length(solvers) == Np ||
        throw(ArgumentError("Length of monomer_solver vector must match number of shapes ($Np)"))
    cache = Dict{Any, AbstractTransitionMatrix}()
    Ts = Vector{AbstractTransitionMatrix}(undef, Np)
    for i in 1:Np
        key = (c.shapes[i], solvers[i])
        Ts[i] = get!(cache, key) do
            mslv = solvers[i]
            if !(backend isa CPUBackend) &&
               (mslv isa IITM || mslv isa ConformalIITM ||
                mslv isa SurfaceIntegral || mslv isa AdaptiveSurfaceIntegral)
                transition_matrix(c.shapes[i], λ, mslv; backend = backend)
            else
                transition_matrix(c.shapes[i], λ, mslv)
            end
        end
    end
    rads = [Float64(rmax(s)) for s in c.shapes]
    return cluster_scattering_properties(Ts, c.positions, λ;
        θs, n_orientations, n_phi_scatter, n_theta_quad, radii = rads,
        linear_solver = slv.linear_solver, gmres_tol = slv.gmres_tol,
        gmres_restart = slv.gmres_restart, gmres_maxiter = slv.gmres_maxiter,
        block_size = slv.block_size, fmm_leaf_size = slv.fmm_leaf_size,
        fmm_eta = slv.fmm_eta, mlfma_digits = slv.mlfma_digits,
        full, strict = slv.strict, backend, dist)
end

@testitem "FaSTMM diagonal plane-wave cluster :mlfma and plane-wave orientation averaging" begin
    using KernelAbstractions
    using TransitionMatrices: SVector, norm, Spheroid, ClusterShape, ClusterTMatrix, EBCM,
                              MieTransitionMatrix, transition_matrix,
                              cluster_transition_matrix, cluster_scattering_properties,
                              scattering_cross_section, extinction_cross_section,
                              asymmetry_parameter, scattering_matrix, gpu_backend

    λ = 2π
    mie_T(r, m, n) = MieTransitionMatrix{ComplexF64, n}(r, m)

    # 1. Multilevel (3-level) diagonal plane-wave cluster :mlfma vs exact :lu
    #    32-sphere (2×4×4) cluster with leaf_size = 2 exercises upward M2M & downward L2L resampling!
    pos32 = [SVector(1.6 * ix, 1.6 * iy, 1.6 * iz) for ix in 0:1, iy in 0:3, iz in 0:3][:]
    r32 = fill(0.4, 32)
    T32 = fill(mie_T(0.4, 1.5 + 0.01im, 2), 32)
    T32_gm  = cluster_transition_matrix(T32, pos32, λ, 5; radii = r32, linear_solver = :gmres, gmres_tol = 1e-8)
    T32_mlf = cluster_transition_matrix(T32, pos32, λ, 5; radii = r32, linear_solver = :mlfma,
        mlfma_digits = 5, fmm_leaf_size = 2)
    @test norm(T32_mlf.container .- T32_gm.container) / norm(T32_gm.container) < 5e-5
    @test isapprox(scattering_cross_section(T32_mlf, λ), scattering_cross_section(T32_gm, λ); rtol = 5e-5)

    # Sub-wavelength pair (kd = 1, order = 5): MLFMA admissibility demotes to exact near-field (no dropped terms!)
    T_o5 = mie_T(0.3, 1.5 + 0.01im, 5)
    pos_sub = [SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0)]
    T_sub_lu  = cluster_transition_matrix([T_o5, T_o5], pos_sub, λ, 6; linear_solver = :lu)
    T_sub_mlf = cluster_transition_matrix([T_o5, T_o5], pos_sub, λ, 6;
        radii = [0.3, 0.3], linear_solver = :mlfma, fmm_leaf_size = 1)
    @test norm(T_sub_mlf.container .- T_sub_lu.container) / norm(T_sub_lu.container) < 1e-7

    # Unbalanced tree (5 collinear spheres) exercises level-aligned MLFMA interaction
    pos_unb = [SVector(0.0, 0.0, 0.0), SVector(1.5, 0.0, 0.0), SVector(3.0, 0.0, 0.0),
               SVector(4.5, 0.0, 0.0), SVector(12.0, 0.0, 0.0)]
    T5 = fill(mie_T(0.4, 1.5 + 0.01im, 2), 5)
    T5_lu  = cluster_transition_matrix(T5, pos_unb, λ, 5; linear_solver = :lu)
    T5_mlf = cluster_transition_matrix(T5, pos_unb, λ, 5;
        radii = fill(0.4, 5), linear_solver = :mlfma, fmm_leaf_size = 1)
    @test norm(T5_mlf.container .- T5_lu.container) / norm(T5_lu.container) < 5e-5

    # 2. cluster_scattering_properties (Fibonacci QMC plane-wave) vs exact cluster_transition_matrix
    pos4 = [SVector(0.0, 0.0, 0.0), SVector(0.95, 0.0, 0.0),
            SVector(0.95, 0.95, 0.45), SVector(0.15, 1.05, 1.25)]
    rad4 = [0.38, 0.44, 0.34, 0.41]
    T4 = [mie_T(r, 1.55 + 0.02im, 4) for r in rad4]
    T4_cl = cluster_transition_matrix(T4, pos4, λ, 8; linear_solver = :lu)
    θs = collect(0.0:30.0:180.0)
    F_ref = scattering_matrix(T4_cl, λ, θs; full = true)
    Cext_ref = extinction_cross_section(T4_cl, λ)
    Csca_ref = scattering_cross_section(T4_cl, λ)
    g_ref = asymmetry_parameter(T4_cl, λ)

    res_pw = cluster_scattering_properties(T4, pos4, λ; θs = θs, n_orientations = 64,
        n_phi_scatter = 16, linear_solver = :lu, full = true)
    @test size(res_pw.F) == (length(θs), 10)
    @test isapprox(res_pw.Cext, Cext_ref; rtol = 2e-3)
    @test isapprox(res_pw.Csca, Csca_ref; rtol = 2e-3)
    @test isapprox(res_pw.Cabs, Cext_ref - Csca_ref; rtol = 2e-3)
    @test isapprox(res_pw.albedo, Csca_ref / Cext_ref; rtol = 2e-3)
    @test isapprox(res_pw.g, g_ref; atol = 2e-3)
    @test maximum(abs, res_pw.F[:, 1] .- F_ref[:, 1]) / maximum(abs, F_ref[:, 1]) < 2e-3

    # 3. Composition with ClusterShape, :mlfma, :fmm, and KA GPU (:gmres)
    bk64 = gpu_backend(KernelAbstractions.CPU())
    bk32 = gpu_backend(KernelAbstractions.CPU(); precision = Float32)
    res_ka = cluster_scattering_properties(T4, pos4, λ; θs = θs, n_orientations = 16,
        n_phi_scatter = 8, linear_solver = :gmres, backend = bk64)
    res_cpu = cluster_scattering_properties(T4, pos4, λ; θs = θs, n_orientations = 16,
        n_phi_scatter = 8, linear_solver = :lu)
    @test size(res_ka.F) == (length(θs), 6)
    @test isapprox(res_ka.Cext, res_cpu.Cext; rtol = 1e-7)
    @test isapprox(res_ka.Csca, res_cpu.Csca; rtol = 1e-7)

    pos16 = [SVector(1.5 * ix, 1.5 * iy, 1.5 * iz) for ix in 0:1, iy in 0:1, iz in 0:3][:]
    r16 = fill(0.4, 16)
    T16 = fill(mie_T(0.4, 1.5 + 0.01im, 3), 16)
    res_mlf = cluster_scattering_properties(T16, pos16, λ; θs = [0.0, 90.0, 180.0],
        n_orientations = 8, n_phi_scatter = 8, radii = r16, linear_solver = :mlfma)
    res_fmm = cluster_scattering_properties(T16, pos16, λ; θs = [0.0, 90.0, 180.0],
        n_orientations = 8, n_phi_scatter = 8, radii = r16, linear_solver = :fmm)
    @test isapprox(res_mlf.Cext, res_fmm.Cext; rtol = 1e-4)
    @test isapprox(res_mlf.Csca, res_fmm.Csca; rtol = 1e-4)

    cl4 = ClusterShape([Spheroid(r, r, 1.55 + 0.02im) for r in rad4], pos4)
    res_cl = cluster_scattering_properties(cl4, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :lu);
        θs = [0.0, 90.0, 180.0], n_orientations = 8, n_phi_scatter = 8)
    @test res_cl.Cext > res_cl.Csca > 0.0

    # 4. Validation errors (including n_theta_quad floor, overflow mlfma_digits, backend guards, strict)
    @test_throws ArgumentError cluster_transition_matrix(T16, pos16, λ, 4; linear_solver = :mlfma)
    @test_throws ArgumentError cluster_transition_matrix(T16, pos16, λ, 4;
        radii = r16, linear_solver = :mlfma, backend = bk64)
    @test_throws InexactError cluster_transition_matrix(T16, pos16, λ, 4;
        radii = r16, linear_solver = :mlfma, mlfma_digits = big(typemax(Int)) + 1)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; n_orientations = 0)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; n_theta_quad = 4)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ; linear_solver = :mlfma)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        radii = rad4, linear_solver = :mlfma, backend = bk64)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        linear_solver = :lu, backend = bk64)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        radii = rad4, linear_solver = :fmm, backend = bk32)
    @test_throws ArgumentError cluster_scattering_properties(T4, pos4, λ;
        linear_solver = :gmres, gmres_tol = 1e-7, backend = bk32)
    @test_throws ErrorException cluster_scattering_properties(T4, pos4, λ;
        n_orientations = 2, linear_solver = :gmres, gmres_tol = 1e-14, gmres_maxiter = 1, strict = true)
end
