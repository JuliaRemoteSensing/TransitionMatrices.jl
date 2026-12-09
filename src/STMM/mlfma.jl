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

    # Check which levels fit within the dense leaf-pattern memory budget (<= 256 MiB)
    max_dim = 2 * max_mon_N * (max_mon_N + 2)
    pat_budget_bytes = 256 * 1024 * 1024
    lvl_fits_budget = Dict{Int, Bool}()
    for (lvl, L_lvl) in L_by_lvl
        q_lvl = (L_lvl + 1) * (2 * L_lvl + 2)
        lvl_fits_budget[lvl] = 2 * q_lvl * max_dim * sizeof(ComplexF64) ≤ pat_budget_bytes
    end

    # Re-classify interactions with level-aligned + Rokhlin-stability + memory admissibility:
    #   1. Always split the shallower internal box first (keeps M2L strictly same-level
    #      without expanding unbalanced cross-level pairs into quadratic near-field).
    #   2. Accept (id1, id2) as a Rokhlin MLFMA far pair ONLY when depth_of[id1] == depth_of[id2],
    #      dist > eta_eff * (R1 + R2), k * dist >= 1.0 (avoids sub-wavelength Hankel cancellation),
    #      L_by_lvl[lvl] <= _rokhlin_max_stable_order(k * dist), and level patterns fit <= 256 MiB.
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
        if d1 == d2 && lvl_fits_budget[d1]
            dist = norm(n1.center - n2.center)
            kd = k * dist
            if dist > eta_eff * (n1.radius + n2.radius) &&
               kd ≥ 1.0 &&
               L_by_lvl[d1] ≤ _rokhlin_max_stable_order(kd)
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

