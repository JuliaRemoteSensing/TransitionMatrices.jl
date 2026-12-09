# ── 3. Monomer T-Matrix Action & Helpers ─────────────────────────────────────

struct _MonomerOp
    N::Int
    dim::Int
    kind::Symbol  # :mie (diagonal), :axisym (m-block), :dense (general)
    diag::Vector{ComplexF64}               # for :mie
    m_blocks::Vector{Matrix{ComplexF64}}   # for :axisym (m = 0:N, reused for ±m with sign)
    dense::Matrix{ComplexF64}              # for :dense
end

function _build_monomer_op(T::AbstractTransitionMatrix{CT, N}) where {CT, N}
    dim = 2 * N * (N + 2)
    if T isa MieTransitionMatrix
        d = Vector{ComplexF64}(undef, dim)
        idx = 0
        @inbounds for n in 1:N
            t11 = -ComplexF64(T.b[n])
            t22 = -ComplexF64(T.a[n])
            for _ in (-n):n
                idx += 1; d[idx] = t11
                idx += 1; d[idx] = t22
            end
        end
        return _MonomerOp(N, dim, :mie, d, Matrix{ComplexF64}[], Matrix{ComplexF64}(undef, 0, 0))
    else
        # Pack into dense 2M × 2M (used by general rotated/non-axisymmetric monomers and :axisym)
        M = Matrix{ComplexF64}(undef, dim, dim)
        modes = collect(OrderDegreeIterator(N))
        @inbounds for (j, (n′, m′)) in enumerate(modes)
            c1, c2 = 2j - 1, 2j
            for (i, (n, m)) in enumerate(modes)
                r1, r2 = 2i - 1, 2i
                M[r1, c1] = ComplexF64(T[m, n, m′, n′, 1, 1])
                M[r1, c2] = ComplexF64(T[m, n, m′, n′, 1, 2])
                M[r2, c1] = ComplexF64(T[m, n, m′, n′, 2, 1])
                M[r2, c2] = ComplexF64(T[m, n, m′, n′, 2, 2])
            end
        end
        return _MonomerOp(N, dim, :dense, ComplexF64[], Matrix{ComplexF64}[], M)
    end
end

function _apply_monomer!(Y::AbstractMatrix{ComplexF64}, op::_MonomerOp,
        X::AbstractMatrix{ComplexF64}; alpha::ComplexF64 = one(ComplexF64),
        beta::ComplexF64 = zero(ComplexF64))
    if op.kind === :mie
        d = op.diag
        @inbounds for c in axes(X, 2), r in 1:op.dim
            Y[r, c] = beta * Y[r, c] + alpha * d[r] * X[r, c]
        end
    else
        mul!(Y, op.dense, X, alpha, beta)
    end
    return Y
end

# ── 4. MSTM v4 Spatial Octree (M2M -> M2L -> L2L) + Leaf Block-Jacobi ────────

mutable struct _ClusterOctreeNode
    id::Int
    parent::Int
    children::Vector{Int}
    monomers::Vector{Int}           # non-empty for leaves (all enclosed monomers for internal)
    center::SVector{3, Float64}
    radius::Float64                 # enclosing sphere radius around `center`
    order::Int                      # multipole truncation order N_B
    far_boxes::Vector{Int}          # M2L source box IDs (well-separated from this box)
    near_leaves::Vector{Int}        # leaf-to-leaf near interaction boxes (leaves only)
end

function _wiscombe_cluster_order(kR::Float64, min_ord::Int)
    kR ≤ 0.0 && return min_ord
    return max(min_ord, ceil(Int, kR + 4.05 * cbrt(kR) + 4.0))
end

function _build_cluster_octree(positions::Vector{SVector{3, Float64}},
        radii::Vector{Float64}, orders::Vector{Int}, k::Float64;
        leaf_size::Int = 4, eta::Float64 = 1.25)
    Np = length(positions)
    nodes = _ClusterOctreeNode[]

    function _make_node(parent_id::Int, m_ids::Vector{Int})
        # Compute centroid & enclosing sphere radius
        c = sum(positions[i] for i in m_ids) / length(m_ids)
        R = maximum(norm(positions[i] - c) + radii[i] for i in m_ids)
        ord = _wiscombe_cluster_order(k * R, maximum(orders[i] for i in m_ids))
        id = length(nodes) + 1
        node = _ClusterOctreeNode(id, parent_id, Int[], m_ids, c, R, ord, Int[], Int[])
        push!(nodes, node)

        if length(m_ids) > leaf_size
            # Split into up to 8 octants around geometric midpoint of bounding box
            lo = SVector(minimum(positions[i][1] for i in m_ids),
                         minimum(positions[i][2] for i in m_ids),
                         minimum(positions[i][3] for i in m_ids))
            hi = SVector(maximum(positions[i][1] for i in m_ids),
                         maximum(positions[i][2] for i in m_ids),
                         maximum(positions[i][3] for i in m_ids))
            mid = 0.5 * (lo + hi)
            bins = [Int[] for _ in 1:8]
            for i in m_ids
                p = positions[i]
                oct = 1 + (p[1] ≥ mid[1] ? 1 : 0) + (p[2] ≥ mid[2] ? 2 : 0) + (p[3] ≥ mid[3] ? 4 : 0)
                push!(bins[oct], i)
            end
            nonempty = [b for b in bins if !isempty(b)]
            # Only split if strictly reduces group size (guards coincident centers)
            if length(nonempty) ≥ 2
                for b in nonempty
                    cid = _make_node(id, b)
                    push!(node.children, cid)
                end
            end
        end
        return id
    end

    root_id = _make_node(0, collect(1:Np))

    # Dual-tree traversal: classify all box pairs into M2L (well-separated) vs near leaves
    function _interact(id1::Int, id2::Int)
        n1 = nodes[id1]; n2 = nodes[id2]
        if id1 == id2
            if isempty(n1.children)
                push!(n1.near_leaves, id1)
            else
                for c1 in n1.children, c2 in n1.children
                    _interact(c1, c2)
                end
            end
            return
        end
        dist = norm(n1.center - n2.center)
        if dist > eta * (n1.radius + n2.radius)
            push!(n1.far_boxes, id2)
            return
        end
        l1 = isempty(n1.children)
        l2 = isempty(n2.children)
        if l1 && l2
            push!(n1.near_leaves, id2)
        elseif l1
            for c2 in n2.children
                _interact(id1, c2)
            end
        elseif l2
            for c1 in n1.children
                _interact(c1, id2)
            end
        else
            if n1.radius ≥ n2.radius
                for c1 in n1.children
                    _interact(c1, id2)
                end
            else
                for c2 in n2.children
                    _interact(id1, c2)
                end
            end
        end
    end

    _interact(root_id, root_id)
    return nodes, root_id
end

# Leaf Block-Jacobi Right Preconditioner: inverts (I - T H)_{L, L} once per leaf!
struct _ClusterLeafPrecond
    leaf_monomers::Vector{Vector{Int}}
    monomer_ranges::Vector{UnitRange{Int}}
    leaf_lu::Vector{LU{ComplexF64, Matrix{ComplexF64}, Vector{Int}}}
end

function (P::_ClusterLeafPrecond)(X::AbstractMatrix{ComplexF64})
    Y = Matrix{ComplexF64}(undef, size(X))
    Threads.@threads for li in eachindex(P.leaf_monomers)
        mids = P.leaf_monomers[li]
        # Gather local rows across monomers in leaf
        tot = sum(length(P.monomer_ranges[i]) for i in mids)
        loc = Matrix{ComplexF64}(undef, tot, size(X, 2))
        off = 0
        @inbounds for i in mids
            rg = P.monomer_ranges[i]
            w = length(rg)
            loc[(off + 1):(off + w), :] .= view(X, rg, :)
            off += w
        end
        sol = P.leaf_lu[li] \ loc
        off = 0
        @inbounds for i in mids
            rg = P.monomer_ranges[i]
            w = length(rg)
            Y[rg, :] .= view(sol, (off + 1):(off + w), :)
            off += w
        end
    end
    return Y
end

# ── 5. Matrix-Free Pairwise (:gmres) and Octree Multilevel (:fmm) Actions ────


struct _ClusterDirectAction
    ops::Vector{_MonomerOp}
    ranges::Vector{UnitRange{Int}}
    # Pairwise translators stored once per unordered pair (i < j): (i, j) -> _FactoredTranslator(r_i - r_j)
    pair_tr::Dict{Tuple{Int, Int}, _FactoredTranslator}
end

function (act::_ClusterDirectAction)(P::AbstractMatrix{ComplexF64})
    Np = length(act.ops)
    K = size(P, 2)
    Y = Matrix{ComplexF64}(P)
    Threads.@threads for i in 1:Np
        rg_i = act.ranges[i]
        H_i = zeros(ComplexF64, length(rg_i), K)
        for j in 1:Np
            i == j && continue
            rg_j = act.ranges[j]
            if i < j
                _apply_factored_translator!(H_i, act.pair_tr[(i, j)], view(P, rg_j, :);
                    reverse_dir = false)
            else
                _apply_factored_translator!(H_i, act.pair_tr[(j, i)], view(P, rg_j, :);
                    reverse_dir = true)
            end
        end
        _apply_monomer!(view(Y, rg_i, :), act.ops[i], H_i;
            alpha = -one(ComplexF64), beta = one(ComplexF64))
    end
    return Y
end

struct _ClusterFMMAction
    has_far::Bool
    ops::Vector{_MonomerOp}
    ranges::Vector{UnitRange{Int}}
    nodes::Vector{_ClusterOctreeNode}
    root_id::Int
    leaf_ids::Vector{Int}
    postorder::Vector{Int}          # leaves -> root (for M2M upward pass)
    preorder::Vector{Int}           # root -> leaves (for L2L downward pass)
    active_up::BitVector            # boxes needed along upward M2M paths to M2L sources
    active_dn::BitVector            # boxes needed along downward L2L paths from M2L targets
    m2m_monomer::Dict{Int, _FactoredTranslator}       # monomer i -> its leaf center (if active_up || active_dn)
    m2m_child::Dict{Int, _FactoredTranslator}         # child box -> parent box (if active_up || active_dn)
    m2l_tr::Dict{Tuple{Int, Int}, _FactoredTranslator} # unordered {b1 < b2} -> r_{b1} - r_{b2}
    near_pairs::Vector{Vector{Int}}                   # near monomer j list per target monomer i
    near_tr::Dict{Tuple{Int, Int}, _FactoredTranslator} # unordered {i < j} -> r_i - r_j
    precond::_ClusterLeafPrecond
end

function _build_cluster_fmm(ops::Vector{_MonomerOp}, ranges::Vector{UnitRange{Int}},
        positions::Vector{SVector{3, Float64}}, radii::Vector{Float64}, k::Float64;
        leaf_size::Int = 4, eta::Float64 = 1.25)
    Np = length(ops)
    orders = [op.N for op in ops]
    nodes, root_id = _build_cluster_octree(positions, radii, orders, k; leaf_size, eta)
    n_boxes = length(nodes)

    # Preorder / postorder traversals
    preorder = Int[]
    stack = [root_id]
    while !isempty(stack)
        id = pop!(stack)
        push!(preorder, id)
        for cid in reverse(nodes[id].children)
            push!(stack, cid)
        end
    end
    postorder = reverse(preorder)
    leaf_ids = [id for id in preorder if isempty(nodes[id].children)]
    has_far = any(nd -> !isempty(nd.far_boxes), nodes)

    # Mark ONLY boxes on paths feeding M2L sources (active_up) or receiving M2L targets (active_dn)
    # so unused internal/root boxes (e.g. a giant root with no far interactions) never build translators!
    active_up = falses(n_boxes)
    active_dn = falses(n_boxes)
    if has_far
        for node in nodes
            isempty(node.far_boxes) && continue
            active_dn[node.id] = true
            for src_id in node.far_boxes
                active_up[src_id] = true
            end
        end
        # Propagate top-down: if a box needs multipoles (active_up) or receives locals (active_dn),
        # all of its descendants participate in M2M / L2L!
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

        monomer_leaf = Vector{Int}(undef, Np)
        for lid in leaf_ids
            for i in nodes[lid].monomers
                monomer_leaf[i] = lid
            end
        end

        active_monomers = [i for i in 1:Np if active_up[monomer_leaf[i]] || active_dn[monomer_leaf[i]]]
        m2m_mon_list = Vector{Pair{Int, _FactoredTranslator}}(undef, length(active_monomers))
        Threads.@threads for idx in eachindex(active_monomers)
            i = active_monomers[idx]
            lid = monomer_leaf[i]
            m2m_mon_list[idx] = i => _build_factored_translator(
                nodes[lid].center - positions[i], k, nodes[lid].order, ops[i].N; kind = :regular)
        end
        m2m_monomer = Dict{Int, _FactoredTranslator}(m2m_mon_list)

        # Only build child <-> parent translators where BOTH child and parent are active on that pass!
        child_ids = [id for id in preorder if nodes[id].parent != 0 &&
                     ((active_up[id] && active_up[nodes[id].parent]) ||
                      (active_dn[id] && active_dn[nodes[id].parent]))]
        m2m_child_list = Vector{Pair{Int, _FactoredTranslator}}(undef, length(child_ids))
        Threads.@threads for idx in eachindex(child_ids)
            cid = child_ids[idx]
            pid = nodes[cid].parent
            m2m_child_list[idx] = cid => _build_factored_translator(
                nodes[pid].center - nodes[cid].center, k, nodes[pid].order, nodes[cid].order;
                kind = :regular)
        end
        m2m_child = Dict{Int, _FactoredTranslator}(m2m_child_list)

        m2l_pair_set = Set{Tuple{Int, Int}}()
        for node in nodes
            for b2 in node.far_boxes
                a, b = minmax(node.id, b2)
                push!(m2l_pair_set, (a, b))
            end
        end
        m2l_pairs = collect(m2l_pair_set)
        m2l_list = Vector{Pair{Tuple{Int, Int}, _FactoredTranslator}}(undef, length(m2l_pairs))
        Threads.@threads for idx in eachindex(m2l_pairs)
            a, b = m2l_pairs[idx]
            m2l_list[idx] = (a, b) => _build_factored_translator(
                nodes[a].center - nodes[b].center, k, nodes[a].order, nodes[b].order;
                kind = :outgoing)
        end
        m2l_tr = Dict{Tuple{Int, Int}, _FactoredTranslator}(m2l_list)
    else
        m2m_monomer = Dict{Int, _FactoredTranslator}()
        m2m_child = Dict{Int, _FactoredTranslator}()
        m2l_tr = Dict{Tuple{Int, Int}, _FactoredTranslator}()
    end

    # Precompute unique near-field monomer-pair translators (i < j)
    near_pairs = [Int[] for _ in 1:Np]
    near_pair_set = Set{Tuple{Int, Int}}()
    for lid in leaf_ids
        leaf = nodes[lid]
        for nl_id in leaf.near_leaves
            nleaf = nodes[nl_id]
            for i in leaf.monomers, j in nleaf.monomers
                i == j && continue
                push!(near_pairs[i], j)
                a, b = minmax(i, j)
                push!(near_pair_set, (a, b))
            end
        end
    end
    near_pair_vec = collect(near_pair_set)
    near_list = Vector{Pair{Tuple{Int, Int}, _FactoredTranslator}}(undef, length(near_pair_vec))
    Threads.@threads for idx in eachindex(near_pair_vec)
        a, b = near_pair_vec[idx]
        near_list[idx] = (a, b) => _build_factored_translator(
            positions[a] - positions[b], k, ops[a].N, ops[b].N; kind = :outgoing)
    end
    near_tr = Dict{Tuple{Int, Int}, _FactoredTranslator}(near_list)

    # Build Leaf Block-Jacobi preconditioner: LU-factor (I - T H)_{L, L} per leaf
    leaf_monomers = [nodes[lid].monomers for lid in leaf_ids]
    leaf_lu = Vector{LU{ComplexF64, Matrix{ComplexF64}, Vector{Int}}}(undef, length(leaf_ids))
    Threads.@threads for li in eachindex(leaf_ids)
        mids = leaf_monomers[li]
        # Local offsets inside leaf matrix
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

    return _ClusterFMMAction(has_far, ops, ranges, nodes, root_id, leaf_ids, postorder, preorder,
        active_up, active_dn, m2m_monomer, m2m_child, m2l_tr, near_pairs, near_tr, precond)
end

function (fmm::_ClusterFMMAction)(P::AbstractMatrix{ComplexF64})
    K = size(P, 2)
    n_boxes = length(fmm.nodes)
    box_dim(id) = 2 * fmm.nodes[id].order * (fmm.nodes[id].order + 2)

    locals = if fmm.has_far
        # 1. Upward M2M pass (only active_up boxes!)
        mpoles = [fmm.active_up[id] ? zeros(ComplexF64, box_dim(id), K) : Matrix{ComplexF64}(undef, 0, 0)
                  for id in 1:n_boxes]
        Threads.@threads for li in eachindex(fmm.leaf_ids)
            lid = fmm.leaf_ids[li]
            fmm.active_up[lid] || continue
            M_box = mpoles[lid]
            for i in fmm.nodes[lid].monomers
                _apply_factored_translator!(M_box, fmm.m2m_monomer[i], view(P, fmm.ranges[i], :);
                    reverse_dir = false)
            end
        end
        for id in fmm.postorder
            fmm.active_up[id] || continue
            node = fmm.nodes[id]
            isempty(node.children) && continue
            M_box = mpoles[id]
            for cid in node.children
                fmm.active_up[cid] || continue
                _apply_factored_translator!(M_box, fmm.m2m_child[cid], mpoles[cid];
                    reverse_dir = false)
            end
        end

        # 2. M2L box-to-box far translations (parallel over target boxes)
        locs = [fmm.active_dn[id] ? zeros(ComplexF64, box_dim(id), K) : Matrix{ComplexF64}(undef, 0, 0)
                for id in 1:n_boxes]
        Threads.@threads for id in 1:n_boxes
            node = fmm.nodes[id]
            isempty(node.far_boxes) && continue
            L_box = locs[id]
            for src_id in node.far_boxes
                if id < src_id
                    _apply_factored_translator!(L_box, fmm.m2l_tr[(id, src_id)], mpoles[src_id];
                        reverse_dir = false)
                else
                    _apply_factored_translator!(L_box, fmm.m2l_tr[(src_id, id)], mpoles[src_id];
                        reverse_dir = true)
                end
            end
        end

        # 3. Downward L2L pass (only active_dn boxes!)
        for id in fmm.preorder
            fmm.active_dn[id] || continue
            node = fmm.nodes[id]
            isempty(node.children) && continue
            L_parent = locs[id]
            for cid in node.children
                fmm.active_dn[cid] || continue
                _apply_factored_translator!(locs[cid], fmm.m2m_child[cid], L_parent;
                    reverse_dir = true)
            end
        end
        locs
    else
        nothing
    end

    # 4. Leaf L2L -> monomers + exact near-field monomer pairs + apply (I - T H)
    Y = Matrix{ComplexF64}(P)
    Threads.@threads for li in eachindex(fmm.leaf_ids)
        lid = fmm.leaf_ids[li]
        for i in fmm.nodes[lid].monomers
            rg_i = fmm.ranges[i]
            H_i = zeros(ComplexF64, length(rg_i), K)
            if locals !== nothing && fmm.active_dn[lid]
                _apply_factored_translator!(H_i, fmm.m2m_monomer[i], locals[lid];
                    reverse_dir = true)
            end
            for j in fmm.near_pairs[i]
                rg_j = fmm.ranges[j]
                if i < j
                    _apply_factored_translator!(H_i, fmm.near_tr[(i, j)], view(P, rg_j, :);
                        reverse_dir = false)
                else
                    _apply_factored_translator!(H_i, fmm.near_tr[(j, i)], view(P, rg_j, :);
                        reverse_dir = true)
                end
            end
            _apply_monomer!(view(Y, rg_i, :), fmm.ops[i], H_i;
                alpha = -one(ComplexF64), beta = one(ComplexF64))
        end
    end
    return Y
end

