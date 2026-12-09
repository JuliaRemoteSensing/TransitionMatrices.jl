# ── GPU / KA Acceleration for Multi-Particle Cluster T-Matrix (:gmres & :fmm) ─
#
# Unified 3-kernel batched O(N³) Rotation-Axial-Rotation engine powering BOTH:
#   - `_KAClusterDirectAction` (all pairwise monomer edges on GPU)
#   - `_KAClusterFMMAction`    (octree M2M -> M2L -> L2L + near-field + leaf Block-Jacobi)
# Scratch arrays are dual-tiled across both RHS columns (c_tile) and edges (e_tile)
# to strictly cap peak GPU VRAM at <= 64 MiB.

# 1. Rotate source node vectors into each edge's axial frame (ndrange = (M_src, n_e, n_c))
@kernel function _ka_cluster_rot_in_kernel!(X_rot, @Const(X_src),
        @Const(D_mat), @Const(deg_tab), @Const(ord_tab),
        @Const(src_offs), @Const(src_ords),
        @Const(edge_src), @Const(edge_tr), @Const(edge_rev), @Const(tr_skip_rot),
        e_off::Int32, c_off::Int32)
    mode_j, ei, ci = @index(Global, NTuple)
    CT = eltype(X_rot)
    @inbounds begin
        e = e_off + ei
        c = c_off + ci
        n = deg_tab[mode_j]
        s_id = edge_src[e]
        if n > src_ords[s_id]
            X_rot[mode_j, 1, ei, ci] = zero(CT)
            X_rot[mode_j, 2, ei, ci] = zero(CT)
        else
            m = ord_tab[mode_j]
            base_s = src_offs[s_id]
            deg_off = (n - Int32(1)) * (n + Int32(1))
            tid = edge_tr[e]
            if tr_skip_rot[tid] != UInt8(0)
                r0 = base_s + Int32(2) * (deg_off + m + n)
                X_rot[mode_j, 1, ei, ci] = X_src[r0 + Int32(1), c]
                X_rot[mode_j, 2, ei, ci] = X_src[r0 + Int32(2), c]
            else
                w = Int32(2) * n + Int32(1)
                col_m = m + n + Int32(1)
                am = zero(CT); an = zero(CT)
                for q in Int32(1):w
                    d_conj = conj(D_mat[q, col_m, n, tid])
                    r0 = base_s + Int32(2) * (deg_off + q - Int32(1))
                    am += d_conj * X_src[r0 + Int32(1), c]
                    an += d_conj * X_src[r0 + Int32(2), c]
                end
                X_rot[mode_j, 1, ei, ci] = am
                X_rot[mode_j, 2, ei, ci] = an
            end
        end
    end
end

# 2. Apply axial (A_m, B_m) in rotated frame (ndrange = (M_dst, n_e, n_c))
@kernel function _ka_cluster_axial_kernel!(Y_rot, @Const(X_rot),
        @Const(A_mat), @Const(B_mat), @Const(deg_tab), @Const(ord_tab),
        @Const(src_ords), @Const(dst_ords),
        @Const(edge_src), @Const(edge_dst), @Const(edge_tr),
        @Const(edge_rev), @Const(tr_axial_neg), e_off::Int32)
    mode_i, ei, ci = @index(Global, NTuple)
    CT = eltype(Y_rot)
    FT = real(CT)
    @inbounds begin
        e = e_off + ei
        ν = deg_tab[mode_i]
        d_id = edge_dst[e]
        if ν > dst_ords[d_id]
            Y_rot[mode_i, 1, ei, ci] = zero(CT)
            Y_rot[mode_i, 2, ei, ci] = zero(CT)
        else
            m = ord_tab[mode_i]
            ma = abs(m)
            ns_max = src_ords[edge_src[e]]
            tid = edge_tr[e]
            rev = edge_rev[e] != UInt8(0)
            ax_neg = tr_axial_neg[tid] != UInt8(0)
            sgn_B_m = m < Int32(0) ? -one(FT) : one(FT)
            lo = ma > Int32(1) ? ma : Int32(1)
            ym = zero(CT); yn = zero(CT)
            for n in lo:ns_max
                mj = (n - Int32(1)) * (n + Int32(1)) + m + n + Int32(1)
                xm = X_rot[mj, 1, ei, ci]
                xn = X_rot[mj, 2, ei, ci]
                par = isodd(n + ν) ? -one(FT) : one(FT)
                if rev
                    a_raw = A_mat[n, ν, ma + Int32(1), tid]
                    b_raw = B_mat[n, ν, ma + Int32(1), tid]
                    if ax_neg
                        ae = par * a_raw
                        be = (par * sgn_B_m) * b_raw
                    else
                        ae = a_raw
                        be = (-sgn_B_m) * b_raw
                    end
                else
                    a_raw = A_mat[ν, n, ma + Int32(1), tid]
                    b_raw = B_mat[ν, n, ma + Int32(1), tid]
                    if ax_neg
                        ae = par * a_raw
                        be = (-par * sgn_B_m) * b_raw
                    else
                        ae = a_raw
                        be = sgn_B_m * b_raw
                    end
                end
                ym += ae * xm + be * xn
                yn += be * xm + ae * xn
            end
            Y_rot[mode_i, 1, ei, ci] = ym
            Y_rot[mode_i, 2, ei, ci] = yn
        end
    end
end

# 3. Rotate destination back to lab frame & accumulate over each target's ascending CSR
#    incoming edges within tile [e_lo, e_hi] via binary search (ndrange = (M_dst, n_dst_nodes, n_c))
@kernel function _ka_cluster_rot_out_accum_kernel!(Y_dst, @Const(Y_rot),
        @Const(D_mat), @Const(deg_tab), @Const(ord_tab),
        @Const(dst_offs), @Const(dst_ords),
        @Const(in_offs), @Const(in_edges), @Const(edge_tr), @Const(tr_skip_rot),
        e_lo::Int32, e_hi::Int32, c_off::Int32)
    mode_i, d_id, ci = @index(Global, NTuple)
    CT = eltype(Y_dst)
    @inbounds begin
        ν = deg_tab[mode_i]
        lo = in_offs[d_id]
        hi = in_offs[d_id + Int32(1)] - Int32(1)
        if ν ≤ dst_ords[d_id] && lo ≤ hi
            # Binary search for first edge >= e_lo in sorted in_edges[lo:hi]
            l = lo
            r = hi + Int32(1)
            while l < r
                mid = l + ((r - l) >> 1)
                if in_edges[mid] < e_lo
                    l = mid + Int32(1)
                else
                    r = mid
                end
            end
            if l ≤ hi && in_edges[l] ≤ e_hi
                c = c_off + ci
                m = ord_tab[mode_i]
                row_m = m + ν + Int32(1)
                deg_off = (ν - Int32(1)) * (ν + Int32(1))
                w = Int32(2) * ν + Int32(1)
                am = zero(CT); an = zero(CT)
                idx = l
                while idx ≤ hi
                    e = in_edges[idx]
                    e > e_hi && break
                    ei = e - e_lo + Int32(1)
                    tid = edge_tr[e]
                    if tr_skip_rot[tid] != UInt8(0)
                        am += Y_rot[mode_i, 1, ei, ci]
                        an += Y_rot[mode_i, 2, ei, ci]
                    else
                        for q in Int32(1):w
                            dq = D_mat[row_m, q, ν, tid]
                            mq = deg_off + q
                            am += dq * Y_rot[mq, 1, ei, ci]
                            an += dq * Y_rot[mq, 2, ei, ci]
                        end
                    end
                    idx += Int32(1)
                end
                r0 = dst_offs[d_id] + Int32(2) * (mode_i - Int32(1))
                Y_dst[r0 + Int32(1), c] += am
                Y_dst[r0 + Int32(2), c] += an
            end
        end
    end
end

# 4. Monomer T-matrix application: Y = P - T_diag * H (diagonal Mie or dense general monomers)
@kernel function _ka_cluster_apply_monomers_kernel!(Y, @Const(P), @Const(H),
        @Const(row_monomer), @Const(row_local), @Const(mon_offs), @Const(mon_dims),
        @Const(mon_is_mie), @Const(mie_diag), @Const(dense_offs), @Const(dense_vals))
    r, c = @index(Global, NTuple)
    CT = eltype(Y)
    @inbounds begin
        mi = row_monomer[r]
        if mon_is_mie[mi] != UInt8(0)
            Y[r, c] = P[r, c] - mie_diag[r] * H[r, c]
        else
            lr = row_local[r]
            dim = mon_dims[mi]
            base_h = mon_offs[mi]
            base_d = dense_offs[mi]
            acc = zero(CT)
            for j in Int32(1):dim
                acc += dense_vals[base_d + (j - Int32(1)) * dim + lr] * H[base_h + j, c]
            end
            Y[r, c] = P[r, c] - acc
        end
    end
end

# 5. Leaf Block-Jacobi preconditioner kernel on GPU (ndrange = (d_tot, K))
@kernel function _ka_cluster_leaf_precond_kernel!(Y, @Const(X),
        @Const(row_leaf), @Const(row_leaf_pos), @Const(leaf_inv_offs),
        @Const(leaf_dims), @Const(leaf_row_map), @Const(leaf_inv_vals))
    r, c = @index(Global, NTuple)
    CT = eltype(Y)
    @inbounds begin
        li = row_leaf[r]
        lr = row_leaf_pos[r]
        dim = leaf_dims[li]
        inv_off = leaf_inv_offs[li]
        map_off = leaf_row_map[li]
        acc = zero(CT)
        for j in Int32(1):dim
            src_r = leaf_row_map[map_off + j]
            acc += leaf_inv_vals[inv_off + (j - Int32(1)) * dim + lr] * X[src_r, c]
        end
        Y[r, c] = acc
    end
end

struct _KAClusterEdgeBatch{FT, AC, AI, AU}
    n_edges::Int
    n_dst_nodes::Int
    M_src::Int
    M_dst::Int
    D_mat::AC       # (2N+1, 2N+1, N, n_trs)
    A_mat::AC       # (N, N, N+1, n_trs)
    B_mat::AC       # (N, N, N+1, n_trs)
    deg_src::AI
    ord_src::AI
    deg_dst::AI
    ord_dst::AI
    src_offs::AI    # 0-based row offsets
    src_ords::AI
    dst_offs::AI    # 0-based row offsets
    dst_ords::AI
    edge_src::AI
    edge_dst::AI
    edge_tr::AI
    edge_rev::AU
    tr_skip_rot::AU
    tr_axial_neg::AU
    in_offs::AI     # target CSR offsets
    in_edges::AI    # target CSR edge indices (ascending per target)
end

function _ka_mode_tables(N::Int)
    M = N * (N + 2)
    degs = Vector{Int32}(undef, M)
    ords = Vector{Int32}(undef, M)
    idx = 0
    for n in 1:N, m in (-n):n
        idx += 1
        degs[idx] = Int32(n)
        ords[idx] = Int32(m)
    end
    return degs, ords
end

function _ka_upload_edge_batch(ka::KernelAbstractions.Backend, ::Type{FT},
        trs::Vector{_FactoredTranslator},
        edges::Vector{Tuple{Int, Int, Int, Bool}}, # (src_id, dst_id, tr_idx, rev)
        src_offs_h::Vector{Int32}, src_ords_h::Vector{Int32},
        dst_offs_h::Vector{Int32}, dst_ords_h::Vector{Int32}) where {FT <: AbstractFloat}
    CT = Complex{FT}
    n_trs = length(trs)
    n_edges = length(edges)
    n_dst = length(dst_ords_h)

    # Size batch dimensions strictly from ACTIVE endpoints of `edges` (not unused boxes!)
    if isempty(edges)
        N_src_max = 1
        N_dst_max = 1
    else
        N_src_max = maximum(Int(src_ords_h[e[1]]) for e in edges)
        N_dst_max = maximum(Int(dst_ords_h[e[2]]) for e in edges)
    end
    N_max = max(N_src_max, N_dst_max)

    D_h = zeros(CT, 2 * N_max + 1, 2 * N_max + 1, N_max, max(1, n_trs))
    A_h = zeros(CT, N_max, N_max, N_max + 1, max(1, n_trs))
    B_h = zeros(CT, N_max, N_max, N_max + 1, max(1, n_trs))
    skip_rot_h = zeros(UInt8, max(1, n_trs))
    ax_neg_h = zeros(UInt8, max(1, n_trs))

    for (tid, tr) in enumerate(trs)
        if tr.is_axial_pos || tr.is_axial_neg
            skip_rot_h[tid] = UInt8(1)
            ax_neg_h[tid] = tr.is_axial_neg ? UInt8(1) : UInt8(0)
        else
            D_src_or_dst = length(tr.D_dst) ≥ length(tr.D_src) ? tr.D_dst : tr.D_src
            n_lim = min(N_max, length(D_src_or_dst))
            for n in 1:n_lim
                w = 2n + 1
                D_h[1:w, 1:w, n, tid] .= CT.(D_src_or_dst[n])
            end
        end
        m_lim = min(N_max, length(tr.A_pos) - 1)
        for m in 0:m_lim
            lo = max(1, m)
            Am = tr.A_pos[m + 1]
            Bm = tr.B_pos[m + 1]
            nd = min(size(Am, 1), N_max - lo + 1)
            ns = min(size(Am, 2), N_max - lo + 1)
            @inbounds for j in 1:ns, i in 1:nd
                av = CT(Am[i, j])
                bv = CT(Bm[i, j])
                if !(isfinite(av) && isfinite(bv))
                    throw(ArgumentError(
                        "Cluster translation coefficient overflowed $FT precision (translator #$tid, m=$m, ν=$(lo+i-1), n=$(lo+j-1)); use a Float64 GPU backend (CUDA/AMDGPU) or CPUBackend()"))
                end
                A_h[lo + i - 1, lo + j - 1, m + 1, tid] = av
                B_h[lo + i - 1, lo + j - 1, m + 1, tid] = bv
            end
        end
    end

    e_src = Int32[e[1] for e in edges]
    e_dst = Int32[e[2] for e in edges]
    e_tr  = Int32[e[3] for e in edges]
    e_rev = UInt8[e[4] ? UInt8(1) : UInt8(0) for e in edges]
    if isempty(edges)
        e_src = Int32[1]; e_dst = Int32[1]; e_tr = Int32[1]; e_rev = UInt8[0]
    end

    # Target-CSR incoming edge lists (emitted in strictly ascending edge order per target)
    buckets = [Int32[] for _ in 1:n_dst]
    for (ei, e) in enumerate(edges)
        push!(buckets[e[2]], Int32(ei))
    end
    in_offs_h = Vector{Int32}(undef, n_dst + 1)
    in_edges_h = Vector{Int32}(undef, max(1, n_edges))
    cur = Int32(1)
    for d in 1:n_dst
        in_offs_h[d] = cur
        for ei in buckets[d]
            in_edges_h[cur] = ei
            cur += Int32(1)
        end
    end
    in_offs_h[n_dst + 1] = cur

    deg_s, ord_s = _ka_mode_tables(N_src_max)
    deg_d, ord_d = _ka_mode_tables(N_dst_max)

    D_d = _ka_upload(ka, D_h)
    is_d = _ka_upload(ka, deg_s)
    sr_d = _ka_upload(ka, skip_rot_h)
    return _KAClusterEdgeBatch{FT, typeof(D_d), typeof(is_d), typeof(sr_d)}(
        n_edges, n_dst, N_src_max * (N_src_max + 2), N_dst_max * (N_dst_max + 2),
        D_d, _ka_upload(ka, A_h), _ka_upload(ka, B_h),
        is_d, _ka_upload(ka, ord_s), _ka_upload(ka, deg_d), _ka_upload(ka, ord_d),
        _ka_upload(ka, src_offs_h), _ka_upload(ka, src_ords_h),
        _ka_upload(ka, dst_offs_h), _ka_upload(ka, dst_ords_h),
        _ka_upload(ka, e_src), _ka_upload(ka, e_dst), _ka_upload(ka, e_tr),
        _ka_upload(ka, e_rev), sr_d, _ka_upload(ka, ax_neg_h),
        _ka_upload(ka, in_offs_h), _ka_upload(ka, in_edges_h))
end

function _ka_apply_edge_batch!(ka::KernelAbstractions.Backend, ::Type{FT},
        Y_dst, batch::_KAClusterEdgeBatch{FT}, X_src) where {FT <: AbstractFloat}
    batch.n_edges == 0 && return Y_dst
    CT = Complex{FT}
    K = size(X_src, 2)
    budget = 64 * 1024 * 1024
    bytes_per_edge_col = sizeof(CT) * 2 * (batch.M_src + batch.M_dst)
    # Dual tiling: tile RHS columns if even 1 full-width edge exceeds 64 MiB, then tile edges
    c_tile = clamp(fld(budget, max(1, bytes_per_edge_col)), 1, K)
    e_tile = clamp(fld(budget, max(1, bytes_per_edge_col * c_tile)), 1, batch.n_edges)
    X_rot = allocate(ka, CT, batch.M_src, 2, e_tile, c_tile)
    Y_rot = allocate(ka, CT, batch.M_dst, 2, e_tile, c_tile)

    for c_first in 1:c_tile:K
        n_c = min(c_tile, K - c_first + 1)
        c_off = Int32(c_first - 1)
        for e_first in 1:e_tile:batch.n_edges
            n_e = min(e_tile, batch.n_edges - e_first + 1)
            e_off = Int32(e_first - 1)
            _ka_cluster_rot_in_kernel!(ka)(X_rot, X_src, batch.D_mat,
                batch.deg_src, batch.ord_src, batch.src_offs, batch.src_ords,
                batch.edge_src, batch.edge_tr, batch.edge_rev, batch.tr_skip_rot,
                e_off, c_off; ndrange = (batch.M_src, n_e, n_c))
            _ka_cluster_axial_kernel!(ka)(Y_rot, X_rot, batch.A_mat, batch.B_mat,
                batch.deg_dst, batch.ord_dst, batch.src_ords, batch.dst_ords,
                batch.edge_src, batch.edge_dst, batch.edge_tr, batch.edge_rev,
                batch.tr_axial_neg, e_off; ndrange = (batch.M_dst, n_e, n_c))
            _ka_cluster_rot_out_accum_kernel!(ka)(Y_dst, Y_rot, batch.D_mat,
                batch.deg_dst, batch.ord_dst, batch.dst_offs, batch.dst_ords,
                batch.in_offs, batch.in_edges, batch.edge_tr, batch.tr_skip_rot,
                Int32(e_first), Int32(e_first + n_e - 1), c_off;
                ndrange = (batch.M_dst, batch.n_dst_nodes, n_c))
        end
    end
    return Y_dst
end

struct _KAClusterMonomers{FT, AV, AI, AU}
    d_tot::Int
    row_monomer::AI
    row_local::AI
    mon_offs::AI
    mon_dims::AI
    mon_is_mie::AU
    mie_diag::AV
    dense_offs::AI
    dense_vals::AV
end

function _ka_upload_monomers(ka::KernelAbstractions.Backend, ::Type{FT},
        ops::Vector{_MonomerOp}, ranges::Vector{UnitRange{Int}}) where {FT <: AbstractFloat}
    CT = Complex{FT}
    Np = length(ops)
    d_tot = last(ranges[end])
    row_mon = Vector{Int32}(undef, d_tot)
    row_loc = Vector{Int32}(undef, d_tot)
    mon_offs = Int32[Int32(first(rg) - 1) for rg in ranges]
    mon_dims = Int32[Int32(op.dim) for op in ops]
    mon_mie = UInt8[op.kind === :mie ? UInt8(1) : UInt8(0) for op in ops]
    mie_diag = zeros(CT, d_tot)
    dense_offs = zeros(Int32, Np)
    tot_dense = sum(op -> op.kind === :mie ? 0 : op.dim * op.dim, ops; init = 0)
    dense_vals = zeros(CT, max(1, tot_dense))
    cur_d = 0
    for i in 1:Np
        rg = ranges[i]
        for (lr, r) in enumerate(rg)
            row_mon[r] = Int32(i)
            row_loc[r] = Int32(lr)
        end
        if ops[i].kind === :mie
            mie_diag[rg] .= CT.(ops[i].diag)
        else
            dense_offs[i] = Int32(cur_d)
            len = ops[i].dim * ops[i].dim
            dense_vals[(cur_d + 1):(cur_d + len)] .= CT.(vec(ops[i].dense))
            cur_d += len
        end
    end
    md_d = _ka_upload(ka, mie_diag)
    rm_d = _ka_upload(ka, row_mon)
    mm_d = _ka_upload(ka, mon_mie)
    return _KAClusterMonomers{FT, typeof(md_d), typeof(rm_d), typeof(mm_d)}(
        d_tot, rm_d, _ka_upload(ka, row_loc), _ka_upload(ka, mon_offs),
        _ka_upload(ka, mon_dims), mm_d, md_d, _ka_upload(ka, dense_offs),
        _ka_upload(ka, dense_vals))
end

struct _KAClusterDirectAction{B, FT, EB, MN}
    ka_backend::B
    d_tot::Int
    batch::EB
    monomers::MN
end

function TransitionMatrices._ka_build_cluster_direct_action(bk::KABackend{B, FT},
        cpu_act::_ClusterDirectAction) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    offs = Int32[Int32(first(rg) - 1) for rg in cpu_act.ranges]
    ords = Int32[Int32(op.N) for op in cpu_act.ops]
    trs = _FactoredTranslator[]
    edges = Tuple{Int, Int, Int, Bool}[]
    for ((i, j), tr) in cpu_act.pair_tr
        push!(trs, tr)
        tid = length(trs)
        push!(edges, (j, i, tid, false))
        push!(edges, (i, j, tid, true))
    end
    batch = _ka_upload_edge_batch(ka, FT, trs, edges, offs, ords, offs, ords)
    mon = _ka_upload_monomers(ka, FT, cpu_act.ops, cpu_act.ranges)
    return _KAClusterDirectAction{B, FT, typeof(batch), typeof(mon)}(ka, mon.d_tot, batch, mon)
end

function (act::_KAClusterDirectAction{B, FT})(P_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = act.ka_backend
    CT = Complex{FT}
    K = size(P_host, 2)
    P_dev = _ka_upload(ka, CT.(P_host))
    H_dev = KernelAbstractions.zeros(ka, CT, act.d_tot, K)
    Y_dev = allocate(ka, CT, act.d_tot, K)
    _ka_apply_edge_batch!(ka, FT, H_dev, act.batch, P_dev)
    mon = act.monomers
    _ka_cluster_apply_monomers_kernel!(ka)(Y_dev, P_dev, H_dev,
        mon.row_monomer, mon.row_local, mon.mon_offs, mon.mon_dims,
        mon.mon_is_mie, mon.mie_diag, mon.dense_offs, mon.dense_vals;
        ndrange = (act.d_tot, K))
    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end

struct _KAClusterLeafPrecond{B, FT, AV, AI}
    ka_backend::B
    d_tot::Int
    row_leaf::AI
    row_leaf_pos::AI
    leaf_inv_offs::AI
    leaf_dims::AI
    leaf_row_map::AI
    leaf_inv_vals::AV
end

function (P::_KAClusterLeafPrecond{B, FT})(X_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = P.ka_backend
    CT = Complex{FT}
    K = size(X_host, 2)
    X_dev = _ka_upload(ka, CT.(X_host))
    Y_dev = allocate(ka, CT, P.d_tot, K)
    _ka_cluster_leaf_precond_kernel!(ka)(Y_dev, X_dev,
        P.row_leaf, P.row_leaf_pos, P.leaf_inv_offs, P.leaf_dims,
        P.leaf_row_map, P.leaf_inv_vals;
        ndrange = (P.d_tot, K))
    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end

struct _KAClusterFMMAction{B, FT, EB, MN, PR}
    ka_backend::B
    has_far::Bool
    d_tot::Int
    box_d_tot::Int
    m2m_leaf::EB
    m2m_levels::Vector{EB}   # bottom-up level batches
    m2l_batch::EB
    l2l_levels::Vector{EB}   # top-down level batches
    l2l_leaf::EB
    near_batch::EB
    monomers::MN
    precond::PR
end

function TransitionMatrices._ka_build_cluster_fmm_action(bk::KABackend{B, FT},
        cpu_fmm::_ClusterFMMAction) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    n_boxes = length(cpu_fmm.nodes)
    has_far = cpu_fmm.has_far

    mon_offs = Int32[Int32(first(rg) - 1) for rg in cpu_fmm.ranges]
    mon_ords = Int32[Int32(op.N) for op in cpu_fmm.ops]

    # 1. Near-field monomer batch (always built)
    near_trs = _FactoredTranslator[]
    near_edges = Tuple{Int, Int, Int, Bool}[]
    for ((a, b), tr) in cpu_fmm.near_tr
        push!(near_trs, tr)
        tid = length(near_trs)
        push!(near_edges, (b, a, tid, false))
        push!(near_edges, (a, b, tid, true))
    end
    near_batch = _ka_upload_edge_batch(ka, FT, near_trs, near_edges,
        mon_offs, mon_ords, mon_offs, mon_ords)
    EBType = typeof(near_batch)

    # 2. Far-field M2M / M2L / L2L batches (only active boxes & directed recorded edges!)
    if has_far
        box_ords = Int32[(cpu_fmm.active_up[id] || cpu_fmm.active_dn[id]) ?
                         Int32(cpu_fmm.nodes[id].order) : Int32(0) for id in 1:n_boxes]
        box_offs = zeros(Int32, n_boxes)
        cur_b = 0
        for id in 1:n_boxes
            if cpu_fmm.active_up[id] || cpu_fmm.active_dn[id]
                box_offs[id] = Int32(cur_b)
                cur_b += 2 * cpu_fmm.nodes[id].order * (cpu_fmm.nodes[id].order + 2)
            end
        end
        box_d_tot = cur_b

        # Active monomer <-> leaf batches
        m2m_leaf_trs = _FactoredTranslator[]
        m2m_leaf_edges = Tuple{Int, Int, Int, Bool}[]
        l2l_leaf_trs = _FactoredTranslator[]
        l2l_leaf_edges = Tuple{Int, Int, Int, Bool}[]
        for lid in cpu_fmm.leaf_ids
            if cpu_fmm.active_up[lid]
                for i in cpu_fmm.nodes[lid].monomers
                    push!(m2m_leaf_trs, cpu_fmm.m2m_monomer[i])
                    push!(m2m_leaf_edges, (i, lid, length(m2m_leaf_trs), false))
                end
            end
            if cpu_fmm.active_dn[lid]
                for i in cpu_fmm.nodes[lid].monomers
                    push!(l2l_leaf_trs, cpu_fmm.m2m_monomer[i])
                    push!(l2l_leaf_edges, (lid, i, length(l2l_leaf_trs), true))
                end
            end
        end
        m2m_leaf = _ka_upload_edge_batch(ka, FT, m2m_leaf_trs, m2m_leaf_edges,
            mon_offs, mon_ords, box_offs, box_ords)
        l2l_leaf = _ka_upload_edge_batch(ka, FT, l2l_leaf_trs, l2l_leaf_edges,
            box_offs, box_ords, mon_offs, mon_ords)

        # Level-by-level active internal M2M / L2L batches
        depth_of = zeros(Int, n_boxes)
        for id in cpu_fmm.preorder
            pid = cpu_fmm.nodes[id].parent
            depth_of[id] = pid == 0 ? 0 : depth_of[pid] + 1
        end
        max_depth = maximum(depth_of)
        m2m_levels = EBType[]
        l2l_levels = EBType[]
        for lvl in max_depth:-1:1
            trs_l = _FactoredTranslator[]
            e_up = Tuple{Int, Int, Int, Bool}[]
            for id in 1:n_boxes
                depth_of[id] == lvl || continue
                pid = cpu_fmm.nodes[id].parent
                (pid != 0 && cpu_fmm.active_up[id] && cpu_fmm.active_up[pid]) || continue
                push!(trs_l, cpu_fmm.m2m_child[id])
                push!(e_up, (id, pid, length(trs_l), false))
            end
            isempty(e_up) && continue
            push!(m2m_levels, _ka_upload_edge_batch(ka, FT, trs_l, e_up,
                box_offs, box_ords, box_offs, box_ords))
        end
        for lvl in 1:max_depth
            trs_l = _FactoredTranslator[]
            e_dn = Tuple{Int, Int, Int, Bool}[]
            for id in 1:n_boxes
                depth_of[id] == lvl || continue
                pid = cpu_fmm.nodes[id].parent
                (pid != 0 && cpu_fmm.active_dn[id] && cpu_fmm.active_dn[pid]) || continue
                push!(trs_l, cpu_fmm.m2m_child[id])
                push!(e_dn, (pid, id, length(trs_l), true))
            end
            isempty(e_dn) && continue
            push!(l2l_levels, _ka_upload_edge_batch(ka, FT, trs_l, e_dn,
                box_offs, box_ords, box_offs, box_ords))
        end

        # M2L: emit ONLY the exact directed edges recorded in `node.far_boxes`!
        m2l_trs = _FactoredTranslator[]
        m2l_pair_to_tid = Dict{Tuple{Int, Int}, Int}()
        m2l_edges = Tuple{Int, Int, Int, Bool}[]
        for node in cpu_fmm.nodes
            dst_id = node.id
            for src_id in node.far_boxes
                key = minmax(dst_id, src_id)
                tid = get!(m2l_pair_to_tid, key) do
                    push!(m2l_trs, cpu_fmm.m2l_tr[key])
                    length(m2l_trs)
                end
                rev = dst_id > src_id
                push!(m2l_edges, (src_id, dst_id, tid, rev))
            end
        end
        m2l_batch = _ka_upload_edge_batch(ka, FT, m2l_trs, m2l_edges,
            box_offs, box_ords, box_offs, box_ords)
    else
        box_d_tot = 0
        m2m_leaf = near_batch
        l2l_leaf = near_batch
        m2l_batch = near_batch
        m2m_levels = EBType[]
        l2l_levels = EBType[]
    end

    # 3. Monomers & pre-inverted GPU leaf Block-Jacobi preconditioner
    mon = _ka_upload_monomers(ka, FT, cpu_fmm.ops, cpu_fmm.ranges)
    pc_cpu = cpu_fmm.precond
    n_leaves = length(pc_cpu.leaf_monomers)
    row_leaf = Vector{Int32}(undef, mon.d_tot)
    row_leaf_pos = Vector{Int32}(undef, mon.d_tot)
    leaf_dims = Vector{Int32}(undef, n_leaves)
    leaf_inv_offs = Vector{Int32}(undef, n_leaves)
    leaf_row_map = Vector{Int32}(undef, n_leaves + mon.d_tot)
    tot_inv = 0
    cur_map = n_leaves
    for li in 1:n_leaves
        leaf_row_map[li] = Int32(cur_map)
        dim = 0
        for mi in pc_cpu.leaf_monomers[li]
            for r in pc_cpu.monomer_ranges[mi]
                dim += 1
                cur_map += 1
                leaf_row_map[cur_map] = Int32(r)
                row_leaf[r] = Int32(li)
                row_leaf_pos[r] = Int32(dim)
            end
        end
        leaf_dims[li] = Int32(dim)
        leaf_inv_offs[li] = Int32(tot_inv)
        tot_inv += dim * dim
    end
    leaf_inv_vals = Vector{CT}(undef, max(1, tot_inv))
    for li in 1:n_leaves
        dim = Int(leaf_dims[li])
        inv_blk = pc_cpu.leaf_lu[li] \ Matrix{ComplexF64}(I, dim, dim)
        off = Int(leaf_inv_offs[li])
        leaf_inv_vals[(off + 1):(off + dim * dim)] .= CT.(vec(inv_blk))
    end
    liv_d = _ka_upload(ka, leaf_inv_vals)
    rl_d = _ka_upload(ka, row_leaf)
    precond = _KAClusterLeafPrecond{B, FT, typeof(liv_d), typeof(rl_d)}(
        ka, mon.d_tot, rl_d, _ka_upload(ka, row_leaf_pos),
        _ka_upload(ka, leaf_inv_offs), _ka_upload(ka, leaf_dims),
        _ka_upload(ka, leaf_row_map), liv_d)

    return _KAClusterFMMAction{B, FT, EBType, typeof(mon), typeof(precond)}(
        ka, has_far, mon.d_tot, box_d_tot, m2m_leaf, m2m_levels, m2l_batch, l2l_levels,
        l2l_leaf, near_batch, mon, precond)
end

function (fmm::_KAClusterFMMAction{B, FT})(P_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = fmm.ka_backend
    CT = Complex{FT}
    K = size(P_host, 2)
    P_dev = _ka_upload(ka, CT.(P_host))
    H_dev = KernelAbstractions.zeros(ka, CT, fmm.d_tot, K)
    Y_dev = allocate(ka, CT, fmm.d_tot, K)

    if fmm.has_far
        M_dev = KernelAbstractions.zeros(ka, CT, fmm.box_d_tot, K)
        L_dev = KernelAbstractions.zeros(ka, CT, fmm.box_d_tot, K)
        _ka_apply_edge_batch!(ka, FT, M_dev, fmm.m2m_leaf, P_dev)
        for lvl_batch in fmm.m2m_levels
            _ka_apply_edge_batch!(ka, FT, M_dev, lvl_batch, M_dev)
        end
        _ka_apply_edge_batch!(ka, FT, L_dev, fmm.m2l_batch, M_dev)
        for lvl_batch in fmm.l2l_levels
            _ka_apply_edge_batch!(ka, FT, L_dev, lvl_batch, L_dev)
        end
        _ka_apply_edge_batch!(ka, FT, H_dev, fmm.l2l_leaf, L_dev)
    end
    _ka_apply_edge_batch!(ka, FT, H_dev, fmm.near_batch, P_dev)
    mon = fmm.monomers
    _ka_cluster_apply_monomers_kernel!(ka)(Y_dev, P_dev, H_dev,
        mon.row_monomer, mon.row_local, mon.mon_offs, mon.mon_dims,
        mon.mon_is_mie, mon.mie_diag, mon.dense_offs, mon.dense_vals;
        ndrange = (fmm.d_tot, K))

    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end
