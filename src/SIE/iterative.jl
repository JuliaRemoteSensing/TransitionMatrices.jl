# ── Matrix-Free Normalized Müller SIE, Patch-Jacobi & Block-GMRES ────────────
#
# Adapted from Guanglang Xu (2026), "Adaptive surface-integral T-matrix programs
# for irregular and internally inhomogeneous dielectric particles",
# Zenodo, doi:10.5281/zenodo.24000896 (MIT License, Copyright (c) 2026 Guanglang Xu).

using LinearAlgebra: LinearAlgebra, qr, qr!, svd, norm, UpperTriangular, ldiv!

# ── Rank-deflated restarted Block-GMRES with fixed right preconditioning ──────

function _sie_block_factor(V::Matrix{ComplexF64}, ref_norm::Float64)
    F_qr = qr(V)
    Q = Matrix(F_qr.Q)
    R = Matrix(F_qr.R)
    S_svd = svd(R)
    isempty(S_svd.S) && return Matrix{ComplexF64}(undef, size(V, 1), 0),
                               Matrix{ComplexF64}(undef, 0, size(V, 2))
    thresh = max(1e-13 * S_svd.S[1], 4.0 * eps(Float64) * ref_norm)
    k = count(>(thresh), S_svd.S)
    k == 0 && return Matrix{ComplexF64}(undef, size(V, 1), 0),
                     Matrix{ComplexF64}(undef, 0, size(V, 2))
    Q_red = Q * view(S_svd.U, :, 1:k)
    R_red = Diagonal(S_svd.S[1:k]) * view(S_svd.Vt, 1:k, :)
    return Q_red, R_red
end

function _sie_lstsq_svd(H::AbstractMatrix{ComplexF64}, rhs::AbstractMatrix{ComplexF64};
        rcond::Float64 = 1e-13)
    m, n = size(H)
    (m == 0 || n == 0) && return zeros(ComplexF64, n, size(rhs, 2))
    # Fast Householder QR path when H is well-conditioned (5-6x faster than gesdd! SVD)
    if m >= n
        F_qr = qr!(Matrix(H))
        R = F_qr.R
        rmax = 0.0
        rmin = Inf
        @inbounds for i in 1:n
            d = abs(R[i, i])
            d > rmax && (rmax = d)
            d < rmin && (rmin = d)
        end
        if rmax > 0.0 && rmin > 100.0 * rcond * rmax
            Qtb = F_qr.Q' * rhs
            return ldiv!(UpperTriangular(R), Matrix(view(Qtb, 1:n, :)))
        end
    end
    F = svd(Matrix(H))
    isempty(F.S) && return zeros(ComplexF64, n, size(rhs, 2))
    cutoff = rcond * F.S[1]
    invS = [s > cutoff ? inv(s) : 0.0 for s in F.S]
    return F.Vt' * (invS .* (F.U' * rhs))
end

function _sie_block_gmres(apply_op, B::Matrix{ComplexF64};
        precond = identity, restart::Int = 40, maxiter::Int = 200,
        tol::Float64 = 1e-8)
    restart ≥ 1 || throw(ArgumentError("gmres_restart must be ≥ 1"))
    maxiter ≥ 1 || throw(ArgumentError("gmres_maxiter must be ≥ 1"))
    (isfinite(tol) && 0.0 < tol < 1.0) || throw(ArgumentError("gmres_tol must satisfy 0 < tol < 1"))

    rows, nrhs = size(B)
    X = zeros(ComplexF64, rows, nrhs)
    b_norm = norm(B)
    b_norm == 0.0 && return X, 0, 0.0

    R = copy(B)
    rel_err = 1.0
    iters = 0

    while rel_err > tol && iters < maxiter
        cap = min(restart, maxiter - iters)
        Q0, R0 = _sie_block_factor(R, norm(R))
        r0 = size(Q0, 2)
        r0 == 0 && break

        max_cols = min(rows, r0 * (cap + 1))
        V = Matrix{ComplexF64}(undef, rows, max_cols)
        V[:, 1:r0] .= Q0
        H = zeros(ComplexF64, max_cols, max_cols)
        X_base = copy(X)

        first_col = 1
        stop_col = r0
        for stp in 1:cap
            V_blk = view(V, :, first_col:stop_col)
            W = apply_op(precond(Matrix(V_blk)))
            w_norm = norm(W)

            # Two-pass Classical Gram–Schmidt orthogonalization
            V_act = view(V, :, 1:stop_col)
            for _ in 1:2
                proj = V_act' * W
                mul!(W, V_act, proj, -one(ComplexF64), one(ComplexF64))
                H[1:stop_col, first_col:stop_col] .+= proj
            end

            Q_next, R_next = _sie_block_factor(W, w_norm)
            r_next = min(size(Q_next, 2), max_cols - stop_col)
            if r_next > 0
                H[(stop_col + 1):(stop_col + r_next), first_col:stop_col] .=
                    view(R_next, 1:r_next, :)
            end

            H_sub = view(H, 1:(stop_col + r_next), 1:stop_col)
            g_sub = zeros(ComplexF64, stop_col + r_next, nrhs)
            g_sub[1:r0, :] .= R0
            y = _sie_lstsq_svd(H_sub, g_sub)
            proj_err = norm(g_sub - H_sub * y) / b_norm
            iters += 1

            breakdown = (r_next == 0)
            do_check = (proj_err ≤ tol || breakdown || iters ≥ maxiter || stp == cap)
            if do_check
                X = X_base + precond(V_act * y)
                R = B - apply_op(X)
                rel_err = norm(R) / b_norm
                if rel_err ≤ tol || iters ≥ maxiter || breakdown || proj_err ≤ tol
                    break
                end
            end

            V[:, (stop_col + 1):(stop_col + r_next)] .= view(Q_next, :, 1:r_next)
            first_col = stop_col + 1
            stop_col += r_next
        end
    end

    if rel_err > tol
        @warn "SIE Block-GMRES reached $iters iterations with relative residual $rel_err > $tol"
    end
    return X, iters, rel_err
end

# ── Patch-Block Jacobi Right Preconditioner ──────────────────────────────────

struct _SIEPatchJacobi
    patch_lu::Vector{LinearAlgebra.LU{ComplexF64, Matrix{ComplexF64}, Vector{Int}}}
    width::Int
end

function (P::_SIEPatchJacobi)(X::AbstractMatrix{ComplexF64})
    Y = Matrix{ComplexF64}(undef, size(X))
    w = P.width
    Threads.@threads for pi in eachindex(P.patch_lu)
        rows = ((pi - 1) * w + 1):(pi * w)
        Y[rows, :] .= P.patch_lu[pi] \ view(X, rows, :)
    end
    return Y
end

struct _SIETwoInterfacePrecond
    p_out::_SIEPatchJacobi
    p_in::_SIEPatchJacobi
    d0::Int
end

function (P::_SIETwoInterfacePrecond)(X::AbstractMatrix{ComplexF64})
    Y = Matrix{ComplexF64}(undef, size(X))
    d0 = P.d0
    Y[1:d0, :] .= P.p_out(view(X, 1:d0, :))
    Y[(d0 + 1):end, :] .= P.p_in(view(X, (d0 + 1):size(X, 1), :))
    return Y
end

# ── Sparse Near-Correction + Matrix-Free Normalized Müller Operator ──────────

struct _SIENearCorrection
    patch_idx::Int
    block::Matrix{ComplexF64}   # 4 × (4 p^2): exact Duffy block minus public-rule block
end

struct _SIESingleInterfaceAction{S}
    mesh::_SIEMesh{S}
    pub::_SIEPublicRule
    k::Float64
    m_out::ComplexF64
    m_in::ComplexF64
    near_corrs::Vector{Vector{_SIENearCorrection}}
    precond::_SIEPatchJacobi
end

# Assemble ONE (target node ti, source patch pi) 4 × (4 p^2) Müller block using
# either the public Gauss–Legendre rule or Duffy polar quadrature.
function _sie_patch_muller_block(mesh::_SIEMesh, pub::_SIEPublicRule,
        ti::Int, pi::Int, k::Float64, m_out::ComplexF64, m_in::ComplexF64;
        use_duffy::Bool, near_order::Int)
    p = mesh.order
    p2 = p * p
    q2 = pub.order * pub.order
    denom = m_out * m_out + m_in * m_in
    c_e1 = 2.0 / denom
    c_e2 = (2.0im * k) / denom
    c_h1 = -im * k

    xt = mesh.positions[ti]
    nt = mesh.normals[ti]
    t1t = mesh.t1[ti]
    t2t = mesh.t2[ti]

    z3 = zero(SVector{3, ComplexF64})
    n_k1_1 = fill(z3, p2); n_k1_2 = fill(z3, p2)
    n_k2_1 = fill(z3, p2); n_k2_2 = fill(z3, p2)
    n_q_1 = fill(z3, p2);  n_q_2 = fill(z3, p2)

    if !use_duffy
        basis = pub.basis
        base_q = (pi - 1) * q2
        @inbounds for qi in 1:q2
            sidx = base_q + qi
            xs = pub.positions[sidx]
            ns = pub.normals[sidx]
            ws = pub.weights[sidx]
            r = _sie_norm3(xt - xs)
            r ≤ 1e-14 * mesh.scale_radius && continue
            gw, gd, qid, qrad = _sie_regional_radial_factors(r, k, m_out, m_in)
            k11, k12, k21, k22, q1, q2v = _sie_point_kernels(
                xt, nt, t1t, t2t, xs, ns, gw, gd, qid, qrad, r)
            for j in 1:p2
                w_bj = ws * basis[qi, j]
                n_k1_1[j] += w_bj * k11; n_k1_2[j] += w_bj * k12
                n_k2_1[j] += w_bj * k21; n_k2_2[j] += w_bj * k22
                n_q_1[j] += w_bj * q1;   n_q_2[j] += w_bj * q2v
            end
        end
    else
        patch = mesh.patches[pi]
        uo, vo = _sie_project_target(patch, xt)
        po, _, _, _, _ = _sie_eval_patch(patch, uo, vo)
        dist = _sie_norm3(po - xt)
        ratio = dist ≤ 64.0 * eps(Float64) * mesh.scale_radius ? 0.0 :
                dist / (2.0 * patch.bound_radius)
        us, vs, ws_param = _sie_duffy_rule(patch, uo, vo, near_order, ratio)
        um, hu = 0.5 * (patch.u0 + patch.u1), 0.5 * (patch.u1 - patch.u0)
        vm, hv = 0.5 * (patch.v0 + patch.v1), 0.5 * (patch.v1 - patch.v0)
        Bu = _sie_barycentric_matrix(mesh.local_nodes, [(u - um) / hu for u in us])
        Bv = _sie_barycentric_matrix(mesh.local_nodes, [(v - vm) / hv for v in vs])
        @inbounds for qi in eachindex(us)
            xs, ns, jac, _, _ = _sie_eval_patch(patch, us[qi], vs[qi])
            r = _sie_norm3(xt - xs)
            r ≤ 1e-14 * mesh.scale_radius && continue
            w_tot = ws_param[qi] * jac
            gw, gd, qid, qrad = _sie_regional_radial_factors(r, k, m_out, m_in)
            k11, k12, k21, k22, q1, q2v = _sie_point_kernels(
                xt, nt, t1t, t2t, xs, ns, gw, gd, qid, qrad, r)
            pj = 0
            for ju in 1:p
                bu = Bu[qi, ju] * w_tot
                for jv in 1:p
                    pj += 1
                    wb = bu * Bv[qi, jv]
                    n_k1_1[pj] += wb * k11; n_k1_2[pj] += wb * k12
                    n_k2_1[pj] += wb * k21; n_k2_2[pj] += wb * k22
                    n_q_1[pj] += wb * q1;   n_q_2[pj] += wb * q2v
                end
            end
        end
    end

    blk = Matrix{ComplexF64}(undef, 4, 4 * p2)
    base_node = (pi - 1) * p2
    @inbounds for j in 1:p2
        sj = base_node + j
        t1s = mesh.t1[sj]
        t2s = mesh.t2[sj]
        c1, c2, c3, c4 = 4j - 3, 4j - 2, 4j - 1, 4j

        k1_11 = _sie_dot3(n_k1_1[j], t1s); k1_12 = _sie_dot3(n_k1_1[j], t2s)
        k1_21 = _sie_dot3(n_k1_2[j], t1s); k1_22 = _sie_dot3(n_k1_2[j], t2s)
        k2_11 = _sie_dot3(n_k2_1[j], t1s); k2_12 = _sie_dot3(n_k2_1[j], t2s)
        k2_21 = _sie_dot3(n_k2_2[j], t1s); k2_22 = _sie_dot3(n_k2_2[j], t2s)
        q_11 = _sie_dot3(n_q_1[j], t1s);   q_12 = _sie_dot3(n_q_1[j], t2s)
        q_21 = _sie_dot3(n_q_2[j], t1s);   q_22 = _sie_dot3(n_q_2[j], t2s)

        blk[1, c1] = c_e1 * k1_11; blk[1, c2] = c_e1 * k1_12
        blk[2, c1] = c_e1 * k1_21; blk[2, c2] = c_e1 * k1_22
        blk[1, c3] = c_e2 * q_11;  blk[1, c4] = c_e2 * q_12
        blk[2, c3] = c_e2 * q_21;  blk[2, c4] = c_e2 * q_22

        blk[3, c1] = c_h1 * q_11;  blk[3, c2] = c_h1 * q_12
        blk[4, c1] = c_h1 * q_21;  blk[4, c2] = c_h1 * q_22
        blk[3, c3] = k2_11;        blk[3, c4] = k2_12
        blk[4, c3] = k2_21;        blk[4, c4] = k2_22
    end
    return blk
end

function _sie_build_matrix_free(mesh::_SIEMesh, k::Float64,
        m_out::ComplexF64, m_in::ComplexF64;
        public_order::Int = 8, near_order::Int = 10, near_factor::Float64 = 1.6)
    near_order ≥ 1 || throw(ArgumentError("near_order must be ≥ 1"))
    near_factor ≥ 1.0 || throw(ArgumentError("near_factor must be ≥ 1.0"))
    denom = m_out * m_out + m_in * m_in
    iszero(denom) && throw(ArgumentError("Normalized Müller form undefined at m_out² + m_in² = 0"))

    pub = _sie_public_rule(mesh, public_order)
    near_lists = _sie_near_patch_lists(mesh, near_factor)
    n_nodes = length(mesh.positions)
    n_patches = length(mesh.patches)
    p2 = mesh.order^2
    w_patch = 4 * p2

    near_corrs = [Vector{_SIENearCorrection}(undef, length(near_lists[ti])) for ti in 1:n_nodes]
    self_blocks = [zeros(ComplexF64, w_patch, w_patch) for _ in 1:n_patches]
    for pi in 1:n_patches, i in 1:w_patch
        self_blocks[pi][i, i] = one(ComplexF64)
    end

    if m_out != m_in
        Threads.@threads for ti in 1:n_nodes
            self_pi = cld(ti, p2)
            local_i = ti - (self_pi - 1) * p2
            lst = near_lists[ti]
            corrs = near_corrs[ti]
            for (idx, pi) in enumerate(lst)
                blk_duffy = _sie_patch_muller_block(mesh, pub, ti, pi, k, m_out, m_in;
                    use_duffy = true, near_order)
                blk_pub = _sie_patch_muller_block(mesh, pub, ti, pi, k, m_out, m_in;
                    use_duffy = false, near_order)
                corrs[idx] = _SIENearCorrection(pi, blk_duffy .- blk_pub)
                if pi == self_pi
                    rows = (4 * local_i - 3):(4 * local_i)
                    self_blocks[self_pi][rows, :] .+= blk_duffy
                end
            end
        end
    else
        for ti in 1:n_nodes
            empty!(near_corrs[ti])
        end
    end

    patch_lu = [lu(self_blocks[pi]) for pi in 1:n_patches]
    return _SIESingleInterfaceAction(mesh, pub, k, m_out, m_in, near_corrs,
        _SIEPatchJacobi(patch_lu, w_patch))
end

# Interpolate nodal tangent traces X (4*N_nodes × nrhs) to weighted Cartesian
# electric & magnetic densities at all public Gauss–Legendre source points.
function _sie_interpolate_weighted_densities(mesh::_SIEMesh, pub::_SIEPublicRule,
        X::AbstractMatrix{ComplexF64})
    n_patches = length(mesh.patches)
    p2 = mesh.order^2
    q2 = pub.order^2
    n_pub = n_patches * q2
    nrhs = size(X, 2)
    basis = pub.basis

    Je = Matrix{SVector{3, ComplexF64}}(undef, n_pub, nrhs)
    Jh = Matrix{SVector{3, ComplexF64}}(undef, n_pub, nrhs)
    z3 = zero(SVector{3, ComplexF64})

    Threads.@threads for pi in 1:n_patches
        base_node = (pi - 1) * p2
        base_q = (pi - 1) * q2
        # Gather nodal Cartesian traces for this patch
        ne_blk = Matrix{SVector{3, ComplexF64}}(undef, p2, nrhs)
        nh_blk = Matrix{SVector{3, ComplexF64}}(undef, p2, nrhs)
        @inbounds for j in 1:p2
            sj = base_node + j
            t1s = mesh.t1[sj]
            t2s = mesh.t2[sj]
            r1, r2, r3, r4 = 4 * sj - 3, 4 * sj - 2, 4 * sj - 1, 4 * sj
            for rhs in 1:nrhs
                ne_blk[j, rhs] = X[r1, rhs] * t1s + X[r2, rhs] * t2s
                nh_blk[j, rhs] = X[r3, rhs] * t1s + X[r4, rhs] * t2s
            end
        end
        @inbounds for qi in 1:q2
            sidx = base_q + qi
            ws = pub.weights[sidx]
            for rhs in 1:nrhs
                ae = z3
                ah = z3
                for j in 1:p2
                    b = basis[qi, j]
                    ae += b * ne_blk[j, rhs]
                    ah += b * nh_blk[j, rhs]
                end
                Je[sidx, rhs] = ws * ae
                Jh[sidx, rhs] = ws * ah
            end
        end
    end
    return Je, Jh
end

function (op::_SIESingleInterfaceAction)(X::AbstractMatrix{ComplexF64})
    Y = Matrix{ComplexF64}(X)
    op.m_out == op.m_in && return Y

    mesh = op.mesh
    pub = op.pub
    n_nodes = length(mesh.positions)
    n_pub = length(pub.positions)
    nrhs = size(X, 2)
    p2 = mesh.order^2
    w_patch = 4 * p2
    k = op.k
    m_out, m_in = op.m_out, op.m_in
    denom = m_out * m_out + m_in * m_in
    c_e1 = 2.0 / denom
    c_e2 = (2.0im * k) / denom
    c_h1 = -im * k

    Je, Jh = _sie_interpolate_weighted_densities(mesh, pub, X)

    Threads.@threads for ti in 1:n_nodes
        xt = mesh.positions[ti]
        nt = mesh.normals[ti]
        t1t = mesh.t1[ti]
        t2t = mesh.t2[ti]
        r1, r2, r3, r4 = 4 * ti - 3, 4 * ti - 2, 4 * ti - 1, 4 * ti

        acc1 = zeros(ComplexF64, nrhs)
        acc2 = zeros(ComplexF64, nrhs)
        acc3 = zeros(ComplexF64, nrhs)
        acc4 = zeros(ComplexF64, nrhs)

        # 1. Public-rule far-field action across all source points (shared kernel over nrhs)
        @inbounds for sidx in 1:n_pub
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

        # 2. Sparse near/self-patch Duffy difference corrections
        @inbounds for corr in op.near_corrs[ti]
            c0 = (corr.patch_idx - 1) * w_patch
            blk = corr.block
            for rhs in 1:nrhs
                s1 = zero(ComplexF64); s2 = zero(ComplexF64)
                s3 = zero(ComplexF64); s4 = zero(ComplexF64)
                for j in 1:w_patch
                    xj = X[c0 + j, rhs]
                    s1 += blk[1, j] * xj
                    s2 += blk[2, j] * xj
                    s3 += blk[3, j] * xj
                    s4 += blk[4, j] * xj
                end
                acc1[rhs] += s1; acc2[rhs] += s2
                acc3[rhs] += s3; acc4[rhs] += s4
            end
        end

        @inbounds for rhs in 1:nrhs
            Y[r1, rhs] += acc1[rhs]
            Y[r2, rhs] += acc2[rhs]
            Y[r3, rhs] += acc3[rhs]
            Y[r4, rhs] += acc4[rhs]
        end
    end

    return Y
end

# Matrix-free separated cross-interface action (target_mesh <- source_mesh through m_shell).
function _sie_apply_cross!(Y_tgt::AbstractMatrix{ComplexF64},
        target_mesh::_SIEMesh, source_mesh::_SIEMesh, source_pub::_SIEPublicRule,
        X_src::AbstractMatrix{ComplexF64}, k::Float64, m_shell::ComplexF64,
        target_m_out::ComplexF64, target_m_in::ComplexF64, sgn::Float64)
    n_t = length(target_mesh.positions)
    n_pub = length(source_pub.positions)
    nrhs = size(X_src, 2)
    denom = target_m_out * target_m_out + target_m_in * target_m_in
    ms2 = m_shell * m_shell
    scale = 2.0 * ms2 / denom
    c_e1 = sgn * scale
    c_e2 = sgn * scale * (im * k)
    c_h1 = sgn * (-im * k * ms2)
    c_h2 = sgn

    Je, Jh = _sie_interpolate_weighted_densities(source_mesh, source_pub, X_src)

    Threads.@threads for ti in 1:n_t
        xt = target_mesh.positions[ti]
        nt = target_mesh.normals[ti]
        t1t = target_mesh.t1[ti]
        t2t = target_mesh.t2[ti]
        r1, r2, r3, r4 = 4 * ti - 3, 4 * ti - 2, 4 * ti - 1, 4 * ti

        acc1 = zeros(ComplexF64, nrhs)
        acc2 = zeros(ComplexF64, nrhs)
        acc3 = zeros(ComplexF64, nrhs)
        acc4 = zeros(ComplexF64, nrhs)

        @inbounds for sidx in 1:n_pub
            xs = source_pub.positions[sidx]
            ns = source_pub.normals[sidx]
            r = _sie_norm3(xt - xs)
            gw, gd, qid, qrad = _sie_cross_radial_factors(r, k, m_shell)
            k11, k12, _, _, q1, q2v = _sie_point_kernels(
                xt, nt, t1t, t2t, xs, ns, gw, gd, qid, qrad, r)
            for rhs in 1:nrhs
                je = Je[sidx, rhs]
                jh = Jh[sidx, rhs]
                acc1[rhs] += c_e1 * _sie_dot3(k11, je) + c_e2 * _sie_dot3(q1, jh)
                acc2[rhs] += c_e1 * _sie_dot3(k12, je) + c_e2 * _sie_dot3(q2v, jh)
                acc3[rhs] += c_h1 * _sie_dot3(q1, je) + c_h2 * _sie_dot3(k11, jh)
                acc4[rhs] += c_h1 * _sie_dot3(q2v, je) + c_h2 * _sie_dot3(k12, jh)
            end
        end

        @inbounds for rhs in 1:nrhs
            Y_tgt[r1, rhs] += acc1[rhs]
            Y_tgt[r2, rhs] += acc2[rhs]
            Y_tgt[r3, rhs] += acc3[rhs]
            Y_tgt[r4, rhs] += acc4[rhs]
        end
    end
    return Y_tgt
end

struct _SIETwoInterfaceAction{S1, S2}
    out_op::_SIESingleInterfaceAction{S1}
    in_op::_SIESingleInterfaceAction{S2}
    out_cross_pub::_SIEPublicRule
    in_cross_pub::_SIEPublicRule
    k::Float64
    m_shell::ComplexF64
    m_core::ComplexF64
    d0::Int
    precond::_SIETwoInterfacePrecond
end

function (op::_SIETwoInterfaceAction)(X::AbstractMatrix{ComplexF64})
    d0 = op.d0
    X_out = view(X, 1:d0, :)
    X_in = view(X, (d0 + 1):size(X, 1), :)
    Y = Matrix{ComplexF64}(undef, size(X))
    Y_out = view(Y, 1:d0, :)
    Y_in = view(Y, (d0 + 1):size(X, 1), :)
    Y_out .= op.out_op(X_out)
    Y_in .= op.in_op(X_in)
    _sie_apply_cross!(Y_out, op.out_op.mesh, op.in_op.mesh, op.in_cross_pub,
        X_in, op.k, op.m_shell, one(ComplexF64), op.m_shell, -1.0)
    _sie_apply_cross!(Y_in, op.in_op.mesh, op.out_op.mesh, op.out_cross_pub,
        X_out, op.k, op.m_shell, op.m_shell, op.m_core, 1.0)
    return Y
end

# ── Mixed-Precision LU (ComplexF32 factorization + ComplexF64 refinement) ────

struct _SIEMixedLU
    A64::Matrix{ComplexF64}
    F32::LinearAlgebra.LU{ComplexF32, Matrix{ComplexF32}, Vector{Int}}
end

function _sie_build_mixed_lu(A64::Matrix{ComplexF64})
    F32 = lu(ComplexF32.(A64))
    return _SIEMixedLU(A64, F32)
end

function _sie_solve_rhs(M::_SIEMixedLU, rhs::Matrix{ComplexF64};
        gmres_tol::Float64 = 1e-12, gmres_restart::Int = 40,
        gmres_maxiter::Int = 200, block_size::Int = 16)
    b_norm = norm(rhs)
    b_norm == 0.0 && return zeros(ComplexF64, size(rhs))
    X = ComplexF64.(M.F32 \ ComplexF32.(rhs))
    R = rhs - M.A64 * X
    tol = min(gmres_tol, 1e-12)
    for _ in 1:8
        norm(R) / b_norm ≤ tol && break
        dX = ComplexF64.(M.F32 \ ComplexF32.(R))
        X .+= dX
        R = rhs - M.A64 * X
    end
    return X
end

# Unified solve helper dispatching between dense LU, mixed-precision LU, and
# matrix-free chunked Block-GMRES with Patch-Jacobi right preconditioning.
function _sie_solve_rhs(F_lu::LinearAlgebra.LU, rhs::Matrix{ComplexF64};
        gmres_tol::Float64 = 1e-8, gmres_restart::Int = 40,
        gmres_maxiter::Int = 200, block_size::Int = 16)
    return F_lu \ rhs
end

function _sie_solve_rhs(op, rhs::Matrix{ComplexF64};
        gmres_tol::Float64 = 1e-8, gmres_restart::Int = 40,
        gmres_maxiter::Int = 200, block_size::Int = 16)
    block_size ≥ 1 || throw(ArgumentError("block_size must be ≥ 1"))
    rows, ncols = size(rhs)
    sol = Matrix{ComplexF64}(undef, rows, ncols)
    for first in 1:block_size:ncols
        last = min(first + block_size - 1, ncols)
        blk = Matrix{ComplexF64}(view(rhs, :, first:last))
        X_blk, _, _ = _sie_block_gmres(op, blk; precond = op.precond,
            restart = gmres_restart, maxiter = gmres_maxiter, tol = gmres_tol)
        sol[:, first:last] .= X_blk
    end
    return sol
end
