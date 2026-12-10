# ── Dense Normalized Müller Surface Integral Operator Assembly ───────────────
#
# Assembles the 4N×4N single-interface normalized Müller operator (with Duffy
# polar-graded self/near-patch singular quadrature corrections) and the
# separated two-interface coupling blocks for CoreShellShape.

function _sie_assemble_self_block(mesh::_SIEMesh{S, RTM}, k::Real,
        m_out::Complex, m_in::Complex;
        public_order::Int = 8, near_order::Int = 10, near_factor::Float64 = 1.6) where {S, RTM}
    near_order ≥ 1 || throw(ArgumentError("near_order must be ≥ 1"))
    near_factor ≥ 1.0 || throw(ArgumentError("near_factor must be ≥ 1.0"))
    n_nodes = length(mesh.positions)
    n_patches = length(mesh.patches)
    p = mesh.order
    p2 = p * p
    q2 = public_order * public_order

    RT = float(promote_type(RTM, typeof(k), real(typeof(m_out)), real(typeof(m_in))))
    CT = Complex{RT}
    kT = RT(k)
    mo = CT(m_out)
    mi = CT(m_in)

    A = zeros(CT, 4 * n_nodes, 4 * n_nodes)
    @inbounds for i in 1:(4 * n_nodes)
        A[i, i] = one(CT)
    end
    mo == mi && return A

    denom = mo * mo + mi * mi
    iszero(denom) && throw(ArgumentError("Normalized Müller form undefined at m_out² + m_in² = 0"))
    c_e1 = 2.0 / denom
    c_e2 = (2.0im * kT) / denom
    c_h1 = -im * kT

    pub = _sie_public_rule(mesh, public_order)
    near_lists = _sie_near_patch_lists(mesh, near_factor)
    near_sets = [Set(lst) for lst in near_lists]
    basis = pub.basis

    # Precompute 1D Chebyshev nodes for barycentric evaluation on Duffy points
    lnodes = mesh.local_nodes
    inv_2 = 0.5

    Threads.@threads for ti in 1:n_nodes
        xt = mesh.positions[ti]
        nt = mesh.normals[ti]
        t1t = mesh.t1[ti]
        t2t = mesh.t2[ti]
        near_set = near_sets[ti]
        r1, r2, r3, r4 = 4 * ti - 3, 4 * ti - 2, 4 * ti - 1, 4 * ti

        # Workspace for accumulating one patch's (3 kernels × 2 target tangents × 3 cart) at p2 local nodes
        n_k1_1 = Vector{SVector{3, CT}}(undef, p2)
        n_k1_2 = Vector{SVector{3, CT}}(undef, p2)
        n_k2_1 = Vector{SVector{3, CT}}(undef, p2)
        n_k2_2 = Vector{SVector{3, CT}}(undef, p2)
        n_q_1 = Vector{SVector{3, CT}}(undef, p2)
        n_q_2 = Vector{SVector{3, CT}}(undef, p2)
        z3 = zero(SVector{3, CT})

        for pi in 1:n_patches
            fill!(n_k1_1, z3); fill!(n_k1_2, z3)
            fill!(n_k2_1, z3); fill!(n_k2_2, z3)
            fill!(n_q_1, z3); fill!(n_q_2, z3)

            if !(pi in near_set)
                # Far patch: public Gauss–Legendre quadrature projected onto Chebyshev nodes
                base_q = (pi - 1) * q2
                @inbounds for qi in 1:q2
                    sidx = base_q + qi
                    xs = pub.positions[sidx]
                    ns = pub.normals[sidx]
                    ws = pub.weights[sidx]
                    r = _sie_norm3(xt - xs)
                    gw, gd, qid, qrad = _sie_regional_radial_factors(r, kT, mo, mi)
                    k11, k12, k21, k22, q1, q2v = _sie_point_kernels(
                        xt, nt, t1t, t2t, xs, ns, gw, gd, qid, qrad, r)
                    for j in 1:p2
                        w_bj = ws * basis[qi, j]
                        n_k1_1[j] += w_bj * k11
                        n_k1_2[j] += w_bj * k12
                        n_k2_1[j] += w_bj * k21
                        n_k2_2[j] += w_bj * k22
                        n_q_1[j] += w_bj * q1
                        n_q_2[j] += w_bj * q2v
                    end
                end
            else
                # Self or near patch: Duffy polar-graded quadrature directly around projected target
                patch = mesh.patches[pi]
                uo, vo = _sie_project_target(patch, xt)
                po, _, _ = _sie_eval_patch_pos_n_jac(patch, uo, vo)
                dist = _sie_norm3(_sie_primal3(po) - _sie_primal3(xt))
                ratio = dist ≤ 64.0 * eps(Float64) * mesh.scale_radius ? 0.0 :
                        dist / (2.0 * patch.bound_radius)
                us, vs, ws_param = _sie_duffy_rule(patch, uo, vo, near_order, ratio)
                # Map (u, v) to reference [-1, 1]² and evaluate 1D barycentric weights
                um, hu = inv_2 * (patch.u0 + patch.u1), inv_2 * (patch.u1 - patch.u0)
                vm, hv = inv_2 * (patch.v0 + patch.v1), inv_2 * (patch.v1 - patch.v0)
                lu_q = [(u - um) / hu for u in us]
                lv_q = [(v - vm) / hv for v in vs]
                Bu = _sie_barycentric_matrix(lnodes, lu_q)
                Bv = _sie_barycentric_matrix(lnodes, lv_q)

                @inbounds for qi in eachindex(us)
                    xs, ns, jac = _sie_eval_patch_pos_n_jac(patch, us[qi], vs[qi])
                    r = _sie_norm3(xt - xs)
                    _sie_primal(r) ≤ 1e-14 * mesh.scale_radius && continue
                    w_tot = ws_param[qi] * jac
                    gw, gd, qid, qrad = _sie_regional_radial_factors(r, kT, mo, mi)
                    k11, k12, k21, k22, q1, q2v = _sie_point_kernels(
                        xt, nt, t1t, t2t, xs, ns, gw, gd, qid, qrad, r)
                    pj = 0
                    for ju in 1:p
                        bu = Bu[qi, ju] * w_tot
                        for jv in 1:p
                            pj += 1
                            wb = bu * Bv[qi, jv]
                            n_k1_1[pj] += wb * k11
                            n_k1_2[pj] += wb * k12
                            n_k2_1[pj] += wb * k21
                            n_k2_2[pj] += wb * k22
                            n_q_1[pj] += wb * q1
                            n_q_2[pj] += wb * q2v
                        end
                    end
                end
            end

            # Project source Cartesian vectors onto source nodal tangent frame (t1_s, t2_s)
            # and scatter into the 4×4 normalized Müller block
            base_node = (pi - 1) * p2
            @inbounds for j in 1:p2
                sj = base_node + j
                t1s = mesh.t1[sj]
                t2s = mesh.t2[sj]
                c1, c2, c3, c4 = 4 * sj - 3, 4 * sj - 2, 4 * sj - 1, 4 * sj

                k1_11 = _sie_dot3(n_k1_1[j], t1s); k1_12 = _sie_dot3(n_k1_1[j], t2s)
                k1_21 = _sie_dot3(n_k1_2[j], t1s); k1_22 = _sie_dot3(n_k1_2[j], t2s)
                k2_11 = _sie_dot3(n_k2_1[j], t1s); k2_12 = _sie_dot3(n_k2_1[j], t2s)
                k2_21 = _sie_dot3(n_k2_2[j], t1s); k2_22 = _sie_dot3(n_k2_2[j], t2s)
                q_11 = _sie_dot3(n_q_1[j], t1s); q_12 = _sie_dot3(n_q_1[j], t2s)
                q_21 = _sie_dot3(n_q_2[j], t1s); q_22 = _sie_dot3(n_q_2[j], t2s)

                A[r1, c1] += c_e1 * k1_11; A[r1, c2] += c_e1 * k1_12
                A[r2, c1] += c_e1 * k1_21; A[r2, c2] += c_e1 * k1_22
                A[r1, c3] += c_e2 * q_11;  A[r1, c4] += c_e2 * q_12
                A[r2, c3] += c_e2 * q_21;  A[r2, c4] += c_e2 * q_22

                A[r3, c1] += c_h1 * q_11;  A[r3, c2] += c_h1 * q_12
                A[r4, c1] += c_h1 * q_21;  A[r4, c2] += c_h1 * q_22
                A[r3, c3] += k2_11;        A[r3, c4] += k2_12
                A[r4, c3] += k2_21;        A[r4, c4] += k2_22
            end
        end
    end

    return A
end

# Separated two-interface Müller coupling block (outer <-> inner through shell medium `m_shell`).
function _sie_assemble_cross_block(target_mesh::_SIEMesh{S1, RT1},
        source_mesh::_SIEMesh{S2, RT2}, k::Real, m_shell::Complex,
        target_m_out::Complex, target_m_in::Complex, sgn::Float64;
        cross_order::Int = 10) where {S1, RT1, S2, RT2}
    n_t = length(target_mesh.positions)
    n_s = length(source_mesh.positions)
    n_p = length(source_mesh.patches)
    p = source_mesh.order
    p2 = p * p
    q2 = cross_order * cross_order

    RT = float(promote_type(RT1, RT2, typeof(k), real(typeof(m_shell)),
        real(typeof(target_m_out)), real(typeof(target_m_in))))
    CT = Complex{RT}
    kT = RT(k)
    ms = CT(m_shell)
    tmo = CT(target_m_out)
    tmi = CT(target_m_in)

    denom = tmo * tmo + tmi * tmi
    iszero(denom) && throw(ArgumentError("Zero target electric normalization denominator"))
    ms2 = ms * ms
    scale = 2.0 * ms2 / denom
    c_e1 = sgn * scale
    c_e2 = sgn * scale * (im * kT)
    c_h1 = sgn * (-im * kT * ms2)
    c_h2 = sgn

    pub = _sie_public_rule(source_mesh, cross_order)
    basis = pub.basis
    C = zeros(CT, 4 * n_t, 4 * n_s)

    Threads.@threads for ti in 1:n_t
        xt = target_mesh.positions[ti]
        nt = target_mesh.normals[ti]
        t1t = target_mesh.t1[ti]
        t2t = target_mesh.t2[ti]
        r1, r2, r3, r4 = 4 * ti - 3, 4 * ti - 2, 4 * ti - 1, 4 * ti

        n_k1_1 = Vector{SVector{3, CT}}(undef, p2)
        n_k1_2 = Vector{SVector{3, CT}}(undef, p2)
        n_q_1 = Vector{SVector{3, CT}}(undef, p2)
        n_q_2 = Vector{SVector{3, CT}}(undef, p2)
        z3 = zero(SVector{3, CT})

        for pi in 1:n_p
            fill!(n_k1_1, z3); fill!(n_k1_2, z3)
            fill!(n_q_1, z3); fill!(n_q_2, z3)
            base_q = (pi - 1) * q2
            @inbounds for qi in 1:q2
                sidx = base_q + qi
                xs = pub.positions[sidx]
                ns = pub.normals[sidx]
                ws = pub.weights[sidx]
                r = _sie_norm3(xt - xs)
                gw, gd, qid, qrad = _sie_cross_radial_factors(r, kT, ms)
                k11, k12, _, _, q1, q2v = _sie_point_kernels(
                    xt, nt, t1t, t2t, xs, ns, gw, gd, qid, qrad, r)
                for j in 1:p2
                    w_bj = ws * basis[qi, j]
                    n_k1_1[j] += w_bj * k11
                    n_k1_2[j] += w_bj * k12
                    n_q_1[j] += w_bj * q1
                    n_q_2[j] += w_bj * q2v
                end
            end

            base_node = (pi - 1) * p2
            @inbounds for j in 1:p2
                sj = base_node + j
                t1s = source_mesh.t1[sj]
                t2s = source_mesh.t2[sj]
                c1, c2, c3, c4 = 4 * sj - 3, 4 * sj - 2, 4 * sj - 1, 4 * sj

                k1_11 = _sie_dot3(n_k1_1[j], t1s); k1_12 = _sie_dot3(n_k1_1[j], t2s)
                k1_21 = _sie_dot3(n_k1_2[j], t1s); k1_22 = _sie_dot3(n_k1_2[j], t2s)
                q_11 = _sie_dot3(n_q_1[j], t1s); q_12 = _sie_dot3(n_q_1[j], t2s)
                q_21 = _sie_dot3(n_q_2[j], t1s); q_22 = _sie_dot3(n_q_2[j], t2s)

                C[r1, c1] = c_e1 * k1_11; C[r1, c2] = c_e1 * k1_12
                C[r2, c1] = c_e1 * k1_21; C[r2, c2] = c_e1 * k1_22
                C[r1, c3] = c_e2 * q_11;  C[r1, c4] = c_e2 * q_12
                C[r2, c3] = c_e2 * q_21;  C[r2, c4] = c_e2 * q_22

                C[r3, c1] = c_h1 * q_11;  C[r3, c2] = c_h1 * q_12
                C[r4, c1] = c_h1 * q_21;  C[r4, c2] = c_h1 * q_22
                C[r3, c3] = c_h2 * k1_11; C[r3, c4] = c_h2 * k1_12
                C[r4, c3] = c_h2 * k1_21; C[r4, c4] = c_h2 * k1_22
            end
        end
    end

    return C
end
