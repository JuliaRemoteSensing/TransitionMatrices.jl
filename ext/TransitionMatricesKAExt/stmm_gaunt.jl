# ── SMUTHI-Style On-the-Fly GPU Pairwise Cluster Operator (O(N_p N²) VRAM) ───
#
# Eliminates O(N_p² N³) pairwise translator storage and O(N_p²) CPU setup for
# moderate monomer orders (N <= 8) by combining:
#   1. A compact 1D phase-factored log-Hermite radial lookup table for
#      h̃_p(kd) = exp(-i kd) * h_p^{(1)}(kd) (smooth, non-oscillatory at ALL kd,
#      immune to upward j_p recurrence instability)
#   2. A compact cached lab-frame Gaunt table (cA, cB) of size O(M² N)
#   3. Target-monomer tiled on-the-fly GPU kernels (<= 32 MiB scratch VRAM),
#      enabling 500–2,000+ monomer clusters on a single Metal/CUDA GPU.

# 1. Evaluate Z_pair[pq_idx, ii, j] = h_p^{(1)}(kd) * Ybar_corr(p, q) for target tile
#    i = i_off + ii and all sources j ∈ 1:N_p (ndrange = (B_i, N_p)).
#    pq_idx(p, q) = p*p + p + q + 1 ∈ 1:(2N_max + 1)^2.
@kernel function _ka_smuthi_pair_Y_kernel!(Z_pair, @Const(pos_x), @Const(pos_y), @Const(pos_z),
        @Const(ht_grid), @Const(dht_grid), @Const(sqrt_diag), @Const(sqrt_sub),
        @Const(inv_sqrt_p2mq2), @Const(sqrt_p12mq2),
        k_ft::FT, u_min::FT, inv_du::FT, n_grid::Int32, p_max::Int32, i_off::Int32) where {FT}
    ii, j = @index(Global, NTuple)
    CT = eltype(Z_pair)
    @inbounds begin
        i = i_off + ii
        n_pq = (p_max + Int32(1)) * (p_max + Int32(1))
        if i == j
            for idx in Int32(1):n_pq
                Z_pair[idx, ii, j] = zero(CT)
            end
        else
            dx = pos_x[i] - pos_x[j]
            dy = pos_y[i] - pos_y[j]
            dz = pos_z[i] - pos_z[j]
            d = sqrt(dx * dx + dy * dy + dz * dz)
            kd = k_ft * d
            cosθ = dz / d
            ρ = sqrt(dx * dx + dy * dy)
            sinθ = ρ / d
            # Unit azimuthal phasor e^{iφ} = (dx + i dy) / ρ (1 + 0i when purely axial)
            if ρ > FT(1e-14) * d
                cφ = dx / ρ
                sφ = dy / ρ
            else
                cφ = one(FT)
                sφ = zero(FT)
            end
            e_iφ = CT(cφ, sφ)

            # Cubic-Hermite lookup for phase-factored h̃_p(kd) on log(kd) grid
            pos_g = (log(kd) - u_min) * inv_du
            ig = unsafe_trunc(Int32, floor(pos_g)) + Int32(1)
            ig = ig < Int32(1) ? Int32(1) : (ig ≥ n_grid ? n_grid - Int32(1) : ig)
            t = pos_g - FT(ig - Int32(1))
            t2 = t * t
            t3 = t2 * t
            c00 = FT(2) * t3 - FT(3) * t2 + one(FT)
            c10 = t3 - FT(2) * t2 + t
            c01 = -FT(2) * t3 + FT(3) * t2
            c11 = t3 - t2
            e_kd = CT(cos(kd), sin(kd))

            # Sweep q = 0:p_max in registers: P̃_q^q -> P̃_{q+1}^q -> P̃_p^q
            # At each (p, q), compute h_p(kd) * P̃_p^q and write BOTH +q and -q entries!
            p_qq = one(FT)
            e_iqφ = one(CT)
            sgn_neg_q = one(FT) # (-1)^q for q < 0 sign in Ybar_corr
            for q in Int32(0):p_max
                if q > Int32(0)
                    p_qq *= sqrt_diag[q] * sinθ
                    e_iqφ *= e_iφ
                    sgn_neg_q = -sgn_neg_q
                end
                e_miqφ = conj(e_iqφ) * sgn_neg_q

                # p = q
                p_prev2 = zero(FT)
                p_prev1 = p_qq
                h_val = e_kd * (c00 * ht_grid[q + Int32(1), ig] + c10 * dht_grid[q + Int32(1), ig] +
                                c01 * ht_grid[q + Int32(1), ig + Int32(1)] + c11 * dht_grid[q + Int32(1), ig + Int32(1)])
                hp_P = h_val * p_prev1
                base_p = q * q + q + Int32(1)
                Z_pair[base_p + q, ii, j] = hp_P * e_iqφ
                if q > Int32(0)
                    Z_pair[base_p - q, ii, j] = hp_P * e_miqφ
                end

                # p = q + 1
                if q < p_max
                    p1 = q + Int32(1)
                    p_cur = sqrt_sub[q + Int32(1)] * cosθ * p_prev1
                    h_val = e_kd * (c00 * ht_grid[p1 + Int32(1), ig] + c10 * dht_grid[p1 + Int32(1), ig] +
                                    c01 * ht_grid[p1 + Int32(1), ig + Int32(1)] + c11 * dht_grid[p1 + Int32(1), ig + Int32(1)])
                    hp_P = h_val * p_cur
                    base_p = p1 * p1 + p1 + Int32(1)
                    Z_pair[base_p + q, ii, j] = hp_P * e_iqφ
                    if q > Int32(0)
                        Z_pair[base_p - q, ii, j] = hp_P * e_miqφ
                    end
                    p_prev2 = p_prev1
                    p_prev1 = p_cur

                    # p = q + 2 : p_max
                    for p in (q + Int32(2)):p_max
                        p_cur = (FT(2 * p - Int32(1)) * cosθ * p_prev1 -
                                 sqrt_p12mq2[p + Int32(1), q + Int32(1)] * p_prev2) *
                                inv_sqrt_p2mq2[p + Int32(1), q + Int32(1)]
                        h_val = e_kd * (c00 * ht_grid[p + Int32(1), ig] + c10 * dht_grid[p + Int32(1), ig] +
                                        c01 * ht_grid[p + Int32(1), ig + Int32(1)] + c11 * dht_grid[p + Int32(1), ig + Int32(1)])
                        hp_P = h_val * p_cur
                        base_p = p * p + p + Int32(1)
                        Z_pair[base_p + q, ii, j] = hp_P * e_iqφ
                        if q > Int32(0)
                            Z_pair[base_p - q, ii, j] = hp_P * e_miqφ
                        end
                        p_prev2 = p_prev1
                        p_prev1 = p_cur
                    end
                end
            end
        end
    end
end

# 2. Contract Z_pair with Gaunt tables (cA, cB) and P_dev for target tile i = i_off + ii
#    (ndrange = (M_max, B_i, K)). Zero atomics, 100% coalesced across RHS columns c.
@kernel function _ka_smuthi_contract_kernel!(H_dst, @Const(P_src), @Const(Z_pair),
        @Const(cA), @Const(cB), @Const(p0_A), @Const(cnt_A), @Const(p0_B), @Const(cnt_B),
        @Const(deg_tab), @Const(ord_tab), @Const(mon_offs), @Const(mon_ords), @Const(mon_modes),
        n_p::Int32, i_off::Int32)
    mode_i, ii, c = @index(Global, NTuple)
    CT = eltype(H_dst)
    @inbounds begin
        i = i_off + ii
        ν = deg_tab[mode_i]
        if ν ≤ mon_ords[i]
            μ = ord_tab[mode_i]
            hm = zero(CT)
            hn = zero(CT)
            for j in Int32(1):n_p
                j == i && continue
                base_j = mon_offs[j]
                Mj = mon_modes[j]
                for mode_j in Int32(1):Mj
                    q = ord_tab[mode_j] - μ
                    # A_ij
                    ka = cnt_A[mode_i, mode_j]
                    pa = p0_A[mode_i, mode_j]
                    aval = zero(CT)
                    for t in Int32(1):ka
                        p = pa + Int32(2) * (t - Int32(1))
                        aval += cA[t, mode_i, mode_j] * Z_pair[p * p + p + q + Int32(1), ii, j]
                    end
                    # B_ij
                    kb = cnt_B[mode_i, mode_j]
                    pb = p0_B[mode_i, mode_j]
                    bval = zero(CT)
                    for t in Int32(1):kb
                        p = pb + Int32(2) * (t - Int32(1))
                        bval += cB[t, mode_i, mode_j] * Z_pair[p * p + p + q + Int32(1), ii, j]
                    end
                    r_src = base_j + Int32(2) * (mode_j - Int32(1))
                    pm = P_src[r_src + Int32(1), c]
                    pn = P_src[r_src + Int32(2), c]
                    hm += aval * pm + bval * pn
                    hn += bval * pm + aval * pn
                end
            end
            r_dst = mon_offs[i] + Int32(2) * (mode_i - Int32(1))
            H_dst[r_dst + Int32(1), c] = hm
            H_dst[r_dst + Int32(2), c] = hn
        end
    end
end

struct _KAClusterSMUTHIAction{B, FT, AR, AC, AC2, AC3, AI, AI2, MN}
    ka_backend::B
    Np::Int
    d_tot::Int
    N_max::Int
    M_max::Int
    p_max::Int
    k_ft::FT
    u_min::FT
    inv_du::FT
    n_grid::Int
    pos_x::AR
    pos_y::AR
    pos_z::AR
    ht_grid::AC2
    dht_grid::AC2
    sqrt_diag::AR
    sqrt_sub::AR
    inv_sqrt_p2mq2::AC   # actually AR2 (Matrix{FT})
    sqrt_p12mq2::AC
    cA::AC3
    cB::AC3
    p0_A::AI2
    cnt_A::AI2
    p0_B::AI2
    cnt_B::AI2
    deg_tab::AI
    ord_tab::AI
    mon_offs::AI
    mon_ords::AI
    mon_modes::AI
    monomers::MN
end

function TransitionMatrices._ka_build_cluster_smuthi_action(bk::KABackend{B, FT},
        ops::Vector{_MonomerOp}, ranges::Vector{UnitRange{Int}},
        positions::Vector{SVector{3, Float64}}, k::Float64) where {
        B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    Np = length(ops)
    N_max = maximum(op.N for op in ops)
    M_max = N_max * (N_max + 2)
    p_max = 2 * N_max

    # 1. Scan min/max pairwise distance in O(N_p²) scalar norm ops (takes < 0.5 ms for N_p = 1000)
    d_min = Inf
    d_max = 0.0
    @inbounds for i in 1:Np
        pi = positions[i]
        for j in (i + 1):Np
            d = norm(pi - positions[j])
            d < d_min && (d_min = d)
            d > d_max && (d_max = d)
        end
    end
    kd_lo = max(1e-12, 0.99 * k * d_min)
    kd_hi = max(kd_lo * 1.01, 1.01 * k * d_max)
    u_min_f64 = log(kd_lo)
    u_max_f64 = log(kd_hi)
    du_target = FT === Float32 ? 0.008 : 0.002
    n_grid = clamp(ceil(Int, (u_max_f64 - u_min_f64) / du_target) + 1, 64, 8192)
    du_f64 = (u_max_f64 - u_min_f64) / (n_grid - 1)

    # 2. Build 1D phase-factored log-Hermite radial Hankel table in Float64, check finite in CT
    ht_h = Matrix{CT}(undef, p_max + 1, n_grid)
    dht_h = Matrix{CT}(undef, p_max + 1, n_grid)
    ht_col = Vector{ComplexF64}(undef, p_max + 1)
    for ig in 1:n_grid
        x = exp(u_min_f64 + (ig - 1) * du_f64)
        ψ, _ = riccatibesselj(p_max + 1, estimate_riccatibesselj_extra_terms(p_max + 1, x), x)
        χ, _ = riccatibessely(p_max + 1, x)
        e_neg = cis(-x)
        ht_col[1] = e_neg * ((sin(x) - im * cos(x)) / x)
        for p in 1:p_max
            ht_col[p + 1] = e_neg * ((ψ[p] + im * χ[p]) / x)
        end
        for p in 0:p_max
            hv = CT(ht_col[p + 1])
            dh_f64 = p == 0 ? (-ht_col[1]) * du_f64 :
                     (x * ht_col[p] - ComplexF64(p + 1, x) * ht_col[p + 1]) * du_f64
            dhv = CT(dh_f64)
            if !(isfinite(hv) && isfinite(dhv))
                throw(ArgumentError(
                    "SMUTHI radial Hankel table overflowed $FT precision at kd = $x, p = $p; use a Float64 GPU backend (CUDA/AMDGPU) or CPUBackend()"))
            end
            ht_h[p + 1, ig] = hv
            dht_h[p + 1, ig] = dhv
        end
    end

    # 3. Precompute Legendre recurrence constants in FT
    sqrt_diag_h = FT[sqrt(FT(2q - 1) / FT(2q)) for q in 1:p_max]
    sqrt_sub_h = FT[sqrt(FT(2q + 1)) for q in 0:(p_max - 1)]
    inv_sqrt_p2mq2_h = zeros(FT, p_max + 1, p_max + 1)
    sqrt_p12mq2_h = zeros(FT, p_max + 1, p_max + 1)
    for q in 0:p_max, p in (q + 2):p_max
        inv_sqrt_p2mq2_h[p + 1, q + 1] = inv(sqrt(FT(p * p - q * q)))
        sqrt_p12mq2_h[p + 1, q + 1] = sqrt(FT((p - 1) * (p - 1) - q * q))
    end

    # 4. Precompute compact Gaunt tables (cA, cB)
    cA_f64, cB_f64, p0_A_h, cnt_A_h, p0_B_h, cnt_B_h = _build_cluster_gaunt_tables(N_max)
    cA_h = CT.(cA_f64)
    cB_h = CT.(cB_f64)

    deg_h, ord_h = _ka_mode_tables(N_max)
    mon_offs_h = Int32[Int32(first(rg) - 1) for rg in ranges]
    mon_ords_h = Int32[Int32(op.N) for op in ops]
    mon_modes_h = Int32[Int32(op.N * (op.N + 2)) for op in ops]

    pos_x_d = _ka_upload(ka, FT[FT(p[1]) for p in positions])
    pos_y_d = _ka_upload(ka, FT[FT(p[2]) for p in positions])
    pos_z_d = _ka_upload(ka, FT[FT(p[3]) for p in positions])
    ht_d = _ka_upload(ka, ht_h)
    dht_d = _ka_upload(ka, dht_h)
    inv_sq_d = _ka_upload(ka, inv_sqrt_p2mq2_h)
    sq_p1_d = _ka_upload(ka, sqrt_p12mq2_h)
    cA_d = _ka_upload(ka, cA_h)
    cB_d = _ka_upload(ka, cB_h)
    p0_A_d = _ka_upload(ka, p0_A_h)
    deg_d = _ka_upload(ka, deg_h)
    mon = _ka_upload_monomers(ka, FT, ops, ranges)

    return _KAClusterSMUTHIAction{B, FT, typeof(pos_x_d), typeof(inv_sq_d),
        typeof(ht_d), typeof(cA_d), typeof(deg_d), typeof(p0_A_d), typeof(mon)}(
        ka, Np, mon.d_tot, N_max, M_max, p_max,
        FT(k), FT(u_min_f64), FT(1.0 / du_f64), n_grid,
        pos_x_d, pos_y_d, pos_z_d, ht_d, dht_d,
        _ka_upload(ka, sqrt_diag_h), _ka_upload(ka, sqrt_sub_h),
        inv_sq_d, sq_p1_d, cA_d, cB_d,
        p0_A_d, _ka_upload(ka, cnt_A_h), _ka_upload(ka, p0_B_h), _ka_upload(ka, cnt_B_h),
        deg_d, _ka_upload(ka, ord_h),
        _ka_upload(ka, mon_offs_h), _ka_upload(ka, mon_ords_h), _ka_upload(ka, mon_modes_h),
        mon)
end

function (act::_KAClusterSMUTHIAction{B, FT})(P_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = act.ka_backend
    CT = Complex{FT}
    K = size(P_host, 2)
    P_dev = _ka_upload(ka, CT.(P_host))
    H_dev = KernelAbstractions.zeros(ka, CT, act.d_tot, K)
    Y_dev = allocate(ka, CT, act.d_tot, K)

    # Tile over target monomers so Z_pair scratch stays <= 32 MiB even for N_p = 2,000!
    n_pq = (act.p_max + 1) * (act.p_max + 1)
    bytes_per_target = sizeof(CT) * n_pq * act.Np
    B_i = clamp(fld(32 * 1024 * 1024, max(1, bytes_per_target)), 1, act.Np)
    Z_pair = allocate(ka, CT, n_pq, B_i, act.Np)

    for i_first in 1:B_i:act.Np
        n_i = min(B_i, act.Np - i_first + 1)
        i_off = Int32(i_first - 1)
        _ka_smuthi_pair_Y_kernel!(ka)(Z_pair, act.pos_x, act.pos_y, act.pos_z,
            act.ht_grid, act.dht_grid, act.sqrt_diag, act.sqrt_sub,
            act.inv_sqrt_p2mq2, act.sqrt_p12mq2,
            act.k_ft, act.u_min, act.inv_du, Int32(act.n_grid), Int32(act.p_max), i_off;
            ndrange = (n_i, act.Np))
        _ka_smuthi_contract_kernel!(ka)(H_dev, P_dev, Z_pair,
            act.cA, act.cB, act.p0_A, act.cnt_A, act.p0_B, act.cnt_B,
            act.deg_tab, act.ord_tab, act.mon_offs, act.mon_ords, act.mon_modes,
            Int32(act.Np), i_off;
            ndrange = (act.M_max, n_i, K))
    end

    mon = act.monomers
    _ka_cluster_apply_monomers_kernel!(ka)(Y_dev, P_dev, H_dev,
        mon.row_monomer, mon.row_local, mon.mon_offs, mon.mon_dims,
        mon.mon_is_mie, mon.mie_diag, mon.dense_offs, mon.dense_vals;
        ndrange = (act.d_tot, K))
    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end
