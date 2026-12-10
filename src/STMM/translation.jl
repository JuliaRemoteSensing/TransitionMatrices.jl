# ── Multi-Particle Cluster / Aggregate T-Matrix (MSTM v4-inspired) ───────────
#
# Exact multiple-scattering T-matrix solver for clusters of arbitrary monomers
# (spheres, spheroids, prisms, GaussianRandomSphere, CoreShellShape, rotated
# and heterogeneous aggregates) using MSTM v4 acceleration techniques:
#   1. O(N³) Mackowski/Chew scalar-to-vector axial translation recurrence
#      (zero Wigner-3j 4-loop overhead, lock-free thread-safe)
#   2. O(N³) Rotation–Axial–Rotation factored translation operators with
#      m <-> -m and r_ji = -r_ij symmetry reuse + BLAS-3 block RHS GEMM
#   3. Hierarchical 3D octree multilevel translation (M2M -> M2L -> L2L,
#      linear_solver = :fmm) with leaf Block-Jacobi preconditioned Block-GMRES
#   4. Orthogonal MPI distribution (dist::AbstractDistribution) across incident
#      cluster VSWF columns

# ── 1. O(N³) Axial VSWF Translation Recurrence ───────────────────────────────

@inline _vswf_b_coef(n::Int, m::Int) =
    n ≤ abs(m) ? 0.0 : sqrt((n * n - m * m) / ((2n - 1) * (2n + 1)))

@inline _vswf_a_coef(n::Int, m::Int) =
    n < abs(m) ? 0.0 : sqrt(((n + m - 1) * (n + m)) / ((2n - 1) * (2n + 1)))

# Compute Mishchenko-normalized axial (+z) VSWF translation blocks (A_m, B_m)
# for m = 0:min(N_dst, N_src) in O(N³) using the exact Mackowski/Chew scalar
# recurrence + O(1) scalar-to-vector formulas (x_src = x_dst + (0, 0, d), d > 0).
# Negative m follows by symmetry: A_{-m} = A_m, B_{-m} = -B_m.
function _vswf_axial_ab(kind::Symbol, N_dst::Int, N_src::Int, kd::Float64)
    m_max = min(N_dst, N_src)
    A_pos = Vector{Matrix{ComplexF64}}(undef, m_max + 1)
    B_pos = Vector{Matrix{ComplexF64}}(undef, m_max + 1)

    if kd == 0.0
        kind === :regular || throw(ArgumentError("Outgoing translation requires non-zero separation"))
        for m in 0:m_max
            lo = max(1, m)
            Am = zeros(ComplexF64, N_dst - lo + 1, N_src - lo + 1)
            Bm = zeros(ComplexF64, N_dst - lo + 1, N_src - lo + 1)
            for n in lo:min(N_dst, N_src)
                Am[n - lo + 1, n - lo + 1] = one(ComplexF64)
            end
            A_pos[m + 1] = Am
            B_pos[m + 1] = Bm
        end
        return A_pos, B_pos
    end

    N_pad = N_dst + N_src + 2
    ψ, _ = riccatibesselj(N_pad, estimate_riccatibesselj_extra_terms(N_pad, kd), kd)
    z_tab = if kind === :regular
        ComplexF64[sin(kd) / kd; [ψ[p] / kd for p in 1:N_pad]]
    elseif kind === :outgoing
        χ, _ = riccatibessely(N_pad, kd)
        ComplexF64[(sin(kd) - im * cos(kd)) / kd; [(ψ[p] + im * χ[p]) / kd for p in 1:N_pad]]
    else
        throw(ArgumentError("Translation kind must be :regular or :outgoing, got :$kind"))
    end

    # Precompute sqrt(n*(n+1)) for fast vector projection
    inv_sn = [inv(sqrt(Float64(n * (n + 1)))) for n in 1:max(N_dst, N_src)]

    # Build scalar translation matrix S[ν+1, n+1] for m = 0 first
    S_prev = zeros(ComplexF64, N_pad + 1, N_src + 1)
    @inbounds for ν in 0:N_pad
        S_prev[ν + 1, 1] = sqrt(Float64(2ν + 1)) * (isodd(ν) ? -1.0 : 1.0) * z_tab[ν + 1]
    end
    @inbounds for n in 0:(N_src - 1)
        inv_bn1 = inv(_vswf_b_coef(n + 1, 0))
        bn = _vswf_b_coef(n, 0)
        for ν in 0:(N_pad - n - 1)
            t1 = n == 0 ? zero(ComplexF64) : bn * S_prev[ν + 1, n]
            t2 = ν == 0 ? zero(ComplexF64) : _vswf_b_coef(ν, 0) * S_prev[ν, n + 1]
            t3 = _vswf_b_coef(ν + 1, 0) * S_prev[ν + 2, n + 1]
            S_prev[ν + 1, n + 2] = (t1 + t2 - t3) * inv_bn1
        end
    end

    # Helper: extract vector (A_m, B_m) from scalar S_cur in O(N_dst * N_src)
    function _extract_ab(S_cur::Matrix{ComplexF64}, m::Int)
        lo = max(1, m)
        Am = Matrix{ComplexF64}(undef, N_dst - lo + 1, N_src - lo + 1)
        Bm = Matrix{ComplexF64}(undef, N_dst - lo + 1, N_src - lo + 1)
        im_m_kd = ComplexF64(0.0, m * kd)
        @inbounds for n in lo:N_src
            in_s = inv_sn[n]
            for ν in lo:N_dst
                scale = in_s * inv_sn[ν]
                s_c = S_cur[ν + 1, n + 1]
                s_m = S_cur[ν, n + 1]
                s_p = S_cur[ν + 2, n + 1]
                Am[ν - lo + 1, n - lo + 1] = (ν * (ν + 1) * s_c +
                    kd * ((ν + 1) * _vswf_b_coef(ν, m) * s_m +
                          ν * _vswf_b_coef(ν + 1, m) * s_p)) * scale
                Bm[ν - lo + 1, n - lo + 1] = im_m_kd * s_c * scale
            end
        end
        return Am, Bm
    end

    A_pos[1], B_pos[1] = _extract_ab(S_prev, 0)

    # Sector shift m -> m + 1 and upward recurrence in n for m = 1:m_max
    S_cur = zeros(ComplexF64, N_pad + 1, N_src + 1)
    for m in 0:(m_max - 1)
        mp = m + 1
        fill!(S_cur, zero(ComplexF64))
        inv_amp = inv(_vswf_a_coef(mp, mp))
        @inbounds for ν in mp:(N_pad - mp)
            S_cur[ν + 1, mp + 1] = (_vswf_a_coef(ν, mp) * S_prev[ν, m + 1] +
                                    _vswf_a_coef(ν + 1, -m) * S_prev[ν + 2, m + 1]) * inv_amp
        end
        @inbounds for n in mp:(N_src - 1)
            inv_bn1 = inv(_vswf_b_coef(n + 1, mp))
            bn = _vswf_b_coef(n, mp)
            for ν in mp:(N_pad - n - 1)
                t1 = n == mp ? zero(ComplexF64) : bn * S_cur[ν + 1, n]
                t2 = ν == mp ? zero(ComplexF64) : _vswf_b_coef(ν, mp) * S_cur[ν, n + 1]
                t3 = _vswf_b_coef(ν + 1, mp) * S_cur[ν + 2, n + 1]
                S_cur[ν + 1, n + 2] = (t1 + t2 - t3) * inv_bn1
            end
        end
        A_pos[mp + 1], B_pos[mp + 1] = _extract_ab(S_cur, mp)
        S_prev, S_cur = S_cur, S_prev
    end

    return A_pos, B_pos
end

# Build unitary Wigner-D rotation blocks D[n][m+n+1, m′+n+1] = e^{-imφ} d^n_{m,m′}(θ)
# for n = 1:N (maps axial +z frame -> lab frame pointing along (θ, φ)).
function _vswf_wigner_D_blocks(N::Int, θ::Float64, φ::Float64)
    d_mats = [zeros(Float64, 2n + 1, 2n + 1) for n in 1:N]
    buf = Vector{Float64}(undef, N + 1)
    for m in (-N):N, m2 in (-N):N
        s0 = max(abs(m), abs(m2))
        s0 > N && continue
        smin = max(1, s0)
        len = N - s0 + 1
        wigner_d_recursion!(view(buf, 1:len), m, m2, N, θ)
        @inbounds for n in smin:N
            d_mats[n][m + n + 1, m2 + n + 1] = buf[n - s0 + 1]
        end
    end
    D = Vector{Matrix{ComplexF64}}(undef, N)
    eimφ = [cis(-m * φ) for m in (-N):N]
    for n in 1:N
        Dn = Matrix{ComplexF64}(undef, 2n + 1, 2n + 1)
        dn = d_mats[n]
        @inbounds for col in 1:(2n + 1), row in 1:(2n + 1)
            m = row - n - 1
            Dn[row, col] = eimφ[m + N + 1] * dn[row, col]
        end
        D[n] = Dn
    end
    return D
end

# ── 2. Factored O(N³) Rotation–Axial–Rotation Translator ─────────────────────
#
# Mode ordering in flat vectors/matrices of order N (matching OrderDegreeIterator(N)):
#   mode index j ∈ 1:M, M = N*(N+2), ordered by n = 1:N, m = -n:n
#   with 2 rows per mode: (2j-1) = TE (M), (2j) = TM (N).
# Notice degree n occupies contiguous mode block [(n-1)(n+1)+1 : n(n+2)] of width 2n+1!

@inline _vswf_degree_offset(n::Int) = (n - 1) * (n + 1)  # 0-based mode offset for degree n

struct _FactoredTranslator
    kind::Symbol
    N_dst::Int
    N_src::Int
    is_axial_pos::Bool     # true when r_vec is along +z (skip Wigner-D rotation)
    is_axial_neg::Bool     # true when r_vec is along -z (parity flip only)
    D_dst::Vector{Matrix{ComplexF64}}   # empty when purely axial
    D_src::Vector{Matrix{ComplexF64}}   # empty when purely axial
    A_pos::Vector{Matrix{ComplexF64}}   # m = 0:min(N_dst,N_src)
    B_pos::Vector{Matrix{ComplexF64}}
end

function _build_factored_translator(r_vec::SVector{3, Float64}, k::Float64,
        N_dst::Int, N_src::Int; kind::Symbol = :regular)
    d = norm(r_vec)
    A_pos, B_pos = _vswf_axial_ab(kind, N_dst, N_src, k * d)
    if d == 0.0
        return _FactoredTranslator(kind, N_dst, N_src, true, false,
            Matrix{ComplexF64}[], Matrix{ComplexF64}[], A_pos, B_pos)
    end
    ρ = hypot(r_vec[1], r_vec[2])
    if ρ ≤ 1e-14 * d
        return _FactoredTranslator(kind, N_dst, N_src, r_vec[3] ≥ 0.0, r_vec[3] < 0.0,
            Matrix{ComplexF64}[], Matrix{ComplexF64}[], A_pos, B_pos)
    end
    θ = atan(ρ, r_vec[3])
    φ = atan(r_vec[2], r_vec[1])
    N_max = max(N_dst, N_src)
    D_all = _vswf_wigner_D_blocks(N_max, θ, φ)
    D_dst = N_dst == N_max ? D_all : D_all[1:N_dst]
    D_src = N_src == N_max ? D_all : D_all[1:N_src]
    return _FactoredTranslator(kind, N_dst, N_src, false, false, D_dst, D_src, A_pos, B_pos)
end

# Apply Y .+= α * T_trans(±r_vec) * X to a block of K RHS columns in O(N³ K) BLAS-3 GEMMs!
# When `reverse_dir = true`, applies the opposite translation -r_vec (mapping N_dst -> N_src
# when the translator was built for r_vec with N_dst == N_src, or using transpose parity):
# For +r_vec: T(+r) = D_dst * Axial(+kd) * D_srcᴴ
# For -r_vec: T(-r) = D_src * Axial(-kd) * D_dstᴴ  where
#   A(-kd)_{m,n,ν} = (-1)^{n+ν} A(+kd)_{m,ν,n}  (Wait: A_{mν,mn}(kd) is symmetric in n<->ν up to (-1)^{n+ν}!)
# Let us keep reverse_dir strictly exact: A_{m,n,ν}(-kd) = (-1)^{n+ν} A_{m,ν,n}(+kd)?
# Wait: for A_{mν,mn}(+kd) = c sum i^{ν-n+p} (2p+1)(...) z_p(kd):
#   Replacing kd -> -kd flips z_p(-kd) = (-1)^p z_p(kd) (for regular j_p; for outgoing h_p, -r has θ -> π-θ, φ -> φ+π, NOT -kd!).
#   In Rotation-Axial-Rotation, flipping r -> -r keeps +kd > 0 and simply flips the axial frame:
#   z̃ -> -z̃, which sends mode (m, n) -> (-1)^{n+m} (-m, n)? Even simpler:
#   In the SAME axial frame (r along +z̃), translating by -d along z̃ satisfies:
#     A_{m,ν,n}(-d ẑ) = (-1)^{n + ν} A_{m,ν,n}(+d ẑ)
#     B_{m,ν,n}(-d ẑ) = (-1)^{n + ν + 1} B_{m,ν,n}(+d ẑ)
#   (VALID FOR BOTH :regular AND :outgoing because reflection z -> -z reverses ẑ while keeping d > 0 positive!).
# Reusable per-thread workspace for zero-allocation `_apply_factored_translator!`
mutable struct _TranslatorScratch
    n_cap::Int
    k_cap::Int
    X_tmp_M::Matrix{ComplexF64}
    X_tmp_N::Matrix{ComplexF64}
    X_rot_M::Matrix{ComplexF64}
    X_rot_N::Matrix{ComplexF64}
    Y_rot_M::Matrix{ComplexF64}
    Y_rot_N::Matrix{ComplexF64}
    Sm::Matrix{ComplexF64}
    Sn::Matrix{ComplexF64}
    Dm::Matrix{ComplexF64}
    Dn::Matrix{ComplexF64}
    A_eff::Matrix{ComplexF64}
    B_eff::Matrix{ComplexF64}
    Y_tmp_M::Matrix{ComplexF64}
    Y_tmp_N::Matrix{ComplexF64}
end

function _TranslatorScratch(n_cap::Int = 8, k_cap::Int = 8)
    n_modes = n_cap * (n_cap + 2)
    w_max = 2 * n_cap + 1
    return _TranslatorScratch(
        n_cap, k_cap,
        Matrix{ComplexF64}(undef, w_max, k_cap),
        Matrix{ComplexF64}(undef, w_max, k_cap),
        Matrix{ComplexF64}(undef, n_modes, k_cap),
        Matrix{ComplexF64}(undef, n_modes, k_cap),
        Matrix{ComplexF64}(undef, n_modes, k_cap),
        Matrix{ComplexF64}(undef, n_modes, k_cap),
        Matrix{ComplexF64}(undef, n_cap, k_cap),
        Matrix{ComplexF64}(undef, n_cap, k_cap),
        Matrix{ComplexF64}(undef, n_cap, k_cap),
        Matrix{ComplexF64}(undef, n_cap, k_cap),
        Matrix{ComplexF64}(undef, n_cap, n_cap),
        Matrix{ComplexF64}(undef, n_cap, n_cap),
        Matrix{ComplexF64}(undef, w_max, k_cap),
        Matrix{ComplexF64}(undef, w_max, k_cap),
    )
end

mutable struct _AtomicTrScratchVec
    @atomic val::Vector{_TranslatorScratch}
end

const _TR_SCRATCH_LOCK = ReentrantLock()
const _TR_SCRATCH_VEC = _AtomicTrScratchVec(_TranslatorScratch[])

@inline function _get_translator_scratch(n_req::Int, k_req::Int)::_TranslatorScratch
    tid = Threads.threadid()
    vec = @atomic :acquire _TR_SCRATCH_VEC.val
    ws = if tid <= length(vec)
        @inbounds vec[tid]
    else
        lock(_TR_SCRATCH_LOCK) do
            tid_now = Threads.threadid()
            v = @atomic :acquire _TR_SCRATCH_VEC.val
            if tid_now > length(v)
                nv = Vector{_TranslatorScratch}(undef, max(tid_now, Threads.maxthreadid()))
                for i in eachindex(v); nv[i] = v[i]; end
                for i in (length(v) + 1):length(nv); nv[i] = _TranslatorScratch(n_req, k_req); end
                @atomic :release _TR_SCRATCH_VEC.val = nv
                v = nv
            end
            v[tid_now]
        end
    end
    if ws.n_cap < n_req || ws.k_cap < k_req
        nc = max(n_req, ws.n_cap)
        kc = max(k_req, ws.k_cap)
        n_modes = nc * (nc + 2)
        w_max = 2 * nc + 1
        ws.n_cap = nc; ws.k_cap = kc
        ws.X_tmp_M = Matrix{ComplexF64}(undef, w_max, kc)
        ws.X_tmp_N = Matrix{ComplexF64}(undef, w_max, kc)
        ws.X_rot_M = Matrix{ComplexF64}(undef, n_modes, kc)
        ws.X_rot_N = Matrix{ComplexF64}(undef, n_modes, kc)
        ws.Y_rot_M = Matrix{ComplexF64}(undef, n_modes, kc)
        ws.Y_rot_N = Matrix{ComplexF64}(undef, n_modes, kc)
        ws.Sm = Matrix{ComplexF64}(undef, nc, kc)
        ws.Sn = Matrix{ComplexF64}(undef, nc, kc)
        ws.Dm = Matrix{ComplexF64}(undef, nc, kc)
        ws.Dn = Matrix{ComplexF64}(undef, nc, kc)
        ws.A_eff = Matrix{ComplexF64}(undef, nc, nc)
        ws.B_eff = Matrix{ComplexF64}(undef, nc, nc)
        ws.Y_tmp_M = Matrix{ComplexF64}(undef, w_max, kc)
        ws.Y_tmp_N = Matrix{ComplexF64}(undef, w_max, kc)
    end
    return ws
end

function _apply_factored_translator!(Y::AbstractMatrix{ComplexF64},
        tr::_FactoredTranslator, X::AbstractMatrix{ComplexF64};
        reverse_dir::Bool = false)
    K = size(X, 2)
    N_dst = reverse_dir ? tr.N_src : tr.N_dst
    N_src = reverse_dir ? tr.N_dst : tr.N_src
    D_dst = reverse_dir ? tr.D_src : tr.D_dst
    D_src = reverse_dir ? tr.D_dst : tr.D_src
    m_max = min(N_dst, N_src)

    # Parity flip when translating along -z̃ (either native -z axis or reverse_dir)
    neg_z = xor(tr.is_axial_neg, reverse_dir)
    skip_rot = tr.is_axial_pos || tr.is_axial_neg

    ws = _get_translator_scratch(max(N_dst, N_src), K)
    X_rot_M = ws.X_rot_M
    X_rot_N = ws.X_rot_N
    Y_rot_M = ws.Y_rot_M
    Y_rot_N = ws.Y_rot_N

    # 1. De-interleave (M, N) and rotate source X into axial frame in-place (zero allocations!)
    for n in 1:N_src
        w = 2n + 1
        off = _vswf_degree_offset(n)
        rng = (off + 1):(off + w)
        if skip_rot
            @inbounds for c in 1:K, idx in 1:w
                r0 = 2 * (off + idx - 1)
                X_rot_M[off + idx, c] = X[r0 + 1, c]
                X_rot_N[off + idx, c] = X[r0 + 2, c]
            end
        else
            Xm = @view ws.X_tmp_M[1:w, 1:K]
            Xn = @view ws.X_tmp_N[1:w, 1:K]
            @inbounds for c in 1:K, idx in 1:w
                r0 = 2 * (off + idx - 1)
                Xm[idx, c] = X[r0 + 1, c]
                Xn[idx, c] = X[r0 + 2, c]
            end
            Dn_adj = adjoint(D_src[n])
            mul!(view(X_rot_M, rng, 1:K), Dn_adj, Xm)
            mul!(view(X_rot_N, rng, 1:K), Dn_adj, Xn)
        end
    end

    # 2. Apply block-diagonal axial (A_m, B_m) for each m ∈ -m_max:m_max via in-place BLAS-3 GEMM
    n_dst_modes = N_dst * (N_dst + 2)
    fill!(view(Y_rot_M, 1:n_dst_modes, 1:K), zero(ComplexF64))
    fill!(view(Y_rot_N, 1:n_dst_modes, 1:K), zero(ComplexF64))

    for m in (-m_max):m_max
        ma = abs(m)
        lo = max(1, ma)
        nd = N_dst - lo + 1
        ns = N_src - lo + 1
        Am_base = tr.A_pos[ma + 1]
        Bm_base = tr.B_pos[ma + 1]

        Sm = @view ws.Sm[1:ns, 1:K]
        Sn = @view ws.Sn[1:ns, 1:K]
        @inbounds for c in 1:K, j in 1:ns
            n = lo + j - 1
            row = _vswf_degree_offset(n) + m + n + 1
            Sm[j, c] = X_rot_M[row, c]
            Sn[j, c] = X_rot_N[row, c]
        end

        Dm = @view ws.Dm[1:nd, 1:K]
        Dn = @view ws.Dn[1:nd, 1:K]

        if !reverse_dir && !neg_z && m ≥ 0
            mul!(Dm, Am_base, Sm)
            mul!(Dn, Am_base, Sn)
            if m != 0
                mul!(Dm, Bm_base, Sn, one(ComplexF64), one(ComplexF64))
                mul!(Dn, Bm_base, Sm, one(ComplexF64), one(ComplexF64))
            end
        elseif !reverse_dir && !neg_z && m < 0
            # A_eff == Am_base, B_eff == -Bm_base (zero copy!)
            mul!(Dm, Am_base, Sm)
            mul!(Dn, Am_base, Sn)
            mul!(Dm, Bm_base, Sn, -one(ComplexF64), one(ComplexF64))
            mul!(Dn, Bm_base, Sm, -one(ComplexF64), one(ComplexF64))
        elseif reverse_dir && !tr.is_axial_neg
            # A_eff == transpose(Am_base), B_eff == (-sgn_B_m) * transpose(Bm_base) (zero copy!)
            sB = m < 0 ? one(ComplexF64) : -one(ComplexF64)
            mul!(Dm, transpose(Am_base), Sm)
            mul!(Dn, transpose(Am_base), Sn)
            if m != 0
                mul!(Dm, transpose(Bm_base), Sn, sB, one(ComplexF64))
                mul!(Dn, transpose(Bm_base), Sm, sB, one(ComplexF64))
            end
        else
            A_eff = @view ws.A_eff[1:nd, 1:ns]
            B_eff = @view ws.B_eff[1:nd, 1:ns]
            sgn_B_m = m < 0 ? -1.0 : 1.0
            @inbounds for j in 1:ns, i in 1:nd
                ν = lo + i - 1
                n = lo + j - 1
                if reverse_dir
                    par = isodd(n + ν) ? -1.0 : 1.0
                    A_eff[i, j] = par * Am_base[j, i]
                    B_eff[i, j] = par * sgn_B_m * Bm_base[j, i]
                else
                    par = isodd(n + ν) ? -1.0 : 1.0
                    A_eff[i, j] = par * Am_base[i, j]
                    B_eff[i, j] = -par * sgn_B_m * Bm_base[i, j]
                end
            end
            mul!(Dm, A_eff, Sm)
            mul!(Dn, A_eff, Sn)
            if m != 0
                mul!(Dm, B_eff, Sn, one(ComplexF64), one(ComplexF64))
                mul!(Dn, B_eff, Sm, one(ComplexF64), one(ComplexF64))
            end
        end

        @inbounds for c in 1:K, i in 1:nd
            ν = lo + i - 1
            row = _vswf_degree_offset(ν) + m + ν + 1
            Y_rot_M[row, c] = Dm[i, c]
            Y_rot_N[row, c] = Dn[i, c]
        end
    end

    # 3. Rotate destination back to lab frame and accumulate into Y in-place (zero allocations!)
    for ν in 1:N_dst
        w = 2ν + 1
        off = _vswf_degree_offset(ν)
        rng = (off + 1):(off + w)
        if skip_rot
            @inbounds for c in 1:K, idx in 1:w
                r0 = 2 * (off + idx - 1)
                Y[r0 + 1, c] += Y_rot_M[off + idx, c]
                Y[r0 + 2, c] += Y_rot_N[off + idx, c]
            end
        else
            Ym = @view ws.Y_tmp_M[1:w, 1:K]
            Yn = @view ws.Y_tmp_N[1:w, 1:K]
            mul!(Ym, D_dst[ν], view(Y_rot_M, rng, 1:K))
            mul!(Yn, D_dst[ν], view(Y_rot_N, rng, 1:K))
            @inbounds for c in 1:K, idx in 1:w
                r0 = 2 * (off + idx - 1)
                Y[r0 + 1, c] += Ym[idx, c]
                Y[r0 + 2, c] += Yn[idx, c]
            end
        end
    end
    return Y
end

"""
    vswf_translation_matrix(r_vec, k, n_dst, n_src; kind = :regular) -> Matrix{ComplexF64}

Assemble the Mishchenko-normalized VSWF translation addition-theorem matrix
of size `(2 * n_dst*(n_dst+2)) × (2 * n_src*(n_src+2))` for displacement
`r_vec = r_dst - r_src` (so field points satisfy `x_src = x_dst + r_vec`) and
wavenumber `k = 2π / λ`.

- `kind = :regular`: regular-to-regular (or outgoing-to-outgoing for
  `|x_dst| > |r_vec|`) translator ``\\mathbf{J}^{(1)}(k\\mathbf{r})``.
- `kind = :outgoing`: outgoing-to-regular translator
  ``\\mathbf{H}^{(3)}(k\\mathbf{r})`` (valid for `|x_dst| < |r_vec|`).

Computed via the `O(N³)` Mackowski/Chew axial recurrence and Wigner-D
Rotation–Axial–Rotation factorization. Mode ordering follows
`OrderDegreeIterator(n)` with interleaved `(TE/M, TM/N)` pairs.
"""
function vswf_translation_matrix(r_vec, k::Real, n_dst::Integer, n_src::Integer;
        kind::Symbol = :regular)
    n_dst ≥ 1 && n_src ≥ 1 || throw(ArgumentError("n_dst and n_src must be ≥ 1"))
    rv = SVector{3, Float64}(Float64(r_vec[1]), Float64(r_vec[2]), Float64(r_vec[3]))
    tr = _build_factored_translator(rv, Float64(k), Int(n_dst), Int(n_src); kind)
    d_dst = 2 * Int(n_dst) * (Int(n_dst) + 2)
    d_src = 2 * Int(n_src) * (Int(n_src) + 2)
    M = zeros(ComplexF64, d_dst, d_src)
    bs = 64
    for first in 1:bs:d_src
        last = min(first + bs - 1, d_src)
        k_blk = last - first + 1
        E_blk = zeros(ComplexF64, d_src, k_blk)
        @inbounds for j in 1:k_blk
            E_blk[first + j - 1, j] = one(ComplexF64)
        end
        _apply_factored_translator!(view(M, :, first:last), tr, E_blk)
    end
    return M
end


# Precompute compact lab-frame Gaunt translation tables (cA, cB) for monomer orders <= N_max.
# Uses the shared process-wide `_WIGXJPF_LOCK` so concurrent `expansion_coefficients` calls
# cannot race on Wigxjpf's global table.
# Returns (cA, cB, p0_A, cnt_A, p0_B, cnt_B) where:
#   cA[t, i, j] multiplies h_p^{(1)}(kd) * Ybar_corr(p, m - μ) at p = p0_A[i,j] + 2*(t-1)
#   cB[t, i, j] multiplies h_p^{(1)}(kd) * Ybar_corr(p, m - μ) at p = p0_B[i,j] + 2*(t-1)
function _build_cluster_gaunt_tables(N_max::Int)
    modes = collect(OrderDegreeIterator(N_max))
    M = length(modes)
    p_cap = N_max + 1
    cA = zeros(ComplexF64, p_cap, M, M)
    cB = zeros(ComplexF64, p_cap, M, M)
    p0_A = zeros(Int32, M, M)
    cnt_A = zeros(Int32, M, M)
    p0_B = zeros(Int32, M, M)
    cnt_B = zeros(Int32, M, M)

    w0_buf = Vector{Float64}(undef, 2N_max + 2)
    wm_buf = Vector{Float64}(undef, 2N_max + 2)
    @inbounds for j in 1:M
        n, m = modes[j]
        for i in 1:M
            ν, μ = modes[i]
            q = m - μ
            aq = abs(q)
            pref = (isodd(μ) ? -1.0 : 1.0) * 0.5 *
                   sqrt(Float64((2n + 1) * (2ν + 1)) /
                        Float64(n * (n + 1) * ν * (ν + 1)))

            lo0_2, hi0_2 = wig3jj_all_j3!(w0_buf, 2n, 2ν, 0, 0)
            lom_2, him_2 = wig3jj_all_j3!(wm_buf, 2n, 2ν, 2m, -2μ)
            lo0 = lo0_2 >> 1
            lom = lom_2 >> 1

            # A terms: p ∈ [abs(n-ν), n+ν], p >= |q|, n + ν + p even
            p_lo_a = max(abs(n - ν), aq)
            if isodd(n + ν + p_lo_a)
                p_lo_a += 1
            end
            p0_A[i, j] = Int32(p_lo_a)
            ka = 0
            for p in p_lo_a:2:(n + ν)
                ka += 1
                w0 = (lo0_2 <= 2p <= hi0_2) ? w0_buf[p - lo0 + 1] : 0.0
                wm = (lom_2 <= 2p <= him_2) ? wm_buf[p - lom + 1] : 0.0
                g = (2p + 1) * w0 * wm
                cA[ka, i, j] = pref * (im^(ν - n + p)) *
                               Float64(n * (n + 1) + ν * (ν + 1) - p * (p + 1)) * g
            end
            cnt_A[i, j] = Int32(ka)

            # B terms: p ∈ [abs(n-ν)+1, n+ν-1], p >= |q|, n + ν + p odd
            p_lo_b = max(abs(n - ν) + 1, aq)
            if iseven(n + ν + p_lo_b)
                p_lo_b += 1
            end
            p0_B[i, j] = Int32(p_lo_b)
            kb = 0
            for p in p_lo_b:2:(n + ν - 1)
                kb += 1
                pm1 = p - 1
                w0 = (lo0_2 <= 2pm1 <= hi0_2) ? w0_buf[pm1 - lo0 + 1] : 0.0
                wm = (lom_2 <= 2p <= him_2) ? wm_buf[p - lom + 1] : 0.0
                gB = (2p + 1) *
                     sqrt(Float64((p * p - (n - ν)^2) * ((n + ν + 1)^2 - p * p))) *
                     w0 * wm
                cB[kb, i, j] = pref * (im^(ν - n + p)) * gB
            end
            cnt_B[i, j] = Int32(kb)
        end
    end
    return cA, cB, p0_A, cnt_A, p0_B, cnt_B
end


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

