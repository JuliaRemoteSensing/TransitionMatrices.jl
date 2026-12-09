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

    # 1. De-interleave (M, N) and rotate source X into axial frame:
    #    X_rot_M[n] (2n+1 × K), X_rot_N[n] (2n+1 × K)
    X_rot_M = Vector{Matrix{ComplexF64}}(undef, N_src)
    X_rot_N = Vector{Matrix{ComplexF64}}(undef, N_src)
    for n in 1:N_src
        w = 2n + 1
        off = _vswf_degree_offset(n)
        Xm = Matrix{ComplexF64}(undef, w, K)
        Xn = Matrix{ComplexF64}(undef, w, K)
        @inbounds for c in 1:K, idx in 1:w
            r0 = 2 * (off + idx - 1)
            Xm[idx, c] = X[r0 + 1, c]
            Xn[idx, c] = X[r0 + 2, c]
        end
        if skip_rot
            X_rot_M[n] = Xm
            X_rot_N[n] = Xn
        else
            Dn_adj = adjoint(D_src[n])
            X_rot_M[n] = Dn_adj * Xm
            X_rot_N[n] = Dn_adj * Xn
        end
    end

    # 2. Apply block-diagonal axial (A_m, B_m) for each m ∈ -m_max:m_max via BLAS-3 GEMM
    Y_rot_M = [zeros(ComplexF64, 2ν + 1, K) for ν in 1:N_dst]
    Y_rot_N = [zeros(ComplexF64, 2ν + 1, K) for ν in 1:N_dst]

    for m in (-m_max):m_max
        ma = abs(m)
        lo = max(1, ma)
        nd = N_dst - lo + 1
        ns = N_src - lo + 1
        Am_base = tr.A_pos[ma + 1]
        Bm_base = tr.B_pos[ma + 1]

        # Fast zero-copy path when forward +z-oriented and m ≥ 0; otherwise apply exact parity/transpose
        if !reverse_dir && !neg_z && m ≥ 0
            A_eff = Am_base
            B_eff = Bm_base
        else
            A_eff = Matrix{ComplexF64}(undef, nd, ns)
            B_eff = Matrix{ComplexF64}(undef, nd, ns)
            sgn_B_m = m < 0 ? -1.0 : 1.0
            @inbounds for j in 1:ns, i in 1:nd
                ν = lo + i - 1
                n = lo + j - 1
                if reverse_dir
                    if tr.is_axial_neg
                        par = isodd(n + ν) ? -1.0 : 1.0
                        A_eff[i, j] = par * Am_base[j, i]
                        B_eff[i, j] = par * sgn_B_m * Bm_base[j, i]
                    else
                        A_eff[i, j] = Am_base[j, i]
                        B_eff[i, j] = -sgn_B_m * Bm_base[j, i]
                    end
                else
                    if neg_z
                        par = isodd(n + ν) ? -1.0 : 1.0
                        A_eff[i, j] = par * Am_base[i, j]
                        B_eff[i, j] = -par * sgn_B_m * Bm_base[i, j]
                    else
                        A_eff[i, j] = Am_base[i, j]
                        B_eff[i, j] = sgn_B_m * Bm_base[i, j]
                    end
                end
            end
        end

        # Gather source slice for azimuthal order m across n = lo:N_src
        Sm = Matrix{ComplexF64}(undef, ns, K)
        Sn = Matrix{ComplexF64}(undef, ns, K)
        @inbounds for c in 1:K, j in 1:ns
            n = lo + j - 1
            Sm[j, c] = X_rot_M[n][m + n + 1, c]
            Sn[j, c] = X_rot_N[n][m + n + 1, c]
        end

        # BLAS-3 GEMM: Dm = A*Sm + B*Sn, Dn = B*Sm + A*Sn
        Dm = A_eff * Sm
        Dn = A_eff * Sn
        if m != 0
            mul!(Dm, B_eff, Sn, one(ComplexF64), one(ComplexF64))
            mul!(Dn, B_eff, Sm, one(ComplexF64), one(ComplexF64))
        end

        @inbounds for c in 1:K, i in 1:nd
            ν = lo + i - 1
            Y_rot_M[ν][m + ν + 1, c] = Dm[i, c]
            Y_rot_N[ν][m + ν + 1, c] = Dn[i, c]
        end
    end

    # 3. Rotate destination back to lab frame and accumulate into Y
    for ν in 1:N_dst
        w = 2ν + 1
        off = _vswf_degree_offset(ν)
        Ym = skip_rot ? Y_rot_M[ν] : D_dst[ν] * Y_rot_M[ν]
        Yn = skip_rot ? Y_rot_N[ν] : D_dst[ν] * Y_rot_N[ν]
        @inbounds for c in 1:K, idx in 1:w
            r0 = 2 * (off + idx - 1)
            Y[r0 + 1, c] += Ym[idx, c]
            Y[r0 + 2, c] += Yn[idx, c]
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

const _CLUSTER_WIG_LOCK = ReentrantLock()

# Precompute compact lab-frame Gaunt translation tables (cA, cB) for monomer orders <= N_max.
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

    lock(_CLUSTER_WIG_LOCK) do
        wig_table_init(2 * (2N_max + 2), 3)
        wig_temp_init(2 * (2N_max + 2))
        try
            @inbounds for j in 1:M
                n, m = modes[j]
                for i in 1:M
                    ν, μ = modes[i]
                    q = m - μ
                    aq = abs(q)
                    pref = (isodd(μ) ? -1.0 : 1.0) * 0.5 *
                           sqrt(Float64((2n + 1) * (2ν + 1)) /
                                Float64(n * (n + 1) * ν * (ν + 1)))

                    # A terms: p ∈ [abs(n-ν), n+ν], p >= |q|, n + ν + p even
                    p_lo_a = max(abs(n - ν), aq)
                    if isodd(n + ν + p_lo_a)
                        p_lo_a += 1
                    end
                    p0_A[i, j] = Int32(p_lo_a)
                    ka = 0
                    for p in p_lo_a:2:(n + ν)
                        ka += 1
                        g = (2p + 1) * wig3jj(2n, 2ν, 2p, 0, 0, 0) *
                            wig3jj(2n, 2ν, 2p, 2m, -2μ, -2q)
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
                        gB = (2p + 1) *
                             sqrt(Float64((p * p - (n - ν)^2) * ((n + ν + 1)^2 - p * p))) *
                             wig3jj(2n, 2ν, 2 * (p - 1), 0, 0, 0) *
                             wig3jj(2n, 2ν, 2p, 2m, -2μ, -2q)
                        cB[kb, i, j] = pref * (im^(ν - n + p)) * gB
                    end
                    cnt_B[i, j] = Int32(kb)
                end
            end
        finally
            wig_temp_free()
            wig_table_free()
        end
    end
    return cA, cB, p0_A, cnt_A, p0_B, cnt_B
end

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

# ── 6. High-Level ClusterShape, ClusterTMatrix, & cluster_transition_matrix ──

"""
    ClusterShape(shapes, positions; check_overlap = true)

Composite multi-particle scatterer consisting of disjoint constituent `shapes`
centered at 3D `positions`. Each constituent can be any `AbstractShape`
(spheres, spheroids, prisms, `GaussianRandomSphere`, `CoreShellShape`, or
heterogeneous mixtures). When `check_overlap = true` (default), verifies that
the circumscribing spheres of all pairs do not overlap.
"""
struct ClusterShape{S <: AbstractVector{<:AbstractShape}, T <: Real, CT} <: AbstractShape{T, CT}
    shapes::S
    positions::Vector{SVector{3, T}}
    center::SVector{3, T}
    radius::T
end

function ClusterShape(shapes::AbstractVector{<:AbstractShape}, positions::AbstractVector;
        check_overlap::Bool = true)
    Np = length(shapes)
    Np ≥ 1 || throw(ArgumentError("ClusterShape requires at least one constituent shape"))
    length(positions) == Np ||
        throw(ArgumentError("Length of positions ($(length(positions))) must match shapes ($Np)"))
    T = float(mapreduce(_shape_real_type, promote_type, shapes; init = Float64))
    CT = promote_type(Complex{T}, mapreduce(_shape_complex_type, promote_type, shapes; init = Complex{T}))
    pos_vec = [SVector{3, T}(T(p[1]), T(p[2]), T(p[3])) for p in positions]
    rads = [T(rmax(s)) for s in shapes]
    if check_overlap
        for i in 1:Np, j in (i + 1):Np
            dist = norm(pos_vec[i] - pos_vec[j])
            min_d = rads[i] + rads[j]
            if dist < min_d * (one(T) - 1e-12)
                throw(ArgumentError(
                    "Constituent circumscribing spheres $i and $j overlap (distance $dist < $(rads[i]) + $(rads[j]))"))
            end
        end
    end
    ctr = sum(pos_vec) / Np
    R_cl = maximum(norm(pos_vec[i] - ctr) + rads[i] for i in 1:Np)
    return ClusterShape{typeof(shapes), T, CT}(shapes, pos_vec, ctr, R_cl)
end

_shape_real_type(::AbstractShape{T, CT}) where {T, CT} = T
_shape_complex_type(::AbstractShape{T, CT}) where {T, CT} = CT
rmax(c::ClusterShape) = c.radius
rmin(c::ClusterShape) = zero(c.radius)
volume(c::ClusterShape) = sum(volume, c.shapes)
volume_equivalent_radius(c::ClusterShape) = cbrt(3 * volume(c) / (4π))

function refractive_index(c::ClusterShape{S, T, CT}, x) where {S, T, CT}
    xv = SVector{3, T}(T(x[1]), T(x[2]), T(x[3]))
    for i in eachindex(c.shapes)
        # Cluster-local origin is at c.center; monomer i sits at c.positions[i] - c.center
        x_loc = xv - (c.positions[i] - c.center)
        if norm(x_loc) ≤ rmax(c.shapes[i])
            m_loc = CT(refractive_index(c.shapes[i], x_loc))
            m_loc != one(CT) && return m_loc
        end
    end
    return one(CT)
end

"""
    ClusterTMatrix(nₘₐₓ, monomer_solver;
                   linear_solver = :auto, gmres_tol = nothing,
                   gmres_restart = 40, gmres_maxiter = 200, block_size = 16,
                   fmm_leaf_size = 4, fmm_eta = 1.25, strict = false)

Multi-particle cluster T-matrix solver (MSTM v4-inspired) for [`ClusterShape`](@ref).
Computes each unique constituent monomer T-matrix using `monomer_solver`
(either a single `AbstractSolver` applied to all monomers or a vector of
per-monomer `AbstractSolver` instances), then solves the coupled multiple-scattering
system. For clusters containing individually rotated non-spherical monomers,
solve each monomer T-matrix, apply [`rotate`](@ref), and pass the resulting
matrices directly to [`cluster_transition_matrix`](@ref).

Available `linear_solver` modes:
- `:lu`: exact dense LU factorization of `I - T H` (CPU only)
- `:gmres`: matrix-free `O(N³)` Rotation–Axial–Rotation pairwise action +
  Block-GMRES (CPU and GPU `KABackend`)
- `:fmm`: MSTM v4 hierarchical octree multilevel translation (M2M → M2L → L2L)
  with leaf Block-Jacobi preconditioned Block-GMRES (`O(N_p log N_p)`; CPU and
  `Float64` GPU `KABackend`)
- `:auto` (default): selects `:lu` for small CPU systems (`D ≤ 600`), `:gmres`
  for `Float32` GPUs or `N_p ≤ 80`, and `:fmm` for larger aggregates.

When `strict = true`, throws an error if any Block-GMRES block fails to reach
`gmres_tol` within `gmres_maxiter` iterations.
"""
struct ClusterTMatrix{MS} <: AbstractFixedSolver
    nₘₐₓ::Int
    monomer_solver::MS
    linear_solver::Symbol
    gmres_tol::Union{Nothing, Float64}
    gmres_restart::Int
    gmres_maxiter::Int
    block_size::Int
    fmm_leaf_size::Int
    fmm_eta::Float64
    mlfma_digits::Int
    strict::Bool
end

function ClusterTMatrix(nₘₐₓ::Integer, monomer_solver;
        linear_solver::Symbol = :auto,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        fmm_leaf_size::Integer = 4,
        fmm_eta::Real = 1.25,
        mlfma_digits::Integer = 6,
        strict::Bool = false)
    nₘₐₓ ≥ 1 || throw(ArgumentError("nₘₐₓ must be ≥ 1"))
    linear_solver in (:auto, :lu, :gmres, :fmm, :mlfma) ||
        throw(ArgumentError("linear_solver must be :auto, :lu, :gmres, :fmm, or :mlfma, got :$linear_solver"))
    gmres_restart ≥ 1 || throw(ArgumentError("gmres_restart must be ≥ 1"))
    gmres_maxiter ≥ 1 || throw(ArgumentError("gmres_maxiter must be ≥ 1"))
    block_size ≥ 1 || throw(ArgumentError("block_size must be ≥ 1"))
    fmm_leaf_size ≥ 1 || throw(ArgumentError("fmm_leaf_size must be ≥ 1"))
    mlfma_digits ≥ 2 || throw(ArgumentError("mlfma_digits must be ≥ 2"))
    eta_f = Float64(fmm_eta)
    (isfinite(eta_f) && eta_f ≥ 1.0) ||
        throw(ArgumentError("fmm_eta must be finite and ≥ 1.0 (got $fmm_eta)"))
    tol = gmres_tol === nothing ? nothing : Float64(gmres_tol)
    if tol !== nothing
        (isfinite(tol) && 0.0 < tol < 1.0) ||
            throw(ArgumentError("gmres_tol must satisfy 0 < gmres_tol < 1"))
    end
    return ClusterTMatrix(Int(nₘₐₓ), monomer_solver, linear_solver,
        tol, Int(gmres_restart), Int(gmres_maxiter),
        Int(block_size), Int(fmm_leaf_size), eta_f, Int(mlfma_digits), Bool(strict))
end

"""
    cluster_transition_matrix(Ts, positions, λ, nₘₐₓ;
                              origin = nothing, radii = nothing,
                              linear_solver = :auto, gmres_tol = nothing,
                              gmres_restart = 40, gmres_maxiter = 200,
                              block_size = 16, fmm_leaf_size = 4, fmm_eta = 1.25,
                              strict = false,
                              backend = CPUBackend(),
                              dist = SerialDistribution()) -> TransitionMatrix{ComplexF64, nₘₐₓ}

Compute the coupled multiple-scattering cluster `TransitionMatrix` of modal
order `nₘₐₓ` for a collection of precomputed monomer T-matrices `Ts` (any mix of
`MieTransitionMatrix`, `AxisymmetricTransitionMatrix`, or general
`TransitionMatrix`) located at 3D `positions`, at host-medium wavelength `λ`.

Supports `:lu` (direct exact solve), matrix-free `O(N³)` Rotation–Axial–Rotation
`:gmres` (exact pairwise operator to `gmres_tol`), MSTM v4 octree multilevel
`:fmm` (requires explicit circumscribing `radii`; far pairs use finite-order box
expansions whose truncation accuracy is controlled by `fmm_eta` independently of
`gmres_tol`), and `:auto` selection (`:lu` on CPU for `D ≤ 600`; `:fmm` for
`N_p > 80` on `Float64` backends when `radii` is provided, falling back to
`:gmres` whenever `radii === nothing` or on `Float32` GPUs — whereas
[`ClusterTMatrix`](@ref) automatically supplies `radii = rmax.(c.shapes)`).
Supports GPU acceleration via `backend = gpu_backend(...)` (`:gmres`, Float64
`:fmm`, `:auto`) and MPI RHS-column parallelism via `dist`. When
`gmres_tol = nothing` (default), automatically selects `1e-8` on `Float64`
backends and `1e-5` on `Float32` backends (e.g. Metal). When `strict = true`,
throws an error if any Block-GMRES block fails to converge within `gmres_maxiter`.
"""
function cluster_transition_matrix(Ts::AbstractVector{<:AbstractTransitionMatrix},
        positions::AbstractVector, λ::Real, nₘₐₓ::Integer;
        origin = nothing,
        radii::Union{Nothing, AbstractVector{<:Real}} = nothing,
        linear_solver::Symbol = :auto,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        fmm_leaf_size::Integer = 4,
        fmm_eta::Real = 1.25,
        mlfma_digits::Integer = 6,
        strict::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(Ts)
    Np ≥ 1 || throw(ArgumentError("cluster_transition_matrix requires at least one monomer"))
    length(positions) == Np ||
        throw(ArgumentError("Length of positions ($(length(positions))) must match Ts ($Np)"))
    n_cl = Int(nₘₐₓ)
    n_cl ≥ 1 || throw(ArgumentError("nₘₐₓ must be ≥ 1"))
    linear_solver in (:auto, :lu, :gmres, :fmm, :mlfma) ||
        throw(ArgumentError("linear_solver must be :auto, :lu, :gmres, :fmm, or :mlfma, got :$linear_solver"))
    gmres_restart ≥ 1 || throw(ArgumentError("gmres_restart must be ≥ 1"))
    gmres_maxiter ≥ 1 || throw(ArgumentError("gmres_maxiter must be ≥ 1"))
    block_size ≥ 1 || throw(ArgumentError("block_size must be ≥ 1"))
    fmm_leaf_size ≥ 1 || throw(ArgumentError("fmm_leaf_size must be ≥ 1"))
    mlfma_digits ≥ 2 || throw(ArgumentError("mlfma_digits must be ≥ 2"))
    eta_f = Float64(fmm_eta)
    (isfinite(eta_f) && eta_f ≥ 1.0) ||
        throw(ArgumentError("fmm_eta must be finite and ≥ 1.0 (got $fmm_eta)"))
    if backend isa KABackend && linear_solver === :lu
        throw(ArgumentError(
            "KABackend supports `linear_solver = :gmres`, `:fmm` (Float64), or `:auto` for cluster_transition_matrix (got `:lu`)"))
    end
    if backend isa KABackend && linear_solver === :mlfma
        throw(ArgumentError(
            "Cluster `linear_solver = :mlfma` runs on `CPUBackend()`; use `:gmres` (SMUTHI GPU) or Float64 `:fmm` on `KABackend`"))
    end
    is_fp32 = backend_precision(backend) === Float32
    if backend isa KABackend && linear_solver === :fmm && is_fp32
        throw(ArgumentError(
            "Hierarchical octree `:fmm` requires `Float64` precision on GPU backends due to high-order M2L Hankel cancellation (got `Float32`); use `linear_solver = :gmres` on Float32 GPUs (e.g. Metal), or run `:fmm` on a Float64 GPU (CUDA/AMDGPU) or `CPUBackend()`"))
    end
    eff_tol = gmres_tol === nothing ? (is_fp32 ? 1e-5 : 1e-8) : Float64(gmres_tol)
    (isfinite(eff_tol) && 0.0 < eff_tol < 1.0) ||
        throw(ArgumentError("gmres_tol must satisfy 0 < gmres_tol < 1"))
    if is_fp32 && gmres_tol !== nothing && eff_tol < 1e-5
        throw(ArgumentError(
            "gmres_tol = $eff_tol is tighter than the 1e-5 precision floor of Float32 backends; omit `gmres_tol` for automatic selection, pass `gmres_tol ≥ 1e-5`, or use a Float64 backend"))
    end

    λ_f = Float64(λ)
    k = 2π / λ_f
    (isfinite(λ_f) && λ_f > 0.0 && isfinite(k) && k > 0.0) ||
        throw(ArgumentError("λ must be finite and positive, and k = 2π/λ must be finite and positive (got λ = $λ)"))
    pos_vec = [SVector{3, Float64}(Float64(p[1]), Float64(p[2]), Float64(p[3])) for p in positions]
    # Validate distinct monomer centers on every rank before MPI partitioning
    for i in 1:Np, j in (i + 1):Np
        norm(pos_vec[i] - pos_vec[j]) > 0.0 ||
            throw(ArgumentError("Monomers $i and $j have coincident center positions"))
    end

    rads_vec = if radii !== nothing
        rv = Vector{Float64}(radii)
        length(rv) == Np ||
            throw(ArgumentError("Length of radii ($(length(rv))) must match Ts ($Np)"))
        all(r -> isfinite(r) && r > 0.0, rv) ||
            throw(ArgumentError("All monomer radii must be finite and strictly positive"))
        rv
    else
        nothing
    end
    if (linear_solver === :fmm || linear_solver === :mlfma) && rads_vec === nothing
        throw(ArgumentError(
            "linear_solver = :$linear_solver requires explicit circumscribing monomer `radii` (or use `ClusterShape` + `ClusterTMatrix`, or pass `linear_solver = :gmres`)"))
    end

    r0 = origin === nothing ? (sum(pos_vec) / Np) :
         SVector{3, Float64}(Float64(origin[1]), Float64(origin[2]), Float64(origin[3]))

    ops = [_build_monomer_op(T) for T in Ts]
    ranges = Vector{UnitRange{Int}}(undef, Np)
    cur = 0
    for i in 1:Np
        ranges[i] = (cur + 1):(cur + ops[i].dim)
        cur += ops[i].dim
    end
    d_tot = cur

    # Choose solver mode based on backend, radii availability, and measured crossover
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

    # Precompute regular translators from cluster origin r0 -> monomer i: J(r_i - r0)
    # Note: J(r_i - r0) maps incident cluster VSWFs -> monomer i (forward),
    # and its reverse J(r0 - r_i) maps outgoing monomer i -> cluster origin r0!
    origin_tr = Vector{_FactoredTranslator}(undef, Np)
    Threads.@threads for i in 1:Np
        origin_tr[i] = _build_factored_translator(pos_vec[i] - r0, k, ops[i].N, n_cl;
            kind = :regular)
    end

    # Shard the 2 * M_c incident cluster RHS columns across MPI ranks
    modes_cl = collect(OrderDegreeIterator(n_cl))
    n_cols = 2 * length(modes_cl)
    col_ranges = dist_partition_all(n_cols, dist)
    my_range = col_ranges[dist_rank(dist) + 1]
    my_ncols = length(my_range)

    # Assemble local incident RHS: B_i = T_i * J(r_i - r0) * E_my_cols
    B_loc = zeros(ComplexF64, d_tot, my_ncols)
    if my_ncols > 0
        E_loc = zeros(ComplexF64, n_cols, my_ncols)
        @inbounds for (j, col) in enumerate(my_range)
            E_loc[col, j] = one(ComplexF64)
        end
        Threads.@threads for i in 1:Np
            A_i = zeros(ComplexF64, ops[i].dim, my_ncols)
            _apply_factored_translator!(A_i, origin_tr[i], E_loc; reverse_dir = false)
            _apply_monomer!(view(B_loc, ranges[i], :), ops[i], A_i)
        end
    end

    # Solve (I - T H) P_loc = B_loc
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
    elseif eff_solver === :gmres
        max_mon_N = maximum(op.N for op in ops)
        act = if backend isa KABackend && max_mon_N ≤ 8 && Np ≥ 3
            # SMUTHI-style on-the-fly GPU operator: O(N_p N²) VRAM, ~ms setup (no O(N_p²) CPU tables!)
            _ka_build_cluster_smuthi_action(backend, ops, ranges, pos_vec, k)
        else
            pair_list = [(i, j) for i in 1:Np for j in (i + 1):Np]
            pair_entries = Vector{Pair{Tuple{Int, Int}, _FactoredTranslator}}(undef, length(pair_list))
            Threads.@threads for idx in eachindex(pair_list)
                i, j = pair_list[idx]
                pair_entries[idx] = (i, j) => _build_factored_translator(
                    pos_vec[i] - pos_vec[j], k, ops[i].N, ops[j].N; kind = :outgoing)
            end
            cpu_act = _ClusterDirectAction(ops, ranges, Dict(pair_entries))
            backend isa KABackend ? _ka_build_cluster_direct_action(backend, cpu_act) : cpu_act
        end
        sol = Matrix{ComplexF64}(undef, d_tot, my_ncols)
        bs = Int(block_size)
        for first in 1:bs:my_ncols
            last = min(first + bs - 1, my_ncols)
            X_blk, _, res_blk = _sie_block_gmres(act, Matrix{ComplexF64}(view(B_loc, :, first:last));
                restart = Int(gmres_restart), maxiter = Int(gmres_maxiter),
                tol = eff_tol)
            max_res_loc = max(max_res_loc, res_blk)
            sol[:, first:last] .= X_blk
        end
        sol
    elseif eff_solver === :fmm # MSTM v4 octree M2M -> M2L -> L2L + leaf Block-Jacobi + Block-GMRES
        cpu_fmm = _build_cluster_fmm(ops, ranges, pos_vec, rads_vec::Vector{Float64}, k;
            leaf_size = Int(fmm_leaf_size), eta = eta_f)
        fmm_op = backend isa KABackend ? _ka_build_cluster_fmm_action(backend, cpu_fmm) : cpu_fmm
        sol = Matrix{ComplexF64}(undef, d_tot, my_ncols)
        bs = Int(block_size)
        for first in 1:bs:my_ncols
            last = min(first + bs - 1, my_ncols)
            X_blk, _, res_blk = _sie_block_gmres(fmm_op, Matrix{ComplexF64}(view(B_loc, :, first:last));
                precond = fmm_op.precond, restart = Int(gmres_restart),
                maxiter = Int(gmres_maxiter), tol = eff_tol)
            max_res_loc = max(max_res_loc, res_blk)
            sol[:, first:last] .= X_blk
        end
        sol
    else # :mlfma (FaSTMM / MSTM v4 diagonal plane-wave MLFMA + leaf Block-Jacobi)
        mlf_op = _build_cluster_mlfma(ops, ranges, pos_vec, rads_vec::Vector{Float64}, k;
            leaf_size = Int(fmm_leaf_size), eta = eta_f, digits = Int(mlfma_digits))
        sol = Matrix{ComplexF64}(undef, d_tot, my_ncols)
        bs = Int(block_size)
        for first in 1:bs:my_ncols
            last = min(first + bs - 1, my_ncols)
            X_blk, _, res_blk = _sie_block_gmres(mlf_op, Matrix{ComplexF64}(view(B_loc, :, first:last));
                precond = mlf_op.precond, restart = Int(gmres_restart),
                maxiter = Int(gmres_maxiter), tol = eff_tol)
            max_res_loc = max(max_res_loc, res_blk)
            sol[:, first:last] .= X_blk
        end
        sol
    end

    if strict && (eff_solver === :gmres || eff_solver === :fmm || eff_solver === :mlfma) && Np > 1
        fail_flag = Float64[!(max_res_loc ≤ eff_tol) ? 1.0 : 0.0]
        dist_allreduce!(fail_flag, +, dist)
        if fail_flag[1] > 0.0
            error("cluster_transition_matrix Block-GMRES failed to reach gmres_tol = $eff_tol within $gmres_maxiter iterations (local max residual = $max_res_loc)")
        end
    end

    # Project local scattered monomer coefficients back to cluster origin r0:
    #   T_loc = ∑_i J(r0 - r_i) * P_loc^{(i)}
    T_loc = zeros(ComplexF64, n_cols, my_ncols)
    if my_ncols > 0
        for i in 1:Np
            _apply_factored_translator!(T_loc, origin_tr[i], view(P_loc, ranges[i], :);
                reverse_dir = true)
        end
    end

    T_dense = if dist_size(dist) == 1
        T_loc
    else
        T_all = Matrix{ComplexF64}(undef, n_cols, n_cols)
        dist_allgather_cols!(T_all, T_loc, length.(col_ranges), dist)
        T_all
    end

    return _sie_pack_tmatrix(T_dense, modes_cl, n_cl)
end

function transition_matrix(c::ClusterShape, λ, slv::ClusterTMatrix;
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    Np = length(c.shapes)
    solvers = slv.monomer_solver isa AbstractVector ? slv.monomer_solver :
              fill(slv.monomer_solver, Np)
    length(solvers) == Np ||
        throw(ArgumentError("Length of monomer_solver vector must match number of shapes ($Np)"))

    # Deduplicate identical (shape, solver) pairs so homogeneous aggregates solve once!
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
    return cluster_transition_matrix(Ts, c.positions, λ, slv.nₘₐₓ;
        origin = c.center, radii = rads,
        linear_solver = slv.linear_solver,
        gmres_tol = slv.gmres_tol,
        gmres_restart = slv.gmres_restart,
        gmres_maxiter = slv.gmres_maxiter,
        block_size = slv.block_size,
        fmm_leaf_size = slv.fmm_leaf_size,
        fmm_eta = slv.fmm_eta,
        mlfma_digits = slv.mlfma_digits,
        strict = slv.strict,
        backend = backend,
        dist = dist)
end

@testitem "Multi-particle Cluster T-matrix (VSWF translation, bisphere, heterogeneous aggregate, MSTM-v4 FMM)" begin
    using Rotations: RotZYZ
    using TransitionMatrices: SVector, norm, I, AbstractShape,
                              Spheroid, Prism, ClusterShape, ClusterTMatrix,
                              EBCM, ConformalIITM, MieTransitionMatrix,
                              transition_matrix, cluster_transition_matrix,
                              vswf_translation_matrix, vswf, rotate,
                              scattering_cross_section, extinction_cross_section,
                              asymmetry_parameter, volume, volume_equivalent_radius,
                              rmax, rmin, refractive_index, wigner_d_recursion!,
                              OrderDegreeIterator, _is_reciprocal,
                              _solver_computation_spec

    λ = 2π
    k = 1.0

    # 1. Exact VSWF translation theorem: pointwise regular/outgoing + group composition + reverse_dir
    r_vec = SVector(0.8, -1.1, 1.3)
    x_dst = SVector(0.25, 0.2, -0.3)
    x_src = x_dst + r_vec
    sph(x) = (norm(x), acos(x[3] / norm(x)), atan(x[2], x[1]))
    r_d, θ_d, φ_d = sph(x_dst)
    r_s, θ_s, φ_s = sph(x_src)
    N_dst, N_src = 20, 3
    modes_d = collect(OrderDegreeIterator(N_dst))
    modes_s = collect(OrderDegreeIterator(N_src))
    for kind in (:regular, :outgoing)
        M_tr = vswf_translation_matrix(r_vec, k, N_dst, N_src; kind)
        j = findfirst(==((2, -1)), modes_s)
        M_t, N_t = vswf(kind, -1, 2, k, r_s, θ_s, φ_s)
        M_rec = zero(SVector{3, ComplexF64})
        N_rec = zero(SVector{3, ComplexF64})
        for (i, (ν, μ)) in enumerate(modes_d)
            Md, Nd = vswf(:regular, μ, ν, k, r_d, θ_d, φ_d)
            M_rec += M_tr[2i - 1, 2j - 1] * Md + M_tr[2i, 2j - 1] * Nd
            N_rec += M_tr[2i - 1, 2j] * Md + M_tr[2i, 2j] * Nd
        end
        tol = kind === :regular ? 1e-13 : 1e-10
        @test norm(M_rec - M_t) / norm(M_t) < tol
        @test norm(N_rec - N_t) / norm(N_t) < tol
    end
    # Zero separation returns identity for :regular and throws for :outgoing
    J0 = vswf_translation_matrix(SVector(0.0, 0.0, 0.0), k, 2, 2; kind = :regular)
    @test norm(J0 - Matrix{ComplexF64}(I, size(J0)...)) < 1e-15
    @test_throws ArgumentError vswf_translation_matrix(SVector(0.0, 0.0, 0.0), k, 2, 2; kind = :outgoing)
    @test_throws ArgumentError vswf_translation_matrix(r_vec, k, 2, 2; kind = :bogus)

    # Group composition J(r2) * J(r1) == J(r1 + r2)
    r1 = SVector(0.6, -0.7, 0.9)
    r2 = SVector(-0.4, 0.7, 0.5)
    J1 = vswf_translation_matrix(r1, k, 16, 3; kind = :regular)
    J2 = vswf_translation_matrix(r2, k, 10, 16; kind = :regular)
    J12 = vswf_translation_matrix(r1 + r2, k, 10, 3; kind = :regular)
    @test norm(J2 * J1 - J12) / norm(J12) < 1e-13

    # 2. Single-particle shift invariance (exact to machine precision)
    T_mie = MieTransitionMatrix{ComplexF64, 4}(1.0, 1.5 + 0.02im)
    T_shift = cluster_transition_matrix([T_mie], [SVector(0.4, -0.5, 0.3)], λ, 10;
        origin = SVector(0.0, 0.0, 0.0))
    @test isapprox(scattering_cross_section(T_shift, λ), scattering_cross_section(T_mie, λ); rtol = 1e-12)
    @test isapprox(extinction_cross_section(T_shift, λ), extinction_cross_section(T_mie, λ); rtol = 1e-12)
    @test isapprox(asymmetry_parameter(T_shift, λ), asymmetry_parameter(T_mie, λ); rtol = 1e-12)

    # 3. Touching lossless bisphere along z-axis (tests is_axial_neg + reverse_dir, reciprocity, energy conservation)
    T_s = MieTransitionMatrix{ComplexF64, 4}(0.5, 1.5 + 0.0im)
    pos2 = [SVector(0.0, 0.0, -0.5), SVector(0.0, 0.0, 0.5)]
    T_bi_lu = cluster_transition_matrix([T_s, T_s], pos2, λ, 7; linear_solver = :lu)
    T_bi_gm = cluster_transition_matrix([T_s, T_s], pos2, λ, 7; linear_solver = :gmres, gmres_tol = 1e-11)
    Csca_bi = scattering_cross_section(T_bi_lu, λ)
    Cext_bi = extinction_cross_section(T_bi_lu, λ)
    @test abs(Cext_bi - Csca_bi) / Cext_bi < 1e-12
    @test norm(T_bi_lu.container .- T_bi_gm.container) / norm(T_bi_lu.container) < 1e-9
    @test _is_reciprocal(T_bi_lu; tol = 1e-11)

    # 4. Heterogeneous non-spherical cluster (Spheroid + Prism + Sphere): ClusterShape + 3D rotation invariance
    s1 = Spheroid(0.4, 0.6, 1.45 + 0.01im)
    s2 = Prism(6, 0.35, 0.5, 1.4 + 0.02im)
    s3 = Spheroid(0.4, 0.4, 1.55 + 0.01im)
    pos3 = [SVector(-0.8, 0.0, 0.0), SVector(0.7, 0.5, -0.2), SVector(0.1, -0.9, 0.4)]
    cl_het = ClusterShape([s1, s2, s3], pos3)
    @test isapprox(volume(cl_het), volume(s1) + volume(s2) + volume(s3); rtol = 1e-12)
    @test volume_equivalent_radius(cl_het) > 0.0
    @test rmax(cl_het) > 1.0 && rmin(cl_het) == 0.0
    slv_het = ClusterTMatrix(7, [EBCM(4, 32), ConformalIITM(4, 6, 10), EBCM(4, 32)]; linear_solver = :auto)
    T_het = transition_matrix(cl_het, λ, slv_het)

    rot = RotZYZ(0.4, 0.9, -0.7)
    T1 = transition_matrix(s1, λ, EBCM(4, 32))
    T2 = transition_matrix(s2, λ, ConformalIITM(4, 6, 10))
    T3 = MieTransitionMatrix{ComplexF64, 4}(0.4, 1.55 + 0.01im)
    T_het_rot = cluster_transition_matrix([rotate(T1, rot), rotate(T2, rot), T3],
        [rot * p for p in pos3], λ, 7; linear_solver = :lu)
    @test isapprox(scattering_cross_section(T_het, λ), scattering_cross_section(T_het_rot, λ); rtol = 1e-10)
    @test isapprox(extinction_cross_section(T_het, λ), extinction_cross_section(T_het_rot, λ); rtol = 1e-10)
    @test isapprox(asymmetry_parameter(T_het, λ), asymmetry_parameter(T_het_rot, λ); rtol = 1e-10)

    # 5. MSTM v4 Octree FMM (:fmm) + leaf Block-Jacobi matches exact :lu on a 12-sphere cluster
    pos12 = [SVector(1.2 * ix, 1.2 * iy, 1.2 * iz) for ix in 0:1, iy in 0:1, iz in 0:2][:]
    sp12 = Spheroid(0.4, 0.4, 1.5 + 0.01im)
    cl12 = ClusterShape(fill(sp12, 12), pos12)
    T12_lu = transition_matrix(cl12, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :lu))
    T12_fmm = transition_matrix(cl12, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :fmm,
        gmres_tol = 1e-8, fmm_leaf_size = 4, fmm_eta = 1.25))
    @test norm(T12_fmm.container .- T12_lu.container) / norm(T12_lu.container) < 2e-5
    @test isapprox(scattering_cross_section(T12_fmm, λ), scattering_cross_section(T12_lu, λ); rtol = 2e-5)

    # 6. GPU / KernelAbstractions backend (:gmres in Float64 & Float32, :fmm in Float64)
    using KernelAbstractions
    bk64 = TransitionMatrices.gpu_backend(KernelAbstractions.CPU())
    bk32 = TransitionMatrices.gpu_backend(KernelAbstractions.CPU(); precision = Float32)
    T_het_ka64 = cluster_transition_matrix([T1, T2, T3], pos3, λ, 7; linear_solver = :gmres, backend = bk64)
    T_het_ka32 = cluster_transition_matrix([T1, T2, T3], pos3, λ, 7; linear_solver = :gmres, backend = bk32)
    @test norm(T_het_ka64.container .- T_het.container) / norm(T_het.container) < 1e-7
    @test norm(T_het_ka32.container .- T_het.container) / norm(T_het.container) < 5e-5
    T12_fmm_ka64 = transition_matrix(cl12, λ, ClusterTMatrix(6, EBCM(3, 24); linear_solver = :fmm);
        backend = bk64)
    @test norm(T12_fmm_ka64.container .- T12_fmm.container) / norm(T12_fmm.container) < 1e-7
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 5;
        linear_solver = :lu, backend = bk64)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 5;
        linear_solver = :gmres, gmres_tol = 1e-7, backend = bk32)

    # 7. High-order Wigner-d (n = 86), nearly-axial tilt, rectangular translation,
    #    refractive_index(::ClusterShape), wrapper without `.m`, SVector radii,
    #    no-far-boxes FMM fast path, strict mode, and validation errors
    d86 = zeros(Float64, 1)
    wigner_d_recursion!(d86, 86, 85, 86, 0.7)
    @test isfinite(d86[1]) && d86[1] != 0.0

    # Nearly-axial (1e-9, 0, 1) retains tilt (non-zero m=0 <-> m=±1 coupling)
    J_tilt = vswf_translation_matrix(SVector(1e-9, 0.0, 1.0), k, 1, 1; kind = :regular)
    @test maximum(abs, J_tilt[1:2, 3:4]) > 1e-11

    # Rectangular translation uses bounded column blocks cleanly
    J_rect = vswf_translation_matrix(r_vec, k, 1, 8; kind = :regular)
    @test size(J_rect) == (6, 2 * 8 * 10) && all(isfinite, J_rect)

    # Spatial refractive_index(c::ClusterShape, x)
    @test refractive_index(cl_het, pos3[1] - cl_het.center) == s1.m
    @test refractive_index(cl_het, pos3[3] - cl_het.center) == s3.m
    @test refractive_index(cl_het, SVector(50.0, 0.0, 0.0)) == one(ComplexF64)

    # Custom AbstractShape wrapper without `.m` field
    struct _NoMShape <: AbstractShape{Float64, ComplexF64}
        inner::Spheroid{Float64, ComplexF64}
    end
    TransitionMatrices.rmax(w::_NoMShape) = rmax(w.inner)
    TransitionMatrices.rmin(w::_NoMShape) = rmin(w.inner)
    TransitionMatrices.volume(w::_NoMShape) = volume(w.inner)
    TransitionMatrices.volume_equivalent_radius(w::_NoMShape) = volume_equivalent_radius(w.inner)
    TransitionMatrices.refractive_index(w::_NoMShape, x) = refractive_index(w.inner, x)
    cl_wrap = ClusterShape([_NoMShape(s1)], [SVector(0.0, 0.0, 0.0)])
    @test refractive_index(cl_wrap, SVector(0.0, 0.0, 0.0)) == s1.m

    # No-far-boxes FMM fast path (2 distant monomers in one leaf: skips huge far Wigner build) + SVector radii
    T_far2 = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 4)
    @test all(isfinite, T_far2.container)
    T_far2_ka = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 4, backend = bk64)
    @test norm(T_far2_ka.container .- T_far2.container) / norm(T_far2.container) < 1e-12

    # Asymmetric 4-sphere tree ({0, 2, 3, 5}, fmm_leaf_size = 1): verifies directed M2L edges (no double counting)
    pos_asym = [SVector(0.0, 0.0, 0.0), SVector(2.0, 0.0, 0.0),
                SVector(3.0, 0.0, 0.0), SVector(5.0, 0.0, 0.0)]
    T_s3 = MieTransitionMatrix{ComplexF64, 3}(0.4, 1.5 + 0.01im)
    T_as_cpu = cluster_transition_matrix(fill(T_s3, 4), pos_asym, λ, 5;
        radii = fill(0.4, 4), linear_solver = :fmm, fmm_leaf_size = 1, fmm_eta = 1.25)
    T_as_ka  = cluster_transition_matrix(fill(T_s3, 4), pos_asym, λ, 5;
        radii = fill(0.4, 4), linear_solver = :fmm, fmm_leaf_size = 1, fmm_eta = 1.25, backend = bk64)
    @test norm(T_as_ka.container .- T_as_cpu.container) / norm(T_as_cpu.container) < 1e-10

    # Distant 2-monomer cluster with fmm_leaf_size = 1: leaves interact directly, root M2M/L2L is pruned!
    T_far_leaf1 = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 1)
    T_far_leaf1_ka = cluster_transition_matrix([T_s, T_s],
        [SVector(-1000.0, 0.0, 0.0), SVector(1000.0, 0.0, 0.0)], λ, 1;
        radii = SVector(0.5, 0.5), linear_solver = :fmm, fmm_leaf_size = 1, backend = bk64)
    @test norm(T_far_leaf1_ka.container .- T_far_leaf1.container) / norm(T_far_leaf1.container) < 1e-12

    # Float32 axial overflow detection:
    #   (a) N = 12 close pair exercises Rotation-Axial-Rotation KA fallback
    #   (b) N = 8 very close triple exercises SMUTHI radial Hankel table overflow check
    T_o12 = MieTransitionMatrix{ComplexF64, 12}(0.10, 1.5 + 0.0im)
    @test_throws ArgumentError cluster_transition_matrix([T_o12, T_o12],
        [SVector(0.0, 0.0, 0.0), SVector(0.25, 0.0, 0.0)], λ, 2;
        linear_solver = :gmres, backend = bk32)
    T_o8 = MieTransitionMatrix{ComplexF64, 8}(0.02, 1.5 + 0.0im)
    @test_throws ArgumentError cluster_transition_matrix([T_o8, T_o8, T_o8],
        [SVector(0.0, 0.0, 0.0), SVector(0.04, 0.0, 0.0), SVector(0.02, 0.035, 0.0)], λ, 2;
        linear_solver = :gmres, backend = bk32)

    # Equilateral triangle (d_min == d_max) + mixed monomer orders on SMUTHI KA64 & KA32
    pos_eq = [SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0), SVector(0.5, sqrt(3) / 2, 0.0)]
    Ts_mix = [MieTransitionMatrix{ComplexF64, 3}(0.35, 1.5 + 0.01im),
              MieTransitionMatrix{ComplexF64, 4}(0.38, 1.45 + 0.01im),
              MieTransitionMatrix{ComplexF64, 2}(0.30, 1.55 + 0.01im)]
    T_eq_lu   = cluster_transition_matrix(Ts_mix, pos_eq, λ, 6; linear_solver = :lu)
    T_eq_ka64 = cluster_transition_matrix(Ts_mix, pos_eq, λ, 6; linear_solver = :gmres, backend = bk64)
    T_eq_ka32 = cluster_transition_matrix(Ts_mix, pos_eq, λ, 6; linear_solver = :gmres, backend = bk32)
    @test norm(T_eq_ka64.container .- T_eq_lu.container) / norm(T_eq_lu.container) < 1e-7
    @test norm(T_eq_ka32.container .- T_eq_lu.container) / norm(T_eq_lu.container) < 5e-5

    # Non-finite / non-positive wavelength rejection
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, Inf, 2)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, 0.0, 2)

    # Strict mode rejects unconverged GMRES
    @test_throws ErrorException cluster_transition_matrix([T_s, T_s], pos2, λ, 3;
        linear_solver = :gmres, gmres_tol = 1e-14, gmres_maxiter = 1, strict = true)

    spec = _solver_computation_spec(slv_het, T_het)
    @test occursin("MSTM", spec.method)
    @test_throws ArgumentError ClusterShape([s1, s1], [SVector(0.0, 0.0, 0.0), SVector(0.5, 0.0, 0.0)])
    @test_throws ArgumentError ClusterShape(AbstractShape[], SVector{3, Float64}[])
    @test_throws ArgumentError ClusterTMatrix(0, EBCM(3, 20))
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); linear_solver = :bogus)
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); fmm_eta = 0.5)
    @test_throws ArgumentError ClusterTMatrix(4, EBCM(3, 20); block_size = 0)
    @test_throws ArgumentError cluster_transition_matrix([T_s], pos2, λ, 4)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4; linear_solver = :fmm)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4;
        radii = [0.5, 0.5], linear_solver = :fmm, fmm_eta = 0.5)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s],
        [SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.0)], λ, 4)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4;
        linear_solver = :gmres, block_size = -1)
    @test_throws ArgumentError cluster_transition_matrix([T_s, T_s], pos2, λ, 4;
        radii = [0.5, 0.5], linear_solver = :fmm, backend = bk32)
end
