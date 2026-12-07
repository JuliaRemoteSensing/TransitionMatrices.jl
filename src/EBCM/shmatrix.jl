# ── Sh-matrix moment-separation feature ──────────────────────────────────────
#
# The EBCM surface integrals that build `𝐏` and `𝐔` all have the form
#
#     ∫ (angular×geometry) · f_n(kr) · g_{n′}(s·kr) dϑ ,
#
# where `f,g` are Riccati–Bessel functions `ψ,ψ′,χ,χ′`, `k = 2π/λ` is the size
# parameter and `s` the relative refractive index. Expanding the radial
# functions in their power series (DLMF 10.53, coefficients `_β`,`_γ` — the same
# tables used by the `F⁺` stabilization) factors every integral as
#
#     ∫ = Σ_{terms} [size/material coefficient in (k,s)] × [shape-only moment M(q)] ,
#
# where the *shape moment* `M(q) = ∫ (angular×geometry) · r^q dϑ` depends only on
# the particle geometry and the azimuthal index `m`, **not** on `k` or `s`. The
# moments are therefore computed once (`prepare_sh`); each `(λ, s)` evaluation is
# a cheap coefficient×moment sum, which is what makes parameter sweeps fast.
#
# This is the same idea as the `F⁺` construction (expand and integrate term by
# term), generalized to every EBCM integral. It also recovers the spheroid `𝐔`
# stabilization for free: for a spheroid the negative-`r`-power moments vanish
# analytically, so — computed at high precision — they contribute ≈0 and the
# catastrophic cancellation in the irregular `χ_n·ψ_{n′}` products never forms.
#
# References (full entries in the README "Methods & references"):
# - Farafonov et al. (2003) — the size/material vs geometry parameter separation;
#   Petrov et al. (2007, 2009) — the "Sh-matrix" name and formalism.
# - Somerville et al. (2013) — the `F⁺` projection reused for the radial integrals.

# ── Radial power-series term tables (reuse `_β`, `_γ`) ────────────────────────
#
# For order `n`, each Riccati–Bessel function is `Σ_{b≥0} c_b · z^{base+2b}`:
#   ψ_n(z)  : base = n+1,   c_b = β_{n,b}
#   ψ′_n(z) : base = n,     c_b = β_{n,b}·(n+1+2b)
#   χ_n(z)  : base = -n,    c_b = γ_{n,b}
#   χ′_n(z) : base = -n-1,  c_b = γ_{n,b}·(2b-n)
@doc raw"""
    _sh_series(kind, n, B, R) -> (base, coeffs::Vector{R})

Coefficients `c_b` (`b = 0:B-1`) and the lowest exponent `base` of the power
series of a Riccati–Bessel function `kind ∈ (:ψ, :ψ′, :χ, :χ′)` of order `n`,
i.e. ``f_n(z) = \sum_b \text{coeffs}[b+1] \cdot z^{\text{base} + 2b}``.
"""
function _sh_series(kind::Symbol, n::Integer, B::Integer, ::Type{R}) where {R}
    coeffs = Vector{R}(undef, B)
    if kind === :ψ
        base = n + 1
        for b in 0:(B - 1)
            coeffs[b + 1] = R(_β(n, b))
        end
    elseif kind === :ψ′
        base = n
        for b in 0:(B - 1)
            coeffs[b + 1] = R(_β(n, b)) * (n + 1 + 2b)
        end
    elseif kind === :χ
        base = -n
        for b in 0:(B - 1)
            coeffs[b + 1] = R(_γ(n, b))
        end
    elseif kind === :χ′
        base = -n - 1
        for b in 0:(B - 1)
            coeffs[b + 1] = R(_γ(n, b)) * (2b - n)
        end
    else
        throw(ArgumentError("unknown Riccati–Bessel kind $kind"))
    end
    return base, coeffs
end

# ── Precomputed coefficient tables (size/material-independent) ────────────────
"""
    _sh_coeff_tables(nₘₐₓ, B, R) -> NamedTuple(ψ, ψ′, χ, χ′)

Build the radial power-series coefficient tables once (they depend only on the
order and `B`, not on `k`/`mᵣ`), so a parameter sweep never re-runs the BigInt
`_β`/`_γ` arithmetic. Each entry is an `OffsetVector` over `n = 1:nₘₐₓ` of
`(base, coeffs)` from `_sh_series`.
"""
function _sh_coeff_tables(nₘₐₓ::Integer, B::Integer, ::Type{R}) where {R}
    mk(kind) = OffsetArray([_sh_series(kind, n, B, R) for n in 1:nₘₐₓ], 1:nₘₐₓ)
    return (ψ = mk(:ψ), ψ′ = mk(:ψ′), χ = mk(:χ), χ′ = mk(:χ′))
end

# ── Per-evaluation power weighting ────────────────────────────────────────────
@doc raw"""
    _sh_weighted(tbl, nₘᵢₙ, nₘₐₓ, z) -> OffsetVector of (base, w)

Fold the argument power ``z^{\text{base}+2b}`` into the series coefficients, giving
``w[b+1] = \text{coeffs}[b+1]\cdot z^{\text{base}+2b}``, with `z = k` for the regular factor `f(kr)`
or `z = s·k` for the internal factor `g(s·kr)`. Built once per `(k, mᵣ)` point
per order and reused across all integrands. Powers advance incrementally — no
`^` in the hot loop. The `base` is kept so `_sh_conv` can index the
shape moment by the correct `r`-power.
"""
function _sh_weighted(tbl, nₘᵢₙ::Integer, nₘₐₓ::Integer, z::Number)
    z2 = z * z
    Tz = typeof(z * one(eltype(tbl[nₘᵢₙ][2])))
    out = OffsetArray(Vector{Tuple{Int, Vector{Tz}}}(undef, nₘₐₓ - nₘᵢₙ + 1), nₘᵢₙ:nₘₐₓ)
    for n in nₘᵢₙ:nₘₐₓ
        base, cf = tbl[n]
        B = length(cf)
        w = Vector{Tz}(undef, B)
        zb = z^base
        @inbounds for b in 1:B
            w[b] = cf[b] * zb
            zb *= z2
        end
        out[n] = (base, w)
    end
    return out
end

# ── Folded coefficient×moment reconstruction ──────────────────────────────────
@doc raw"""
    _sh_conv(f, g, M, shift) -> Complex

Reconstruct ``\int (\text{geometry}) \cdot f_n(kr) \cdot g_{n'}(s\cdot kr) \cdot r^{\text{shift}} \, d\vartheta`` from the
weighted radial terms `f = (basef, u)`, `g = (baseg, v)` (see `_sh_weighted`)
and the shape-moment lookup `M(q)`. The double sum is folded along the
anti-diagonals `j = b+c`: the `r`-power is ``q_0 + 2j`` (``q_0 = \text{basef}+\text{baseg}+\text{shift}``)
and depends only on `j`, so the moment `M` is fetched `O(B)` times instead of
`O(B²)`, and the inner convolution ``\sum_{b+c=j} u[b]\cdot v[c]`` reuses the precomputed
weighted terms with no `^` and no per-term coefficient work.
"""
@inline function _sh_conv(f, g, M, shift::Integer)
    basef, u = f
    baseg, v = g
    Bf = length(u)
    Bg = length(v)
    q0 = basef + baseg + shift
    acc = zero(eltype(v))
    @inbounds for j in 0:(Bf + Bg - 2)
        si = zero(eltype(v))
        for b in max(0, j - (Bg - 1)):min(j, Bf - 1)
            si += u[b + 1] * v[j - b + 1]
        end
        acc += si * M(q0 + 2j)
    end
    return acc
end

# ── High-precision shape widening (for the vanishing negative-power moments) ──
function _sh_widen(s::Spheroid, ::Type{R}) where {R}
    Spheroid{R, Complex{R}}(R(s.a), R(s.c), Complex{R}(s.m))
end
# Fallback: a general shape is used at its native precision. The negative-power
# moments then carry only native round-off, so the analytic `𝐔` stabilization is
# *not* available for non-spheroid shapes (gated in `prepare_sh`); `𝐏` and the
# parameter-sweep reuse work for any axisymmetric shape.
_sh_widen(s, ::Type{R}) where {R} = s

# ── Shape moments for one azimuthal index `m` ────────────────────────────────
@doc raw"""
    _sh_geometry(shape, Ng, qlo, qhi; momtype, store) -> NamedTuple

Compute the `m`-independent geometry once: the (high-precision) Gauss–Legendre
nodes/weights, the polar angles `ϑ`, and the two `r`-power weight tables shared
by every azimuthal block,

  ``WR[i,q] = w_i r'_i r_i^q``     (for the `τd`/`πd` families)
  ``Wq[i,q] = w_i r_i^q``          (for the `ππττ` family, which carries no `r′`)

`gaussquad` and the ``r_i^q`` table do not depend on `m`, so hoisting them out of
the per-`m` loop avoids recomputing them `nₘₐₓ+1` times.

The weights are also returned cast to the fast accumulation type
`Tf = store<:IEEEFloat ? store : momtype` as `WRf`/`Wqf`: the catastrophic
cancellation lives entirely in the negative-`r`-power (`q<0`) moments, so the
well-conditioned ``q \ge 0`` bulk can be contracted in hardware precision while only
the `q<0` part keeps the slow `momtype` accumulation (see `_sh_moments_m`).
"""
function _sh_geometry(shape, Ng::Integer, qlo::Integer, qhi::Integer;
        momtype::Type{R} = BigFloat, store::Type = Float64) where {R}
    sym = has_symmetric_plane(shape)
    ng = sym ? Ng ÷ 2 : Ng

    sh = _sh_widen(shape, R)
    x, w, r, r′ = gaussquad(sh, Ng)
    ϑ = acos.(x)

    nq = qhi - qlo + 1
    WR = OffsetArray(zeros(R, ng, nq), 1:ng, qlo:qhi)
    Wq = OffsetArray(zeros(R, ng, nq), 1:ng, qlo:qhi)
    for i in 1:ng
        ri = r[i]
        wi = w[i]
        wri = wi * r′[i]
        rqᵢ = one(R)
        Wq[i, 0] = wi
        WR[i, 0] = wri
        for q in 1:qhi
            rqᵢ *= ri
            Wq[i, q] = wi * rqᵢ
            WR[i, q] = wri * rqᵢ
        end
        rqᵢ = one(R)
        for q in -1:-1:qlo
            rqᵢ /= ri
            Wq[i, q] = wi * rqᵢ
            WR[i, q] = wri * rqᵢ
        end
    end

    Tf = store <: Base.IEEEFloat ? store : R
    WRf = Tf === R ? WR : Tf.(WR)
    Wqf = Tf === R ? Wq : Tf.(Wq)

    return (; sym, ng, ϑ, WR, Wq, WRf, Wqf, qlo, qhi)
end

@doc raw"""
    _sh_moments_m(geom, m, nₘₐₓ; store) -> NamedTuple

Compute the shape-only moment tables for azimuthal index `m` from the shared
`_sh_geometry` `geom`, stored as `store` (default `Float64`). Families
(sum over `i in 1:ng`, mirroring `ebcm_matrices_m₀`):

  ``M_{\tau d}[n,n',q]  = \sum_i WR[i,q]\,\tau[i,n]\,d[i,n']``
  ``M_{\pi d}[n,n',q]  = \sum_i WR[i,q]\,\pi[i,n]\,d[i,n']``   (only `m>0`)
  ``M_{\pi\pi\tau\tau}[n,q]   = \sum_i Wq[i,q]\,(\pi[i,n]^2+\tau[i,n]^2)``

``Md\tau[n,n',q] = M\tau d[n',n,q]`` exactly (swap the two orders), so it is not stored —
the assembly reads `Mτd` with the indices transposed. The angular products are
formed once per `(n,n′)` instead of once per `q`.

**Precision split.** The catastrophic cancellation that motivates the
high-precision accumulation lives entirely in the negative-`r`-power (`q<0`)
moments — for a spheroid those vanish analytically and must reach ≈0 rather than
round-off. The ``q \ge 0`` bulk is well conditioned, so it is contracted in the fast
type `Tf` (hardware float when `store` is one), while only the `q<0` slice keeps
the slow `momtype` accumulation. This is where most of the precompute time goes,
so the split is the dominant speedup; it leaves results unchanged because the
``q \ge 0`` moments never needed the extra precision.
"""
function _sh_moments_m(geom, m::Integer, nₘₐₓ::Integer;
        store::Type{Ts} = Float64, vanish_negative::Bool = false) where {Ts}
    WR, Wq, WRf, Wqf = geom.WR, geom.Wq, geom.WRf, geom.Wqf
    R = eltype(WR)
    Tf = eltype(WRf)
    ϑ = geom.ϑ
    ng = geom.ng
    qlo, qhi = geom.qlo, geom.qhi
    Ng = length(ϑ)
    mm = Int(m)
    nₘᵢₙ = max(1, mm)
    nq = qhi - qlo + 1

    # When the negative-power moments vanish analytically (spheroid), skip them
    # entirely (they stay 0) and integrate the well-conditioned q ≥ -1 moments in
    # the fast type; otherwise integrate q < 0 in the high-precision type and the
    # q ≥ 0 bulk fast.
    qbulk_lo = vanish_negative ? -1 : 0
    qneg = vanish_negative ? (1:0) : (qlo:-1)

    d = OffsetArray(zeros(R, Ng, nₘₐₓ - mm + 1), 1:Ng, mm:nₘₐₓ)
    τ = similar(d)
    πₘₙ = similar(d)
    for i in 1:Ng
        wigner_d_recursion!(view(d, i, :), 0, mm, nₘₐₓ, ϑ[i]; deriv = view(τ, i, :))
        for n in mm:nₘₐₓ
            πₘₙ[i, n] = pi_func(R, mm, n, ϑ[i]; d = d[i, n])
        end
    end
    # Fast-type copies of the angular functions for the well-conditioned q≥0 bulk.
    df = Tf === R ? d : Tf.(d)
    τf = Tf === R ? τ : Tf.(τ)
    πₘₙf = Tf === R ? πₘₙ : Tf.(πₘₙ)

    Mτd = OffsetArray(zeros(Ts, nₘₐₓ, nₘₐₓ, nq), 1:nₘₐₓ, 1:nₘₐₓ, qlo:qhi)
    Mπd = OffsetArray(zeros(Ts, nₘₐₓ, nₘₐₓ, nq), 1:nₘₐₓ, 1:nₘₐₓ, qlo:qhi)
    Mππττ = OffsetArray(zeros(Ts, nₘₐₓ, nq), 1:nₘₐₓ, qlo:qhi)

    gτd = Vector{R}(undef, ng)
    gπd = Vector{R}(undef, ng)
    gτdf = Vector{Tf}(undef, ng)
    gπdf = Vector{Tf}(undef, ng)
    for n in nₘᵢₙ:nₘₐₓ, n′ in nₘᵢₙ:nₘₐₓ
        # q < 0: ill-conditioned, accumulate in momtype precision.
        @inbounds for i in 1:ng
            dᵢ = d[i, n′]
            gτd[i] = τ[i, n] * dᵢ
            gπd[i] = πₘₙ[i, n] * dᵢ
        end
        @inbounds for q in qneg
            sτd = zero(R)
            sπd = zero(R)
            for i in 1:ng
                wr = WR[i, q]
                sτd += wr * gτd[i]
                sπd += wr * gπd[i]
            end
            Mτd[n, n′, q] = Ts(sτd)
            Mπd[n, n′, q] = Ts(sπd)
        end
        # q ≥ qbulk_lo: well conditioned, fast accumulation.
        @inbounds for i in 1:ng
            dᵢ = df[i, n′]
            gτdf[i] = τf[i, n] * dᵢ
            gπdf[i] = πₘₙf[i, n] * dᵢ
        end
        @inbounds for q in qbulk_lo:qhi
            sτd = zero(Tf)
            sπd = zero(Tf)
            @simd for i in 1:ng
                wr = WRf[i, q]
                sτd += wr * gτdf[i]
                sπd += wr * gπdf[i]
            end
            Mτd[n, n′, q] = Ts(sτd)
            Mπd[n, n′, q] = Ts(sπd)
        end
    end

    gππττ = Vector{R}(undef, ng)
    gππττf = Vector{Tf}(undef, ng)
    for n in nₘᵢₙ:nₘₐₓ
        @inbounds for i in 1:ng
            gππττ[i] = πₘₙ[i, n]^2 + τ[i, n]^2
        end
        @inbounds for q in qneg
            sm = zero(R)
            for i in 1:ng
                sm += Wq[i, q] * gππττ[i]
            end
            Mππττ[n, q] = Ts(sm)
        end
        @inbounds for i in 1:ng
            gππττf[i] = πₘₙf[i, n]^2 + τf[i, n]^2
        end
        @inbounds for q in qbulk_lo:qhi
            sm = zero(Tf)
            @simd for i in 1:ng
                sm += Wqf[i, q] * gππττf[i]
            end
            Mππττ[n, q] = Ts(sm)
        end
    end

    return (; Mτd, Mπd, Mππττ, nₘᵢₙ, qlo, qhi, sym = geom.sym, ng)
end

# Default `q` band wide enough for every `m=0..nₘₐₓ` integrand:
#   lowest  : χ′_n·ψ_{n′}/(kr)²  → (-n-1)+(n′)-2 ≥ -(nₘₐₓ+2)
#   highest : ψ_n·ψ_{n′}         → (n+1)+(n′+1)+2(B-1) ≤ 2nₘₐₓ+2B
_sh_qband(nₘₐₓ::Integer, B::Integer) = (-(nₘₐₓ + 2), 2nₘₐₓ + 2B)

# Bounds-safe moment lookup (terms outside the stored band are negligibly small
# high-order tails / analytically absent low orders).
@inline function _sh_lookup(M3, n::Integer, n′::Integer, q::Integer, qlo::Integer,
        qhi::Integer)
    (qlo ≤ q ≤ qhi) ? (@inbounds M3[n, n′, q]) : zero(eltype(M3))
end
@inline function _sh_lookup(M2, n::Integer, q::Integer, qlo::Integer, qhi::Integer)
    (qlo ≤ q ≤ qhi) ? (@inbounds M2[n, q]) : zero(eltype(M2))
end

# ── m=0 assembly from moments (mirrors `ebcm_matrices_m₀`) ────────────────────
"""
    _sh_matrices_m₀(mom, coeffs, k, s, nₘₐₓ, CT) -> (𝐏, 𝐔)

Reconstruct the `m=0` `𝐏` and `𝐔` blocks from the precomputed `m=0` moment
tables `mom` and the size/material-independent coefficient tables `coeffs` at
size parameter `k` and refractive index `s`. The algebra reproduces
`ebcm_matrices_m₀` term by term.
"""
function _sh_matrices_m₀(mom, coeffs, k::Real, s::Number, nₘₐₓ::Integer,
        ::Type{CT}) where {CT}
    R = real(CT)
    sym = mom.sym
    qlo, qhi = mom.qlo, mom.qhi
    Mτd, Mππττ = mom.Mτd, mom.Mππττ

    a = [n * (n + 1) for n in 1:nₘₐₓ]
    A = [√(R(2n + 1) / (2n * (n + 1))) for n in 1:nₘₐₓ]

    sc = Complex{R}(s)
    kk = R(k)
    sk = sc * kk
    Uψ = _sh_weighted(coeffs.ψ, 1, nₘₐₓ, kk)
    Uψ′ = _sh_weighted(coeffs.ψ′, 1, nₘₐₓ, kk)
    Uχ = _sh_weighted(coeffs.χ, 1, nₘₐₓ, kk)
    Uχ′ = _sh_weighted(coeffs.χ′, 1, nₘₐₓ, kk)
    Vψ = _sh_weighted(coeffs.ψ, 1, nₘₐₓ, sk)
    Vψ′ = _sh_weighted(coeffs.ψ′, 1, nₘₐₓ, sk)

    𝐏 = zeros(CT, 2nₘₐₓ, 2nₘₐₓ)
    𝐏₁₁ = view(𝐏, 1:nₘₐₓ, 1:nₘₐₓ)
    𝐏₂₂ = view(𝐏, (nₘₐₓ + 1):(2nₘₐₓ), (nₘₐₓ + 1):(2nₘₐₓ))
    𝐔 = zeros(CT, 2nₘₐₓ, 2nₘₐₓ)
    𝐔₁₁ = view(𝐔, 1:nₘₐₓ, 1:nₘₐₓ)
    𝐔₂₂ = view(𝐔, (nₘₐₓ + 1):(2nₘₐₓ), (nₘₐₓ + 1):(2nₘₐₓ))

    # Mdτ[n,n′,q] = Mτd[n′,n,q] exactly, so read Mτd with the orders swapped.
    Mτd_q(n, n′) = q -> _sh_lookup(Mτd, n, n′, q, qlo, qhi)
    Mdτ_q(n, n′) = q -> _sh_lookup(Mτd, n′, n, q, qlo, qhi)
    Mππττ_q(n) = q -> _sh_lookup(Mππττ, n, q, qlo, qhi)

    for n in 1:nₘₐₓ, n′ in 1:nₘₐₓ

        sym && isodd(n + n′) && continue
        if n != n′
            fτd = Mτd_q(n, n′)
            fdτ = Mdτ_q(n, n′)
            PL₁ = kk * _sh_conv(Uψ[n], Vψ[n′], fτd, 0)
            PL₂ = kk * _sh_conv(Uψ[n], Vψ[n′], fdτ, 0)
            PL₇ = kk * _sh_conv(Uψ′[n], Vψ′[n′], fτd, 0) +
                  (a[n] / sc / kk) * _sh_conv(Uψ[n], Vψ[n′], fτd, -2)
            PL₈ = kk * _sh_conv(Uψ′[n], Vψ′[n′], fdτ, 0) +
                  (a[n′] / sc / kk) * _sh_conv(Uψ[n], Vψ[n′], fdτ, -2)

            UL₁ = kk * _sh_conv(Uχ[n], Vψ[n′], fτd, 0)
            UL₂ = kk * _sh_conv(Uχ[n], Vψ[n′], fdτ, 0)
            UL₇ = kk * _sh_conv(Uχ′[n], Vψ′[n′], fτd, 0) +
                  (a[n] / sc / kk) * _sh_conv(Uχ[n], Vψ[n′], fτd, -2)
            UL₈ = kk * _sh_conv(Uχ′[n], Vψ′[n′], fdτ, 0) +
                  (a[n′] / sc / kk) * _sh_conv(Uχ[n], Vψ[n′], fdτ, -2)

            pref = 1im * A[n] * A[n′] * (sc^2 - 1) / (sc * (a[n] - a[n′]))
            𝐏₁₁[n, n′] = pref * (a[n] * PL₂ - a[n′] * PL₁)
            𝐏₂₂[n, n′] = pref * (a[n] * PL₈ - a[n′] * PL₇)
            𝐔₁₁[n, n′] = pref * (a[n] * UL₂ - a[n′] * UL₁)
            𝐔₂₂[n, n′] = pref * (a[n] * UL₈ - a[n′] * UL₇)
        else
            fππττ = Mππττ_q(n)
            fτd = Mτd_q(n, n)
            PL̃₁ = _sh_conv(Uψ′[n], Vψ[n], fππττ, 0) -
                   sc * _sh_conv(Uψ[n], Vψ′[n], fππττ, 0)
            PL̃₂ = sc * _sh_conv(Uψ′[n], Vψ[n], fππττ, 0) -
                   _sh_conv(Uψ[n], Vψ′[n], fππττ, 0)
            PL̃₃ = (1 / sc / kk) * _sh_conv(Uψ[n], Vψ[n], fτd, -2)

            UL̃₁ = _sh_conv(Uχ′[n], Vψ[n], fππττ, 0) -
                   sc * _sh_conv(Uχ[n], Vψ′[n], fππττ, 0)
            UL̃₂ = sc * _sh_conv(Uχ′[n], Vψ[n], fππττ, 0) -
                   _sh_conv(Uχ[n], Vψ′[n], fππττ, 0)
            UL̃₃ = (1 / sc / kk) * _sh_conv(Uχ[n], Vψ[n], fτd, -2)

            𝐏₁₁[n, n] = -1im / sc * A[n]^2 * PL̃₁
            𝐏₂₂[n, n] = -1im / sc * A[n]^2 * (PL̃₂ + (sc^2 - 1) * a[n] * PL̃₃)
            𝐔₁₁[n, n] = -1im / sc * A[n]^2 * UL̃₁
            𝐔₂₂[n, n] = -1im / sc * A[n]^2 * (UL̃₂ + (sc^2 - 1) * a[n] * UL̃₃)
        end
    end

    return 𝐏, 𝐔
end

# ── m>0 assembly from moments (mirrors `_transition_matrix_m_core`) ───────────
@doc raw"""
    _sh_matrices_m(mom, coeffs, m, k, s, nₘₐₓ, CT) -> (𝐏, 𝐔)

Reconstruct the `m`-th `𝐏` and `𝐔` blocks (``2nn \times 2nn``, ``nn = n_{\max}-m+1`` for
``m \ge 1``) from the precomputed moment tables `mom` for that `m` and the
size/material-independent coefficient tables `coeffs`. The `K`-blocks use the
``M^{\pi d}`` family; the `L`-blocks reuse the same reconstruction as the `m=0` case
(with the `m`-dependent Wigner functions baked into `mom`). The algebra
reproduces `_transition_matrix_m_core` term by term.
"""
function _sh_matrices_m(mom, coeffs, m::Integer, k::Real, s::Number, nₘₐₓ::Integer,
        ::Type{CT}) where {CT}
    R = real(CT)
    sym = mom.sym
    qlo, qhi = mom.qlo, mom.qhi
    Mτd, Mπd, Mππττ = mom.Mτd, mom.Mπd, mom.Mππττ
    nₘᵢₙ = max(1, Int(m))
    nn = nₘₐₓ - nₘᵢₙ + 1

    a = OffsetArray([n * (n + 1) for n in nₘᵢₙ:nₘₐₓ], nₘᵢₙ:nₘₐₓ)
    A = OffsetArray([√(R(2n + 1) / (2n * (n + 1))) for n in nₘᵢₙ:nₘₐₓ], nₘᵢₙ:nₘₐₓ)

    sc = Complex{R}(s)
    kk = R(k)
    sk = sc * kk
    Uψ = _sh_weighted(coeffs.ψ, nₘᵢₙ, nₘₐₓ, kk)
    Uψ′ = _sh_weighted(coeffs.ψ′, nₘᵢₙ, nₘₐₓ, kk)
    Uχ = _sh_weighted(coeffs.χ, nₘᵢₙ, nₘₐₓ, kk)
    Uχ′ = _sh_weighted(coeffs.χ′, nₘᵢₙ, nₘₐₓ, kk)
    Vψ = _sh_weighted(coeffs.ψ, nₘᵢₙ, nₘₐₓ, sk)
    Vψ′ = _sh_weighted(coeffs.ψ′, nₘᵢₙ, nₘₐₓ, sk)

    𝐏 = zeros(CT, 2nn, 2nn)
    𝐏₁₁ = OffsetArray(view(𝐏, 1:nn, 1:nn), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)
    𝐏₁₂ = OffsetArray(view(𝐏, 1:nn, (nn + 1):(2nn)), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)
    𝐏₂₁ = OffsetArray(view(𝐏, (nn + 1):(2nn), 1:nn), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)
    𝐏₂₂ = OffsetArray(view(𝐏, (nn + 1):(2nn), (nn + 1):(2nn)), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)

    𝐔 = zeros(CT, 2nn, 2nn)
    𝐔₁₁ = OffsetArray(view(𝐔, 1:nn, 1:nn), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)
    𝐔₁₂ = OffsetArray(view(𝐔, 1:nn, (nn + 1):(2nn)), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)
    𝐔₂₁ = OffsetArray(view(𝐔, (nn + 1):(2nn), 1:nn), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)
    𝐔₂₂ = OffsetArray(view(𝐔, (nn + 1):(2nn), (nn + 1):(2nn)), nₘᵢₙ:nₘₐₓ, nₘᵢₙ:nₘₐₓ)

    # Mdτ[n,n′,q] = Mτd[n′,n,q] exactly, so read Mτd with the orders swapped.
    Mτd_q(n, n′) = q -> _sh_lookup(Mτd, n, n′, q, qlo, qhi)
    Mdτ_q(n, n′) = q -> _sh_lookup(Mτd, n′, n, q, qlo, qhi)
    Mπd_q(n, n′) = q -> _sh_lookup(Mπd, n, n′, q, qlo, qhi)
    Mππττ_q(n) = q -> _sh_lookup(Mππττ, n, q, qlo, qhi)

    for n in nₘᵢₙ:nₘₐₓ, n′ in nₘᵢₙ:nₘₐₓ

        if !(sym && iseven(n + n′))
            fπd = Mπd_q(n, n′)
            PK₁ = kk * _sh_conv(Uψ[n], Vψ′[n′], fπd, 0)
            PK₂ = kk * _sh_conv(Uψ′[n], Vψ[n′], fπd, 0)
            UK₁ = kk * _sh_conv(Uχ[n], Vψ′[n′], fπd, 0)
            UK₂ = kk * _sh_conv(Uχ′[n], Vψ[n′], fπd, 0)

            𝐏₁₂[n, n′] = A[n] * A[n′] * (sc^2 - 1) / sc * PK₁
            𝐏₂₁[n, n′] = A[n] * A[n′] * (1 - sc^2) / sc * PK₂
            𝐔₁₂[n, n′] = A[n] * A[n′] * (sc^2 - 1) / sc * UK₁
            𝐔₂₁[n, n′] = A[n] * A[n′] * (1 - sc^2) / sc * UK₂
        end

        if !(sym && isodd(n + n′))
            if n != n′
                fτd = Mτd_q(n, n′)
                fdτ = Mdτ_q(n, n′)
                PL₁ = kk * _sh_conv(Uψ[n], Vψ[n′], fτd, 0)
                PL₂ = kk * _sh_conv(Uψ[n], Vψ[n′], fdτ, 0)
                PL₇ = kk * _sh_conv(Uψ′[n], Vψ′[n′], fτd, 0) +
                      (a[n] / sc / kk) * _sh_conv(Uψ[n], Vψ[n′], fτd, -2)
                PL₈ = kk * _sh_conv(Uψ′[n], Vψ′[n′], fdτ, 0) +
                      (a[n′] / sc / kk) * _sh_conv(Uψ[n], Vψ[n′], fdτ, -2)

                UL₁ = kk * _sh_conv(Uχ[n], Vψ[n′], fτd, 0)
                UL₂ = kk * _sh_conv(Uχ[n], Vψ[n′], fdτ, 0)
                UL₇ = kk * _sh_conv(Uχ′[n], Vψ′[n′], fτd, 0) +
                      (a[n] / sc / kk) * _sh_conv(Uχ[n], Vψ[n′], fτd, -2)
                UL₈ = kk * _sh_conv(Uχ′[n], Vψ′[n′], fdτ, 0) +
                      (a[n′] / sc / kk) * _sh_conv(Uχ[n], Vψ[n′], fdτ, -2)

                pref = 1im * A[n] * A[n′] * (sc^2 - 1) / (sc * (a[n] - a[n′]))
                𝐏₁₁[n, n′] = pref * (a[n] * PL₂ - a[n′] * PL₁)
                𝐏₂₂[n, n′] = pref * (a[n] * PL₈ - a[n′] * PL₇)
                𝐔₁₁[n, n′] = pref * (a[n] * UL₂ - a[n′] * UL₁)
                𝐔₂₂[n, n′] = pref * (a[n] * UL₈ - a[n′] * UL₇)
            else
                fππττ = Mππττ_q(n)
                fτd = Mτd_q(n, n)
                PL̃₁ = _sh_conv(Uψ′[n], Vψ[n], fππττ, 0) -
                       sc * _sh_conv(Uψ[n], Vψ′[n], fππττ, 0)
                PL̃₂ = sc * _sh_conv(Uψ′[n], Vψ[n], fππττ, 0) -
                       _sh_conv(Uψ[n], Vψ′[n], fππττ, 0)
                PL̃₃ = (1 / sc / kk) * _sh_conv(Uψ[n], Vψ[n], fτd, -2)

                UL̃₁ = _sh_conv(Uχ′[n], Vψ[n], fππττ, 0) -
                       sc * _sh_conv(Uχ[n], Vψ′[n], fππττ, 0)
                UL̃₂ = sc * _sh_conv(Uχ′[n], Vψ[n], fππττ, 0) -
                       _sh_conv(Uχ[n], Vψ′[n], fππττ, 0)
                UL̃₃ = (1 / sc / kk) * _sh_conv(Uχ[n], Vψ[n], fτd, -2)

                𝐏₁₁[n, n] = -1im / sc * A[n]^2 * PL̃₁
                𝐏₂₂[n, n] = -1im / sc * A[n]^2 * (PL̃₂ + (sc^2 - 1) * a[n] * PL̃₃)
                𝐔₁₁[n, n] = -1im / sc * A[n]^2 * UL̃₁
                𝐔₂₂[n, n] = -1im / sc * A[n]^2 * (UL̃₂ + (sc^2 - 1) * a[n] * UL̃₃)
            end
        end
    end

    return 𝐏, 𝐔
end

# ── Two-step public API: `prepare_sh` then `transition_matrix(prep, λ, mᵣ)` ───
"""
    ShPreparation

Precomputed shape-only moment tables for the Sh-matrix moment-separation method,
returned by [`prepare_sh`](@ref). Holds the moments for every azimuthal index
`m = 0:nₘₐₓ`, which depend only on the particle geometry — not on the wavelength
or refractive index — so a single preparation feeds an arbitrarily long sweep of
`transition_matrix(prep, λ, mᵣ)` evaluations cheaply.

The `stable` field records whether the analytic `𝐔` stabilization is valid: it
is `true` only for spheroids, whose negative-`r`-power moments vanish (computed
at high precision they contribute ≈0, removing the irregular-product
cancellation). For other axisymmetric shapes the moment machinery and `𝐏` are
still correct, but the `𝐔` reconstruction is not stabilized.
"""
struct ShPreparation{ST, MT, CF}
    shape::ST
    nₘₐₓ::Int
    Ng::Int
    B::Int
    moments::MT
    coeffs::CF
    stable::Bool
end

@doc raw"""
    prepare_sh(shape, nₘₐₓ, Ng; B, momtype, store) -> ShPreparation

Precompute the Sh-matrix shape-only moment tables for `shape` up to order `nₘₐₓ`
with `Ng` Gauss–Legendre points. The result is reused across many
`transition_matrix(prep, λ, mᵣ)` calls (a wavelength / refractive-index sweep)
at the cost of only a cheap coefficient×moment sum each.

Keyword arguments:

- `B`: number of radial power-series terms per Riccati–Bessel function. It sets
  the largest size parameter the reconstruction resolves (the series, like the
  `F⁺` evaluation, needs more terms as ``k\cdot r_{\max}\cdot|m_r|`` grows); it is fixed at
  preparation time because it determines the moment band. Default `max(30,
  nₘₐₓ+15)`.
- `momtype`: precision used to accumulate the moments. The default (`nothing`)
  selects automatically: for a `Spheroid` the negative-power moments vanish
  analytically (the `F⁺` result), so they are set to zero and the whole
  precompute runs in the shape's hardware precision — orders of magnitude faster
  and with no `BigFloat` dependency, at the same accuracy as `stable=true`. For
  other shapes (whose negative-power moments do not vanish) it falls back to
  `BigFloat` so the cancellation is resolved numerically. Pass `momtype=BigFloat`
  explicitly to force the high-precision path for a spheroid too (slower, and
  bit-for-bit closer to the full-precision moments in the highest-order, smallest
  `𝐓` entries).
- `store`: element type the moments are stored as (default the shape's real
  type); reconstruction runs in this precision.

The analytic `𝐔` stabilization is enabled only for `Spheroid` (see
[`ShPreparation`](@ref)).
"""
function prepare_sh(shape::AbstractAxisymmetricShape{T}, nₘₐₓ::Integer, Ng::Integer;
        B::Integer = max(30, nₘₐₓ + 15), momtype::Union{Nothing, Type} = nothing,
        store::Type = T) where {T}
    # Only the symmetry shortcut (folding the quadrature to Ng ÷ 2 for shapes with
    # an equatorial symmetry plane) requires an even Ng; see `_sh_geometry`.
    if has_symmetric_plane(shape)
        @assert iseven(Ng) "Ng must be even!"
    end
    qlo, qhi = _sh_qband(nₘₐₓ, B)

    # For a spheroid the negative-r-power moments vanish analytically (the F⁺
    # result), so they can be set to zero and the whole precompute run in fast
    # hardware precision; only the well-conditioned q ≥ -1 moments are integrated.
    # Other shapes (and an explicit high-precision `momtype`) keep the robust
    # high-precision path that resolves the cancellation numerically.
    vanish = shape isa Spheroid
    mt = momtype === nothing ? (vanish ? T : BigFloat) : momtype
    vanish_negative = vanish && (mt <: Base.IEEEFloat)

    geom = _sh_geometry(shape, Ng, qlo, qhi; momtype = mt, store)
    moments = [_sh_moments_m(geom, m, nₘₐₓ; store, vanish_negative) for m in 0:nₘₐₓ]
    coeffs = _sh_coeff_tables(nₘₐₓ, B, store)
    return ShPreparation(shape, Int(nₘₐₓ), Int(Ng), Int(B), moments, coeffs, vanish)
end

"""
    transition_matrix(prep::ShPreparation, λ, mᵣ) -> AxisymmetricTransitionMatrix
    transition_matrix(prep::ShPreparation, λ)      # uses the prepared shape's mᵣ

Assemble the full T-matrix at wavelength `λ` and relative refractive index `mᵣ`
from a [`prepare_sh`](@ref) preparation, reconstructing every `m`-block from the
precomputed moments. This is the cheap inner call of a parameter sweep; the
expensive geometry quadrature was done once in `prepare_sh`.
"""
function transition_matrix(prep::ShPreparation, λ::Real, mᵣ::Number)
    nₘₐₓ = prep.nₘₐₓ
    R = promote_type(eltype(prep.moments[1].Mτd), typeof(float(λ)),
        typeof(float(real(mᵣ))))
    CT = Complex{R}
    k = 2R(π) / R(λ)
    s = CT(mᵣ)
    coeffs = prep.coeffs

    𝐓 = Vector{Matrix{CT}}(undef, nₘₐₓ + 1)
    𝐏, 𝐔 = _sh_matrices_m₀(prep.moments[1], coeffs, k, s, nₘₐₓ, CT)
    𝐓[1] = 𝐓_from_𝐏_and_𝐔(𝐏, 𝐔)
    for m in 1:nₘₐₓ
        𝐏ₘ, 𝐔ₘ = _sh_matrices_m(prep.moments[m + 1], coeffs, m, k, s, nₘₐₓ, CT)
        𝐓[m + 1] = 𝐓_from_𝐏_and_𝐔(𝐏ₘ, 𝐔ₘ)
    end

    return AxisymmetricTransitionMatrix{CT, nₘₐₓ, typeof(𝐓), R}(𝐓)
end

transition_matrix(prep::ShPreparation, λ::Real) = transition_matrix(prep, λ, prep.shape.m)

"""
    transition_matrix_spectrum(prep::ShPreparation, λs, mᵣs) -> Vector

Reconstruct a T-matrix at each `(λ, mᵣ)` pair, reusing the prepared moments. If
`mᵣs` is a single number it is held fixed across all `λs`; otherwise `λs` and
`mᵣs` are iterated together (and must have equal length). Pass a dispersion
table as `mᵣs` to sweep a material with wavelength-dependent index.
"""
function transition_matrix_spectrum(prep::ShPreparation, λs, mᵣs)
    if mᵣs isa Number
        ms = Iterators.repeated(mᵣs, length(λs))
    else
        length(mᵣs) == length(λs) || throw(ArgumentError(
            "transition_matrix_spectrum: length(mᵣs) = $(length(mᵣs)) does not match \
             length(λs) = $(length(λs))"))
        ms = mᵣs
    end
    return [transition_matrix(prep, λ, m) for (λ, m) in zip(λs, ms)]
end

@testitem "Sh-matrix reproduces the ebcm P and U blocks (m=0 and m>0)" begin
    using TransitionMatrices: Spheroid, ebcm_matrices_m₀, ebcm_matrices_m,
                              _sh_geometry, _sh_moments_m, _sh_matrices_m₀,
                              _sh_matrices_m, _sh_qband, _sh_coeff_tables

    relmax(A,
        B;
        tol = 1e-10) = maximum(
        (abs(B[i, j]) < tol ? 0.0 : abs(A[i, j] - B[i, j]) / abs(B[i, j])
        for i in axes(A, 1), j in axes(A, 2)); init = 0.0)

    a, c, λ, sm = 2.0, 1.0, 2π, 1.5 + 0.02im
    nₘₐₓ, Ng, B = 6, 120, 26
    shape = Spheroid{Float64, ComplexF64}(a, c, sm)
    k = 2π / λ
    qlo, qhi = _sh_qband(nₘₐₓ, B)
    coeffs = _sh_coeff_tables(nₘₐₓ, B, Float64)
    geom = _sh_geometry(shape, Ng, qlo, qhi)

    mom0 = _sh_moments_m(geom, 0, nₘₐₓ)
    Psh, Ush = _sh_matrices_m₀(mom0, coeffs, k, sm, nₘₐₓ, ComplexF64)
    Pref, Uref = ebcm_matrices_m₀(shape, λ, nₘₐₓ, Ng)
    @test relmax(Psh, Pref) < 1e-9
    @test relmax(Ush, Uref) < 1e-7

    for m in 1:4
        mom = _sh_moments_m(geom, m, nₘₐₓ)
        Pm, Um = _sh_matrices_m(mom, coeffs, m, k, sm, nₘₐₓ, ComplexF64)
        Pr, Ur = ebcm_matrices_m(m, shape, λ, nₘₐₓ, Ng)
        @test relmax(Pm, Pr) < 1e-9
        @test relmax(Um, Ur) < 1e-7
    end
end

@testitem "Sh-matrix transition_matrix reproduces the package T and cross sections" begin
    using TransitionMatrices: Spheroid, prepare_sh, transition_matrix, calc_Csca, calc_Cext

    # Moderate aspect-2 spheroid: full T must match the standard assembly.
    sh = Spheroid{Float64, ComplexF64}(2.0, 1.0, 1.5 + 0.02im)
    nₘₐₓ, Ng, λ = 8, 160, 2π
    Tpkg = transition_matrix(sh, λ, nₘₐₓ, Ng)
    prep = prepare_sh(sh, nₘₐₓ, Ng; B = 28)
    Tsh = transition_matrix(prep, λ)
    @test prep.stable
    @test calc_Csca(Tsh) ≈ calc_Csca(Tpkg) rtol = 1e-9
    @test calc_Cext(Tsh) ≈ calc_Cext(Tpkg) rtol = 1e-9

    # High-aspect prolate: matches the stabilized (F⁺) path where the standard
    # Float64 assembly loses precision.
    shp = Spheroid{Float64, ComplexF64}(2.5198421, 10.079368, 1.55 + 0.01im)
    nmax2, Ng2 = 22, 360
    Tstab = transition_matrix(shp, λ, nmax2, Ng2; stable = true)
    prep2 = prepare_sh(shp, nmax2, Ng2; B = 42)
    Tsh2 = transition_matrix(prep2, λ)
    @test calc_Csca(Tsh2) ≈ calc_Csca(Tstab) rtol = 1e-6
end

@testitem "Sh-matrix spectrum sweep matches per-point assembly" begin
    using TransitionMatrices: Spheroid, prepare_sh, transition_matrix,
                              transition_matrix_spectrum, calc_Csca

    sh = Spheroid{Float64, ComplexF64}(2.0, 1.0, 1.5 + 0.02im)
    nₘₐₓ, Ng = 8, 160
    prep = prepare_sh(sh, nₘₐₓ, Ng; B = 28)

    λs = [2π, 2.3π, 2.6π]
    ms = [1.5 + 0.02im, 1.52 + 0.02im, 1.55 + 0.03im]
    Ts = transition_matrix_spectrum(prep, λs, ms)
    @test length(Ts) == length(λs)
    for (Ti, λi, mi) in zip(Ts, λs, ms)
        Tp = transition_matrix(Spheroid{Float64, ComplexF64}(2.0, 1.0, mi), λi, nₘₐₓ, Ng)
        @test calc_Csca(Ti) ≈ calc_Csca(Tp) rtol = 1e-9
    end

    # A scalar refractive index is held fixed across the whole sweep.
    Tsf = transition_matrix_spectrum(prep, λs, sh.m)
    @test length(Tsf) == length(λs)
    @test calc_Csca(Tsf[1]) ≈ calc_Csca(transition_matrix(prep, λs[1], sh.m)) rtol = 1e-12
end

@testitem "Sh-matrix reconstructs non-spheroid shapes (cylinder, Chebyshev)" begin
    using TransitionMatrices: Cylinder, Chebyshev, ebcm_matrices_m₀, _sh_geometry,
                              _sh_moments_m, _sh_matrices_m₀, _sh_qband, _sh_coeff_tables,
                              prepare_sh, transition_matrix, calc_Csca, calc_Cext

    relmax(A,
        B;
        tol = 1e-10) = maximum(
        (abs(B[i, j]) < tol ? 0.0 : abs(A[i, j] - B[i, j]) / abs(B[i, j])
        for i in axes(A, 1), j in axes(A, 2)); init = 0.0)

    λ, nₘₐₓ, Ng, B = 2π, 8, 160, 26
    k = 2π / λ
    qlo, qhi = _sh_qband(nₘₐₓ, B)
    coeffs = _sh_coeff_tables(nₘₐₓ, B, Float64)

    @testset "$name" for (name, s) in (
        ("cylinder", Cylinder{Float64, ComplexF64}(1.0, 2.0, 1.5 + 0.02im)),
        ("chebyshev", Chebyshev{Float64, ComplexF64}(1.0, 0.1, 4, 1.5 + 0.02im)))
        # The analytic-zeroing fast path is spheroid-only; non-spheroids use the
        # high-precision moment path. Both P and U still reconstruct correctly at
        # moderate size (the χ negative-power moments are physical, not vanishing).
        prep = prepare_sh(s, nₘₐₓ, Ng; B)
        @test prep.stable == false

        geom = _sh_geometry(s, Ng, qlo, qhi; momtype = BigFloat, store = Float64)
        mom = _sh_moments_m(geom, 0, nₘₐₓ)
        Psh, Ush = _sh_matrices_m₀(mom, coeffs, k, s.m, nₘₐₓ, ComplexF64)
        Pref, Uref = ebcm_matrices_m₀(s, λ, nₘₐₓ, Ng)
        @test relmax(Psh, Pref) < 1e-10
        @test relmax(Ush, Uref) < 1e-10

        Tsh = transition_matrix(prep, λ)
        Tcl = transition_matrix(s, λ, nₘₐₓ, Ng)
        @test calc_Csca(Tsh) ≈ calc_Csca(Tcl) rtol = 1e-9
        @test calc_Cext(Tsh) ≈ calc_Cext(Tcl) rtol = 1e-9
    end
end
