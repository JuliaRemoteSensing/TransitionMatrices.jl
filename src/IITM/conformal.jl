# ── Boundary-conformal IITM solvers ──────────────────────────────────────────
#
# Implements the boundary-conformal integration and 4th-order Möbius radial
# march for the invariant-imbedding T-matrix method:
#   Z. Wu & Y. Xiong, "Boundary-conformal integration for the invariant-imbedding
#   T-matrix method: high-order convergence for faceted particles",
#   arXiv:2606.21063 (2026).
#
# Key ingredients:
#   1. Closed-form azimuthal arc Fourier integrals for regular N-fold faceted
#      cross sections (Prism, Bullet), eliminating O(1/Nφ) azimuthal staircasing.
#   2. Per-shell zenithal Gauss panels split at analytic face/edge tangency loci,
#      with optional √-absorbing substitution ϑ = ϑ_c ± t².
#   3. Radial panels split at critical tangency radii with either 1st-order
#      resolvent Riccati stepping (:riccati) or 4th-order Möbius RK4 stepping
#      (:mobius), combined with diagonal order balancing for subwavelength stability.

_iitm_rdiv(𝐀, 𝐁::AbstractMatrix{<:Union{Arb, Acb}}) = 𝐀 * inv(𝐁)
_iitm_rdiv(𝐀, 𝐁) = 𝐀 / lu(𝐁)

function _dedup_sorted(vals::AbstractVector{T}, tol) where {T}
    isempty(vals) && return T[]
    svals = sort(vals)
    out = T[svals[1]]
    for v in @view(svals[2:end])
        if abs(v - out[end]) > tol
            push!(out, v)
        end
    end
    return out
end

# ── Per-shape conformal geometry queries ──────────────────────────────────────

function _inside_arcs(s::Prism{N, T}, ρ, zc) where {N, T}
    bₚ, Rc = _ngon_radii(N, s.a)
    hh = s.h / 2
    period = 2 * T(π) / N
    if abs(zc) > hh || ρ ≥ Rc
        return NTuple{2, T}[]
    elseif ρ ≤ bₚ
        return [(zero(T), period)]
    else
        δ = acos(clamp(bₚ / ρ, -one(T), one(T)))
        return [(zero(T), T(π) / N - δ), (T(π) / N + δ, period)]
    end
end

function _inside_arcs(s::Bullet{N, T}, ρ, zc) where {N, T}
    period = 2 * T(π) / N
    beff, Rceff = _bullet_radii(s, zc)
    if beff < 0 || ρ ≥ Rceff
        return NTuple{2, T}[]
    elseif ρ ≤ beff
        return [(zero(T), period)]
    else
        δ = acos(clamp(beff / ρ, -one(T), one(T)))
        return [(zero(T), T(π) / N - δ), (T(π) / N + δ, period)]
    end
end

function _theta_breakpoints(s::Prism{N, T}, r) where {N, T}
    bₚ, Rc = _ngon_radii(N, s.a)
    bks = T[]
    hr = s.h / (2r)
    (0 < hr < 1) && push!(bks, acos(hr))
    br = bₚ / r
    (0 < br < 1) && push!(bks, asin(br))
    rr = Rc / r
    (0 < rr < 1) && push!(bks, asin(rr))
    return _dedup_sorted(bks, sqrt(eps(T)))
end

function _theta_breakpoints(s::Bullet{N, T}, r) where {N, T}
    b, Rc, z_b, z_p, z_a, t = _bullet_dims(s)
    ez_ϑ = sqrt(eps(T))
    ez_r = ez_ϑ * r
    bks = T[]
    for zz in (z_b, z_p, z_a)
        abs(zz) ≥ r && continue
        ρ = sqrt(r^2 - zz^2)
        _, Rceff = _bullet_radii(s, zz)
        Rceff > 0 && ρ < Rceff + ez_r && push!(bks, acos(zz / r))
    end
    for rad in (b, Rc)
        rad < r || continue
        for ϑ in (asin(rad / r), T(π) - asin(rad / r))
            z = r * cos(ϑ)
            z_b - ez_r ≤ z ≤ z_p + ez_r && push!(bks, ϑ)
        end
    end
    if t > 0
        for rad in (b, Rc)
            R = hypot(t, rad)
            ψ0 = atan(rad, t)
            val = rad * z_a / (R * r)
            abs(val) ≤ 1 || continue
            for ϑ in (asin(val) - ψ0, T(π) - asin(val) - ψ0)
                (0 ≤ ϑ ≤ T(π)) || continue
                z = r * cos(ϑ)
                z_p - ez_r ≤ z ≤ z_a + ez_r && push!(bks, ϑ)
            end
        end
    end
    interior = filter(ϑ -> ez_ϑ < ϑ < T(π) - ez_ϑ, bks)
    return _dedup_sorted(interior, T(1e-10))
end

function _arc_halfwidth(s::Bullet{N, T}, r, ϑ) where {N, T}
    ρ = r * sin(ϑ)
    beff, Rceff = _bullet_radii(s, r * cos(ϑ))
    (beff < 0 || ρ ≥ Rceff) && return T(NaN)
    ρ ≤ beff && return zero(T)
    return acos(clamp(beff / ρ, -one(T), one(T)))
end

function _is_face_tangency(s::Bullet{N, T}, r, ϑ) where {N, T}
    bf = _bullet_radii(s, r * cos(ϑ))[1]
    return bf > 0 && abs(r * sin(ϑ) - bf) < T(1e-6) * r
end

function _conformal_theta_nodes(s::Prism{N, T}, r, nϑ_panel;
        sqrt_sub::Bool = false) where {N, T}
    bₚ, Rc = _ngon_radii(N, s.a)
    hh = s.h / 2
    bks = _theta_breakpoints(s, r)
    edges = vcat(zero(T), bks, T(π) / 2)
    ϑb = bₚ / r < 1 ? asin(bₚ / r) : T(NaN)
    xg, wg = gausslegendre(T, nϑ_panel)
    ϑ = T[]
    w = T[]
    for p in 1:(length(edges) - 1)
        lo, hi = edges[p], edges[p + 1]
        hi - lo ≤ eps(T) && continue
        ϑm = (lo + hi) / 2
        active = abs(r * cos(ϑm)) < hh && r * sin(ϑm) < Rc
        if sqrt_sub && active && isfinite(ϑb) && abs(lo - ϑb) ≤ sqrt(eps(T))
            Thi = sqrt(hi - lo)
            for j in 1:nϑ_panel
                tj = Thi * (xg[j] + 1) / 2
                ωj = Thi / 2 * wg[j]
                ϑj = lo + tj^2
                push!(ϑ, ϑj)
                push!(w, ωj * 2 * tj * sin(ϑj))
            end
        else
            for j in 1:nϑ_panel
                ϑj = (hi - lo) * (xg[j] + 1) / 2 + lo
                push!(ϑ, ϑj)
                push!(w, (hi - lo) / 2 * wg[j] * sin(ϑj))
            end
        end
    end
    return ϑ, w
end

function _conformal_theta_nodes(s::Bullet{N, T}, r, nϑ_panel;
        sqrt_sub::Bool = false) where {N, T}
    base = vcat(zero(T), _theta_breakpoints(s, r), T(π))
    edges = T[]
    for p in 1:(length(base) - 1)
        lo, hi = base[p], base[p + 1]
        push!(edges, lo)
        hi - lo ≤ eps(T) && continue
        δm = _arc_halfwidth(s, r, (lo + hi) / 2)
        if sqrt_sub && isfinite(δm) && δm > sqrt(eps(T)) &&
           _is_face_tangency(s, r, lo) && _is_face_tangency(s, r, hi)
            push!(edges, (lo + hi) / 2)
        end
    end
    push!(edges, base[end])

    xg, wg = gausslegendre(T, nϑ_panel)
    ϑ = T[]
    w = T[]
    for p in 1:(length(edges) - 1)
        lo, hi = edges[p], edges[p + 1]
        hi - lo ≤ eps(T) && continue
        δm = _arc_halfwidth(s, r, (lo + hi) / 2)
        partial = isfinite(δm) && δm > sqrt(eps(T))
        blo = sqrt_sub && partial && _is_face_tangency(s, r, lo)
        bhi = sqrt_sub && partial && _is_face_tangency(s, r, hi) && !blo
        if blo || bhi
            anchor = blo ? lo : hi
            Th = sqrt(hi - lo)
            for j in 1:nϑ_panel
                tj = Th * (xg[j] + 1) / 2
                ωj = Th / 2 * wg[j]
                ϑj = blo ? anchor + tj^2 : anchor - tj^2
                push!(ϑ, ϑj)
                push!(w, ωj * 2 * tj * sin(ϑj))
            end
        else
            for j in 1:nϑ_panel
                ϑj = (hi - lo) * (xg[j] + 1) / 2 + lo
                push!(ϑ, ϑj)
                push!(w, (hi - lo) / 2 * wg[j] * sin(ϑj))
            end
        end
    end
    return ϑ, w
end

function _spheroid_theta_nodes(s::Spheroid{T}, r, nq) where {T}
    a, c = s.a, s.c
    ϑ = T[]
    w = T[]
    if a == c
        r > a + eps(T) * a && return ϑ, w
        lo, hi = zero(T), T(π) / 2
    else
        val = clamp((inv(r^2) - inv(c^2)) / (inv(a^2) - inv(c^2)), zero(T), one(T))
        ϑs = asin(sqrt(val))
        lo, hi = a < c ? (zero(T), ϑs) : (ϑs, T(π) / 2)
    end
    (hi ≤ lo + eps(T)) && return ϑ, w
    xg, wg = gausslegendre(T, nq)
    for j in 1:nq
        ϑj = (hi - lo) * (xg[j] + 1) / 2 + lo
        push!(ϑ, ϑj)
        push!(w, (hi - lo) / 2 * wg[j] * sin(ϑj))
    end
    return ϑ, w
end

function _cylinder_theta_nodes(s::Cylinder{T}, r, nq) where {T}
    a = s.r
    H = s.h / 2
    ϑH = r > H ? acos(clamp(H / r, -one(T), one(T))) : zero(T)
    ϑa = r > a ? asin(clamp(a / r, -one(T), one(T))) : T(π) / 2
    ϑ = T[]
    w = T[]
    (ϑa ≤ ϑH + eps(T)) && return ϑ, w
    xg, wg = gausslegendre(T, nq)
    for j in 1:nq
        ϑj = (ϑa - ϑH) * (xg[j] + 1) / 2 + ϑH
        push!(ϑ, ϑj)
        push!(w, (ϑa - ϑH) / 2 * wg[j] * sin(ϑj))
    end
    return ϑ, w
end

function _radial_scale_tols(::Type{T}, rₘᵢₙ, rₘₐₓ) where {T}
    rscale = max(abs(rₘₐₓ), abs(rₘᵢₙ))
    return eps(T) * rscale, sqrt(eps(T)) * rscale
end

function _critical_radii(s::Prism{N, T}, rₘᵢₙ, rₘₐₓ) where {N, T}
    bₚ, Rc = _ngon_radii(N, s.a)
    hh = s.h / 2
    cands = T[bₚ, Rc, hypot(bₚ, hh), hypot(Rc, hh), hh]
    _, tol = _radial_scale_tols(T, rₘᵢₙ, rₘₐₓ)
    return _dedup_sorted(filter(x -> rₘᵢₙ + tol < x < rₘₐₓ - tol, cands), tol)
end

function _critical_radii(s::Bullet{N, T}, rₘᵢₙ, rₘₐₓ) where {N, T}
    b, Rc, z_b, z_p, z_a, t = _bullet_dims(s)
    cands = T[b, Rc, abs(z_b), z_p, z_a,
        hypot(b, z_b), hypot(Rc, z_b), hypot(b, z_p), hypot(Rc, z_p),
        t > 0 ? b * z_a / hypot(t, b) : zero(T),
        t > 0 ? Rc * z_a / hypot(t, Rc) : zero(T)]
    _, tol = _radial_scale_tols(T, rₘᵢₙ, rₘₐₓ)
    return _dedup_sorted(filter(x -> rₘᵢₙ + tol < x < rₘₐₓ - tol, cands), tol)
end

function _conformal_radial_nodes(s::Prism{N, T}, rₘᵢₙ, rₘₐₓ, Nr_panel;
        radial_sqrt::Bool = false) where {N, T}
    bₚ, _ = _ngon_radii(N, s.a)
    hh = s.h / 2
    sqrt_radii = T[bₚ, hypot(bₚ, hh)]
    edges = vcat(rₘᵢₙ, _critical_radii(s, rₘᵢₙ, rₘₐₓ), rₘₐₓ)
    xg, wg = gausslegendre(T, Nr_panel)
    rr = T[]
    ww = T[]
    r_eps, tol = _radial_scale_tols(T, rₘᵢₙ, rₘₐₓ)
    for p in 1:(length(edges) - 1)
        lo, hi = edges[p], edges[p + 1]
        hi - lo ≤ r_eps && continue
        if radial_sqrt && any(abs(lo - sr) ≤ tol for sr in sqrt_radii)
            Thi = sqrt(hi - lo)
            for j in 1:Nr_panel
                tj = Thi * (xg[j] + 1) / 2
                ωj = Thi / 2 * wg[j]
                push!(rr, lo + tj^2)
                push!(ww, ωj * 2 * tj)
            end
        else
            for j in 1:Nr_panel
                push!(rr, (hi - lo) * (xg[j] + 1) / 2 + lo)
                push!(ww, (hi - lo) / 2 * wg[j])
            end
        end
    end
    return rr, ww
end

function _conformal_radial_nodes(s::Bullet{N, T}, rₘᵢₙ, rₘₐₓ, Nr_panel;
        radial_sqrt::Bool = false) where {N, T}
    edges = vcat(rₘᵢₙ, _critical_radii(s, rₘᵢₙ, rₘₐₓ), rₘₐₓ)
    xg, wg = gausslegendre(T, Nr_panel)
    rr = T[]
    ww = T[]
    r_eps, _ = _radial_scale_tols(T, rₘᵢₙ, rₘₐₓ)
    for p in 1:(length(edges) - 1)
        lo, hi = edges[p], edges[p + 1]
        hi - lo ≤ r_eps && continue
        if radial_sqrt
            mid = (lo + hi) / 2
            Th1 = sqrt(mid - lo)
            for j in 1:Nr_panel
                tj = Th1 * (xg[j] + 1) / 2
                ωj = Th1 / 2 * wg[j]
                push!(rr, lo + tj^2)
                push!(ww, ωj * 2 * tj)
            end
            Th2 = sqrt(hi - mid)
            for j in 1:Nr_panel
                tj = Th2 * (1 - xg[j]) / 2
                ωj = Th2 / 2 * wg[j]
                push!(rr, hi - tj^2)
                push!(ww, ωj * 2 * tj)
            end
        else
            for j in 1:Nr_panel
                push!(rr, (hi - lo) * (xg[j] + 1) / 2 + lo)
                push!(ww, (hi - lo) / 2 * wg[j])
            end
        end
    end
    return rr, ww
end

# ── Shared conformal IITM numerical kernels ───────────────────────────────────

function _conformal_block_iterators(N, nₘₐₓ)
    it = collect(OrderDegreeIterator(nₘₐₓ))
    return [collect(enumerate([y for y in it if (y[2] % N + N) % N == i]))
            for i in 0:(N - 1)]
end

function _conformal_bessel_blocks(::Type{T}, nₘₐₓ, kr, a½) where {T}
    nₑₓ = estimate_riccatibesselj_extra_terms(nₘₐₓ, kr)
    ψ = zeros(T, nₘₐₓ)
    zb = zeros(T, nₘₐₓ + nₑₓ)
    ψ′ = similar(ψ)
    χ = similar(ψ)
    χ′ = similar(ψ)
    riccatibesselj!(ψ, ψ′, zb, nₘₐₓ, nₑₓ, kr)
    riccatibessely!(χ, χ′, nₘₐₓ, kr)
    𝐉ᵈ = [@SMatrix [ψ[n]/kr 0; 0 ψ′[n]/kr; 0 a½[n] * ψ[n] / (kr)^2] for n in 1:nₘₐₓ]
    𝐘ᵈ = [@SMatrix [χ[n]/kr 0; 0 χ′[n]/kr; 0 a½[n] * χ[n] / (kr)^2] for n in 1:nₘₐₓ]
    𝐇ᵈ = @. 𝐉ᵈ + 1im * 𝐘ᵈ
    return 𝐉ᵈ, 𝐇ᵈ
end

function _conformal_angular_tables(::Type{T}, nₘₐₓ, ϑ) where {T}
    Nϑ = length(ϑ)
    M = max(Nϑ, 1)
    d = OffsetArray(zeros(T, M, nₘₐₓ + 1, 2nₘₐₓ + 1), 1:M, 0:nₘₐₓ, (-nₘₐₓ):nₘₐₓ)
    πₘₙ = similar(d)
    τ = similar(d)
    Nϑ == 0 && return d, πₘₙ, τ
    Threads.@threads for (i, m) in collect(Iterators.product(1:Nϑ, (-nₘₐₓ):nₘₐₓ))
        wigner_d_recursion!(view(d, i, abs(m):nₘₐₓ, m), 0, m, nₘₐₓ, ϑ[i];
            deriv = view(τ, i, abs(m):nₘₐₓ, m))
        for n in max(abs(m), 1):nₘₐₓ
            πₘₙ[i, n, m] = pi_func(T, m, n, ϑ[i]; d = d[i, n, m])
        end
    end
    return d, πₘₙ, τ
end

function _conformal_angular_tables_nonneg(::Type{T}, nₘₐₓ, ϑ) where {T}
    Nϑ = length(ϑ)
    M = max(Nϑ, 1)
    d = OffsetArray(zeros(T, M, nₘₐₓ + 1, nₘₐₓ + 1), 1:M, 0:nₘₐₓ, 0:nₘₐₓ)
    πₘₙ = similar(d)
    τ = similar(d)
    Nϑ == 0 && return d, πₘₙ, τ
    Threads.@threads for (i, m) in collect(Iterators.product(1:Nϑ, 0:nₘₐₓ))
        wigner_d_recursion!(view(d, i, m:nₘₐₓ, m), 0, m, nₘₐₓ, ϑ[i];
            deriv = view(τ, i, m:nₘₐₓ, m))
        for n in max(m, 1):nₘₐₓ
            πₘₙ[i, n, m] = pi_func(T, m, n, ϑ[i]; d = d[i, n, m])
        end
    end
    return d, πₘₙ, τ
end

function _arc_coeffs!(coeff_ε, coeff_εinv, s, m², nₘₐₓ, i, ρ, zc)
    CT = eltype(coeff_ε)
    arcs = _inside_arcs(s, ρ, zc)
    for q in (-2nₘₐₓ):(2nₘₐₓ)
        Iq = zero(CT)
        for (φ0, φ1) in arcs
            Iq += q == 0 ? complex(φ1 - φ0) : (cis(q * φ1) - cis(q * φ0)) / (im * q)
        end
        coeff_ε[q, i] = (m² - 1) * Iq
        coeff_εinv[q, i] = (m² - 1) / m² * Iq
    end
    return nothing
end

function _conformal_assemble_U_nfold!(𝐔, it, d, πₘₙ, τ, w, Nϑ, coeff_ε, coeff_εinv,
        kr, a½, A, N, sympl)
    CT = eltype(𝐔)
    if Nϑ == 0
        fill!(𝐔, zero(CT))
        return nothing
    end
    T = eltype(w)
    nₘₐₓ = last(axes(d, 2))
    π_blk, τ_blk, d_blk, n_vec, m_vec = _iitm_pack_angular_block(πₘₙ, τ, d, it, Nϑ, T)
    wcε = Matrix{CT}(undef, Nϑ, 4 * nₘₐₓ + 1)
    wcεinv = Matrix{CT}(undef, Nϑ, 4 * nₘₐₓ + 1)
    _iitm_transpose_weighted_fourier!(wcε, wcεinv, coeff_ε, coeff_εinv, w, Nϑ, nₘₐₓ)
    scale_fac = (kr)^2 * N / (2 * T(π))
    _iitm_assemble_U_fourier!(𝐔, π_blk, τ_blk, d_blk, n_vec, m_vec,
        wcε, wcεinv, A, a½, scale_fac, sympl, Nϑ, nₘₐₓ)
    return nothing
end

function _conformal_assemble_U_axisym(::Type{CT}, m, nₘₐₓ, d, πₘₙ, τ, w, Nϑ, m²,
        kr, a½, A, sympl) where {CT}
    nₘᵢₙ = max(1, m)
    nn = nₘₐₓ - nₘᵢₙ + 1
    𝐔 = zeros(CT, 3nn, 3nn)
    Nϑ == 0 && return 𝐔
    T = eltype(w)
    cε = m² - 1
    cεinv = (m² - 1) / m²
    kr2 = (kr)^2
    zCT = zero(CT)
    # Contiguous (Nϑ × nn) slices for unit-stride @simd dot products
    π_p = Matrix{T}(undef, Nϑ, nn)
    τ_p = Matrix{T}(undef, Nϑ, nn)
    d_p = Matrix{T}(undef, Nϑ, nn)
    @inbounds for j in 1:nn
        n = nₘᵢₙ + j - 1
        for i in 1:Nϑ
            π_p[i, j] = πₘₙ[i, n, m]
            τ_p[i, j] = τ[i, n, m]
            d_p[i, j] = d[i, n, m]
        end
    end
    @inbounds for j in 1:nn
        n′ = nₘᵢₙ + j - 1
        An′ = A[n′]; a½n′ = a½[n′]
        q3 = 3j; q1 = q3 - 2; q2 = q3 - 1
        for k in 1:nn
            n = nₘᵢₙ + k - 1
            pref = A[n] * An′ * kr2
            p3 = 3k; p1 = p3 - 2; p2 = p3 - 1
            if sympl
                if iseven(n + n′)
                    u11 = zero(T); u33 = zero(T)
                    @simd for i in 1:Nϑ
                        wi = w[i]
                        u11 += wi * (π_p[i, k] * π_p[i, j] + τ_p[i, k] * τ_p[i, j])
                        u33 += wi * (d_p[i, k] * d_p[i, j])
                    end
                    p2c = T(2) * pref
                    v11 = p2c * cε * u11
                    v33 = p2c * a½[n] * a½n′ * cεinv * u33
                    𝐔[p1, q1] = v11; 𝐔[p1, q2] = zCT; 𝐔[p1, q3] = zCT
                    𝐔[p2, q1] = zCT; 𝐔[p2, q2] = v11; 𝐔[p2, q3] = zCT
                    𝐔[p3, q1] = zCT; 𝐔[p3, q2] = zCT; 𝐔[p3, q3] = v33
                else
                    u12 = zero(T)
                    @simd for i in 1:Nϑ
                        u12 += w[i] * (π_p[i, k] * τ_p[i, j] + τ_p[i, k] * π_p[i, j])
                    end
                    v21 = (T(2) * pref * im * cε) * u12
                    𝐔[p1, q1] = zCT; 𝐔[p1, q2] = -v21; 𝐔[p1, q3] = zCT
                    𝐔[p2, q1] = v21; 𝐔[p2, q2] = zCT;  𝐔[p2, q3] = zCT
                    𝐔[p3, q1] = zCT; 𝐔[p3, q2] = zCT;  𝐔[p3, q3] = zCT
                end
            else
                u11 = zero(T); u12 = zero(T); u33 = zero(T)
                @simd for i in 1:Nϑ
                    wi = w[i]
                    πk = π_p[i, k]; πj = π_p[i, j]
                    τk = τ_p[i, k]; τj = τ_p[i, j]
                    u11 += wi * (πk * πj + τk * τj)
                    u12 += wi * (πk * τj + τk * πj)
                    u33 += wi * (d_p[i, k] * d_p[i, j])
                end
                v11 = pref * cε * u11
                v21 = (pref * im * cε) * u12
                v33 = pref * a½[n] * a½n′ * cεinv * u33
                𝐔[p1, q1] = v11; 𝐔[p1, q2] = -v21; 𝐔[p1, q3] = zCT
                𝐔[p2, q1] = v21; 𝐔[p2, q2] = v11;  𝐔[p2, q3] = zCT
                𝐔[p3, q1] = zCT; 𝐔[p3, q2] = zCT;  𝐔[p3, q3] = v33
            end
        end
    end
    return 𝐔
end

function _conformal_mobius_step!(Ts, degrees_list, subpanels, shell, k, Nr_panel,
        nₘₐₓ, ::Type{T}, ::Type{CT};
        backend::AbstractComputeBackend = CPUBackend(),
        my_blks::Vector{Int} = collect(eachindex(Ts))) where {T, CT}
    ST = _iitm_scale_type(T)
    s_prev = ones(ST, nₘₐₓ)
    s_ratio = similar(s_prev)

    ka_states = if backend isa KABackend
        [bi in my_blks && !isempty(degrees_list[bi]) ?
         _ka_mobius_prepare_state(backend, Ts[bi], degrees_list[bi]) : nothing
         for bi in eachindex(Ts)]
    else
        nothing
    end

    # Preallocate per-block RK4 scratch buffers once across all radial steps (owned blocks only).
    rk_ws = if ka_states === nothing
        [bi in my_blks && !isempty(degrees_list[bi]) ? begin
             degs = degrees_list[bi]
             L = length(degs)
             n4 = 4L
             n2 = 2L
             (; tmp = Matrix{CT}(undef, n4, n4),
                K2 = Matrix{CT}(undef, n4, n4),
                K3 = Matrix{CT}(undef, n4, n4),
                K4 = Matrix{CT}(undef, n4, n4),
                Φ = Matrix{CT}(undef, n4, n4),
                num = Matrix{CT}(undef, n2, n2),
                den = Matrix{CT}(undef, n2, n2))
         end : nothing for bi in eachindex(degrees_list)]
    else
        nothing
    end

    r_cached = T(NaN)
    cached_shell = nothing

    for (τ0, τ1, rof, drof) in subpanels
        h = (τ1 - τ0) / Nr_panel
        h2 = h / 2
        h6 = h / 6
        for stp in 0:(Nr_panel - 1)
            τa = τ0 + stp * h
            ra, rm, rb = rof(τa), rof(τa + h2), rof(τa + h)
            Ja, Jm, Jb = drof(τa), drof(τa + h2), drof(τa + h)
            Ua, Jda, Hda = (cached_shell !== nothing && ra == r_cached) ? cached_shell : shell(ra)
            Um, Jdm, Hdm = shell(rm)
            Ub, Jdb, Hdb = shell(rb)
            r_cached = rb
            cached_shell = (Ub, Jdb, Hdb)

            # Use a constant midpoint order scale S across [ra, rb] so dS/dr ≡ 0
            # and the Möbius ODE holds identically in balanced coordinates.
            s_mid = [_iitm_order_scale(T, Jdm[n], Hdm[n]) for n in 1:nₘₐₓ]
            for n in 1:nₘₐₓ
                s_ratio[n] = s_prev[n] / s_mid[n]
            end

            if ka_states !== nothing
                for bi in my_blks
                    st = ka_states[bi]
                    st === nothing && continue
                    degs = degrees_list[bi]
                    Ma = _iitm_mobius_Mblock(CT, k, Ua[bi], Jda, Hda, s_mid, degs, Ja)
                    Mm = _iitm_mobius_Mblock(CT, k, Um[bi], Jdm, Hdm, s_mid, degs, Jm)
                    Mb = _iitm_mobius_Mblock(CT, k, Ub[bi], Jdb, Hdb, s_mid, degs, Jb)
                    _ka_mobius_step!(st, Ma, Mm, Mb, s_ratio, h)
                end
                copyto!(s_prev, s_mid)
                continue
            end

            Threads.@threads for bi in my_blks
                degs = degrees_list[bi]
                L = length(degs)
                L == 0 && continue
                _iitm_rescale_block!(Ts[bi], s_ratio, degs)

                Ma = _iitm_mobius_Mblock(CT, k, Ua[bi], Jda, Hda, s_mid, degs, Ja)
                Mm = _iitm_mobius_Mblock(CT, k, Um[bi], Jdm, Hdm, s_mid, degs, Jm)
                Mb = _iitm_mobius_Mblock(CT, k, Ub[bi], Jdb, Hdb, s_mid, degs, Jb)
                ws = rk_ws[bi]
                tmp, K2, K3, K4, Φ = ws.tmp, ws.K2, ws.K3, ws.K4, ws.Φ
                n4 = 4L

                # K1 = Ma; K2 = Mm * (I + (h/2)*K1)
                @. tmp = h2 * Ma
                @inbounds for d in 1:n4
                    tmp[d, d] += one(CT)
                end
                mul!(K2, Mm, tmp)

                # K3 = Mm * (I + (h/2)*K2)
                @. tmp = h2 * K2
                @inbounds for d in 1:n4
                    tmp[d, d] += one(CT)
                end
                mul!(K3, Mm, tmp)

                # K4 = Mb * (I + h*K3)
                @. tmp = h * K3
                @inbounds for d in 1:n4
                    tmp[d, d] += one(CT)
                end
                mul!(K4, Mb, tmp)

                # Φ = I + (h/6) * (K1 + 2K2 + 2K3 + K4)
                @. Φ = h6 * (Ma + 2 * K2 + 2 * K3 + K4)
                @inbounds for d in 1:n4
                    Φ[d, d] += one(CT)
                end

                Φ11 = @view Φ[1:(2L), 1:(2L)]
                Φ12 = @view Φ[1:(2L), (2L + 1):(4L)]
                Φ21 = @view Φ[(2L + 1):(4L), 1:(2L)]
                Φ22 = @view Φ[(2L + 1):(4L), (2L + 1):(4L)]
                𝐓 = Ts[bi]
                mul!(ws.num, Φ22, 𝐓)
                ws.num .+= Φ21
                mul!(ws.den, Φ12, 𝐓)
                ws.den .+= Φ11
                Ts[bi] = _iitm_rdiv(ws.num, ws.den)
            end

            copyto!(s_prev, s_mid)
        end
    end

    if ka_states !== nothing
        for bi in my_blks
            st = ka_states[bi]
            st === nothing && continue
            Ts[bi] = _ka_mobius_download_T(st, CT)
        end
    end

    for bi in my_blks
        degs = degrees_list[bi]
        isempty(degs) && continue
        _iitm_rescale_block!(Ts[bi], s_prev, degs)
    end
    return Ts
end

# ── Conformal IITM entry points ───────────────────────────────────────────────

function _axisym_radial_panels(s::Spheroid{T}, rₘᵢₙ, rₘₐₓ, radial_panels::Bool,
        use_sqrt::Bool) where {T}
    rmid = (rₘᵢₙ + rₘₐₓ) / 2
    if !use_sqrt || !radial_panels || s.a == s.c
        return Tuple{T, T, Function, Function}[(rₘᵢₙ, rₘₐₓ, identity, _ -> one(T))]
    elseif s.a < s.c
        return Tuple{T, T, Function, Function}[
            (zero(T), sqrt(rmid - rₘᵢₙ), t -> rₘᵢₙ + t^2, t -> 2t),
            (rmid, rₘₐₓ, identity, _ -> one(T))]
    else
        return Tuple{T, T, Function, Function}[
            (rₘᵢₙ, rmid, identity, _ -> one(T)),
            (sqrt(rₘₐₓ - rmid), zero(T), t -> rₘₐₓ - t^2, t -> -2t)]
    end
end

function _axisym_radial_panels(s::Cylinder{T}, rₘᵢₙ, rₘₐₓ, radial_panels::Bool,
        use_sqrt::Bool) where {T}
    a, H = s.r, s.h / 2
    r_eps, tol = _radial_scale_tols(T, rₘᵢₙ, rₘₐₓ)
    crit = _dedup_sorted(filter(rc -> rₘᵢₙ + tol < rc < rₘₐₓ - tol, T[a, H]), tol)
    edges = radial_panels ? vcat(rₘᵢₙ, crit, rₘₐₓ) : T[rₘᵢₙ, rₘₐₓ]
    panels = Tuple{T, T, Function, Function}[]
    for pp in 1:(length(edges) - 1)
        lo, hi = edges[pp], edges[pp + 1]
        hi - lo ≤ r_eps && continue
        if use_sqrt && abs(lo - a) ≤ tol
            push!(panels, (zero(T), sqrt(hi - lo), t -> lo + t^2, t -> 2t))
        else
            push!(panels, (lo, hi, identity, _ -> one(T)))
        end
    end
    return panels
end

function _gauss_nodes_from_panels(::Type{T}, panels, Nr_panel) where {T}
    xg, wg = gausslegendre(T, Nr_panel)
    rr = T[]
    ww = T[]
    for (τ0, τ1, rof, drof) in panels
        # Ensure ascending physical radii for the radial recursion
        lo, hi = τ0 ≤ τ1 ? (τ0, τ1) : (τ1, τ0)
        for j in 1:Nr_panel
            τj = τ0 ≤ τ1 ? (hi - lo) * (xg[j] + 1) / 2 + lo :
                 (hi - lo) * (1 - xg[j]) / 2 + lo
            ωj = (hi - lo) / 2 * wg[j]
            push!(rr, rof(τj))
            push!(ww, ωj * abs(drof(τj)))
        end
    end
    return rr, ww
end

function _transition_matrix_conformal_axisym(s::Union{Spheroid{T, CT}, Cylinder{T, CT}},
        λ, nₘₐₓ, Nr, Nϑ;
        rₘᵢₙ = rmin(s), radial::Symbol = :mobius, sqrt_sub::Bool = true,
        radial_panels::Bool = true, radial_sqrt::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution()) where {T, CT}
    _check_dist_eltype(CT, dist)
    if backend isa KABackend && !(T === Float64 || T === Float32)
        throw(ArgumentError("KABackend ConformalIITM requires Float32 or Float64 geometry precision, got $T"))
    end
    k = 2 * T(π) / λ
    rₘₐₓ = rmax(s)
    rₘᵢₙ = T(rₘᵢₙ)
    r_eps, _ = _radial_scale_tols(T, rₘᵢₙ, rₘₐₓ)

    a_mie, b_mie = bhmie(T, k * rₘᵢₙ, s.m; nₘₐₓ = nₘₐₓ)
    Ts = Matrix{CT}[]
    degrees_list = Vector{Int}[]
    for m in 0:nₘₐₓ
        nₘᵢₙ = max(m, 1)
        nn = nₘₐₓ - nₘᵢₙ + 1
        𝐓ₘ = zeros(CT, 2nn, 2nn)
        for n in 1:nn
            𝐓ₘ[2n - 1, 2n - 1] = -b_mie[n + nₘᵢₙ - 1]
            𝐓ₘ[2n, 2n] = -a_mie[n + nₘᵢₙ - 1]
        end
        push!(Ts, 𝐓ₘ)
        push!(degrees_list, collect(nₘᵢₙ:nₘₐₓ))
    end

    if rₘₐₓ ≤ rₘᵢₙ + r_eps
        _iitm_repack_axisym!(Ts, nₘₐₓ)
        return AxisymmetricTransitionMatrix{CT, nₘₐₓ, typeof(Ts), T}(Ts)
    end

    a½ = [√(T(n * (n + 1))) for n in 1:nₘₐₓ]
    A = [√(T(2n + 1) / (2n * (n + 1))) for n in 1:nₘₐₓ]
    m² = s.m^2
    sympl = has_symmetric_plane(s)

    my_blks = dist_cyclic_indices(1:(nₘₐₓ + 1), dist)
    my_blk_set = dist_size(dist) > 1 ? Set(my_blks) : nothing

    function shell(r)
        kr = k * r
        𝐉ᵈ, 𝐇ᵈ = _conformal_bessel_blocks(T, nₘₐₓ, kr, a½)
        ϑ, w = s isa Spheroid ? _spheroid_theta_nodes(s, r, Nϑ) :
               _cylinder_theta_nodes(s, r, Nϑ)
        d, πₘₙ, τ = _conformal_angular_tables_nonneg(T, nₘₐₓ, ϑ)
        Uvec = Vector{Matrix{CT}}(undef, nₘₐₓ + 1)
        Threads.@threads for bi in my_blks
            m = bi - 1
            Uvec[bi] = _conformal_assemble_U_axisym(CT, m, nₘₐₓ, d, πₘₙ, τ, w,
                length(ϑ), m², kr, a½, A, sympl)
        end
        return Uvec, 𝐉ᵈ, 𝐇ᵈ
    end

    use_sqrt = sqrt_sub || radial_sqrt
    subpanels = _axisym_radial_panels(s, rₘᵢₙ, rₘₐₓ, radial_panels, use_sqrt)

    if radial === :mobius
        rₘᵢₙ > zero(T) ||
            throw(ArgumentError("`rₘᵢₙ` must be strictly positive when `radial = :mobius`; use `radial = :riccati` for `rₘᵢₙ = 0`."))
        _conformal_mobius_step!(Ts, degrees_list, subpanels, shell, k, Nr, nₘₐₓ, T, CT;
            backend, my_blks)
    elseif radial === :riccati
        xr, wr = _gauss_nodes_from_panels(T, subpanels, Nr)
        ST = _iitm_scale_type(T)
        s_prev = ones(ST, nₘₐₓ)
        s_curr = similar(s_prev)
        s_ratio = similar(s_prev)
        ka_states = if backend isa KABackend
            [bi in my_blks ? begin
                 degs = degrees_list[bi]
                 L = length(degs)
                 _ka_iitm_prepare_state(backend, Ts[bi], zeros(T, 1, L), zeros(T, 1, L),
                     zeros(T, 1, L), degs, fill(bi - 1, L), sympl, nₘₐₓ)
             end : nothing for bi in 1:(nₘₐₓ + 1)]
        else
            nothing
        end
        for (r, wri) in zip(xr, wr)
            Uvec, 𝐉ᵈ, 𝐇ᵈ = shell(r)
            𝐆ᵈ = _iitm_G_blocks(𝐉ᵈ, 𝐇ᵈ, k)
            for n in 1:nₘₐₓ
                sn = _iitm_order_scale(T, 𝐉ᵈ[n], 𝐇ᵈ[n])
                s_curr[n] = sn
                s_ratio[n] = s_prev[n] / sn
            end
            if ka_states !== nothing
                for bi in my_blks
                    st = ka_states[bi]
                    _ka_iitm_set_U!(st, Uvec[bi])
                    _ka_iitm_riccati_step!(st, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, wri, k)
                end
                copyto!(s_prev, s_curr)
                continue
            end
            Threads.@threads for bi in my_blks
                Ts[bi] = _iitm_riccati_step(CT, Ts[bi], Uvec[bi], 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ,
                    s_curr, s_ratio, degrees_list[bi], wri, k)
            end
            copyto!(s_prev, s_curr)
        end
        if ka_states !== nothing
            for bi in my_blks
                Ts[bi] = _ka_iitm_download_T(ka_states[bi], CT)
            end
        end
        for bi in my_blks
            _iitm_rescale_axisym!(Ts[bi], s_prev, max(1, bi - 1))
        end
    else
        throw(ArgumentError("`radial` must be :mobius or :riccati, got :$radial"))
    end

    if my_blk_set !== nothing
        dist_allreduce_blocks!(Ts, my_blk_set, collect(1:(nₘₐₓ + 1)), dist)
    end

    _iitm_repack_axisym!(Ts, nₘₐₓ)
    return AxisymmetricTransitionMatrix{CT, nₘₐₓ, typeof(Ts), T}(Ts)
end

function _transition_matrix_conformal_nfold(s::Union{Prism{N, T, CT}, Bullet{N, T, CT}},
        λ, nₘₐₓ, Nr, Nϑ;
        rₘᵢₙ = rmin(s), radial::Symbol = :mobius, sqrt_sub::Bool = true,
        radial_panels::Bool = true, radial_sqrt::Bool = false,
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution()) where {N, T, CT}
    _check_dist_eltype(CT, dist)
    if backend isa KABackend && !(T === Float64 || T === Float32)
        throw(ArgumentError("KABackend ConformalIITM requires Float32 or Float64 geometry precision, got $T"))
    end
    k = 2 * T(π) / λ
    rₘₐₓ = rmax(s)
    rₘᵢₙ = T(rₘᵢₙ)
    r_eps, _ = _radial_scale_tols(T, rₘᵢₙ, rₘₐₓ)

    its = _conformal_block_iterators(N, nₘₐₓ)
    degrees_list = [[n for (_, (n, _)) in it] for it in its]
    a_mie, b_mie = bhmie(T, k * rₘᵢₙ, s.m; nₘₐₓ = nₘₐₓ)
    Ts = Matrix{CT}[]
    for it in its
        L = length(it)
        T0 = zeros(CT, 2L, 2L)
        for (j, (n, _)) in it
            T0[2j - 1, 2j - 1] = -b_mie[n]
            T0[2j, 2j] = -a_mie[n]
        end
        push!(Ts, T0)
    end

    a½ = [√(T(n * (n + 1))) for n in 1:nₘₐₓ]
    A = [√(T(2n + 1) / (2n * (n + 1))) for n in 1:nₘₐₓ]
    m² = s.m^2
    sympl = has_symmetric_plane(s)
    my_blks = dist_cyclic_indices(1:length(its), dist)
    my_blk_set = dist_size(dist) > 1 ? Set(my_blks) : nothing

    function shell(r)
        kr = k * r
        𝐉ᵈ, 𝐇ᵈ = _conformal_bessel_blocks(T, nₘₐₓ, kr, a½)
        ϑ, w = _conformal_theta_nodes(s, r, Nϑ; sqrt_sub = sqrt_sub)
        nϑ = length(ϑ)
        x = cos.(ϑ)
        d, πₘₙ, τ = _conformal_angular_tables(T, nₘₐₓ, ϑ)
        coeff_ε = OffsetArray(zeros(CT, 4nₘₐₓ + 1, max(nϑ, 1)), (-2nₘₐₓ):(2nₘₐₓ), 1:max(nϑ, 1))
        coeff_εinv = OffsetArray(zeros(CT, 4nₘₐₓ + 1, max(nϑ, 1)), (-2nₘₐₓ):(2nₘₐₓ), 1:max(nϑ, 1))
        for i in 1:nϑ
            _arc_coeffs!(coeff_ε, coeff_εinv, s, m², nₘₐₓ, i, r * sin(ϑ[i]), r * x[i])
        end
        Uvec = Vector{Matrix{CT}}(undef, length(its))
        for bi in my_blks
            it = its[bi]
            L = length(it)
            𝐔 = zeros(CT, 3L, 3L)
            _conformal_assemble_U_nfold!(𝐔, it, d, πₘₙ, τ, w, nϑ, coeff_ε, coeff_εinv,
                kr, a½, A, N, sympl)
            Uvec[bi] = 𝐔
        end
        return Uvec, 𝐉ᵈ, 𝐇ᵈ
    end

    if radial === :mobius
        rₘᵢₙ > zero(T) ||
            throw(ArgumentError("`rₘᵢₙ` must be strictly positive when `radial = :mobius`; use `radial = :riccati` for `rₘᵢₙ = 0`."))
        edges = radial_panels ? vcat(rₘᵢₙ, _critical_radii(s, rₘᵢₙ, rₘₐₓ), rₘₐₓ) :
                T[rₘᵢₙ, rₘₐₓ]
        subpanels = Tuple{T, T, Function, Function}[]
        for pp in 1:(length(edges) - 1)
            lo, hi = edges[pp], edges[pp + 1]
            hi - lo ≤ r_eps && continue
            if radial_sqrt
                mid = (lo + hi) / 2
                push!(subpanels, (zero(T), sqrt(mid - lo), τ -> lo + τ^2, τ -> 2τ))
                push!(subpanels, (sqrt(hi - mid), zero(T), τ -> hi - τ^2, τ -> -2τ))
            else
                push!(subpanels, (lo, hi, identity, _ -> one(T)))
            end
        end
        _conformal_mobius_step!(Ts, degrees_list, subpanels, shell, k, Nr, nₘₐₓ, T, CT;
            backend, my_blks)
    elseif radial === :riccati
        if radial_panels
            xr, wr = _conformal_radial_nodes(s, rₘᵢₙ, rₘₐₓ, Nr; radial_sqrt = radial_sqrt)
        else
            xr, wr = gausslegendre(T, Nr)
            @. xr = (rₘₐₓ - rₘᵢₙ) * (xr + 1) / 2 + rₘᵢₙ
            @. wr = (rₘₐₓ - rₘᵢₙ) / 2 * wr
        end
        ST = _iitm_scale_type(T)
        s_prev = ones(ST, nₘₐₓ)
        s_curr = similar(s_prev)
        s_ratio = similar(s_prev)
        ka_states = if backend isa KABackend
            [bi in my_blks && !isempty(degrees_list[bi]) ? begin
                 degs = degrees_list[bi]
                 ords = [m for (_, (_, m)) in its[bi]]
                 L = length(degs)
                 _ka_iitm_prepare_state(backend, Ts[bi], zeros(T, 1, L), zeros(T, 1, L),
                     zeros(T, 1, L), degs, ords, sympl, nₘₐₓ)
             end : nothing for bi in eachindex(Ts)]
        else
            nothing
        end
        for (r, wri) in zip(xr, wr)
            Uvec, 𝐉ᵈ, 𝐇ᵈ = shell(r)
            𝐆ᵈ = _iitm_G_blocks(𝐉ᵈ, 𝐇ᵈ, k)
            for n in 1:nₘₐₓ
                sn = _iitm_order_scale(T, 𝐉ᵈ[n], 𝐇ᵈ[n])
                s_curr[n] = sn
                s_ratio[n] = s_prev[n] / sn
            end
            if ka_states !== nothing
                for bi in my_blks
                    st = ka_states[bi]
                    st === nothing && continue
                    _ka_iitm_set_U!(st, Uvec[bi])
                    _ka_iitm_riccati_step!(st, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, wri, k)
                end
                copyto!(s_prev, s_curr)
                continue
            end
            for bi in my_blks
                degs = degrees_list[bi]
                isempty(degs) && continue
                Ts[bi] .= _iitm_riccati_step(CT, Ts[bi], Uvec[bi], 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ,
                    s_curr, s_ratio, degs, wri, k)
            end
            copyto!(s_prev, s_curr)
        end
        if ka_states !== nothing
            for bi in my_blks
                st = ka_states[bi]
                st === nothing && continue
                Ts[bi] = _ka_iitm_download_T(st, CT)
            end
        end
        for bi in my_blks
            degs = degrees_list[bi]
            isempty(degs) && continue
            _iitm_rescale_block!(Ts[bi], s_prev, degs)
        end
    else
        throw(ArgumentError("`radial` must be :mobius or :riccati, got :$radial"))
    end

    if my_blk_set !== nothing
        dist_allreduce_blocks!(Ts, my_blk_set, collect(eachindex(Ts)), dist)
    end

    return _iitm_gather_general(Ts, its, nₘₐₓ, CT)
end

@testitem "ConformalIITM matches EBCM on spheroid and cylinder and plain IITM on prism/bullet" begin
    using TransitionMatrices

    # 1. Prolate spheroid (returns AxisymmetricTransitionMatrix; Möbius vs EBCM)
    s_sph = Spheroid{Float64, ComplexF64}(1.0, 1.5, 1.311 + 0.01im)
    T_ebcm_s = transition_matrix(s_sph, 2π, EBCM(8, 80))
    T_conf_s = transition_matrix(s_sph, 2π, ConformalIITM(8, 12, 16))
    @test T_conf_s isa AxisymmetricTransitionMatrix
    @test isapprox(calc_Cext(T_conf_s), calc_Cext(T_ebcm_s); rtol = 5e-3)
    @test isapprox(calc_Csca(T_conf_s), calc_Csca(T_ebcm_s); rtol = 5e-3)

    # 2. Finite cylinder (faceted axisymmetric; Möbius vs EBCM and dense plain IITM)
    s_cyl = Cylinder{Float64, ComplexF64}(1.0, 2.0, 1.311 + 0.01im)
    T_ebcm_c = transition_matrix(s_cyl, 2π, EBCM(8, 80))
    T_conf_c = transition_matrix(s_cyl, 2π, ConformalIITM(8, 12, 16))
    T_conf_c2 = transition_matrix(s_cyl, 2π, ConformalIITM(8, 24, 24))
    @test T_conf_c isa AxisymmetricTransitionMatrix
    # Quadrature convergence of ConformalIITM at fixed nmax = 8
    @test isapprox(calc_Cext(T_conf_c), calc_Cext(T_conf_c2); rtol = 1e-5)
    @test isapprox(calc_Csca(T_conf_c), calc_Csca(T_conf_c2); rtol = 1e-5)
    # Agreement with EBCM (within finite-nmax truncation)
    @test isapprox(calc_Cext(T_conf_c), calc_Cext(T_ebcm_c); rtol = 1e-2)
    @test isapprox(calc_Csca(T_conf_c), calc_Csca(T_ebcm_c); rtol = 1e-2)

    # 3. Hexagonal prism: ConformalIITM (Möbius and Riccati) agrees with dense plain IITM
    p = Prism(6, 1.0, 2.0, 1.31 + 0.01im)
    T_plain = transition_matrix(p, 2π, IITM(4, 30, 80, 120))
    T_mob = transition_matrix(p, 2π, ConformalIITM(4, 6, 8; radial = :mobius))
    T_ric = transition_matrix(p, 2π, ConformalIITM(4, 10, 8; radial = :riccati))
    @test T_mob isa TransitionMatrix
    @test isapprox(calc_Cext(T_mob), calc_Cext(T_plain); rtol = 5e-3)
    @test isapprox(calc_Cext(T_ric), calc_Cext(T_mob); rtol = 1e-3)

    # 4. Bullet with t = 0 matches Prism; non-zero t matches plain n-fold IITM
    b0 = Bullet(6, 1.0, 2.0, 0.0, 1.31 + 0.01im)
    T_b0 = transition_matrix(b0, 2π, ConformalIITM(4, 6, 8))
    @test isapprox(calc_Cext(T_b0), calc_Cext(T_mob); rtol = 1e-6)

    b = Bullet(6, 1.0, 1.6, 0.8, 1.31 + 0.01im)
    T_b_conf = transition_matrix(b, 2π, ConformalIITM(3, 6, 8))
    T_b_plain = transition_matrix(b, 2π, IITM(3, 30, 80, 120))
    @test isapprox(calc_Cext(T_b_conf), calc_Cext(T_b_plain); rtol = 1e-2)
    @test isapprox(calc_Csca(T_b_conf), calc_Csca(T_b_plain); rtol = 1e-2)
end

@testitem "ConformalIITM covers Prism{4} orientation, oblate/sphere/riccati paths, scale invariance, and extreme scaling" begin
    using TransitionMatrices

    # 1. Prism{4} orientation must match plain IITM and Bullet{4}(t = 0) (vertex at φ = 0)
    p4 = Prism(4, 1.0, 1.4, 1.35 + 0.01im)
    b4_0 = Bullet(4, 1.0, 1.4, 0.0, 1.35 + 0.01im)
    T_p4_conf = transition_matrix(p4, 2π, ConformalIITM(4, 6, 8; radial = :mobius))
    T_b4_conf = transition_matrix(b4_0, 2π, ConformalIITM(4, 6, 8; radial = :mobius))
    T_p4_plain = transition_matrix(p4, 2π, IITM(4, 24, 60, 120))
    S_conf = amplitude_matrix(T_p4_conf, 0.7, 0.2, 1.3, 0.9; λ = 2π)
    S_b4 = amplitude_matrix(T_b4_conf, 0.7, 0.2, 1.3, 0.9; λ = 2π)
    S_plain = amplitude_matrix(T_p4_plain, 0.7, 0.2, 1.3, 0.9; λ = 2π)
    @test isapprox(S_conf, S_plain; rtol = 5e-2)
    @test isapprox(S_conf, S_b4; rtol = 1e-4)
    # Also exercise radial_sqrt = true and radial_panels = false on Prism
    T_p4_rsqrt = transition_matrix(p4, 2π, ConformalIITM(3, 4, 6; radial = :mobius, radial_sqrt = true))
    T_p4_ric_rsqrt = transition_matrix(p4, 2π, ConformalIITM(3, 8, 6; radial = :riccati, radial_sqrt = true))
    T_p4_ric_nopanel = transition_matrix(p4, 2π, ConformalIITM(3, 12, 6; radial = :riccati, radial_panels = false))
    @test isapprox(calc_Cext(T_p4_rsqrt), calc_Cext(T_p4_ric_rsqrt); rtol = 2e-2)
    @test isapprox(calc_Cext(T_p4_ric_nopanel), calc_Cext(T_p4_ric_rsqrt); rtol = 2e-2)

    # 2. Oblate spheroid, sphere shortcut, and axisymmetric :riccati
    s_obl = Spheroid{Float64, ComplexF64}(1.5, 1.0, 1.311 + 0.01im)
    T_obl_ebcm = transition_matrix(s_obl, 2π, EBCM(6, 60))
    T_obl_mob = transition_matrix(s_obl, 2π, ConformalIITM(6, 8, 12))
    T_obl_ric = transition_matrix(s_obl, 2π, ConformalIITM(6, 12, 12; radial = :riccati))
    @test isapprox(calc_Cext(T_obl_mob), calc_Cext(T_obl_ebcm); rtol = 1e-2)
    @test isapprox(calc_Cext(T_obl_ric), calc_Cext(T_obl_mob); rtol = 5e-3)

    s_sphere = Spheroid{Float64, ComplexF64}(1.2, 1.2, 1.4 + 0.01im)
    T_sp_shortcut = transition_matrix(s_sphere, 2π, ConformalIITM(4, 6, 8))
    T_sp_marched = transition_matrix(s_sphere, 2π, ConformalIITM(4, 6, 8; rₘᵢₙ = 0.8))
    @test isapprox(calc_Cext(T_sp_shortcut), calc_Cext(T_sp_marched); rtol = 1e-6)

    # 3. Scale invariance at tiny lengths (1e-16) and thin cylinder (a = 1e-10, H = 2e-11)
    scale = 1e-16
    cyl_unit = Cylinder{Float64, ComplexF64}(1.0, 2.0, 1.31 + 0.01im)
    cyl_tiny = Cylinder{Float64, ComplexF64}(1.0 * scale, 2.0 * scale, 1.31 + 0.01im)
    T_cyl_u = transition_matrix(cyl_unit, 2π, ConformalIITM(4, 6, 8))
    T_cyl_t = transition_matrix(cyl_tiny, 2π * scale, ConformalIITM(4, 6, 8))
    @test isapprox(calc_Cext(T_cyl_u, 2π), calc_Cext(T_cyl_t, 2π * scale) / scale^2; rtol = 1e-10)

    # Thin cylinder where H < a: both panels [H, a] and [a, rmax] must be integrated
    cyl_thin = Cylinder{Float64, ComplexF64}(1e-10, 4e-11, 1.31 + 0.01im)
    cyl_thin_unit = Cylinder{Float64, ComplexF64}(1.0, 0.4, 1.31 + 0.01im)
    T_thin_mob = transition_matrix(cyl_thin, 2π * 1e-10, ConformalIITM(4, 6, 8))
    T_thin_unit = transition_matrix(cyl_thin_unit, 2π, ConformalIITM(4, 6, 8))
    T_thin_ric = transition_matrix(cyl_thin, 2π * 1e-10, ConformalIITM(4, 10, 8; radial = :riccati))
    @test isapprox(calc_Cext(T_thin_mob, 2π * 1e-10) / 1e-20, calc_Cext(T_thin_unit, 2π); rtol = 1e-10)
    @test isapprox(calc_Cext(T_thin_ric, 2π * 1e-10), calc_Cext(T_thin_mob, 2π * 1e-10); rtol = 5e-3)

    # 4. Bullet :riccati (radial_sqrt false & true) and :mobius with radial_sqrt = true
    b = Bullet(6, 1.0, 1.6, 0.8, 1.31 + 0.01im)
    T_b_ric0 = transition_matrix(b, 2π, ConformalIITM(3, 6, 6; radial = :riccati, radial_sqrt = false))
    T_b_ric = transition_matrix(b, 2π, ConformalIITM(3, 6, 6; radial = :riccati, radial_sqrt = true))
    T_b_mob = transition_matrix(b, 2π, ConformalIITM(3, 4, 6; radial = :mobius, radial_sqrt = true))
    @test isapprox(calc_Cext(T_b_ric0), calc_Cext(T_b_mob); rtol = 1e-2)
    @test isapprox(calc_Cext(T_b_ric), calc_Cext(T_b_mob); rtol = 1e-2)

    # 5. Error guards: rmin = 0 with :mobius, invalid radial symbol
    @test_throws ArgumentError transition_matrix(s_obl, 2π, ConformalIITM(3, 4, 6; rₘᵢₙ = 0.0))
    @test_throws ArgumentError transition_matrix(p4, 2π, ConformalIITM(3, 4, 6; rₘᵢₙ = 0.0))
    @test_throws ArgumentError transition_matrix(s_obl, 2π, ConformalIITM(3, 4, 6; radial = :invalid))
    @test_throws ArgumentError transition_matrix(p4, 2π, ConformalIITM(3, 4, 6; radial = :invalid))

    # 6. Overflow-safe midpoint order scale when Hankel entries exceed 1e160 (a=0.01, c=1, nmax=45)
    a½ = [√(Float64(n * (n + 1))) for n in 1:45]
    Jd, Hd = TransitionMatrices._conformal_bessel_blocks(Float64, 45, 0.01086, a½)
    s45 = TransitionMatrices._iitm_order_scale(Float64, Jd[45], Hd[45])
    @test isfinite(s45) && s45 > 0 && s45 < 1e-100
    @test all(isfinite, Jd[45] ./ s45)
    @test all(isfinite, Hd[45] .* s45)
    @test TransitionMatrices._iitm_order_scale(Float32, zeros(Float32, 3, 2), zeros(Float32, 3, 2)) == 1.0f0
end

@testitem "ConformalIITM KernelAbstractions backend (:mobius & :riccati, Float64 & Float32)" begin
    using KernelAbstractions
    using DoubleFloats: Double64
    using TransitionMatrices: Spheroid, Prism, ConformalIITM, gpu_backend, transition_matrix

    λ = 2π
    bk64 = gpu_backend(KernelAbstractions.CPU())
    bk32 = gpu_backend(KernelAbstractions.CPU(); precision = Float32)

    sph = Spheroid(1.0, 1.5, 1.311 + 0.01im)
    pr = Prism(6, 1.0, 1.5, 1.4 + 0.01im)

    for radial in (:mobius, :riccati)
        slv = ConformalIITM(4, 6, 12; radial)
        T_s_cpu = transition_matrix(sph, λ, slv)
        T_s_64 = transition_matrix(sph, λ, slv; backend = bk64)
        T_s_32 = transition_matrix(sph, λ, slv; backend = bk32)
        @test maximum(maximum(abs, a .- b) for (a, b) in zip(T_s_64.𝐓, T_s_cpu.𝐓)) < 1e-13
        @test maximum(maximum(abs, a .- b) for (a, b) in zip(T_s_32.𝐓, T_s_cpu.𝐓)) /
              maximum(maximum(abs, b) for b in T_s_cpu.𝐓) < 2e-5

        slv_p = ConformalIITM(4, 4, 10; radial)
        T_p_cpu = transition_matrix(pr, λ, slv_p)
        T_p_64 = transition_matrix(pr, λ, slv_p; backend = bk64)
        T_p_32 = transition_matrix(pr, λ, slv_p; backend = bk32)
        @test maximum(abs, T_p_64.container .- T_p_cpu.container) /
              maximum(abs, T_p_cpu.container) < 1e-13
        @test maximum(abs, T_p_32.container .- T_p_cpu.container) /
              maximum(abs, T_p_cpu.container) < 2e-5
    end

    # Sequential rescaling prevents si*sj overflow -> 0*Inf = NaN in Float32
    sph_small = Spheroid(0.1, 0.15, 1.31 + 0.01im)
    T_sm_32 = transition_matrix(sph_small, λ, ConformalIITM(12, 12, 8); backend = bk32)
    @test all(B -> all(isfinite, B), T_sm_32.𝐓)

    sph_d64 = Spheroid(Double64(1.0), Double64(1.5), complex(Double64(1.311)))
    pr_d64 = Prism(6, Double64(1.0), Double64(1.5), complex(Double64(1.4)))
    @test_throws ArgumentError transition_matrix(sph_d64, Double64(λ), ConformalIITM(3, 4, 8);
        backend = bk64)
    @test_throws ArgumentError transition_matrix(pr_d64, Double64(λ), ConformalIITM(3, 4, 8);
        backend = bk64)
end

@testitem "ConformalIITM SIMD edge paths and SIE QR/SVD lstsq condition fallback" begin
    nmax = 3
    ϑ_half = [0.4, 0.9, 1.3]
    w_half = [0.25, 0.35, 0.2]
    ϑ_full = vcat(ϑ_half, π .- ϑ_half)
    w_full = vcat(w_half, w_half)
    d_h, π_h, τ_h = TransitionMatrices._conformal_angular_tables_nonneg(Float64, nmax, ϑ_half)
    d_f, π_f, τ_f = TransitionMatrices._conformal_angular_tables_nonneg(Float64, nmax, ϑ_full)
    a½ = [sqrt(Float64(n * (n + 1))) for n in 1:nmax]
    A = [sqrt((2n + 1) / (2.0 * n * (n + 1))) for n in 1:nmax]
    m² = ComplexF64(1.5^2)
    U_sym = TransitionMatrices._conformal_assemble_U_axisym(
        ComplexF64, 1, nmax, d_h, π_h, τ_h, w_half, length(ϑ_half), m², 1.2, a½, A, true)
    U_nosym = TransitionMatrices._conformal_assemble_U_axisym(
        ComplexF64, 1, nmax, d_f, π_f, τ_f, w_full, length(ϑ_full), m², 1.2, a½, A, false)
    @test isapprox(U_nosym, U_sym; rtol = 1e-13, atol = 1e-14)

    # Zero-node guard in _conformal_assemble_U_nfold!
    𝐔0 = ones(ComplexF64, 3, 3)
    TransitionMatrices._conformal_assemble_U_nfold!(
        𝐔0, [(1, (1, 0))], d_h, π_h, τ_h, Float64[], 0, nothing, nothing, 1.0, a½, A, 6, true)
    @test all(iszero, 𝐔0)

    # Ill-conditioned upper-triangular R with unit diagonal triggers LAPACK.trcon! -> SVD fallback
    t = 1e10 + 0.1
    H = ComplexF64[1.0 t t; 0.0 1.0 t; 0.0 0.0 1.0]
    rhs = ComplexF64[1.0; 2.0; 3.0][:, :]
    y = TransitionMatrices._sie_lstsq_svd(H, rhs)
    F = TransitionMatrices.LinearAlgebra.svd(H)
    cutoff = 1e-13 * F.S[1]
    y_svd = F.Vt' * ([s > cutoff ? inv(s) : 0.0 for s in F.S] .* (F.U' * rhs))
    @test isapprox(y, y_svd; rtol = 1e-12, atol = 1e-12)
    @test isempty(TransitionMatrices._sie_lstsq_svd(zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 1)))
end
