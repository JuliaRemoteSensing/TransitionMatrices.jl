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

function _inside_arcs(s::Prism{4, T}, ρ, zc) where {T}
    # Prism{4} in src/shapes/prism.jl is axis-aligned (|x| ≤ a/2, |y| ≤ a/2),
    # with vertices at φ = π/4 + k·π/2 rather than φ = 0.
    bₚ = s.a / 2
    Rc = s.a / √T(2)
    hh = s.h / 2
    period = T(π) / 2
    if abs(zc) > hh || ρ ≥ Rc
        return NTuple{2, T}[]
    elseif ρ ≤ bₚ
        return [(zero(T), period)]
    else
        δ = acos(clamp(bₚ / ρ, -one(T), one(T)))
        return [(δ, period - δ)]
    end
end

function _inside_arcs(s::Prism{N, T}, ρ, zc) where {N, T}
    bₚ = s.a / (2 * tan(T(π) / N))
    Rc = s.a / (2 * sin(T(π) / N))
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
    bₚ = s.a / (2 * tan(T(π) / N))
    Rc = s.a / (2 * sin(T(π) / N))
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
    ez_θ = sqrt(eps(T))
    ez_r = ez_θ * r
    bks = T[]
    for zz in (z_b, z_p, z_a)
        abs(zz) ≥ r && continue
        ρ = sqrt(r^2 - zz^2)
        _, Rceff = _bullet_radii(s, zz)
        Rceff > 0 && ρ < Rceff + ez_r && push!(bks, acos(zz / r))
    end
    for rad in (b, Rc)
        rad < r || continue
        for θ in (asin(rad / r), T(π) - asin(rad / r))
            z = r * cos(θ)
            z_b - ez_r ≤ z ≤ z_p + ez_r && push!(bks, θ)
        end
    end
    if t > 0
        for rad in (b, Rc)
            R = hypot(t, rad)
            ψ0 = atan(rad, t)
            val = rad * z_a / (R * r)
            abs(val) ≤ 1 || continue
            for θ in (asin(val) - ψ0, T(π) - asin(val) - ψ0)
                (0 ≤ θ ≤ T(π)) || continue
                z = r * cos(θ)
                z_p - ez_r ≤ z ≤ z_a + ez_r && push!(bks, θ)
            end
        end
    end
    interior = filter(θ -> ez_θ < θ < T(π) - ez_θ, bks)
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
    bₚ = s.a / (2 * tan(T(π) / N))
    Rc = s.a / (2 * sin(T(π) / N))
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
    bₚ = s.a / (2 * tan(T(π) / N))
    Rc = s.a / (2 * sin(T(π) / N))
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
    bₚ = s.a / (2 * tan(T(π) / N))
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
    nₑₓ = estimate_ricattibesselj_extra_terms(nₘₐₓ, kr)
    ψ = zeros(T, nₘₐₓ)
    zb = zeros(T, nₘₐₓ + nₑₓ)
    ψ′ = similar(ψ)
    χ = similar(ψ)
    χ′ = similar(ψ)
    ricattibesselj!(ψ, ψ′, zb, nₘₐₓ, nₑₓ, kr)
    ricattibessely!(χ, χ′, nₘₐₓ, kr)
    𝐉ᵈ = [@SMatrix [ψ[n]/kr 0; 0 ψ′[n]/kr; 0 a½[n] * ψ[n] / (kr)^2] for n in 1:nₘₐₓ]
    𝐘ᵈ = [@SMatrix [χ[n]/kr 0; 0 χ′[n]/kr; 0 a½[n] * χ[n] / (kr)^2] for n in 1:nₘₐₓ]
    𝐇ᵈ = @. 𝐉ᵈ + 1im * 𝐘ᵈ
    return 𝐉ᵈ, 𝐇ᵈ
end

function _conformal_angular_tables(::Type{T}, nₘₐₓ, ϑ) where {T}
    Nϑ = length(ϑ)
    M = max(Nϑ, 1)
    d = OffsetArray(zeros(T, M, nₘₐₓ + 1, 2nₘₐₓ + 1), 1:M, 0:nₘₐₓ, (-nₘₐₓ):nₘₐₓ)
    𝜋 = similar(d)
    τ = similar(d)
    Nϑ == 0 && return d, 𝜋, τ
    Threads.@threads for (i, m) in collect(Iterators.product(1:Nϑ, (-nₘₐₓ):nₘₐₓ))
        wigner_d_recursion!(view(d, i, abs(m):nₘₐₓ, m), 0, m, nₘₐₓ, ϑ[i];
            deriv = view(τ, i, abs(m):nₘₐₓ, m))
        for n in max(abs(m), 1):nₘₐₓ
            𝜋[i, n, m] = pi_func(T, m, n, ϑ[i]; d = d[i, n, m])
        end
    end
    return d, 𝜋, τ
end

function _conformal_angular_tables_nonneg(::Type{T}, nₘₐₓ, ϑ) where {T}
    Nϑ = length(ϑ)
    M = max(Nϑ, 1)
    d = OffsetArray(zeros(T, M, nₘₐₓ + 1, nₘₐₓ + 1), 1:M, 0:nₘₐₓ, 0:nₘₐₓ)
    𝜋 = similar(d)
    τ = similar(d)
    Nϑ == 0 && return d, 𝜋, τ
    Threads.@threads for (i, m) in collect(Iterators.product(1:Nϑ, 0:nₘₐₓ))
        wigner_d_recursion!(view(d, i, m:nₘₐₓ, m), 0, m, nₘₐₓ, ϑ[i];
            deriv = view(τ, i, m:nₘₐₓ, m))
        for n in max(m, 1):nₘₐₓ
            𝜋[i, n, m] = pi_func(T, m, n, ϑ[i]; d = d[i, n, m])
        end
    end
    return d, 𝜋, τ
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

function _conformal_assemble_U_nfold!(𝐔, it, d, 𝜋, τ, w, Nϑ, coeff_ε, coeff_εinv,
        kr, a½, A, N, sympl)
    CT = eltype(𝐔)
    fill!(𝐔, zero(CT))
    Nϑ == 0 && return nothing
    Threads.@threads for (q, (n′, m′)) in it
        for (p, (n, m)) in it
            sig = iseven(m + m′) ? 1 : -1
            if sympl
                c = iseven(n + m + n′ + m′) ? 2 : 0
                c̃ = 2 - c
            else
                c = 1
                c̃ = 1
            end
            U = zero(SMatrix{3, 3, CT})
            freq = m′ - m
            for i in 1:Nϑ
                pptt = 𝜋[i, n, m] * 𝜋[i, n′, m′] + τ[i, n, m] * τ[i, n′, m′]
                pttp = 𝜋[i, n, m] * τ[i, n′, m′] + τ[i, n, m] * 𝜋[i, n′, m′]
                dd = d[i, n, m] * d[i, n′, m′]
                cε = coeff_ε[freq, i]
                cεinv = coeff_εinv[freq, i]
                U += w[i] * @SMatrix [c*pptt*cε -c̃*im*pttp*cε 0
                                      c̃*im*pttp*cε c*pptt*cε 0
                                      0 0 c * a½[n] * a½[n′] * dd * cεinv]
            end
            U *= (kr)^2 * sig * A[n] * A[n′] * N / 2 / π
            𝐔[(3p - 2):(3p), (3q - 2):(3q)] .= U
        end
    end
    return nothing
end

function _conformal_assemble_U_axisym(::Type{CT}, m, nₘₐₓ, d, 𝜋, τ, w, Nϑ, m²,
        kr, a½, A, sympl) where {CT}
    nₘᵢₙ = max(1, m)
    nn = nₘₐₓ - nₘᵢₙ + 1
    𝐔 = zeros(CT, 3nn, 3nn)
    Nϑ == 0 && return 𝐔
    cε = m² - 1
    cεinv = (m² - 1) / m²
    for n in nₘᵢₙ:nₘₐₓ, n′ in nₘᵢₙ:nₘₐₓ
        if sympl
            c = iseven(n + n′) ? 2 : 0
            c̃ = 2 - c
        else
            c = 1
            c̃ = 1
        end
        U = zero(SMatrix{3, 3, CT})
        for i in 1:Nϑ
            pptt = 𝜋[i, n, m] * 𝜋[i, n′, m] + τ[i, n, m] * τ[i, n′, m]
            pttp = 𝜋[i, n, m] * τ[i, n′, m] + τ[i, n, m] * 𝜋[i, n′, m]
            dd = d[i, n, m] * d[i, n′, m]
            U += w[i] * @SMatrix [c*pptt*cε -c̃*im*pttp*cε 0
                                  c̃*im*pttp*cε c*pptt*cε 0
                                  0 0 c * a½[n] * a½[n′] * dd * cεinv]
        end
        U *= A[n] * A[n′] * (kr)^2
        view(𝐔, (3(n - nₘᵢₙ + 1) - 2):(3(n - nₘᵢₙ + 1)),
            (3(n′ - nₘᵢₙ + 1) - 2):(3(n′ - nₘᵢₙ + 1))) .= U
    end
    return 𝐔
end

function _conformal_Mblock(k, U, J, H)
    XL = hcat(J, H)
    left = vcat(-transpose(H), transpose(J))
    return (im * k) * (left * U * XL)
end

function _conformal_mobius_step!(Ts, degrees_list, subpanels, shell, k, Nr_panel,
        nₘₐₓ, ::Type{T}, ::Type{CT}) where {T, CT}
    ST = _iitm_scale_type(T)
    s_prev = ones(ST, nₘₐₓ)
    s_ratio = similar(s_prev)

    r_cached = T(NaN)
    cached_shell = nothing

    for (τ0, τ1, rof, drof) in subpanels
        h = (τ1 - τ0) / Nr_panel
        for stp in 0:(Nr_panel - 1)
            τa = τ0 + stp * h
            ra, rm, rb = rof(τa), rof(τa + h / 2), rof(τa + h)
            Ja, Jm, Jb = drof(τa), drof(τa + h / 2), drof(τa + h)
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

            Threads.@threads for bi in eachindex(Ts)
                degs = degrees_list[bi]
                L = length(degs)
                L == 0 && continue
                _iitm_rescale_block!(Ts[bi], s_ratio, degs)

                J_a = zeros(CT, 3L, 2L); H_a = zeros(CT, 3L, 2L)
                J_m = zeros(CT, 3L, 2L); H_m = zeros(CT, 3L, 2L)
                J_b = zeros(CT, 3L, 2L); H_b = zeros(CT, 3L, 2L)
                for (i, n) in enumerate(degs)
                    sn = s_mid[n]
                    rows = (3i - 2):(3i)
                    cols = (2i - 1):(2i)
                    J_a[rows, cols] .= Jda[n] ./ sn
                    H_a[rows, cols] .= Hda[n] .* sn
                    J_m[rows, cols] .= Jdm[n] ./ sn
                    H_m[rows, cols] .= Hdm[n] .* sn
                    J_b[rows, cols] .= Jdb[n] ./ sn
                    H_b[rows, cols] .= Hdb[n] .* sn
                end

                Ma = Ja * _conformal_Mblock(k, Ua[bi], J_a, H_a)
                Mm = Jm * _conformal_Mblock(k, Um[bi], J_m, H_m)
                Mb = Jb * _conformal_Mblock(k, Ub[bi], J_b, H_b)
                Idn = Matrix{CT}(𝐈, 4L, 4L)
                K1 = Ma
                K2 = Mm * (Idn + (h / 2) * K1)
                K3 = Mm * (Idn + (h / 2) * K2)
                K4 = Mb * (Idn + h * K3)
                Φ = Idn + (h / 6) * (K1 + 2K2 + 2K3 + K4)
                Φ11 = @view Φ[1:(2L), 1:(2L)]
                Φ12 = @view Φ[1:(2L), (2L + 1):(4L)]
                Φ21 = @view Φ[(2L + 1):(4L), 1:(2L)]
                Φ22 = @view Φ[(2L + 1):(4L), (2L + 1):(4L)]
                𝐓 = Ts[bi]
                Ts[bi] = _iitm_rdiv(Φ21 + Φ22 * 𝐓, Φ11 + Φ12 * 𝐓)
            end

            copyto!(s_prev, s_mid)
        end
    end

    for (𝐓, degs) in zip(Ts, degrees_list)
        isempty(degs) && continue
        _iitm_rescale_block!(𝐓, s_prev, degs)
    end
    return Ts
end

function _repack_axisym_blocks!(Ts, nₘₐₓ)
    Threads.@threads for m in 0:nₘₐₓ
        T′ = similar(Ts[m + 1])
        nₘᵢₙ = max(1, m)
        nn = nₘₐₓ - nₘᵢₙ + 1
        for n in 1:nn, n′ in 1:nn
            T′[n, n′] = Ts[m + 1][2n - 1, 2n′ - 1]
            T′[n, nn + n′] = Ts[m + 1][2n - 1, 2n′]
            T′[nn + n, n′] = Ts[m + 1][2n, 2n′ - 1]
            T′[nn + n, nn + n′] = Ts[m + 1][2n, 2n′]
        end
        Ts[m + 1] = T′
    end
    return Ts
end

function _gather_nfold_T(Ts, its, nₘₐₓ, ::Type{CT}) where {CT}
    𝐓′ = OffsetArray(zeros(CT, 2nₘₐₓ + 1, nₘₐₓ, 2nₘₐₓ + 1, nₘₐₓ, 2, 2),
        (-nₘₐₓ):nₘₐₓ, 1:nₘₐₓ, (-nₘₐₓ):nₘₐₓ, 1:nₘₐₓ, 1:2, 1:2)
    for (𝐓, it) in zip(Ts, its)
        Threads.@threads for (j, (n′, m′)) in it
            for (i, (n, m)) in it
                𝐓′[m, n, m′, n′, 1, 1] = 𝐓[2i - 1, 2j - 1]
                𝐓′[m, n, m′, n′, 1, 2] = 𝐓[2i - 1, 2j]
                𝐓′[m, n, m′, n′, 2, 1] = 𝐓[2i, 2j - 1]
                𝐓′[m, n, m′, n′, 2, 2] = 𝐓[2i, 2j]
            end
        end
    end
    return TransitionMatrix{CT, nₘₐₓ, typeof(𝐓′)}(𝐓′)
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
        radial_panels::Bool = true, radial_sqrt::Bool = false) where {T, CT}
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
        _repack_axisym_blocks!(Ts, nₘₐₓ)
        return AxisymmetricTransitionMatrix{CT, nₘₐₓ, typeof(Ts), T}(Ts)
    end

    a½ = [√(T(n * (n + 1))) for n in 1:nₘₐₓ]
    A = [√(T(2n + 1) / (2n * (n + 1))) for n in 1:nₘₐₓ]
    m² = s.m^2
    sympl = has_symmetric_plane(s)

    function shell(r)
        kr = k * r
        𝐉ᵈ, 𝐇ᵈ = _conformal_bessel_blocks(T, nₘₐₓ, kr, a½)
        ϑ, w = s isa Spheroid ? _spheroid_theta_nodes(s, r, Nϑ) :
               _cylinder_theta_nodes(s, r, Nϑ)
        d, 𝜋, τ = _conformal_angular_tables_nonneg(T, nₘₐₓ, ϑ)
        Uvec = Vector{Matrix{CT}}(undef, nₘₐₓ + 1)
        Threads.@threads for m in 0:nₘₐₓ
            Uvec[m + 1] = _conformal_assemble_U_axisym(CT, m, nₘₐₓ, d, 𝜋, τ, w,
                length(ϑ), m², kr, a½, A, sympl)
        end
        return Uvec, 𝐉ᵈ, 𝐇ᵈ
    end

    use_sqrt = sqrt_sub || radial_sqrt
    subpanels = _axisym_radial_panels(s, rₘᵢₙ, rₘₐₓ, radial_panels, use_sqrt)

    if radial === :mobius
        rₘᵢₙ > zero(T) ||
            throw(ArgumentError("`rₘᵢₙ` must be strictly positive when `radial = :mobius`; use `radial = :riccati` for `rₘᵢₙ = 0`."))
        _conformal_mobius_step!(Ts, degrees_list, subpanels, shell, k, Nr, nₘₐₓ, T, CT)
    elseif radial === :riccati
        xr, wr = _gauss_nodes_from_panels(T, subpanels, Nr)
        ST = _iitm_scale_type(T)
        s_prev = ones(ST, nₘₐₓ)
        s_curr = similar(s_prev)
        s_ratio = similar(s_prev)
        for (r, wri) in zip(xr, wr)
            Uvec, 𝐉ᵈ, 𝐇ᵈ = shell(r)
            for n in 1:nₘₐₓ
                sn = _iitm_order_scale(T, 𝐉ᵈ[n], 𝐇ᵈ[n])
                s_curr[n] = sn
                s_ratio[n] = s_prev[n] / sn
            end
            Threads.@threads for m in 0:nₘₐₓ
                nₘᵢₙ = max(1, m)
                nn = nₘₐₓ - nₘᵢₙ + 1
                𝐉 = zeros(CT, 3nn, 2nn)
                𝐇 = zeros(CT, 3nn, 2nn)
                𝐆 = zeros(CT, 3nn, 3nn)
                for (i, n) in enumerate(nₘᵢₙ:nₘₐₓ)
                    sn = s_curr[n]
                    rows = (3i - 2):(3i)
                    cols = (2i - 1):(2i)
                    𝐉[rows, cols] .= 𝐉ᵈ[n] ./ sn
                    𝐇[rows, cols] .= 𝐇ᵈ[n] .* sn
                    𝐆[rows, rows] .= (𝐇ᵈ[n] * transpose(𝐉ᵈ[n]) .+
                                      𝐉ᵈ[n] * transpose(𝐇ᵈ[n])) .* (im * k / 2)
                end
                𝐔 = Uvec[m + 1]
                𝐐 = wri * _iitm_ldiv(𝐈 - wri * 𝐔 * 𝐆, 𝐔)
                𝐐ⱼⱼ = im * k * transpose(𝐉) * 𝐐 * 𝐉
                𝐐ⱼₕ = im * k * transpose(𝐉) * 𝐐 * 𝐇
                𝐐ₕⱼ = im * k * transpose(𝐇) * 𝐐 * 𝐉
                𝐐ₕₕ = im * k * transpose(𝐇) * 𝐐 * 𝐇
                _iitm_rescale_axisym!(Ts[m + 1], s_ratio, nₘᵢₙ)
                Ts[m + 1] = 𝐐ⱼⱼ +
                            (𝐈 + 𝐐ⱼₕ) * _iitm_ldiv(𝐈 - Ts[m + 1] * 𝐐ₕₕ, Ts[m + 1]) *
                            (𝐈 + 𝐐ₕⱼ)
            end
            copyto!(s_prev, s_curr)
        end
        for m in 0:nₘₐₓ
            _iitm_rescale_axisym!(Ts[m + 1], s_prev, max(1, m))
        end
    else
        throw(ArgumentError("`radial` must be :mobius or :riccati, got :$radial"))
    end

    _repack_axisym_blocks!(Ts, nₘₐₓ)
    return AxisymmetricTransitionMatrix{CT, nₘₐₓ, typeof(Ts), T}(Ts)
end

function _transition_matrix_conformal_nfold(s::Union{Prism{N, T, CT}, Bullet{N, T, CT}},
        λ, nₘₐₓ, Nr, Nϑ;
        rₘᵢₙ = rmin(s), radial::Symbol = :mobius, sqrt_sub::Bool = true,
        radial_panels::Bool = true, radial_sqrt::Bool = false) where {N, T, CT}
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

    function shell(r)
        kr = k * r
        𝐉ᵈ, 𝐇ᵈ = _conformal_bessel_blocks(T, nₘₐₓ, kr, a½)
        ϑ, w = _conformal_theta_nodes(s, r, Nϑ; sqrt_sub = sqrt_sub)
        nϑ = length(ϑ)
        x = cos.(ϑ)
        d, 𝜋, τ = _conformal_angular_tables(T, nₘₐₓ, ϑ)
        coeff_ε = OffsetArray(zeros(CT, 4nₘₐₓ + 1, max(nϑ, 1)), (-2nₘₐₓ):(2nₘₐₓ), 1:max(nϑ, 1))
        coeff_εinv = OffsetArray(zeros(CT, 4nₘₐₓ + 1, max(nϑ, 1)), (-2nₘₐₓ):(2nₘₐₓ), 1:max(nϑ, 1))
        for i in 1:nϑ
            _arc_coeffs!(coeff_ε, coeff_εinv, s, m², nₘₐₓ, i, r * sin(ϑ[i]), r * x[i])
        end
        Uvec = Vector{Matrix{CT}}(undef, length(its))
        for (bi, it) in enumerate(its)
            L = length(it)
            𝐔 = zeros(CT, 3L, 3L)
            _conformal_assemble_U_nfold!(𝐔, it, d, 𝜋, τ, w, nϑ, coeff_ε, coeff_εinv,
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
        _conformal_mobius_step!(Ts, degrees_list, subpanels, shell, k, Nr, nₘₐₓ, T, CT)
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
        for (r, wri) in zip(xr, wr)
            Uvec, 𝐉ᵈ, 𝐇ᵈ = shell(r)
            for n in 1:nₘₐₓ
                sn = _iitm_order_scale(T, 𝐉ᵈ[n], 𝐇ᵈ[n])
                s_curr[n] = sn
                s_ratio[n] = s_prev[n] / sn
            end
            for (bi, (𝐓, degs)) in enumerate(zip(Ts, degrees_list))
                L = length(degs)
                L == 0 && continue
                𝐉 = zeros(CT, 3L, 2L)
                𝐇 = zeros(CT, 3L, 2L)
                𝐆 = zeros(CT, 3L, 3L)
                for (i, n) in enumerate(degs)
                    sn = s_curr[n]
                    rows = (3i - 2):(3i)
                    cols = (2i - 1):(2i)
                    𝐉[rows, cols] .= 𝐉ᵈ[n] ./ sn
                    𝐇[rows, cols] .= 𝐇ᵈ[n] .* sn
                    𝐆[rows, rows] .= (𝐇ᵈ[n] * transpose(𝐉ᵈ[n]) .+
                                      𝐉ᵈ[n] * transpose(𝐇ᵈ[n])) .* (im * k / 2)
                end
                𝐔 = Uvec[bi]
                𝐐 = wri * _iitm_ldiv(𝐈 - wri * 𝐔 * 𝐆, 𝐔)
                𝐐ⱼⱼ = im * k * transpose(𝐉) * 𝐐 * 𝐉
                𝐐ⱼₕ = im * k * transpose(𝐉) * 𝐐 * 𝐇
                𝐐ₕⱼ = im * k * transpose(𝐇) * 𝐐 * 𝐉
                𝐐ₕₕ = im * k * transpose(𝐇) * 𝐐 * 𝐇
                _iitm_rescale_block!(𝐓, s_ratio, degs)
                𝐓 .= 𝐐ⱼⱼ + (𝐈 + 𝐐ⱼₕ) * _iitm_ldiv(𝐈 - 𝐓 * 𝐐ₕₕ, 𝐓) * (𝐈 + 𝐐ₕⱼ)
            end
            copyto!(s_prev, s_curr)
        end
        for (𝐓, degs) in zip(Ts, degrees_list)
            isempty(degs) && continue
            _iitm_rescale_block!(𝐓, s_prev, degs)
        end
    else
        throw(ArgumentError("`radial` must be :mobius or :riccati, got :$radial"))
    end

    return _gather_nfold_T(Ts, its, nₘₐₓ, CT)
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

    # 1. Prism{4} orientation must match plain IITM (axis-aligned square, not rotated by π/4)
    p4 = Prism(4, 1.0, 1.4, 1.35 + 0.01im)
    T_p4_conf = transition_matrix(p4, 2π, ConformalIITM(4, 6, 8; radial = :mobius))
    T_p4_plain = transition_matrix(p4, 2π, IITM(4, 24, 60, 120))
    S_conf = amplitude_matrix(T_p4_conf, 0.7, 0.2, 1.3, 0.9; λ = 2π)
    S_plain = amplitude_matrix(T_p4_plain, 0.7, 0.2, 1.3, 0.9; λ = 2π)
    @test isapprox(S_conf, S_plain; rtol = 5e-2)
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
