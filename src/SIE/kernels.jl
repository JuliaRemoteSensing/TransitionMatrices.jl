# ── Cancellation-free Normalized Müller Maxwell Surface Kernels ──────────────
#
# Conventions (matching TransitionMatrices.jl & Guanglang Xu (2026), MIT):
#   - Time dependence: exp(-i ω t), outgoing Green's function exp(i k r)/(4π r)
#   - Outward unit normal n̂ from inside medium into outside medium
#   - Electric trace: n̂ × E_total, Magnetic trace: n̂ × (Z₀ H_total)
#   - Three tangential kernels: (K_ε, K_diff, Q_diff)

const _SIE_INV_INT = ntuple(i -> 1.0 / Float64(i), 36)

@inline function _sie_complex_expm1(z::Complex{RT}) where {RT <: Real}
    a, b = real(z), imag(z)
    sb, cb = sincos(b)
    ema = expm1(a)
    ea = ema + one(RT)
    cosm1 = abs(b) < RT(0.5) ? (-RT(2) * sin(RT(0.5) * b)^2) : (cb - one(RT))
    re = ema * cb + cosm1
    im_v = ea * sb
    return Complex(re, im_v), Complex(ea * cb, im_v)
end

@inline function _sie_exp_moments(z::Complex{RT}) where {RT <: Real}
    CT = Complex{RT}
    if abs2(z) < one(RT)
        s0 = zero(CT)
        s1 = zero(CT)
        s2 = zero(CT)
        term = one(CT)
        # Early exit when |term|^2 <= eps(RT)^2 * |s0|^2 (converges in ~8-16 steps for |z| < 1)
        tol2 = eps(RT)^2 * RT(0.0625)
        @inbounds for deg in 0:31
            inv1 = RT(_SIE_INV_INT[deg + 1])
            inv2 = RT(_SIE_INV_INT[deg + 2])
            inv3 = RT(_SIE_INV_INT[deg + 3])
            s0 += term * inv1
            s1 += term * inv2
            s2 += term * inv3
            term = (term * z) * inv1
            if deg >= 5 && abs2(term) <= tol2 * max(one(RT), abs2(s0))
                break
            end
        end
        return s0, s1, s2, z * s0
    else
        expm1_z, ez = _sie_complex_expm1(z)
        invz = inv(z)
        m0 = expm1_z * invz
        m1 = (ez - m0) * invz
        m2 = (ez - RT(2) * m1) * invz
        return m0, m1, m2, expm1_z
    end
end

# Dual-medium normalized Müller radial factors for an interface separating
# `m_out` (outside) and `m_in` (inside) at distance `r > 0` and vacuum wavenumber `k`.
# Written directly in terms of Δm = other - anchor so zero-index media remain finite.
@inline function _sie_regional_radial_factors(r::Real, k::Real,
        m_out::Complex, m_in::Complex)
    RT = float(promote_type(typeof(r), typeof(k), real(typeof(m_out)), real(typeof(m_in))))
    CT = Complex{RT}
    rT, kT = RT(r), RT(k)
    mo, mi = CT(m_out), CT(m_in)
    if imag(mo) ≤ imag(mi)
        anchor, other, sgn = mo, mi, one(RT)
    else
        anchor, other, sgn = mi, mo, -one(RT)
    end
    Δm = other - anchor
    kr = kT * rT
    phase = anchor * kr
    arg = im * (Δm * kr)
    m0, m1, m2, expm1_arg = _sie_exp_moments(arg)
    # Fast cis(real(phase)) when anchor is lossless (imag(anchor) == 0)
    e_phase = iszero(imag(phase)) ? cis(real(phase)) : exp(im * phase)
    a_first = Δm * (anchor * m0 + Δm * m1)
    first_term = -sgn * a_first
    second_term = sgn * (a_first - im * kr * Δm *
                  (anchor * anchor * m0 + RT(2) * anchor * Δm * m1 + Δm * Δm * m2))
    ε_delta = (mi - mo) * (mi + mo)
    inv_4π = RT(1 / (4.0 * π))
    inv_r = inv(rT)
    inv_4π_r = inv_4π * inv_r
    e_4π_r = e_phase * inv_4π_r
    grad_diff = e_phase * first_term * (kT * kT * inv_4π)
    grad_weighted = ε_delta * (e_4π_r * inv_r) * (im * phase - one(RT)) +
                    other * other * grad_diff
    q_id = e_4π_r * (ε_delta + other * other * sgn * expm1_arg + first_term)
    q_rad = e_4π_r * second_term
    return grad_weighted, grad_diff, q_id, q_rad
end

# Single-medium cross-interface radial factors (for separated nested interfaces
# coupled through a shell medium of index `m_shell`).
@inline function _sie_cross_radial_factors(r::Real, k::Real, m_shell::Complex)
    RT = float(promote_type(typeof(r), typeof(k), real(typeof(m_shell))))
    CT = Complex{RT}
    rT, kT, ms = RT(r), RT(k), CT(m_shell)
    ks = kT * ms
    phase = ks * rT
    e_phase = iszero(imag(phase)) ? cis(real(phase)) : exp(im * phase)
    e_4π = e_phase * RT(1 / (4.0 * π))
    first = e_4π * (im * phase - one(RT))
    second = e_4π * (RT(3) - RT(3) * im * phase - phase * phase)
    inv_r = inv(rT)
    inv_r2 = inv_r * inv_r
    inv_ks2r3 = inv(ks * ks) * (inv_r2 * inv_r)
    grad_weighted = first * inv_r2
    grad_diff = zero(CT)
    q_id = e_4π * inv_r + first * inv_ks2r3
    q_rad = second * inv_ks2r3
    return grad_weighted, grad_diff, q_id, q_rad
end

# Compute the three 2×3 target-tangent × source-Cartesian point kernels
# (K_ε, K_diff, Q_diff) for a single (target, source) pair, projected onto
# target tangent frame `(t1_t, t2_t)` and source tangent plane (orthogonal to `n_s`).
@inline function _sie_point_kernels(x_t::SVector{3}, n_t::SVector{3},
        t1_t::SVector{3}, t2_t::SVector{3},
        x_s::SVector{3}, n_s::SVector{3},
        grad_w::Complex, grad_d::Complex, q_id::Complex, q_rad::Complex,
        r::Real)
    inv_r = inv(r)
    d = (x_t - x_s) * inv_r
    nt_d = _sie_dot3(n_t, d)

    # Helper: for magnetic kernel M(f) = f * (d ⊗ n_t - (n_t · d) I)
    # Row a ∈ {1,2} is t_aᵀ M(f) = f * ((t_a · d) n_tᵀ - (n_t · d) t_aᵀ)
    t1_d = _sie_dot3(t1_t, d)
    t2_d = _sie_dot3(t2_t, d)
    m1_base = t1_d * n_t - nt_d * t1_t
    m2_base = t2_d * n_t - nt_d * t2_t
    # Project source vector onto source tangent plane: v -> v - (v · n_s) n_s
    m1_tan = m1_base - _sie_dot3(m1_base, n_s) * n_s
    m2_tan = m2_base - _sie_dot3(m2_base, n_s) * n_s

    k1_row1 = grad_w * m1_tan
    k1_row2 = grad_w * m2_tan
    k2_row1 = grad_d * m1_tan
    k2_row2 = grad_d * m2_tan

    # Electric dyadic kernel: Q = n_t × (q_id I + q_rad d ⊗ d)
    q_row1_raw = -(q_id * t2_t + (q_rad * t2_d) * d)
    q_row2_raw = (q_id * t1_t + (q_rad * t1_d) * d)
    q_row1 = q_row1_raw - _sie_dot3(q_row1_raw, n_s) * n_s
    q_row2 = q_row2_raw - _sie_dot3(q_row2_raw, n_s) * n_s

    return k1_row1, k1_row2, k2_row1, k2_row2, q_row1, q_row2
end
