# ── Cancellation-free Normalized Müller Maxwell Surface Kernels ──────────────
#
# Conventions (matching TransitionMatrices.jl & Guanglang Xu (2026), MIT):
#   - Time dependence: exp(-i ω t), outgoing Green's function exp(i k r)/(4π r)
#   - Outward unit normal n̂ from inside medium into outside medium
#   - Electric trace: n̂ × E_total, Magnetic trace: n̂ × (Z₀ H_total)
#   - Three tangential kernels: (K_ε, K_diff, Q_diff)

@inline function _sie_complex_expm1(z::Complex{RT}) where {RT <: Real}
    a, b = real(z), imag(z)
    cb = cos(b)
    sb = sin(b)
    sh = sin(0.5 * b)
    re = expm1(a) * cb - 2.0 * sh * sh
    im_v = exp(a) * sb
    return Complex(re, im_v)
end

@inline function _sie_exp_moments(z::Complex{RT}) where {RT <: Real}
    CT = Complex{RT}
    if abs(z) < one(RT)
        s0 = zero(CT)
        s1 = zero(CT)
        s2 = zero(CT)
        term = one(CT)
        for deg in 0:31
            s0 += term / (deg + 1)
            s1 += term / (deg + 2)
            s2 += term / (deg + 3)
            term = term * z / (deg + 1)
        end
        return s0, s1, s2
    else
        ez = exp(z)
        invz = inv(z)
        m0 = _sie_complex_expm1(z) * invz
        m1 = (ez - m0) * invz
        m2 = (ez - 2.0 * m1) * invz
        return m0, m1, m2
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
    phase = kT * anchor * rT
    arg = im * (kT * Δm * rT)
    m0, m1, m2 = _sie_exp_moments(arg)
    e_phase = exp(im * phase)
    a_first = Δm * (anchor * m0 + Δm * m1)
    first_term = -sgn * a_first
    second_term = sgn * (a_first - im * kT * rT * Δm *
                  (anchor * anchor * m0 + 2.0 * anchor * Δm * m1 + Δm * Δm * m2))
    ε_delta = (mi - mo) * (mi + mo)
    inv_4π = inv(4.0 * π)
    grad_diff = e_phase * first_term * (kT * kT * inv_4π)
    grad_weighted = ε_delta * e_phase * (im * phase - one(RT)) * (inv_4π / (rT * rT)) +
                    other * other * grad_diff
    q_id = e_phase * (ε_delta + other * other * sgn * _sie_complex_expm1(arg) +
                      first_term) * (inv_4π / rT)
    q_rad = e_phase * second_term * (inv_4π / rT)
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
    e_4π = exp(im * phase) / (4.0 * π)
    first = e_4π * (im * phase - one(RT))
    second = e_4π * (3.0 - 3.0im * phase - phase * phase)
    inv_r2 = inv(rT * rT)
    inv_ks2r3 = inv(ks * ks * rT * rT * rT)
    grad_weighted = first * inv_r2
    grad_diff = zero(CT)
    q_id = e_4π / rT + first * inv_ks2r3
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
    d = (x_t - x_s) / r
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
    # Row 1: t1ᵀ (n_t × D) = (t1 × n_t)ᵀ D = (-t2)ᵀ D
    # Row 2: t2ᵀ (n_t × D) = (t2 × n_t)ᵀ D = (+t1)ᵀ D
    # (Since t1, t2, n_t form a right-handed basis: t2 = n_t × t1 => t1 × n_t = -t2, t2 × n_t = +t1!)
    q_row1_raw = -(q_id * t2_t + (q_rad * t2_d) * d)
    q_row2_raw = (q_id * t1_t + (q_rad * t1_d) * d)
    q_row1 = q_row1_raw - _sie_dot3(q_row1_raw, n_s) * n_s
    q_row2 = q_row2_raw - _sie_dot3(q_row2_raw, n_s) * n_s

    return k1_row1, k1_row2, k2_row1, k2_row2, q_row1, q_row2
end
