# ── gpu_backend constructor ──────────────────────────────────────────────────

function TransitionMatrices.gpu_backend(ka_backend::KernelAbstractions.Backend;
        precision = nothing)
    FT = if precision === nothing
        KernelAbstractions.supports_float64(ka_backend) ? Float64 : Float32
    else
        (precision === Float32 || precision === Float64) ||
            throw(ArgumentError("precision must be Float32 or Float64, got $(repr(precision))"))
        if precision === Float64 && !KernelAbstractions.supports_float64(ka_backend)
            throw(ArgumentError(
                "Backend $(typeof(ka_backend)) does not support Float64; pass `precision = Float32` or omit `precision`"))
        end
        precision
    end
    return KABackend(ka_backend, FT)
end

# ── Helper: upload CPU array to KA backend device ────────────────────────────

function _ka_upload(backend::KernelAbstractions.Backend, A::AbstractArray{T}) where {T}
    D = allocate(backend, T, size(A))
    copyto!(D, A)
    return D
end

# ── Pure-FT device math helpers (zero Float64 literals for Metal compatibility) ─

# Pure-FT scaled complex reciprocal (avoids Base.inv(::ComplexF32) widening to Float64 on Metal).
@inline function _ka_cinv(z::Complex{FT}) where {FT <: AbstractFloat}
    a = real(z)
    b = imag(z)
    if abs(a) ≥ abs(b)
        t = b / a
        d = a + b * t
        return Complex{FT}(one(FT) / d, -t / d)
    else
        t = a / b
        d = b + a * t
        return Complex{FT}(t / d, -one(FT) / d)
    end
end

@inline function _ka_complex_expm1(z::Complex{FT}) where {FT <: AbstractFloat}
    a = real(z)
    b = imag(z)
    cb = cos(b)
    sb = sin(b)
    sh = sin(FT(0.5) * b)
    re = expm1(a) * cb - FT(2) * sh * sh
    im_v = exp(a) * sb
    return Complex{FT}(re, im_v)
end

@inline function _ka_exp_moments(z::Complex{FT}) where {FT <: AbstractFloat}
    if abs(z) < one(FT)
        s0 = zero(Complex{FT})
        s1 = zero(Complex{FT})
        s2 = zero(Complex{FT})
        term = one(Complex{FT})
        nterms = FT === Float32 ? 14 : 31
        for deg in 0:nterms
            s0 += term / FT(deg + 1)
            s1 += term / FT(deg + 2)
            s2 += term / FT(deg + 3)
            term = term * z / FT(deg + 1)
        end
        return s0, s1, s2
    else
        ez = exp(z)
        invz = _ka_cinv(z)
        m0 = _ka_complex_expm1(z) * invz
        m1 = (ez - m0) * invz
        m2 = (ez - FT(2) * m1) * invz
        return m0, m1, m2
    end
end

@inline function _ka_regional_radial_factors(r::FT, k::FT,
        m_out::Complex{FT}, m_in::Complex{FT}, inv4pi::FT) where {FT <: AbstractFloat}
    if imag(m_out) ≤ imag(m_in)
        anchor = m_out
        other = m_in
        sgn = one(FT)
    else
        anchor = m_in
        other = m_out
        sgn = -one(FT)
    end
    Δm = other - anchor
    phase = k * anchor * r
    arg = Complex{FT}(zero(FT), one(FT)) * (k * Δm * r)
    m0, m1, m2 = _ka_exp_moments(arg)
    e_phase = exp(Complex{FT}(zero(FT), one(FT)) * phase)
    a_first = Δm * (anchor * m0 + Δm * m1)
    first_term = -sgn * a_first
    second_term = sgn * (a_first - Complex{FT}(zero(FT), one(FT)) * k * r * Δm *
                  (anchor * anchor * m0 + FT(2) * anchor * Δm * m1 + Δm * Δm * m2))
    ε_delta = (m_in - m_out) * (m_in + m_out)
    grad_diff = e_phase * first_term * (k * k * inv4pi)
    grad_weighted = ε_delta * e_phase *
                    (Complex{FT}(zero(FT), one(FT)) * phase - one(FT)) * (inv4pi / (r * r)) +
                    other * other * grad_diff
    q_id = e_phase * (ε_delta + other * other * sgn * _ka_complex_expm1(arg) +
                      first_term) * (inv4pi / r)
    q_rad = e_phase * second_term * (inv4pi / r)
    return grad_weighted, grad_diff, q_id, q_rad
end

@inline function _ka_cross_radial_factors(r::FT, k::FT,
        m_shell::Complex{FT}, inv4pi::FT) where {FT <: AbstractFloat}
    ks = k * m_shell
    phase = ks * r
    im_u = Complex{FT}(zero(FT), one(FT))
    e_4π = exp(im_u * phase) * inv4pi
    first = e_4π * (im_u * phase - one(FT))
    second = e_4π * (FT(3) - FT(3) * im_u * phase - phase * phase)
    inv_r2 = inv(r * r)
    inv_ks2r3 = _ka_cinv(phase * phase) / r
    grad_w = first * inv_r2
    q_id = e_4π / r + first * inv_ks2r3
    q_rad = second * inv_ks2r3
    return grad_w, q_id, q_rad
end

