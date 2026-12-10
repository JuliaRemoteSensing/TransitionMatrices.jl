# Pure-Julia Lanczos log-gamma for Float64 (accuracy ~1e-15, zero FLINT/Arb allocations)
function _lanczos_lgamma(x::Float64)
    x > 0.0 || throw(DomainError(x, "_lanczos_lgamma requires x > 0"))
    if x < 0.5
        return _lanczos_lgamma(x + 1.0) - log(x)
    end
    p = (
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    )
    z = x - 1.0
    acc = p[1]
    @inbounds for i in 2:9
        acc += p[i] / (z + (i - 1))
    end
    t = z + 7.5
    return 0.5 * log(2π) + (z + 0.5) * log(t) - t + log(acc)
end

const _FACTORIAL_F64 = let
    f = Vector{Float64}(undef, 171)
    f[1] = 1.0
    for n in 1:170
        f[n + 1] = f[n] * Float64(n)
    end
    f
end

@doc raw"""
```
factorial([T=Float64,], n)
```

Calculate factorials ``n!``. Uses a precomputed `Float64` lookup table for
`Float64` (zero FLINT allocations), `Base.factorial` for `n ≤ 20`, and
`Arblib.gamma!` for higher-precision types (`Double64`, `Float128`, `BigFloat`,
`Arb`).
"""
@inline function factorial(::Type{Float64}, n::Integer)::Float64
    0 <= n <= 170 && return @inbounds _FACTORIAL_F64[n + 1]
    n < 0 && throw(DomainError(n, "factorial requires n >= 0"))
    return Inf
end

function factorial(::Type{T}, n)::T where {T}
    if n <= 20 && isbits(T)
        return T(Base.factorial(n))
    end

    return T(Arblib.gamma!(Arb(), Arb(n + 1); prec = precision(T)))
end

@inline factorial(n) = factorial(Float64, n)

@testitem "Float64 factorial, Lanczos lgamma, mixed-type IITM, and order-0 expansion edge cases" begin
    @test TransitionMatrices.factorial(Float64, 0) == 1.0
    @test isapprox(TransitionMatrices.factorial(Float64, 50), Float64(factorial(big(50))); rtol = 1e-14)
    @test isinf(TransitionMatrices.factorial(Float64, 171))
    @test_throws DomainError TransitionMatrices.factorial(Float64, -1)
    @test isapprox(TransitionMatrices._lanczos_lgamma(0.25), log(3.6256099082219083); rtol = 1e-13)

    # Mixed Float32 geometry + Float64 λ / ComplexF64 medium in IITM nfold & non-sym-plane arbitrary
    p32 = Prism(4, 1.0f0, 1.5f0, 1.5 + 0.0im)
    T_p32 = transition_matrix(p32, 2π, IITM(3, 8, 8, 8))
    @test extinction_cross_section(T_p32, 2π) > 0

    struct _NoSymSpheroid{T, CT} <: AbstractShape{T, CT}
        s::Spheroid{T, CT}
        m::CT
    end
    TransitionMatrices.rmin(w::_NoSymSpheroid) = rmin(w.s)
    TransitionMatrices.rmax(w::_NoSymSpheroid) = rmax(w.s)
    TransitionMatrices.refractive_index(w::_NoSymSpheroid, x) = refractive_index(w.s, x)
    TransitionMatrices.has_symmetric_plane(::_NoSymSpheroid) = false
    sph = Spheroid(0.8, 1.1, 1.5 + 0.02im)
    T_ns = transition_matrix(_NoSymSpheroid(sph, sph.m), 2π, IITM(3, 10, 10, 12))
    @test extinction_cross_section(T_ns, 2π) > 0

    # Order-0 TransitionMatrix & AxisymmetricTransitionMatrix expansion_coefficients stay defined
    T0_ax = truncate_tmatrix(transition_matrix(sph, 2π, EBCM(2, 24)), 0)
    c0_ax = expansion_coefficients(T0_ax, 2π)
    @test length(c0_ax) == 6 && all(v -> length(v) == 1 && v[0] == 0.0, c0_ax)
    arr0 = TransitionMatrices.OffsetArray(zeros(ComplexF64, 1, 0, 1, 0, 2, 2), 0:0, 1:0, 0:0, 1:0, 1:2, 1:2)
    T0_gen = TransitionMatrix{ComplexF64, 0, typeof(arr0)}(arr0)
    c0_gen = expansion_coefficients(T0_gen, 2π)
    @test length(c0_gen) == 6 && all(v -> length(v) == 1 && v[0] == 0.0, c0_gen)
end
