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

Calculate factorials ``n!``. Uses an exact `Float64` lookup table for `Float64`
(zero FLINT allocations), `Base.factorial` for `n ≤ 20`, and `Arblib.gamma!`
for higher-precision types (`Double64`, `Float128`, `BigFloat`, `Arb`).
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
