@doc raw"""
A Chebyshev scatterer defined by

```math
r(\theta, \phi)=r_0(1+\varepsilon T_n(\cos\theta))
```

where ``T_n(\cos\theta)=\cos n\theta``.

Attributes:

- `r₀`: the radius of the base sphere.
- `ε`: the deformation parameter, which satisfies ``-1\le\varepsilon<1``.
- `n`: the degree of the Chebyshev polynomial.
- `m`: the relative complex refractive index.
"""
struct Chebyshev{T, CT} <: AbstractAxisymmetricShape{T, CT}
    r₀::T
    ε::T
    n::Int
    m::CT
    Chebyshev{T, CT}(r₀, ε, n, m) where {T, CT} = new{T, CT}(r₀, ε, Int(n), m)
end

function Chebyshev(r₀::Real, ε::Real, n::Integer, m::Number)
    T = promote_type(typeof(r₀), typeof(ε))
    return Chebyshev{T, typeof(m)}(T(r₀), T(ε), Int(n), m)
end

function volume_equivalent_radius(c::Chebyshev)
    ε = c.ε
    n = c.n
    a = 3 // 2 * ε^2 * (4n^2 - 2) / (4n^2 - 1) + 1
    if iseven(n)
        a -= 3ε * (1 + 1 // 4 * ε^2) / (n^2 - 1) + 1 // 4 * ε^3 / (9n^2 - 1)
    end

    return ∛a * c.r₀
end

has_symmetric_plane(c::Chebyshev) = iseven(c.n)

function refractive_index(c::Chebyshev{T, CT}, x) where {T, CT}
    r = hypot(x[1], x[2], x[3])
    iszero(r) && return c.m
    ϑ = atan(hypot(x[1], x[2]), x[3])
    r_surf = c.r₀ * (one(T) + c.ε * cos(c.n * ϑ))
    return r ≤ r_surf ? c.m : one(CT)
end

@testitem "Utility functions are correct" begin
    using TransitionMatrices: Chebyshev, volume, volume_equivalent_radius,
                              has_symmetric_plane

    @testset "r₀ = $r₀, ε = $ε, n = $n" for (r₀, ε, n, V, rᵥ) in [
        (1.0, 0.5, 2, 3.4258319889145845, 0.9351741286290055),
        (3.0, -1.0, 3, 277.8963101575429, 4.048225756255873),
        (5.0, 1.0, 8, 1274.5227007709325, 6.725939997427172)
    ]
        c = Chebyshev(r₀, ε, n, 1.5 + 0.01im)
        @test volume(c) ≈ V
        @test volume_equivalent_radius(c) ≈ rᵥ
        @test has_symmetric_plane(c) == iseven(n)
    end
end

@doc raw"""
```
gaussquad(c::Chebyshev{T}, ngauss) where {T}
```

Evaluate the quadrature points, weights and the corresponding radius and radius derivative (to ``\vartheta``) for a Chebyshev particle.

Returns: (`x`, `w`, `r`, `r′`)

- `x`: the quadrature points.
- `w`: the quadrature weights.
- `r`: the radius at each quadrature point.
- `r′`: the radius derivative at each quadrature point.
"""
function gaussquad(c::Chebyshev{T}, ngauss) where {T}
    x, w = gausslegendre(T, ngauss)
    r = similar(x)
    r′ = similar(x)

    # We could have used @turbo for primitive types like 
    # `Float64`, but this is not the bottleneck, so we only use 
    # `@simd` here.
    @simd for i in 1:ngauss
        nϑ = acos(x[i]) * c.n
        r[i] = c.r₀ * (1 + c.ε * cos(nϑ))
        r′[i] = -c.r₀ * c.ε * c.n * sin(nϑ)
    end

    return x, w, r, r′
end

function rmax(c::Chebyshev)
    return c.r₀ * (1 + abs(c.ε))
end

function rmin(c::Chebyshev)
    return c.r₀ * (1 - abs(c.ε))
end
