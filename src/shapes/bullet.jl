@doc raw"""
```
Bullet{N, T, CT}(a, Lc, t, m)
```

Solid regular `N`-fold "bullet" scatterer: a regular `N`-gon column of base edge
length `a` and column length `Lc` (``z \in [-L_c/2, L_c/2]``) capped by a
pyramid of height `t` (apex at ``z = L_c/2 + t``), with relative complex
refractive index `m`. One lateral edge lies at ``\varphi = 0`` for all `N`.
Setting `t = 0` matches `Prism(N, a, Lc, m)` for `N ≠ 4` (for `N = 4`, `Prism{4}`
uses an axis-aligned square rotated by ``\pi/4`` relative to `Bullet{4}`).

Attributes:

- `a`: the base edge length of the regular `N`-gon cross section.
- `Lc`: the column length.
- `t`: the pyramid cap height.
- `m`: the relative complex refractive index.
"""
struct Bullet{N, T, CT} <: AbstractNFoldShape{N, T, CT}
    a::T
    Lc::T
    t::T
    m::CT
end

Bullet(N, a, Lc, t, m) = Bullet{N, typeof(a), typeof(m)}(a, Lc, t, m)

function _bullet_dims(s::Bullet{N, T}) where {N, T}
    b = s.a / (2 * tan(T(π) / N))
    Rc = s.a / (2 * sin(T(π) / N))
    z_b = -s.Lc / 2
    z_p = s.Lc / 2
    z_a = z_p + s.t
    return b, Rc, z_b, z_p, z_a, s.t
end

function _bullet_radii(s::Bullet{N, T}, z) where {N, T}
    b, Rc, z_b, z_p, z_a, t = _bullet_dims(s)
    if z < z_b || z > z_a
        return (-one(T), -one(T))
    elseif z ≤ z_p || iszero(t)
        return (b, Rc)
    else
        f = (z_a - z) / t
        return (b * f, Rc * f)
    end
end

function volume(s::Bullet{N, T}) where {N, T}
    base_area = (N * s.a^2) / (4 * tan(T(π) / N))
    return base_area * (s.Lc + s.t / 3)
end

volume_equivalent_radius(s::Bullet) = ∛(3 * volume(s) / (4 * π))
has_symmetric_plane(::Bullet) = false

function rmax(s::Bullet{N, T}) where {N, T}
    _, Rc, z_b, z_p, z_a, _ = _bullet_dims(s)
    return max(hypot(Rc, z_b), hypot(Rc, z_p), z_a)
end

function rmin(s::Bullet{N, T}) where {N, T}
    b, _, z_b, z_p, _, t = _bullet_dims(s)
    α_p = atan(t, b)
    d_p = t > 0 ? b * sin(α_p) + z_p * cos(α_p) : z_p
    return min(b, -z_b, d_p)
end

function Base.:∈(x, s::Bullet{N, T}) where {N, T}
    b, _, z_b, z_p, z_a, t = _bullet_dims(s)
    z = x[3]
    (z_b ≤ z ≤ z_a) || return false
    beff = (z ≤ z_p || iszero(t)) ? b : b * (z_a - z) / t
    φ′ = mod(mod2pi(atan(x[2], x[1])), 2 * T(π) / N)
    return hypot(x[1], x[2]) ≤ beff / cos(abs(φ′ - T(π) / N))
end

refractive_index(s::Bullet, x) = x ∈ s ? s.m : one(s.m)

@testitem "Bullet geometry utilities are consistent" begin
    using TransitionMatrices: Bullet, Prism, volume, volume_equivalent_radius,
                              has_symmetric_plane, rmin, rmax

    # t = 0 reduces to Prism
    p = Prism(6, 1.0, 2.0, complex(1.31))
    b0 = Bullet(6, 1.0, 2.0, 0.0, complex(1.31))
    @test volume(b0) ≈ volume(p)
    @test volume_equivalent_radius(b0) ≈ volume_equivalent_radius(p)
    @test rmin(b0) ≈ rmin(p)
    @test rmax(b0) ≈ rmax(p)
    @test !has_symmetric_plane(b0)

    # Non-zero pyramid cap
    b = Bullet(6, 1.0, 2.0, 1.5, complex(1.31))
    @test !has_symmetric_plane(b)
    base_area = 6 * 1.0^2 / (4 * tan(π / 6))
    @test volume(b) ≈ base_area * (2.0 + 1.5 / 3)
    @test (0.0, 0.0, 0.0) ∈ b
    @test (0.0, 0.0, 2.49) ∈ b
    @test !((0.0, 0.0, 2.51) ∈ b)
    @test !((0.5, 0.0, 2.0) ∈ b)
    @test rmax(b) ≈ 2.5
end
