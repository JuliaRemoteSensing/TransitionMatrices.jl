"""
    CoreShellShape{S_out, S_in, T, CT} <: AbstractShape{T, CT}

Internally inhomogeneous composite scatterer consisting of an `outer` shell
shape (with refractive index `outer.m`) enclosing an `inner` core shape (with
refractive index `inner.m`) shifted by `center` (default `(0, 0, 0)`).

Constructors:
- `CoreShellShape(outer, inner; center = (0, 0, 0))`
- `CoreShellShape(outer, r_core, m_core; center = (0, 0, 0))`: convenience form
  for a spherical core of radius `r_core` and refractive index `m_core`.

When the core is a concentric sphere lying strictly inside the inscribed sphere
of `outer` (`center == 0` and `0 < r_core ≤ rmin(outer)`), IITM solvers
automatically seed the inscribed sphere from the exact coated-sphere Mie
solution (`bhcoat`) instead of homogeneous `bhmie`.
"""
struct CoreShellShape{S_out <: AbstractShape, S_in <: AbstractShape, T, CT} <: AbstractShape{T, CT}
    outer::S_out
    inner::S_in
    center::SVector{3, T}
    m::CT
end

function CoreShellShape(outer::AbstractShape{T1, CT1}, inner::AbstractShape{T2, CT2};
        center = (zero(promote_type(T1, T2)), zero(promote_type(T1, T2)),
                  zero(promote_type(T1, T2)))) where {T1, CT1, T2, CT2}
    T = float(promote_type(T1, T2, typeof(center[1]), typeof(center[2]), typeof(center[3])))
    CT = promote_type(CT1, CT2, Complex{T})
    c = SVector{3, T}(T(center[1]), T(center[2]), T(center[3]))
    hypot(c[1], c[2], c[3]) + rmax(inner) ≤ rmax(outer) + sqrt(eps(T)) * rmax(outer) ||
        throw(ArgumentError("Inner core exceeds outer circumscribing sphere"))
    return CoreShellShape{typeof(outer), typeof(inner), T, CT}(outer, inner, c, CT(outer.m))
end

function CoreShellShape(outer::AbstractShape{T1, CT1}, r_core::Real, m_core::Number;
        center = (zero(promote_type(T1, typeof(r_core))), zero(promote_type(T1, typeof(r_core))),
                  zero(promote_type(T1, typeof(r_core))))) where {T1, CT1}
    T = float(promote_type(T1, typeof(r_core), typeof(real(m_core)),
        typeof(center[1]), typeof(center[2]), typeof(center[3])))
    CT = promote_type(CT1, Complex{T})
    rc = T(r_core)
    rc > zero(T) || throw(ArgumentError("r_core must be strictly positive"))
    inner = Spheroid{T, CT}(rc, rc, CT(m_core))
    return CoreShellShape(outer, inner; center = center)
end

function _is_concentric_spherical_core(s::CoreShellShape{S_out, S_in, T}) where {S_out, S_in, T}
    return iszero(s.center) && s.inner isa Spheroid && s.inner.a == s.inner.c &&
           zero(T) < s.inner.a ≤ rmin(s.outer)
end

function rmin(s::CoreShellShape{S_out, S_in, T}) where {S_out, S_in, T}
    if _is_concentric_spherical_core(s)
        return rmin(s.outer)
    end
    d = hypot(s.center[1], s.center[2], s.center[3])
    if d < rmin(s.inner)
        # Largest origin-centered homogeneous sphere inside the shifted core
        return min(rmin(s.outer), rmin(s.inner) - d)
    end
    return zero(T)
end

rmax(s::CoreShellShape) = rmax(s.outer)
volume_equivalent_radius(s::CoreShellShape) = volume_equivalent_radius(s.outer)

function has_symmetric_plane(s::CoreShellShape)
    return iszero(s.center[3]) && has_symmetric_plane(s.outer) &&
           has_symmetric_plane(s.inner)
end

Base.:∈(x, s::CoreShellShape) = x ∈ s.outer

function refractive_index(s::CoreShellShape{S_out, S_in, T, CT}, x) where {S_out, S_in, T, CT}
    x_in = SVector{3, T}(x[1] - s.center[1], x[2] - s.center[2], x[3] - s.center[3])
    if x_in ∈ s.inner
        return refractive_index(s.inner, x_in)
    elseif x ∈ s.outer
        return refractive_index(s.outer, x)
    else
        return one(CT)
    end
end

@testitem "CoreShellShape containment, refractive_index, and coated-sphere detection" begin
    using TransitionMatrices: Random, Spheroid, GaussianRandomSphere, CoreShellShape,
                              rmin, rmax, refractive_index, has_symmetric_plane,
                              volume_equivalent_radius, _is_concentric_spherical_core

    outer = Spheroid(1.0, 1.5, 1.311 + 0.0im)
    cs = CoreShellShape(outer, 0.4, 1.6 + 0.02im)
    @test _is_concentric_spherical_core(cs)
    @test rmin(cs) ≈ 1.0
    @test rmax(cs) ≈ 1.5
    @test has_symmetric_plane(cs)
    @test volume_equivalent_radius(cs) ≈ volume_equivalent_radius(outer)
    @test refractive_index(cs, (0.1, 0.0, 0.0)) == 1.6 + 0.02im
    @test refractive_index(cs, (0.6, 0.0, 0.0)) == 1.311 + 0.0im
    @test refractive_index(cs, (2.0, 0.0, 0.0)) == 1.0 + 0.0im

    # Off-center core
    cs_off = CoreShellShape(outer, 0.3, 1.6 + 0.02im; center = (0.0, 0.0, 0.4))
    @test !_is_concentric_spherical_core(cs_off)
    @test !has_symmetric_plane(cs_off)
    @test rmin(cs_off) == 0.0
    @test refractive_index(cs_off, (0.0, 0.0, 0.4)) == 1.6 + 0.02im
    @test refractive_index(cs_off, (0.0, 0.0, 0.0)) == 1.311 + 0.0im

    # GaussianRandomSphere shell + absorbing core
    g = GaussianRandomSphere(1.0, 0.05, 4, 1.311 + 0.0im; rng = Random.MersenneTwister(7))
    cs_g = CoreShellShape(g, 0.35, 1.6 + 0.02im)
    @test _is_concentric_spherical_core(cs_g)
    @test rmin(cs_g) == rmin(g)
    @test refractive_index(cs_g, (0.1, 0.0, 0.0)) == 1.6 + 0.02im
    @test refractive_index(cs_g, (0.6, 0.0, 0.0)) == 1.311 + 0.0im
end
