"""
    AbstractShape{T, CT}

Abstract supertype for all scatterer geometries with real coordinate type `T`
and complex refractive-index type `CT`. Concrete subtypes should implement
[`rmin`](@ref), [`rmax`](@ref), [`refractive_index`](@ref),
[`volume_equivalent_radius`](@ref), and optionally [`has_symmetric_plane`](@ref).
"""
abstract type AbstractShape{T, CT} end

"""
    AbstractAxisymmetricShape{T, CT} <: AbstractShape{T, CT}

Abstract supertype for scatterers rotationally symmetric about the `z`-axis.
Concrete subtypes should additionally implement `gaussquad(s, Ng)` for EBCM.
"""
abstract type AbstractAxisymmetricShape{T, CT} <: AbstractShape{T, CT} end

"""
    AbstractNFoldShape{N, T, CT} <: AbstractShape{T, CT}

Abstract supertype for scatterers with `N`-fold discrete rotational symmetry
about the `z`-axis (`N ≥ 1`).
"""
abstract type AbstractNFoldShape{N, T, CT} <: AbstractShape{T, CT} end

"""
    volume(s::AbstractShape)

Return the volume of scatterer `s` (defaults to ``\\frac{4}{3}\\pi r_v^3`` via
[`volume_equivalent_radius`](@ref)).
"""
volume(s::AbstractShape) = 4 // 3 * π * volume_equivalent_radius(s)^3

"""
    volume_equivalent_radius(s::AbstractShape)

Return the radius ``r_v`` of the sphere having the same volume as `s`.
"""
volume_equivalent_radius(::AbstractShape{T}) where {T} = zero(T)

"""
    refractive_index(s::AbstractShape, x)

Return the complex refractive index of scatterer `s` at Cartesian point `x`
(relative to the host medium; `1` outside the particle).
"""
refractive_index(::AbstractShape{T, CT}, x) where {T, CT} = one(CT)

"""
    has_symmetric_plane(s::AbstractShape) -> Bool

Return `true` if scatterer `s` is mirror-symmetric across the `x`-`y` plane
(`z ↦ -z`), enabling half-hemisphere quadrature and parity-zero exploitation.
"""
has_symmetric_plane(::AbstractShape) = false

"""
    rmin(s::AbstractShape)

Return the radius of the largest origin-centered sphere inscribed inside `s`
(used as the Mie seed radius for IITM solvers).
"""
function rmin end

"""
    rmax(s::AbstractShape)

Return the radius of the smallest origin-centered sphere circumscribing `s`
(used as the outer radius for IITM radial integration).
"""
function rmax end

# Axisymmetric shapes

include("spheroid.jl")
include("cylinder.jl")
include("chebyshev.jl")

# Axisymmetric super-spheroid (surface of revolution)

include("superspheroidrevolved.jl")

# NFold shapes

include("prism.jl")
include("bullet.jl")
include("superspheroid.jl")
include("superellipsoid.jl")

# Irregular & composite shapes

include("gaussian_sphere.jl")
include("coreshell.jl")
