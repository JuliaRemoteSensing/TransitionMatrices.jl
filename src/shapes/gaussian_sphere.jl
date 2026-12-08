using Random: Random, AbstractRNG, default_rng, randn

"""
    GaussianRandomSphere{T, CT} <: AbstractShape{T, CT}

Log-Gaussian random sphere (Muinonen et al., 1996; Xu, 2026) parameterized by a
real spherical-harmonic expansion of the log-radius field on the unit sphere:

```math
r(\\hat{\\mathbf{u}}) = r_0 \\exp\\!\\left(\\sigma \\sum_{\\ell=0}^{\\ell_{\\max}} \\sum_{m=-\\ell}^{\\ell} c_{\\ell m} Y_{\\ell m}^{\\mathrm{real}}(\\hat{\\mathbf{u}})\\right),
```

where ``Y_{\\ell m}^{\\mathrm{real}}`` are orthonormal real spherical harmonics
(``m \\ge 0`` cosine, ``m < 0`` sine).

Constructors:
- `GaussianRandomSphere(r₀, σ, triplets, m)`: from explicit `(ℓ, m, c)` triplets
  (compatible with saved harmonic descriptions such as Xu (2026)).
- `GaussianRandomSphere(r₀, σ, ℓₘₐₓ, m; rng = default_rng(), correlation_degree = 4.0, ℓₘᵢₙ = 2)`:
  random realization with exponential degree spectrum ``C_\\ell \\propto \\exp(-\\ell / \\ell_c)``
  normalized to unit variance.

Provides exact analytical [`radial_value_and_gradient`](@ref) without polar
singularities for both volume (`IITM`) and surface-integral solvers.
"""
struct GaussianRandomSphere{T, CT} <: AbstractShape{T, CT}
    r₀::T
    σ::T
    ℓₘₐₓ::Int
    c_re::Matrix{T}
    c_im::Matrix{T}
    m::CT
    rₘᵢₙ::T
    rₘₐₓ::T
end

function _grs_harmonic_norm(::Type{T}, ℓ::Int, ord::Int) where {T}
    # sqrt((2ℓ+1)/(4π) * (ℓ-ord)!/(ℓ+ord)!) * (ord > 0 ? √2 : 1)
    # Computed via log-gamma ratio in Float64/BigFloat to stay overflow-free.
    ratio = one(Float64)
    for k in (ℓ - ord + 1):(ℓ + ord)
        ratio /= Float64(k)
    end
    val = sqrt((2ℓ + 1) / (4 * Float64(π)) * ratio)
    ord > 0 && (val *= sqrt(2.0))
    return T(val)
end

function _grs_log_field_and_grad(c_re::Matrix{T}, c_im::Matrix{T}, ℓₘₐₓ::Int,
        u::SVector{3, T}) where {T}
    ux, uy, uz = u[1], u[2], u[3]
    u_xy = complex(ux, uy)
    r² = ux * ux + uy * uy + uz * uz
    CT = Complex{T}
    du_xy = SVector{3, CT}(one(CT), im * one(CT), zero(CT))
    du_z = SVector{3, CT}(zero(CT), zero(CT), one(CT))

    field = zero(T)
    gx, gy, gz = zero(T), zero(T), zero(T)

    diag = one(CT)
    ddiag = SVector{3, CT}(zero(CT), zero(CT), zero(CT))

    @inbounds for ord in 0:ℓₘₐₓ
        if ord > 0
            fac = -T(2 * ord - 1)
            ddiag = fac * (ddiag * u_xy + diag * du_xy)
            diag = fac * u_xy * diag
        end
        prev = diag
        dprev = ddiag
        prev2 = zero(CT)
        dprev2 = SVector{3, CT}(zero(CT), zero(CT), zero(CT))

        for ℓ in ord:ℓₘₐₓ
            if ℓ == ord
                val, dval = prev, dprev
            elseif ℓ == ord + 1
                f = T(2 * ord + 1)
                val = f * uz * prev
                dval = f * (uz * dprev + prev * du_z)
            else
                inv_d = inv(T(ℓ - ord))
                f1 = T(2ℓ - 1) * inv_d
                f2 = T(ℓ + ord - 1) * inv_d
                val = f1 * uz * prev - f2 * r² * prev2
                dval = f1 * (uz * dprev + prev * du_z) -
                       f2 * (r² * dprev2 + (2 * prev2) * u)
            end
            cr = c_re[ℓ + 1, ord + 1]
            ci = c_im[ℓ + 1, ord + 1]
            if !iszero(cr) || !iszero(ci)
                field += cr * real(val) + ci * imag(val)
                gx += cr * real(dval[1]) + ci * imag(dval[1])
                gy += cr * real(dval[2]) + ci * imag(dval[2])
                gz += cr * real(dval[3]) + ci * imag(dval[3])
            end
            prev2, dprev2 = prev, dprev
            prev, dprev = val, dval
        end
    end

    # Project gradient onto tangent plane of the unit sphere.
    gdot = ux * gx + uy * gy + uz * gz
    return field, SVector{3, T}(gx - gdot * ux, gy - gdot * uy, gz - gdot * uz)
end

function _grs_bounds(r₀::T, σ::T, c_re::Matrix{T}, c_im::Matrix{T}, ℓₘₐₓ::Int) where {T}
    if iszero(σ) || ℓₘₐₓ == 0
        f0 = ℓₘₐₓ == 0 ? c_re[1, 1] : zero(T)
        r = r₀ * exp(σ * f0)
        return r, r
    end
    # Sample a dense (ϑ, φ) grid and apply an analytic Lipschitz margin from
    # the sampled maximum tangential gradient so rₘᵢₙ ≤ min r(û) and rₘₐₓ ≥ max r(û).
    nϑ = max(24, 4 * ℓₘₐₓ + 8)
    nφ = 2 * nϑ
    fmin = T(Inf)
    fmax = T(-Inf)
    gmax = zero(T)
    for i in 0:nϑ
        ϑ = T(π) * i / nϑ
        sϑ, cϑ = sin(ϑ), cos(ϑ)
        nφ_i = (i == 0 || i == nϑ) ? 1 : nφ
        for j in 0:(nφ_i - 1)
            φ = 2 * T(π) * j / nφ_i
            u = SVector{3, T}(sϑ * cos(φ), sϑ * sin(φ), cϑ)
            f, g = _grs_log_field_and_grad(c_re, c_im, ℓₘₐₓ, u)
            f < fmin && (fmin = f)
            f > fmax && (fmax = f)
            gn = hypot(g[1], g[2], g[3])
            gn > gmax && (gmax = gn)
        end
    end
    # Maximum angular distance from any unit vector to the nearest grid point:
    δ = hypot(T(π) / (2 * nϑ), T(π) / nφ)
    margin = σ * gmax * δ
    rmin_est = r₀ * exp(σ * fmin - margin)
    rmax_est = r₀ * exp(σ * fmax + margin)
    return rmin_est, rmax_est
end

function GaussianRandomSphere(r₀::Real, σ::Real,
        triplets::AbstractVector{<:Tuple{Integer, Integer, Real}}, m::Number)
    TV = isempty(triplets) ? Float64 : mapreduce(t -> typeof(t[3]), promote_type, triplets)
    T = float(promote_type(typeof(r₀), typeof(σ), typeof(real(m)), TV))
    CT = complex(T)
    r₀T = T(r₀)
    σT = T(σ)
    mCT = CT(m)
    r₀T > zero(T) || throw(ArgumentError("r₀ must be strictly positive"))
    σT ≥ zero(T) || throw(ArgumentError("σ must be non-negative"))

    ℓₘₐₓ = isempty(triplets) ? 0 : maximum(Int(t[1]) for t in triplets)
    c_re = zeros(T, ℓₘₐₓ + 1, ℓₘₐₓ + 1)
    c_im = zeros(T, ℓₘₐₓ + 1, ℓₘₐₓ + 1)
    seen = Set{Tuple{Int, Int}}()
    for (ℓ_in, ord_in, val_in) in triplets
        ℓ, ord = Int(ℓ_in), Int(ord_in)
        (ℓ ≥ 0 && abs(ord) ≤ ℓ) ||
            throw(ArgumentError("Invalid harmonic indices (ℓ=$ℓ, m=$ord)"))
        (ℓ, ord) in seen &&
            throw(ArgumentError("Duplicate harmonic coefficient (ℓ=$ℓ, m=$ord)"))
        push!(seen, (ℓ, ord))
        nrm = _grs_harmonic_norm(T, ℓ, abs(ord))
        if ord ≥ 0
            c_re[ℓ + 1, ord + 1] = T(val_in) * nrm
        else
            c_im[ℓ + 1, -ord + 1] = T(val_in) * nrm
        end
    end
    rₘᵢₙ, rₘₐₓ = _grs_bounds(r₀T, σT, c_re, c_im, ℓₘₐₓ)
    return GaussianRandomSphere{T, CT}(r₀T, σT, ℓₘₐₓ, c_re, c_im, mCT, rₘᵢₙ, rₘₐₓ)
end

function GaussianRandomSphere(r₀::Real, σ::Real, ℓₘₐₓ::Integer, m::Number;
        rng::AbstractRNG = default_rng(),
        correlation_degree::Real = 4.0,
        ℓₘᵢₙ::Integer = 2)
    ℓₘₐₓ ≥ 0 || throw(ArgumentError("ℓₘₐₓ must be non-negative"))
    ℓₘᵢₙ ≥ 0 || throw(ArgumentError("ℓₘᵢₙ must be non-negative"))
    correlation_degree > 0 || throw(ArgumentError("correlation_degree must be positive"))
    T = float(promote_type(typeof(r₀), typeof(σ), typeof(real(m))))
    triplets = Tuple{Int, Int, T}[]
    if ℓₘᵢₙ ≤ ℓₘₐₓ
        raw_weights = [exp(-Float64(ℓ) / Float64(correlation_degree)) for ℓ in ℓₘᵢₙ:ℓₘₐₓ]
        total_var = sum((2ℓ + 1) / (4 * Float64(π)) * w
                        for (ℓ, w) in zip(ℓₘᵢₙ:ℓₘₐₓ, raw_weights))
        for (ℓ, w) in zip(ℓₘᵢₙ:ℓₘₐₓ, raw_weights)
            std_ℓ = T(sqrt(w / total_var))
            for ord in (-ℓ):ℓ
                push!(triplets, (ℓ, ord, std_ℓ * T(randn(rng))))
            end
        end
    end
    return GaussianRandomSphere(r₀, σ, triplets, m)
end

"""
    radial_value_and_gradient(s::GaussianRandomSphere, û) -> (r, ∇r)

Evaluate the exact surface radius ``r(\\hat{\\mathbf{u}})`` and its tangential
gradient ``\\nabla_S r(\\hat{\\mathbf{u}})`` on the unit sphere at unit vector `û`.
"""
function radial_value_and_gradient(s::GaussianRandomSphere{T}, û) where {T}
    u = SVector{3, T}(û[1], û[2], û[3])
    un = hypot(u[1], u[2], u[3])
    un > zero(T) || throw(ArgumentError("Direction vector must be non-zero"))
    u = u / un
    f, g = _grs_log_field_and_grad(s.c_re, s.c_im, s.ℓₘₐₓ, u)
    r = s.r₀ * exp(s.σ * f)
    return r, (r * s.σ) * g
end

"""
    radial_value(s::GaussianRandomSphere, û) -> r

Evaluate the surface radius ``r(\\hat{\\mathbf{u}})`` at direction `û`.
"""
radial_value(s::GaussianRandomSphere, û) = first(radial_value_and_gradient(s, û))

rmin(s::GaussianRandomSphere) = s.rₘᵢₙ
rmax(s::GaussianRandomSphere) = s.rₘₐₓ
has_symmetric_plane(::GaussianRandomSphere) = false

function Base.:∈(x, s::GaussianRandomSphere{T}) where {T}
    r = hypot(x[1], x[2], x[3])
    r ≤ s.rₘᵢₙ && return true
    r > s.rₘₐₓ && return false
    return r ≤ radial_value(s, SVector{3, T}(x[1] / r, x[2] / r, x[3] / r))
end

refractive_index(s::GaussianRandomSphere, x) = x ∈ s ? s.m : one(s.m)

function volume_equivalent_radius(s::GaussianRandomSphere{T}) where {T}
    nϑ = max(16, 2 * s.ℓₘₐₓ + 4)
    nφ = 2 * nϑ
    x, w = gausslegendre(T, nϑ)
    acc = zero(T)
    for i in 1:nϑ
        cϑ = x[i]
        sϑ = sqrt(max(zero(T), one(T) - cϑ * cϑ))
        wi = w[i]
        row = zero(T)
        for j in 0:(nφ - 1)
            φ = 2 * T(π) * j / nφ
            r = radial_value(s, SVector{3, T}(sϑ * cos(φ), sϑ * sin(φ), cϑ))
            row += r^3
        end
        acc += wi * (row / nφ)
    end
    return cbrt(acc / 2)
end

@testitem "GaussianRandomSphere analytical gradient, bounds, and sphere limit" begin
    using TransitionMatrices: Random, SVector, GaussianRandomSphere, radial_value,
                              radial_value_and_gradient, rmin, rmax,
                              volume_equivalent_radius, refractive_index

    # 1. Sphere limit (σ = 0)
    g0 = GaussianRandomSphere(1.5, 0.0, 4, 1.4 + 0.02im; rng = Random.MersenneTwister(1))
    @test rmin(g0) ≈ 1.5
    @test rmax(g0) ≈ 1.5
    @test volume_equivalent_radius(g0) ≈ 1.5
    @test (0.0, 0.0, 1.49) ∈ g0
    @test !((0.0, 0.0, 1.51) ∈ g0)

    # 2. Analytical tangential gradient vs finite differences (including poles!)
    triplets = [
        (2, -2, 0.7835), (2, -1, -0.1205), (2, 0, 0.4050), (2, 1, -1.0760), (2, 2, 0.2311),
        (3, -3, 0.5417), (3, 0, -0.3120), (3, 2, 0.2180), (4, -1, 0.1900), (4, 3, -0.2500),
    ]
    g = GaussianRandomSphere(1.0, 0.08, triplets, 1.311 + 0.01im)
    @test rmin(g) < 1.0 < rmax(g)
    @test volume_equivalent_radius(g) ≈ 1.0 atol = 0.05

    h = 1e-7
    for u_raw in (SVector(0.3, -0.5, 0.8), SVector(0.0, 0.0, 1.0),
                  SVector(0.0, 0.0, -1.0), SVector(1.0, 0.0, 0.0))
        u = u_raw / sqrt(sum(abs2, u_raw))
        r, grad = radial_value_and_gradient(g, u)
        @test rmin(g) ≤ r ≤ rmax(g)
        @test abs(sum(u .* grad)) < 1e-13
        @test (0.999 * r .* u) ∈ g
        @test !((1.001 * r .* u) ∈ g)
        @test refractive_index(g, 0.999 * r .* u) == g.m
        @test refractive_index(g, 1.001 * r .* u) == one(g.m)

        # Check directional derivatives along two orthogonal tangent directions
        ref = abs(u[3]) > 0.9 ? SVector(1.0, 0.0, 0.0) : SVector(0.0, 0.0, 1.0)
        t1 = SVector(ref[2] * u[3] - ref[3] * u[2],
                     ref[3] * u[1] - ref[1] * u[3],
                     ref[1] * u[2] - ref[2] * u[1])
        t1 = t1 / sqrt(sum(abs2, t1))
        t2 = SVector(u[2] * t1[3] - u[3] * t1[2],
                     u[3] * t1[1] - u[1] * t1[3],
                     u[1] * t1[2] - u[2] * t1[1])
        for t in (t1, t2)
            up = (u + h * t); up = up / sqrt(sum(abs2, up))
            um = (u - h * t); um = um / sqrt(sum(abs2, um))
            fd = (radial_value(g, up) - radial_value(g, um)) / (2h)
            @test isapprox(sum(grad .* t), fd; rtol = 1e-7, atol = 1e-9)
        end
    end

    # 3. Random constructor reproducibility
    g1 = GaussianRandomSphere(1.2, 0.06, 6, 1.5 + 0.0im; rng = Random.MersenneTwister(42))
    g2 = GaussianRandomSphere(1.2, 0.06, 6, 1.5 + 0.0im; rng = Random.MersenneTwister(42))
    @test g1.c_re == g2.c_re && g1.c_im == g2.c_im
end
