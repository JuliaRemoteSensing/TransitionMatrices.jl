_bhmie_abs_float(z) = Float64(abs(z))
_bhmie_abs_float(z::ForwardDiff.Dual) = _bhmie_abs_float(ForwardDiff.value(z))
function _bhmie_abs_float(z::Complex{<:ForwardDiff.Dual})
    return hypot(_bhmie_abs_float(real(z)), _bhmie_abs_float(imag(z)))
end

@doc raw"""
`bhmie([T=Float64,], x, m; nₘₐₓ)`

This is a simplified version of Bohren (1983)'s `bhmie` routine. Only the Mie coefficients are evaluated and returned.

Inputs:

- `T`: Type used for calculation. Real numbers will be stored as `T`, while complex numbers will be stored as `C = complex(T)`.
- `x`: Size parameter of the sphere scatterer. Defined as ``\frac{2\pi r}{\lambda}``
- `m`: Relative refractive index of the scatterer.

Keyword arguments:

- `nₘₐₓ`: Maximum order of the Mie coefficients. Default to ``\max(x + 4\sqrt{3}{x} + 2, |m|x)``.

Outputs:

- `a, b`: Mie coefficients. Both are `Vector{C}` with `nₘₐₓ` elements.

References:

- C. F. Bohren & D. R. Huffman, *Absorption and Scattering of Light by Small Particles*, Wiley (1983).
"""
function bhmie(T, x, m; nₘₐₓ = ceil(Int, Float64(max(x + 4 * ∛x + 2, x * abs(m)))))
    C = complex(T)
    x = T(x)
    m = C(m)
    (iszero(x) || iszero(nₘₐₓ)) && return zeros(C, nₘₐₓ), zeros(C, nₘₐₓ)
    y = m * x
    n_d = max(nₘₐₓ, ceil(Int, _bhmie_abs_float(y))) + 15 # Need extra terms to ensure accuracy
    d = zeros(C, n_d)
    for n in (n_d - 1):-1:1
        d[n] = (n + 1) / y - (one(C) / (d[n + 1] + (n + 1) / y))
    end

    # Use downward recursion for ψₙ(x) so high orders remain accurate for small x.
    nₑₓₜᵣₐ = estimate_ricattibesselj_extra_terms(nₘₐₓ, _bhmie_abs_float(x))
    ψ = zeros(T, nₘₐₓ)
    ψ′ = zeros(T, nₘₐₓ)
    z = zeros(T, nₘₐₓ + nₑₓₜᵣₐ)
    ricattibesselj!(ψ, ψ′, z, nₘₐₓ, nₑₓₜᵣₐ, x)

    χ = zeros(T, nₘₐₓ)
    χ′ = zeros(T, nₘₐₓ)
    ricattibessely!(χ, χ′, nₘₐₓ, x)

    a = zeros(C, nₘₐₓ)
    b = zeros(C, nₘₐₓ)
    @inbounds for n in 1:nₘₐₓ
        ξ = complex(ψ[n], χ[n])
        ξ′ = complex(ψ′[n], χ′[n])
        dm = d[n] / m
        md = d[n] * m
        a[n] = (dm * ψ[n] - ψ′[n]) / (dm * ξ - ξ′)
        b[n] = (md * ψ[n] - ψ′[n]) / (md * ξ - ξ′)
    end

    return a, b
end

function bhmie(x, m; nₘₐₓ = ceil(Int, Float64(max(x + 4 * ∛x + 2, x * abs(m)))))
    bhmie(Float64, x, m; nₘₐₓ = nₘₐₓ)
end

@testitem "bhmie remains accurate at small x and high nmax" begin
    using TransitionMatrices: bhmie

    x = 0.25
    m = 3.1 + 0.05im
    a_f64, b_f64 = bhmie(Float64, x, m; nₘₐₓ = 30)
    a_bf, b_bf = bhmie(BigFloat, BigFloat(x), Complex{BigFloat}(m); nₘₐₓ = 30)

    for n in 1:30
        @test isapprox(a_f64[n], ComplexF64(a_bf[n]); rtol = 1e-13)
        @test isapprox(b_f64[n], ComplexF64(b_bf[n]); rtol = 1e-11)
    end

    a0, b0 = bhmie(Float64, 0.0, m; nₘₐₓ = 5)
    @test all(iszero, a0) && all(iszero, b0)

    an0, bn0 = bhmie(Float64, 1.0, m; nₘₐₓ = 0)
    @test isempty(an0) && isempty(bn0)

    # Verify x = Float64(π/2) stays finite and matches BigFloat
    a_pi2, b_pi2 = bhmie(Float64, Float64(π / 2), m; nₘₐₓ = 5)
    a_pi2_bf, b_pi2_bf = bhmie(BigFloat, BigFloat(Float64(π / 2)), Complex{BigFloat}(m); nₘₐₓ = 5)
    @test all(isfinite, a_pi2) && all(isfinite, b_pi2)
    @test all(isapprox.(a_pi2, ComplexF64.(a_pi2_bf); rtol = 1e-13))
    @test all(isapprox.(b_pi2, ComplexF64.(b_pi2_bf); rtol = 1e-13))
end
