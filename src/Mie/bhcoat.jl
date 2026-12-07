@doc raw"""
```
bhcoat([T=Float64,], xᵢₙ, xₒᵤₜ, mᵢₙ, mₒᵤₜ; nₘₐₓ, tolerance = 1e-8)
```

Inputs:

- `T`: Type used for calculation. All real numbers will be stored as `T`, while complex numbers will be stored as `C = complex(T)`.
- `xᵢₙ`: Size parameter of the inner sphere. Defined as ``\frac{2\pi r}{\lambda}``
- `xₒᵤₜ`: Size parameter of the coated sphere. `xₒᵤₜ >= xᵢₙ` should hold.
- `mᵢₙ`: Refractive index of the inner sphere, relative to the host medium.
- `mₒᵤₜ`: Refractive index of the mantle, relative to the host medium.

Keyword arguments:

- `nₘₐₓ`: Maximum order of the Mie coefficients. Default to ``\max(x_m + 4\sqrt[3]{x_m} + 2, \max(|m_c|, |m_m|)x_m)``.
- `tolerance`: Error tolerance. Default to `1e-8`.

Outputs:

- `a, b`: Mie coefficients. Both are of type `Vector{C}`.

References:

- C. F. Bohren & D. R. Huffman, *Absorption and Scattering of Light by Small Particles*, Wiley (1983).
"""
function bhcoat(T, xᵢₙ,
        xₒᵤₜ, mᵢₙ, mₒᵤₜ;
        nₘₐₓ = ceil(Int,
            max(xₒᵤₜ + 4 * ∛xₒᵤₜ + 2,
                xₒᵤₜ * max(abs(mᵢₙ), abs(mₒᵤₜ)))),
        tolerance = 1e-8)
    @assert xₒᵤₜ>=xᵢₙ "xₒᵤₜ must be greater than or equal to xᵢₙ"

    C = complex(T)
    x = T(xᵢₙ)
    y = T(xₒᵤₜ)
    m₁ = C(mᵢₙ)
    m₂ = C(mₒᵤₜ)
    a = zeros(C, nₘₐₓ)
    b = zeros(C, nₘₐₓ)
    (iszero(y) || iszero(nₘₐₓ)) && return a, b

    x₁ = m₁ * x
    x₂ = m₂ * x
    y₂ = m₂ * y
    m = m₂ / m₁
    d0x1 = cot(x₁)
    d0x2 = cot(x₂)
    d0y2 = cot(y₂)
    d1x1 = zero(T)
    d1x2 = zero(T)
    brack = zero(T)
    crack = zero(T)

    # Use downward-recursion Riccati–Bessel functions for the outer sphere size
    # parameter y (matching `bhmie`) so high orders n ≫ y stay accurate.
    nₑₓₜᵣₐ = estimate_ricattibesselj_extra_terms(nₘₐₓ, y)
    ψy = Vector{T}(undef, nₘₐₓ)
    ψ′y = Vector{T}(undef, nₘₐₓ)
    zy = Vector{T}(undef, nₘₐₓ + nₑₓₜᵣₐ)
    χy = Vector{T}(undef, nₘₐₓ)
    χ′y = Vector{T}(undef, nₘₐₓ)
    ricattibesselj!(ψy, ψ′y, zy, nₘₐₓ, nₑₓₜᵣₐ, y)
    ricattibessely!(χy, χ′y, nₘₐₓ, y)
    psi1y = sin(y)
    xi1y = complex(sin(y), -cos(y))

    chi0y2 = -sin(y₂)
    chi1y2 = cos(y₂)
    chipy2 = zero(T)
    chiy2 = zero(T)
    chi0x2 = -sin(x₂)
    chi1x2 = cos(x₂)
    chipx2 = zero(T)
    chix2 = zero(T)
    amess1 = zero(T)
    amess2 = zero(T)
    amess3 = zero(T)
    amess4 = zero(T)
    iflag = false
    for n in 1:nₘₐₓ
        rn = T(n)
        psiy = ψy[n]
        xiy = complex(psiy, χy[n])
        d1y2 = 1 / (rn / y₂ - d0y2) - rn / y₂
        if !iflag
            d1x1 = 1 / (rn / x₁ - d0x1) - rn / x₁
            d1x2 = 1 / (rn / x₂ - d0x2) - rn / x₂
            chix2 = (2rn - 1) * chi1x2 / x₂ - chi0x2
            chiy2 = (2rn - 1) * chi1y2 / y₂ - chi0y2
            chipx2 = chi1x2 - rn * chix2 / x₂
            chipy2 = chi1y2 - rn * chiy2 / y₂
            ancap = m * d1x1 - d1x2
            ancap = ancap / (m * d1x1 * chix2 - chipx2)
            ancap = ancap / (chix2 * d1x2 - chipx2)
            brack = ancap * (chiy2 * d1y2 - chipy2)
            bncap = m * d1x2 - d1x1
            bncap = bncap / (m * chipx2 - d1x1 * chix2)
            bncap = bncap / (chix2 * d1x2 - chipx2)
            crack = bncap * (chiy2 * d1y2 - chipy2)
            amess1 = brack * chipy2
            amess2 = brack * chiy2
            amess3 = crack * chipy2
            amess4 = crack * chiy2
        end
        if abs(amess1) < tolerance * abs(d1y2) && abs(amess2) < tolerance &&
           abs(amess3) < tolerance * abs(d1y2) && abs(amess4) < tolerance
            brack = zero(T)
            crack = zero(T)
            iflag = true
        else
            iflag = false
        end
        dnbar = d1y2 - brack * chipy2
        dnbar = dnbar / (1.0 - brack * chiy2)
        gnbar = d1y2 - crack * chipy2
        gnbar = gnbar / (1.0 - crack * chiy2)
        a[n] = ((dnbar / m₂ + rn / y) * psiy - psi1y) / ((dnbar / m₂ + rn / y) * xiy - xi1y)
        b[n] = ((m₂ * gnbar + rn / y) * psiy - psi1y) / ((m₂ * gnbar + rn / y) * xiy - xi1y)
        psi1y = psiy
        xi1y = xiy
        chi0x2 = chi1x2
        chi1x2 = chix2
        chi0y2 = chi1y2
        chi1y2 = chiy2
        d0x1 = d1x1
        d0x2 = d1x2
        d0y2 = d1y2
    end

    return a, b
end

function bhcoat(xᵢₙ, xₒᵤₜ, mᵢₙ, mₒᵤₜ;
        nₘₐₓ = ceil(Int,
            max(xₒᵤₜ + 4 * ∛xₒᵤₜ + 2,
                xₒᵤₜ * max(abs(mᵢₙ), abs(mₒᵤₜ)))),
        tolerance = 1e-8)
    bhcoat(Float64, xᵢₙ, xₒᵤₜ, mᵢₙ, mₒᵤₜ; nₘₐₓ = nₘₐₓ, tolerance = tolerance)
end

@testitem "bhcoat" begin
    using TransitionMatrices: bhmie, bhcoat

    @testset "converges to bhmie when x = $x, m = $m" for (x, m) in [
        (1.0, 1.311),
        (2.0, 1.5 + 0.01im)
    ]
        am, bm = bhmie(x, m)
        ac, bc = bhcoat(x, x, m, m)
        @test all(isapprox.(am, ac; atol = 1e-12))
        @test all(isapprox.(bm, bc; atol = 1e-12))
    end

    # Subwavelength high-order stability (y = 0.25, nₘₐₓ = 16)
    am_hi, bm_hi = bhmie(0.25, 1.5 + 0.01im; nₘₐₓ = 16)
    ac_hi, bc_hi = bhcoat(0.25, 0.25, 1.5 + 0.01im, 1.5 + 0.01im; nₘₐₓ = 16)
    @test all(isapprox.(am_hi, ac_hi; rtol = 1e-10, atol = 1e-14))
    @test all(isapprox.(bm_hi, bc_hi; rtol = 1e-10, atol = 1e-14))
end
