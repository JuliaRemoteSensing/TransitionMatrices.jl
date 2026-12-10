@doc raw"""
Transition matrix of an **axisymmetric** scatterer (spheroid, cylinder, or
Chebyshev particle). Axial symmetry makes the matrix block-diagonal in the
azimuthal order `m`, so only the per-`m` blocks are stored (in the field `𝐓`) —
a far more compact representation than the general [`TransitionMatrix`](@ref).
Indexing as `T[m, n, m′, n′, p, p′]` transparently returns the corresponding
element of the dense layout.
"""
struct AxisymmetricTransitionMatrix{CT, N, V <: AbstractVector{<:AbstractMatrix{CT}}, T} <:
       AbstractTransitionMatrix{CT, N}
    𝐓::V
end

Base.@propagate_inbounds function Base.getindex(
        axi::AxisymmetricTransitionMatrix{CT, N, V},
        m::Integer, n::Integer, m′::Integer,
        n′::Integer, p::Integer,
        p′::Integer) where {CT, N, V}
    if m != m′ || abs(m) > min(n, n′)
        zero(CT)
    else
        mₐ = abs(m)
        sig = m >= 0 ? 1 : (-1)^(p + p′)
        nn = N - max(1, mₐ) + 1
        n₁ = (p - 1) * nn + n - max(1, mₐ) + 1
        n₂ = (p′ - 1) * nn + n′ - max(1, mₐ) + 1
        axi.𝐓[mₐ + 1][n₁, n₂] * sig
    end
end

@doc raw"""
```
scattering_cross_section(axi::AxisymmetricTransitionMatrix{CT, N}, λ=2π) where {CT, N}
```

Calculate the scattering cross section per particle averaged over the uniform orientation distribution, according to Mishchenko et al. (2002), Eq. (5.141).

```math
\left\langle C_{\text {sca }}\right\rangle=\frac{2 \pi}{k_1^2} \sum_{n=1}^{\infty} \sum_{n^{\prime}=1}^{\infty} \sum_{m=0}^{\min \left(n, n^{\prime}\right)} \sum_{k=1}^2 \sum_{l=1}^2\left(2-\delta_{m 0}\right)\left|T_{m n m n^{\prime}}^{k l}(P)\right|^2
```

Parameters:

- `𝐓`: the T-Matrix of the scatterer.
- `λ`: the wavelength of the incident wave in the host medium. Default to 2π.
"""
function scattering_cross_section(𝐓::AxisymmetricTransitionMatrix{CT, N, V, T},
        λ = 2π) where {CT, N, V, T}
    Cˢᶜᵃ = zero(T)
    for m in 0:N
        for p′ in 1:2, p in 1:2

            for n′ in max(m, 1):N, n in max(m, 1):N

                if m == 0
                    Cˢᶜᵃ += abs2(𝐓[m, n, m, n′, p, p′])
                else
                    Cˢᶜᵃ += 2 * abs2(𝐓[m, n, m, n′, p, p′])
                end
            end
        end
    end

    Cˢᶜᵃ * λ^2 / 2π
end

@testitem "scattering cross section should be the same when calculating for axisymmetric scatterers using the general method" begin
    using TransitionMatrices: Spheroid, TransitionMatrix, transition_matrix,
                              scattering_cross_section

    s = Spheroid(1.0, 0.5, 1.5 + 0.01im)
    𝐓 = transition_matrix(s, 2π, 5, 40)
    Cˢᶜᵃ = scattering_cross_section(𝐓)
    Cˢᶜᵃ′ = scattering_cross_section(TransitionMatrix{ComplexF64, 5, typeof(𝐓)}(𝐓))
    @test Cˢᶜᵃ ≈ Cˢᶜᵃ′
end

@doc raw"""
```
extinction_cross_section(axi::AxisymmetricTransitionMatrix{CT, N}, λ=2π) where {CT, N}
```

Calculate the extinction cross section per particle averaged over the uniform orientation distribution, according to Mishchenko et al. (2002), Eq. (5.107).

```math
\left\langle C_{\text {ext }}\right\rangle=-\frac{2 \pi}{k_1^2} \operatorname{Re} \sum_{n=1}^{\infty} \sum_{m=0}^n\left(2-\delta_{m 0}\right)\left[T_{m n m n}^{11}(P)+T_{m n m n}^{22}(P)\right]
```

Parameters:

- `𝐓`: the T-Matrix of the scatterer.
- `λ`: the wavelength of the incident wave in the host medium. Default to 2π.
"""
function extinction_cross_section(𝐓::AxisymmetricTransitionMatrix{CT, N, V, T},
        λ = 2π) where {CT, N, V, T}
    Cᵉˣᵗ = zero(CT)
    for m in 0:N
        coeff = m == 0 ? 1 : 2
        for n in max(m, 1):N
            Cᵉˣᵗ += coeff * (𝐓[m, n, m, n, 1, 1] + 𝐓[m, n, m, n, 2, 2])
        end
    end

    -real(Cᵉˣᵗ) * λ^2 / 2π
end

@testitem "extinction cross section should be the same when calculating for axisymmetric scatterers using the general method" begin
    using TransitionMatrices: Spheroid, TransitionMatrix, transition_matrix,
                              extinction_cross_section

    s = Spheroid(1.0, 0.5, 1.5 + 0.01im)
    𝐓 = transition_matrix(s, 2π, 5, 40)
    Cᵉˣᵗ = extinction_cross_section(𝐓)
    Cᵉˣᵗ′ = extinction_cross_section(TransitionMatrix{ComplexF64, 5, typeof(𝐓)}(𝐓))
    @test Cᵉˣᵗ ≈ Cᵉˣᵗ′
end

function extinction_efficiency_m₀(T₀)
    nₘₐₓ = size(T₀, 1) ÷ 2
    Qᵉˣᵗ = sum((2n + 1) * real(T₀[n, n] + T₀[n + nₘₐₓ, n + nₘₐₓ]) for n in 1:nₘₐₓ)
    return Qᵉˣᵗ
end

function scattering_efficiency_m₀(T₀)
    nₘₐₓ = size(T₀, 1) ÷ 2
    Qˢᶜᵃ = sum((2n + 1) *
               real(T₀[n, n] * T₀[n, n]' +
                    T₀[n + nₘₐₓ, n + nₘₐₓ] * T₀[n + nₘₐₓ, n + nₘₐₓ]')
    for n in 1:nₘₐₓ)
    return Qˢᶜᵃ
end

@doc raw"""
```
expansion_coefficients(𝐓::AxisymmetricTransitionMatrix{CT, N, V, T}, λ) where {CT, N, V, T}
```

Calculate the expansion coefficients from an axisymmetric T-Matrix. Translated from Mishchenko et al.'s Fortran code.

Parameters:

- `𝐓`: The precalculated T-Matrix of a scatterer.
- `λ`: The wavelength.
"""
function expansion_coefficients(𝐓::AxisymmetricTransitionMatrix{CT, N, V, T},
        λ) where {CT, N, V, T}
    Cˢᶜᵃ = Float64(scattering_cross_section(𝐓, λ))
    λ = Float64(λ)

    ci = OffsetArray([(1.0im)^(i % 4) for i in (-N):N], (-N):N)
    s = OffsetArray([Float64(2i + 1) for i in 0:(2N)], 0:(2N))
    ss = sqrt.(s)
    sig = OffsetArray([1 - 2 * (i % 2) for i in 0:(4N)], 0:(4N))

    T1 = OffsetArray(zeros(ComplexF64, 2N + 1, N, N), (-N):N, 1:N, 1:N)
    T2 = OffsetArray(zeros(ComplexF64, 2N + 1, N, N), (-N):N, 1:N, 1:N)
    B1 = OffsetArray(zeros(ComplexF64, 2N + 1, 2N + 1, N), 0:(2N), (-N):N, 1:N)
    B2 = OffsetArray(zeros(ComplexF64, 2N + 1, 2N + 1, N), 0:(2N), (-N):N, 1:N)

    @debug "Calculating B..."
    Threads.@threads for n in 1:N
        @debug "n = $n..."
        # Thread-local A1(n′, n₁), A2(n′, n₁) and reusable wig3jj_all_j3! buffer
        A1_n = OffsetArray(zeros(ComplexF64, N, N + n + 1), 1:N, 0:(N + n))
        A2_n = OffsetArray(zeros(ComplexF64, N, N + n + 1), 1:N, 0:(N + n))
        wbuf = Vector{Float64}(undef, 2N + 2)

        # Calculate T1 and T2
        @inbounds for n′ in 1:N
            for m in 0:min(n, n′)
                T11 = 𝐓[m, n, m, n′, 1, 1]
                T12 = 𝐓[m, n, m, n′, 1, 2]
                T21 = 𝐓[m, n, m, n′, 2, 1]
                T22 = 𝐓[m, n, m, n′, 2, 2]
                T1[m, n′, n] = T11 + T12 + T21 + T22
                T2[m, n′, n] = T11 + T12 - T21 - T22

                if m != 0
                    T1[-m, n′, n] = T11 - T12 - T21 + T22
                    T2[-m, n′, n] = T11 - T12 + T21 - T22
                end
            end
        end

        # Vectorized A1/A2 via wig3jj_all_j3! across ALL n₁ ∈ |n - n′| : n + n′
        # cg(n, m₁, n₁, 0, n′) = (-1)^(n′ + m₁) * ss[n′] * wig3jj(2n, 2n′, 2n₁, 2m₁, -2m₁, 0)
        # Note A1/A2 divides by ss[n′], so ss[n′] cancels identically!
        @inbounds for n′ in 1:N
            ci_fac = ci[n′ - n]
            mlim = min(n, n′)
            for m₁ in (-mlim):mlim
                t1v = T1[m₁, n′, n] * ci_fac
                t2v = T2[m₁, n′, n] * ci_fac
                (iszero(t1v) && iszero(t2v)) && continue
                lo2, hi2 = wig3jj_all_j3!(wbuf, 2n, 2n′, 2m₁, -2m₁)
                lo2 > hi2 && continue
                lo = lo2 >> 1
                hi = min(hi2 >> 1, N + n)
                sgn = isodd(n′ + m₁) ? -1.0 : 1.0
                for n₁ in lo:hi
                    w = sgn * wbuf[n₁ - lo + 1]
                    A1_n[n′, n₁] += w * t1v
                    A2_n[n′, n₁] += w * t2v
                end
            end
        end

        # Vectorized B1/B2 via wig3jj_all_j3! across ALL n′ ∈ |n - n₁| : min(N, n + n₁)
        # cg(n, m, n₁, 1 - m, n′) = (-1)^(n - n₁ + 1) * ss[n′] * wig3jj(2n, 2n₁, 2n′, 2m, 2(1-m), -2)
        @inbounds for n₁ in 0:(N + n)
            sgn_b = isodd(n - n₁ + 1) ? -1.0 : 1.0
            for m in max(1 - n₁, -n):min(n₁ + 1, n)
                lo2, hi2 = wig3jj_all_j3!(wbuf, 2n, 2n₁, 2m, 2 * (1 - m))
                lo2 > hi2 && continue
                lo = lo2 >> 1
                hi = min(hi2 >> 1, N)
                n′_start = max(1, lo)
                b₁ = 0.0im
                b₂ = 0.0im
                for n′ in n′_start:hi
                    cg = sgn_b * ss[n′] * wbuf[n′ - lo + 1]
                    b₁ += cg * A1_n[n′, n₁]
                    b₂ += cg * A2_n[n′, n₁]
                end
                B1[n₁, m, n] = b₁
                B2[n₁, m, n] = b₂
            end
        end
    end

    @debug "Calculating D..."
    D₀₀ = OffsetArray(zeros(2N + 1, N, N), (-N):N, 1:N, 1:N)
    D₀₋₀ = OffsetArray(zeros(2N + 1, N, N), (-N):N, 1:N, 1:N)
    D₂₂ = OffsetArray(zeros(2N + 1, N, N), (-N):N, 1:N, 1:N)
    D₂₋₂ = OffsetArray(zeros(2N + 1, N, N), (-N):N, 1:N, 1:N)
    D₀₂ = OffsetArray(zeros(ComplexF64, 2N + 1, N, N), (-N):N, 1:N, 1:N)

    Threads.@threads for n in 1:N
        @inbounds for n′ in 1:N
            if n′ ≤ n
                for m in (-n′):n′
                    d₀₀ = 0.0
                    d₀₋₀ = 0.0
                    for n₁ in abs(m - 1):(n′ + N)
                        sn₁ = s[n₁]
                        d₀₀ += sn₁ * real(B1[n₁, m, n] * conj(B1[n₁, m, n′]))
                        d₀₋₀ += sn₁ * real(B2[n₁, m, n] * conj(B2[n₁, m, n′]))
                    end
                    D₀₀[m, n′, n] = d₀₀
                    D₀₋₀[m, n′, n] = d₀₋₀
                end
            end

            for m in max(-n, -n′ + 2):min(n, n′ + 2)
                d₂₂ = 0.0
                d₂₋₂ = 0.0
                d₀₂ = zero(ComplexF64)
                m2 = 2 - m
                for n₁ in abs(m - 1):(min(n, n′) + N)
                    sn₁ = s[n₁]
                    b1n = B1[n₁, m, n]
                    b2n = B2[n₁, m, n]
                    b1c = conj(B1[n₁, m2, n′])
                    b2c = conj(B2[n₁, m2, n′])
                    d₂₂ += sn₁ * real(b1n * b1c)
                    d₂₋₂ += sn₁ * real(b2n * b2c)
                    d₀₂ += sn₁ * b2n * b1c
                end
                D₂₂[m, n′, n] = d₂₂
                D₂₋₂[m, n′, n] = d₂₋₂
                D₀₂[m, n′, n] = d₀₂
            end
        end
    end
    @inbounds for n in 1:N, n′ in (n + 1):N, m in (-n):n
        D₀₀[m, n′, n] = D₀₀[m, n, n′]
        D₀₋₀[m, n′, n] = D₀₋₀[m, n, n′]
    end

    h_const = λ^2 / (Cˢᶜᵃ * 4 * π)
    h = OffsetArray([s[l] * h_const * ss[n] / ss[n′]
                     for l in 0:(2N), n in 1:N, n′ in 1:N],
        0:(2N),
        1:N,
        1:N)

    @debug "Calculating g..."
    g₀₀_rows = [zeros(Float64, 2N + 1) for _ in 1:N]
    g₀₋₀_rows = [zeros(Float64, 2N + 1) for _ in 1:N]
    g₂₂_rows = [zeros(Float64, 2N + 1) for _ in 1:N]
    g₂₋₂_rows = [zeros(Float64, 2N + 1) for _ in 1:N]
    g₀₂_rows = [zeros(ComplexF64, 2N + 1) for _ in 1:N]

    Threads.@threads for n in 1:N
        g00 = g₀₀_rows[n]
        g0m0 = g₀₋₀_rows[n]
        g22 = g₂₂_rows[n]
        g2m2 = g₂₋₂_rows[n]
        g02 = g₀₂_rows[n]
        w1 = Vector{Float64}(undef, 2N + 2)
        w2 = Vector{Float64}(undef, 2N + 2)
        wm = Vector{Float64}(undef, 2N + 2)
        sm00_vec = zeros(Float64, 2N + 1)
        sm0m0_vec = zeros(Float64, 2N + 1)
        sm22_vec = zeros(Float64, 2N + 1)
        sm2m2_vec = zeros(Float64, 2N + 1)
        sm02_vec = zeros(ComplexF64, 2N + 1)

        @inbounds for n′ in 1:N
            l_lo = abs(n - n′)
            l_hi = n + n′
            for l in l_lo:l_hi
                idx = l + 1
                sm00_vec[idx] = 0.0
                sm0m0_vec[idx] = 0.0
                sm22_vec[idx] = 0.0
                sm2m2_vec[idx] = 0.0
                sm02_vec[idx] = 0.0im
            end

            # cg(n, 1, l, 0, n′) = (-1)^(n′ + 1) * ss[n′] * wig3jj(2n, 2n′, 2l, 2, -2, 0)
            lo1, hi1 = wig3jj_all_j3!(w1, 2n, 2n′, 2, -2)
            l1_lo = lo1 >> 1
            sgn1 = isodd(n′ + 1) ? -1.0 : 1.0

            # Sweep m for sm₀₀, sm₀₋₀ via wig3jj_all_j3!(wm, 2n, 2n′, 2m, -2m)
            mlim = min(n, n′)
            for m in (-mlim):mlim
                d00 = D₀₀[m, n′, n]
                d0m0 = D₀₋₀[m, n′, n]
                (d00 == 0.0 && d0m0 == 0.0) && continue
                lom, him = wig3jj_all_j3!(wm, 2n, 2n′, 2m, -2m)
                lom > him && continue
                lm_lo = lom >> 1
                lm_hi = him >> 1
                sgnm = isodd(n′ + m) ? -1.0 : 1.0
                c00 = sgnm * ss[n′] * d00
                c0m0 = sgnm * ss[n′] * d0m0
                for l in lm_lo:lm_hi
                    w = wm[l - lm_lo + 1]
                    sm00_vec[l + 1] += w * c00
                    sm0m0_vec[l + 1] += w * c0m0
                end
            end

            for l in l_lo:l_hi
                cg1 = (lo1 <= 2l <= hi1) ? (sgn1 * ss[n′] * w1[l - l1_lo + 1]) : 0.0
                hc = h[l, n, n′] * cg1
                g00[l + 1] += hc * sm00_vec[l + 1]
                g0m0[l + 1] += hc * sig[n + n′ + l] * sm0m0_vec[l + 1]
            end

            if l_hi >= 2
                # cg(n, -1, l, 2, n′) = (-1)^(n′ + 1) * ss[n′] * wig3jj(2n, 2n′, 2l, -2, -2, 4)
                lo2, hi2 = wig3jj_all_j3!(w2, 2n, 2n′, -2, -2)
                l2_lo = lo2 >> 1
                for m in max(-n, -n′ + 2):min(n, n′ + 2)
                    d22 = D₂₂[m, n′, n]
                    d2m2 = D₂₋₂[m, n′, n]
                    d02 = D₀₂[m, n′, n]
                    (d22 == 0.0 && d2m2 == 0.0 && iszero(d02)) && continue
                    # cg(n, -m, l, 2, n′) = (-1)^(n′ - m) * ss[n′] * wig3jj(2n, 2n′, 2l, -2m, 2m - 4, 4)
                    lom, him = wig3jj_all_j3!(wm, 2n, 2n′, -2m, 2m - 4)
                    lom > him && continue
                    lm_lo = max(2, lom >> 1)
                    lm_base = lom >> 1
                    lm_hi = him >> 1
                    sgnm = isodd(n′ - m) ? -1.0 : 1.0
                    fac = sgnm * ss[n′]
                    c22 = fac * d22
                    c2m2 = fac * d2m2
                    c02 = fac * d02
                    for l in lm_lo:lm_hi
                        w = wm[l - lm_base + 1]
                        sm22_vec[l + 1] += w * c22
                        sm2m2_vec[l + 1] += w * c2m2
                        sm02_vec[l + 1] += w * c02
                    end
                end
                for l in max(2, l_lo):l_hi
                    cg1 = (lo1 <= 2l <= hi1) ? (sgn1 * ss[n′] * w1[l - l1_lo + 1]) : 0.0
                    cg2 = (lo2 <= 2l <= hi2) ? (sgn1 * ss[n′] * w2[l - l2_lo + 1]) : 0.0
                    hl = h[l, n, n′]
                    g22[l + 1] += hl * cg2 * sm22_vec[l + 1]
                    g2m2[l + 1] += hl * cg2 * sig[n + n′ + l] * sm2m2_vec[l + 1]
                    g02[l + 1] += -hl * cg1 * sm02_vec[l + 1]
                end
            end
        end
    end

    g₀₀ = OffsetArray(sum(g₀₀_rows), 0:(2N))
    g₀₋₀ = OffsetArray(sum(g₀₋₀_rows), 0:(2N))
    g₂₂ = OffsetArray(sum(g₂₂_rows), 0:(2N))
    g₂₋₂ = OffsetArray(sum(g₂₋₂_rows), 0:(2N))
    g₀₂ = OffsetArray(sum(g₀₂_rows), 0:(2N))

    α₁ = g₀₀ + g₀₋₀
    α₂ = g₂₂ + g₂₋₂
    α₃ = g₂₂ - g₂₋₂
    α₄ = g₀₀ - g₀₋₀
    β₁ = 2real.(g₀₂)
    β₂ = 2imag.(g₀₂)

    return α₁, α₂, α₃, α₄, β₁, β₂
end

@testitem "Can calculate scattering matrix from axisymmetric T-Matrix" begin
    s = Spheroid(1.0, 2.0, complex(1.311))
    λ = 2π
    𝐓 = transition_matrix(s, λ)
    θs = collect(0:180)
    𝐅 = scattering_matrix(𝐓, λ, θs)

    @test size(𝐅) == (181, 6)
end

@testitem "Expansion coefficients can also be calculated by general function" begin
    s = Spheroid(1.0, 2.0, complex(1.311))
    λ = 2π
    𝐓 = transition_matrix(s, λ)
    T = TransitionMatrix{ComplexF64, size(𝐓, 2), typeof(𝐓)}(𝐓)

    α₁, α₂, α₃, α₄, β₁, β₂ = expansion_coefficients(𝐓, λ)
    α₁′, α₂′, α₃′, α₄′, β₁′, β₂′ = expansion_coefficients(T, λ)

    @test all(isapprox.(α₁, α₁′, atol = 1e-14))
    @test all(isapprox.(α₂, α₂′, atol = 1e-14))
    @test all(isapprox.(α₃, α₃′, atol = 1e-14))
    @test all(isapprox.(α₄, α₄′, atol = 1e-14))
    @test all(isapprox.(β₁, β₁′, atol = 1e-14))
    @test all(isapprox.(β₂, β₂′, atol = 1e-14))
end
