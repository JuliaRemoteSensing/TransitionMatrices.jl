@doc raw"""
```
transition_matrix_iitm(s::AbstractAxisymmetricShape{T, CT}, λ, nₘₐₓ, Nr, Nϑ; rₘᵢₙ) where {T, CT}
```

Use IITM to calculate the T-Matrix for a given scatterer and wavelength.

Parameters:

- `s`: the axisymmetric scatterer.
- `λ`: the wavelength.
- `nₘₐₓ`: the maximum order of the T-Matrix.
- `Nr`: the number of radial quadrature points to be used.
- `Nϑ`: the number of zenithal quadrature points to be used.

Keyword arguments:

- `rₘᵢₙ`: the starting point of the radial quadrature. Default to `rmin(s)`, which is the radius of the maximum inscribed sphere.

Returns:

- `𝐓`: an `AxisymmetricTransitionMatrix` struct representing the T-Matrix.
"""
function transition_matrix_iitm(s::AbstractAxisymmetricShape{T, CT}, λ, nₘₐₓ, Nr, Nϑ
        ; rₘᵢₙ = _iitm_default_rmin(s), backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution()) where {T, CT}
    _check_dist_eltype(CT, dist)
    if backend isa KABackend && !(T === Float64 || T === Float32)
        throw(ArgumentError("KABackend IITM requires Float32 or Float64 geometry precision, got $T"))
    end
    k = 2 * T(π) / λ
    rₘₐₓ = rmax(s)

    # Radial quadrature nodes and weights
    xr, wr = gausslegendre(T, Nr)
    @. xr = (rₘₐₓ - rₘᵢₙ) * (xr + 1) / 2 + rₘᵢₙ
    @. wr = (rₘₐₓ - rₘᵢₙ) / 2 * wr

    # Zenithal quadrature nodes and weights
    x, w = gausslegendre(T, Nϑ)
    ϑ = acos.(x)
    Nϑ = has_symmetric_plane(s) ? Nϑ ÷ 2 : Nϑ

    # Initialize T-Matrix with Mie / coated-sphere seed coefficients
    a, b = _iitm_seed_coeffs(s, k, rₘᵢₙ, nₘₐₓ)
    Ts = Matrix{CT}[]
    for m in 0:nₘₐₓ
        nn = nₘₐₓ + 1 - max(m, 1)
        offset = max(m, 1) - 1
        𝐓ₘ = zeros(CT, 2nn, 2nn)

        # Note that during calculation, we are using a different structure for 𝐓 and 𝐐
        for n in 1:nn
            𝐓ₘ[2n - 1, 2n - 1] = -b[n + offset]
            𝐓ₘ[2n, 2n] = -a[n + offset]
        end
        push!(Ts, 𝐓ₘ)
    end

    # Precalculate d, πₘₙ and τ
    d = OffsetArray(zeros(T, Nϑ, nₘₐₓ + 1, nₘₐₓ + 1), 1:Nϑ, 0:nₘₐₓ, 0:nₘₐₓ)
    πₘₙ = similar(d)
    τ = similar(d)

    Threads.@threads for (i, m) in collect(Iterators.product(1:Nϑ, 0:nₘₐₓ))
        wigner_d_recursion!(view(d, i, m:nₘₐₓ, m), 0, m, nₘₐₓ, ϑ[i];
            deriv = view(τ, i, m:nₘₐₓ, m))

        for n in max(m, 1):nₘₐₓ
            πₘₙ[i, n, m] = pi_func(T, m, n, ϑ[i]; d = d[i, n, m])
        end
    end

    # Precalculate scaled angular basis matrices per azimuthal mode m
    a½ = [√(T(n * (n + 1))) for n in 1:nₘₐₓ]
    A = [√(T(2n + 1) / (2n * (n + 1))) for n in 1:nₘₐₓ]
    sym = has_symmetric_plane(s)
    P_mats = [Matrix{T}(undef, Nϑ, nₘₐₓ - max(1, m) + 1) for m in 0:nₘₐₓ]
    T_mats = [Matrix{T}(undef, Nϑ, nₘₐₓ - max(1, m) + 1) for m in 0:nₘₐₓ]
    D_mats = [Matrix{T}(undef, Nϑ, nₘₐₓ - max(1, m) + 1) for m in 0:nₘₐₓ]
    for m in 0:nₘₐₓ
        nₘᵢₙ = max(1, m)
        nn = nₘₐₓ - nₘᵢₙ + 1
        Pm, Tm, Dm = P_mats[m + 1], T_mats[m + 1], D_mats[m + 1]
        @inbounds for j in 1:nn
            n = nₘᵢₙ + j - 1
            An = A[n]
            Ana = An * a½[n]
            for i in 1:Nϑ
                Pm[i, j] = An * πₘₙ[i, n, m]
                Tm[i, j] = An * τ[i, n, m]
                Dm[i, j] = Ana * d[i, n, m]
            end
        end
    end

    nₑₓₜᵣₐ = estimate_riccatibesselj_extra_terms(nₘₐₓ, k * rₘₐₓ)
    ψ = zeros(T, nₘₐₓ)
    z = zeros(T, nₘₐₓ + nₑₓₜᵣₐ)
    ψ′ = similar(ψ)
    χ = similar(ψ)
    χ′ = similar(ψ)

    ST = _iitm_scale_type(T)
    s_prev = ones(ST, nₘₐₓ)
    s_curr = similar(s_prev)
    s_ratio = similar(s_prev)
    degrees_list = [collect(max(1, m):nₘₐₓ) for m in 0:nₘₐₓ]
    my_ms = dist_cyclic_indices(0:nₘₐₓ, dist)
    my_m_set = dist_size(dist) > 1 ? Set(my_ms) : nothing
    ka_states = if backend isa KABackend
        [my_m_set === nothing || (m in my_m_set) ?
         _ka_iitm_prepare_state(backend, Ts[m + 1], P_mats[m + 1], T_mats[m + 1],
             D_mats[m + 1], degrees_list[m + 1], fill(m, length(degrees_list[m + 1])),
             sym, nₘₐₓ) : nothing for m in 0:nₘₐₓ]
    else
        nothing
    end

    # Radial recursion
    for (r, wri) in zip(xr, wr)
        @debug "Calculating layer r = $r"

        # Calculate Riccati-Bessel functions and derivatives
        kr = k * r
        nₑₓₜᵣₐ = estimate_riccatibesselj_extra_terms(nₘₐₓ, kr)
        riccatibesselj!(ψ, ψ′, z, nₘₐₓ, nₑₓₜᵣₐ, kr)
        riccatibessely!(χ, χ′, nₘₐₓ, kr)

        # Since we use Riccati-Bessel instead of spherical Bessel functions,
        # we need to divide the values by an extra `kr`
        𝐉ᵈ = [@SMatrix [ψ[n]/kr 0
                        0 ψ′[n]/kr
                        0 a½[n] * ψ[n]/(kr)^2] for n in 1:nₘₐₓ]
        𝐘ᵈ = [@SMatrix [χ[n]/kr 0
                        0 χ′[n]/kr
                        0 a½[n] * χ[n]/(kr)^2] for n in 1:nₘₐₓ]
        𝐇ᵈ = @. 𝐉ᵈ + 1im * 𝐘ᵈ
        𝐆ᵈ = _iitm_G_blocks(𝐉ᵈ, 𝐇ᵈ, k)

        for n in 1:nₘₐₓ
            sn = _iitm_order_scale(T, 𝐉ᵈ[n], 𝐇ᵈ[n])
            s_curr[n] = sn
            s_ratio[n] = s_prev[n] / sn
        end

        kr2 = kr^2
        if ka_states !== nothing
            cε_row = Matrix{CT}(undef, 1, Nϑ)
            cεi_row = Matrix{CT}(undef, 1, Nϑ)
            @inbounds for i in 1:Nϑ
                εi = refractive_index(s, (r * sin(ϑ[i]), zero(T), r * x[i]))^2
                cε_row[1, i] = εi - one(CT)
                cεi_row[1, i] = (εi - one(CT)) / εi
            end
            w_sub = view(w, 1:Nϑ)
            for m in my_ms
                st = ka_states[m + 1]
                _ka_iitm_assemble_U!(st, cε_row, cεi_row, w_sub, kr2, 1)
                _ka_iitm_riccati_step!(st, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, wri, k)
            end
            copyto!(s_prev, s_curr)
            continue
        end

        # Calculate shell dielectric weights at each polar node
        w_ε = Vector{CT}(undef, Nϑ)
        w_r = Vector{CT}(undef, Nϑ)
        @inbounds for i in 1:Nϑ
            εi = refractive_index(s, (r * sin(ϑ[i]), zero(T), r * x[i]))^2
            c_val = w[i] * kr2 * (εi - one(CT))
            w_ε[i] = c_val
            w_r[i] = c_val / εi
        end

        # Calculate for each m using GEMM U-block assembly
        Threads.@threads for m in my_ms
            nₘᵢₙ = max(1, m)
            nn = nₘₐₓ - nₘᵢₙ + 1
            Pm, Tm, Dm = P_mats[m + 1], T_mats[m + 1], D_mats[m + 1]
            U_diag = transpose(w_ε .* Pm) * Pm .+ transpose(w_ε .* Tm) * Tm
            U_off = transpose(w_ε .* Pm) * Tm .+ transpose(w_ε .* Tm) * Pm
            U_33 = transpose(w_r .* Dm) * Dm

            𝐔 = zeros(CT, 3nn, 3nn)
            @inbounds for j in 1:nn, i in 1:nn
                c = sym ? (iseven(i + j) ? 2 : 0) : 1
                c̃ = sym ? (2 - c) : 1
                r1, r2, r3 = 3i - 2, 3i - 1, 3i
                c1, c2, c3 = 3j - 2, 3j - 1, 3j
                if c != 0
                    ud = c * U_diag[i, j]
                    𝐔[r1, c1] = ud
                    𝐔[r2, c2] = ud
                    𝐔[r3, c3] = c * U_33[i, j]
                end
                if c̃ != 0
                    uo = c̃ * im * U_off[i, j]
                    𝐔[r1, c2] = -uo
                    𝐔[r2, c1] = uo
                end
            end

            Ts[m + 1] = _iitm_riccati_step(CT, Ts[m + 1], 𝐔, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ,
                s_curr, s_ratio, degrees_list[m + 1], wri, k)
        end

        copyto!(s_prev, s_curr)
    end

    if ka_states !== nothing
        for m in my_ms
            Ts[m + 1] = _ka_iitm_download_T(ka_states[m + 1], CT)
        end
    end

    if my_m_set !== nothing
        owned_slots = Set(m + 1 for m in my_m_set)
        dist_allreduce_blocks!(Ts, owned_slots, collect(1:(nₘₐₓ + 1)), dist)
    end

    for m in 0:nₘₐₓ
        _iitm_rescale_axisym!(Ts[m + 1], s_prev, max(1, m))
    end
    _iitm_repack_axisym!(Ts, nₘₐₓ)

    return AxisymmetricTransitionMatrix{CT, nₘₐₓ, typeof(Ts), T}(Ts)
end

@testitem "IITM is correct for spheres" begin
    using TransitionMatrices: transition_matrix_iitm

    r = 5.0
    λ = 2π
    k = 2π / λ
    m = 1.311 + 0.01im
    s = Spheroid(r, r, m)

    nₘₐₓ = 10
    𝐓ₘ = MieTransitionMatrix{ComplexF64, nₘₐₓ}(k * r, m)

    Nr = 50
    Nϑ = 100
    𝐓ᵢ = transition_matrix_iitm(s, λ, nₘₐₓ, Nr, Nϑ; rₘᵢₙ = 4.0)

    Cˢᶜᵃₘ = calc_Csca(𝐓ₘ)
    Cˢᶜᵃᵢ = calc_Csca(𝐓ᵢ)
    Cᵉˣᵗₘ = calc_Cext(𝐓ₘ)
    Cᵉˣᵗᵢ = calc_Cext(𝐓ᵢ)

    @test abs(Cˢᶜᵃₘ - Cˢᶜᵃᵢ) < 1e-2
    @test abs(Cᵉˣᵗₘ - Cᵉˣᵗᵢ) < 1e-2
end

@testitem "IITM is correct for spheroids" begin
    using TransitionMatrices: transition_matrix_iitm

    a = 5.0
    c = 6.0
    λ = 2π
    k = 2π / λ
    m = 1.311 + 0.01im
    s = Spheroid(a, c, m)
    nₘₐₓ = 15
    Ng = 40
    𝐓ₑ = transition_matrix(s, λ, nₘₐₓ, Ng)

    Nr = 500
    𝐓ᵢ = transition_matrix_iitm(s, λ, nₘₐₓ, Nr, 4Ng)

    Cˢᶜᵃₑ = calc_Csca(𝐓ₑ)
    Cˢᶜᵃᵢ = calc_Csca(𝐓ᵢ)
    Cᵉˣᵗₑ = calc_Cext(𝐓ₑ)
    Cᵉˣᵗᵢ = calc_Cext(𝐓ᵢ)

    @test abs(Cˢᶜᵃₑ - Cˢᶜᵃᵢ) < 1e-2
    @test abs(Cᵉˣᵗₑ - Cᵉˣᵗᵢ) < 1e-2
end

@testitem "IITM stays stable in Float64 at small kr and high nmax" begin
    using TransitionMatrices: Spheroid, EBCM, transition_matrix, transition_matrix_iitm,
                              calc_Cext, calc_Csca
    using DoubleFloats: Double64

    # Subwavelength high-index spheroid (kr ∈ [0.25, 0.50]): without diagonal order
    # balancing, `I - T * Q_hh` hits cond > 1e50 and Float64 diverges around nmax = 30.
    λ = 500.0
    s_f64 = Spheroid{Float64, ComplexF64}(20.0, 40.0, 3.1 + 0.05im)
    T_ref = transition_matrix(s_f64, λ, EBCM(16, 160; stable = true))
    Cext_ref = calc_Cext(T_ref, λ)

    T_f64 = transition_matrix_iitm(s_f64, λ, 30, 60, 200)
    Cext_f64 = calc_Cext(T_f64, λ)
    Csca_f64 = calc_Csca(T_f64, λ)

    @test isfinite(Cext_f64) && isfinite(Csca_f64)
    @test abs(Cext_f64 - Cext_ref) / Cext_ref < 0.02

    # Float64 must also match Double64 tightly at the same discretization (nmax = 16).
    s_d64 = Spheroid{Double64, Complex{Double64}}(Double64(20), Double64(40),
        Complex{Double64}(Double64(31) / 10, Double64(5) / 100))
    T_f16 = transition_matrix_iitm(s_f64, λ, 16, 40, 120)
    T_d16 = transition_matrix_iitm(s_d64, Double64(500), 16, 40, 120)
    @test isapprox(calc_Cext(T_f16, λ), Float64(calc_Cext(T_d16, Double64(500))); rtol = 1e-11)
    @test isapprox(calc_Csca(T_f16, λ), Float64(calc_Csca(T_d16, Double64(500))); rtol = 1e-11)
end
