@doc raw"""
```
transition_matrix_iitm(s::AbstractShape{T, CT}, λ, nₘₐₓ, Nr, Nϑ, Nφ; rₘᵢₙ) where {T, CT}
```

Use IITM to calculate the T-Matrix for a given scatterer and wavelength.

Parameters:

- `s`: the scatterer.
- `λ`: the wavelength.
- `nₘₐₓ`: the maximum order of the T-Matrix.
- `Nr`: the number of radial quadrature points to be used.
- `Nϑ`: the number of zenithal quadrature points to be used.
- `Nφ`: the number of azimuthal quadrature points to be used.

Keyword arguments:

- `rₘᵢₙ`: the starting point of the radial quadrature. Default to `rmin(s)`, which is the radius of the maximum inscribed sphere.

Returns:

- `𝐓`: a `TransitionMatrix` struct representing the T-Matrix.
"""
function transition_matrix_iitm(s::AbstractShape{T, CT}, λ, nₘₐₓ, Nr, Nϑ,
        Nφ; rₘᵢₙ = _iitm_default_rmin(s), backend::AbstractComputeBackend = CPUBackend()) where {T, CT}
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

    xφ = range(0, 2 * T(π), length = Nφ + 1)[1:(end - 1)]
    wφ = 2 * T(π) / Nφ
    fourier_workspace = _iitm_fft_capable(CT) ?
                        _azimuthal_fourier_workspace(CT, Nφ, Nϑ, nₘₐₓ;
                            prec = CT === Acb ? Arblib.precision(s.m) : 0) : nothing
    fourier_modes = _iitm_fft_capable(CT) ? _azimuthal_fourier_mode_bins(nₘₐₓ) : nothing

    it = OrderDegreeIterator(nₘₐₓ)
    L = length(it)
    𝐓 = zeros(CT, 2L, 2L)

    # Initialize T-Matrix with Mie / coated-sphere seed coefficients
    a, b = _iitm_seed_coeffs(s, k, rₘᵢₙ, nₘₐₓ)
    for (i, (n, m)) in enumerate(it)
        𝐓[2i - 1, 2i - 1] = -b[n]
        𝐓[2i, 2i] = -a[n]
    end

    # Precalculate d, πₘₙ and τ
    d = OffsetArray(zeros(T, Nϑ, nₘₐₓ + 1, 2nₘₐₓ + 1), 1:Nϑ, 0:nₘₐₓ, (-nₘₐₓ):nₘₐₓ)
    πₘₙ = similar(d)
    τ = similar(d)

    Threads.@threads for (i, m) in collect(Iterators.product(1:Nϑ, (-nₘₐₓ):nₘₐₓ))
        wigner_d_recursion!(
            view(d, i, abs(m):nₘₐₓ, m), 0, m, nₘₐₓ, ϑ[i];
            deriv = view(τ, i, abs(m):nₘₐₓ, m))

        for n in max(abs(m), 1):nₘₐₓ
            πₘₙ[i, n, m] = pi_func(T, m, n, ϑ[i]; d = d[i, n, m])
        end
    end

    # Precalculate coefficients
    a½ = [√(T(n * (n + 1))) for n in 1:nₘₐₓ]
    A = [√(T(2n + 1) / (2n * (n + 1))) for n in 1:nₘₐₓ]

    𝐔 = zeros(CT, 3L, 3L)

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
    degrees = [n for (n, _) in it]
    ka_state = if backend isa KABackend
        P_b = Matrix{T}(undef, Nϑ, L)
        T_b = Matrix{T}(undef, Nϑ, L)
        D_b = Matrix{T}(undef, Nϑ, L)
        ords_b = Vector{Int}(undef, L)
        @inbounds for (j, (n, m)) in enumerate(it)
            An = A[n]
            Ana = An * a½[n]
            ords_b[j] = m
            for i in 1:Nϑ
                P_b[i, j] = An * πₘₙ[i, n, m]
                T_b[i, j] = An * τ[i, n, m]
                D_b[i, j] = Ana * d[i, n, m]
            end
        end
        _ka_iitm_prepare_state(backend, 𝐓, P_b, T_b, D_b, degrees, ords_b,
            has_symmetric_plane(s), nₘₐₓ)
    else
        nothing
    end

    sym_plane = has_symmetric_plane(s)
    π_blk, τ_blk, d_blk, n_vec, m_vec = _iitm_pack_angular_block(πₘₙ, τ, d, collect(enumerate(it)), Nϑ, T)
    wcε_buf = Matrix{CT}(undef, Nϑ, 4 * nₘₐₓ + 1)
    wcεinv_buf = Matrix{CT}(undef, Nϑ, 4 * nₘₐₓ + 1)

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

        # Calculate for each point whether it is within the scatterer
        ε = [refractive_index(s,
                 (r * sin(ϑ[i]) * cos(φ), r * sin(ϑ[i]) * sin(φ),
                     r * x[i]))^2 for φ in xφ, i in 1:Nϑ]
        fourier_coeffs = _iitm_fft_capable(CT) ?
                         _azimuthal_fourier_coefficients(ε, nₘₐₓ, wφ,
            fourier_workspace,
            fourier_modes) : nothing

        if ka_state !== nothing
            coeff_ε, coeff_εinv = fourier_coeffs
            _ka_iitm_assemble_U!(ka_state, parent(coeff_ε), parent(coeff_εinv),
                view(w, 1:Nϑ), (kr)^2 / (2 * T(π)), 2nₘₐₓ + 1)
            _ka_iitm_riccati_step!(ka_state, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, wri, k)
            copyto!(s_prev, s_curr)
            continue
        end

        scale_fac = (kr)^2 / (2 * T(π))
        if !isnothing(fourier_coeffs)
            coeff_ε, coeff_εinv = fourier_coeffs
            _iitm_transpose_weighted_fourier!(wcε_buf, wcεinv_buf, coeff_ε, coeff_εinv, w, Nϑ, nₘₐₓ)
            _iitm_assemble_U_fourier!(𝐔, π_blk, τ_blk, d_blk, n_vec, m_vec,
                wcε_buf, wcεinv_buf, A, a½, scale_fac, sym_plane, Nϑ, nₘₐₓ)
        else
            Threads.@threads for (q, (n′, m′)) in enumerate(it)
                for (p, (n, m)) in enumerate(it)
                    sig = iseven(m + m′) ? 1 : -1

                    if sym_plane
                        c = iseven(n + m + n′ + m′) ? 2 : 0
                        c̃ = 2 - c
                    else
                        c = 1
                        c̃ = 1
                    end

                    U = zero(SMatrix{3, 3, CT})
                    for i in 1:Nϑ
                        pptt = πₘₙ[i, n, m] * πₘₙ[i, n′, m′] + τ[i, n, m] * τ[i, n′, m′]
                        pttp = πₘₙ[i, n, m] * τ[i, n′, m′] + τ[i, n, m] * πₘₙ[i, n′, m′]
                        dd = d[i, n, m] * d[i, n′, m′]
                        for (j, φ) in enumerate(xφ)
                            ΔU = @SMatrix [c*pptt -c̃*im*pttp 0
                                           c̃*im*pttp c*pptt 0
                                           0 0 c * a½[n] * a½[n′] * dd/ε[j, i]]
                            U += w[i] * wφ * cis((m′ - m) * φ) * (ε[j, i] - 1) * ΔU
                        end
                    end

                    U *= scale_fac * sig * A[n] * A[n′]
                    𝐔[(3p - 2):(3p), (3q - 2):(3q)] .= U
                end
            end
        end

        𝐓 = _iitm_riccati_step(CT, 𝐓, 𝐔, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, degrees, wri, k)

        copyto!(s_prev, s_curr)
    end

    if ka_state !== nothing
        𝐓 = _ka_iitm_download_T(ka_state, CT)
    end

    _iitm_rescale_block!(𝐓, s_prev, degrees)

    return _iitm_gather_general((𝐓,), (collect(enumerate(it)),), nₘₐₓ, CT)
end

@testitem "Spheroids can be solved by the arbitrary-shape solver" begin
    struct ArbitrarySpheroid{T, CT} <: AbstractShape{T, CT}
        s::Spheroid{T, CT}
        m::CT
    end

    TransitionMatrices.rmin(s::ArbitrarySpheroid) = rmin(s.s)
    TransitionMatrices.rmax(s::ArbitrarySpheroid) = rmax(s.s)
    TransitionMatrices.refractive_index(s::ArbitrarySpheroid, x) = refractive_index(s.s, x)

    s = Spheroid(1.0, 2.0, complex(1.5))
    ss = ArbitrarySpheroid(s, s.m)

    nₘₐₓ = 5
    Nϑ = 50
    𝐓ₑ = calc_T(s, 2π, nₘₐₓ, Nϑ)

    Nr = 50
    Nφ = 100
    𝐓ᵢ = calc_T_iitm(ss, 2π, nₘₐₓ, Nr, 4Nϑ, Nφ)

    Cˢᶜᵃₑ = calc_Csca(𝐓ₑ)
    Cˢᶜᵃᵢ = calc_Csca(𝐓ᵢ)
    Cᵉˣᵗₑ = calc_Cext(𝐓ₑ)
    Cᵉˣᵗᵢ = calc_Cext(𝐓ᵢ)

    @test abs(Cˢᶜᵃₑ - Cˢᶜᵃᵢ) < 1e-2
    @test abs(Cᵉˣᵗₑ - Cᵉˣᵗᵢ) < 1e-2
end

@testitem "Prisms can be solved by the arbitrary-shape solver" begin
    struct ArbitraryPrism{N, T, CT} <: AbstractShape{T, CT}
        s::Prism{N, T, CT}
        m::CT
    end

    TransitionMatrices.rmin(s::ArbitraryPrism) = rmin(s.s)
    TransitionMatrices.rmax(s::ArbitraryPrism) = rmax(s.s)
    TransitionMatrices.refractive_index(s::ArbitraryPrism, x) = refractive_index(s.s, x)

    s = Prism(5, 4.0, 5.0, complex(1.5))
    ss = ArbitraryPrism(s, s.m)

    nₘₐₓ = 5
    Nϑ = 50
    Nr = 50
    Nφ = 300

    𝐓ₐ = calc_T_iitm(s, 2π, nₘₐₓ, Nr, Nϑ, Nφ)
    𝐓ₙ = calc_T_iitm(ss, 2π, nₘₐₓ, Nr, Nϑ, Nφ)

    Cˢᶜᵃₐ = calc_Csca(𝐓ₐ)
    Cˢᶜᵃₙ = calc_Csca(𝐓ₙ)
    Cᵉˣᵗₐ = calc_Cext(𝐓ₐ)
    Cᵉˣᵗₙ = calc_Cext(𝐓ₙ)

    @test abs(Cˢᶜᵃₐ - Cˢᶜᵃₙ) < 1e-2
    @test abs(Cᵉˣᵗₐ - Cᵉˣᵗₙ) < 1e-2
end

@testitem "IITM coated-sphere seed matches bhcoat and solves CoreShellShape + GaussianRandomSphere" begin
    using TransitionMatrices: Spheroid, GaussianRandomSphere, CoreShellShape,
                              IITM, MieTransitionMatrix, bhcoat, transition_matrix,
                              transition_matrix_iitm, scattering_cross_section,
                              extinction_cross_section, _is_reciprocal

    λ = 2π
    # 1. Concentric coated sphere: CoreShellShape + IITM must match exact bhcoat to machine precision
    m_core = 1.6 + 0.02im
    m_shell = 1.311 + 0.0im
    cs_sph = CoreShellShape(Spheroid(1.0, 1.0, m_shell), 0.4, m_core)
    𝐓_iitm = transition_matrix(cs_sph, λ, IITM(6, 4, 16, 16))
    𝐓_mie = MieTransitionMatrix{ComplexF64, 6}(0.4, 1.0, m_core, m_shell)
    @test isapprox(scattering_cross_section(𝐓_iitm, λ), scattering_cross_section(𝐓_mie, λ);
        rtol = 1e-13)
    @test isapprox(extinction_cross_section(𝐓_iitm, λ), extinction_cross_section(𝐓_mie, λ);
        rtol = 1e-13)

    # 2. Coated sphere marched from core (rₘᵢₙ = 0.4, bhmie seed) through shell matches exact bhcoat
    𝐓_marched = transition_matrix_iitm(cs_sph, λ, 6, 32, 16, 16; rₘᵢₙ = 0.4)
    @test isapprox(scattering_cross_section(𝐓_marched, λ), scattering_cross_section(𝐓_mie, λ);
        rtol = 2e-4)
    @test isapprox(extinction_cross_section(𝐓_marched, λ), extinction_cross_section(𝐓_mie, λ);
        rtol = 2e-4)

    # 3. GaussianRandomSphere with absorbing spherical core
    triplets = [
        (2, -2, 0.7835), (2, -1, -0.1205), (2, 0, 0.4050),
        (2, 1, -1.0760), (2, 2, 0.2311), (3, -1, 0.2500), (3, 2, -0.1800),
    ]
    grs = GaussianRandomSphere(1.0, 0.06, triplets, m_shell)
    cs_grs = CoreShellShape(grs, 0.35, m_core)
    𝐓_grs = transition_matrix(cs_grs, λ, IITM(4, 10, 20, 24))
    Csca = scattering_cross_section(𝐓_grs, λ)
    Cext = extinction_cross_section(𝐓_grs, λ)
    @test isfinite(Csca) && isfinite(Cext) && Cext > Csca > 0
    @test _is_reciprocal(𝐓_grs; tol = 5e-2)
end

@testitem "IITM KernelAbstractions backend (axisymmetric, nfold, arbitrary; Float64 & Float32)" begin
    using KernelAbstractions
    using DoubleFloats: Double64
    using TransitionMatrices: Spheroid, Prism, GaussianRandomSphere, IITM,
                              gpu_backend, transition_matrix

    λ = 2π
    bk64 = gpu_backend(KernelAbstractions.CPU())
    bk32 = gpu_backend(KernelAbstractions.CPU(); precision = Float32)

    # 1. Axisymmetric Spheroid
    sph = Spheroid(1.0, 1.8, 1.5 + 0.02im)
    slv_ax = IITM(6, 16, 28)
    T_ax_cpu = transition_matrix(sph, λ, slv_ax)
    T_ax_64 = transition_matrix(sph, λ, slv_ax; backend = bk64)
    T_ax_32 = transition_matrix(sph, λ, slv_ax; backend = bk32)
    @test maximum(maximum(abs, a .- b) for (a, b) in zip(T_ax_64.𝐓, T_ax_cpu.𝐓)) < 1e-13
    @test maximum(maximum(abs, a .- b) for (a, b) in zip(T_ax_32.𝐓, T_ax_cpu.𝐓)) /
          maximum(maximum(abs, b) for b in T_ax_cpu.𝐓) < 1e-5

    # 2. NFold Prism
    pr = Prism(6, 1.0, 2.0, 1.5 + 0.02im)
    slv_nf = IITM(5, 10, 20, 20)
    T_nf_cpu = transition_matrix(pr, λ, slv_nf)
    T_nf_64 = transition_matrix(pr, λ, slv_nf; backend = bk64)
    T_nf_32 = transition_matrix(pr, λ, slv_nf; backend = bk32)
    @test maximum(abs, T_nf_64.container .- T_nf_cpu.container) /
          maximum(abs, T_nf_cpu.container) < 1e-13
    @test maximum(abs, T_nf_32.container .- T_nf_cpu.container) /
          maximum(abs, T_nf_cpu.container) < 1e-5

    # 3. Arbitrary GaussianRandomSphere
    triplets = [(2, -2, 0.7835), (2, 0, 0.4050), (2, 1, -1.0760), (3, -1, 0.2500)]
    grs = GaussianRandomSphere(1.0, 0.06, triplets, 1.311 + 0.01im)
    slv_arb = IITM(5, 10, 20, 20)
    T_arb_cpu = transition_matrix(grs, λ, slv_arb)
    T_arb_64 = transition_matrix(grs, λ, slv_arb; backend = bk64)
    T_arb_32 = transition_matrix(grs, λ, slv_arb; backend = bk32)
    @test maximum(abs, T_arb_64.container .- T_arb_cpu.container) /
          maximum(abs, T_arb_cpu.container) < 1e-13
    @test maximum(abs, T_arb_32.container .- T_arb_cpu.container) /
          maximum(abs, T_arb_cpu.container) < 1e-5

    # 4. Extended precision shapes rejected cleanly on KABackend across all 3 IITM solvers
    sph_d64 = Spheroid(Double64(1.0), Double64(1.5), complex(Double64(1.5)))
    @test_throws ArgumentError transition_matrix(sph_d64, Double64(λ), IITM(4, 8, 16);
        backend = bk64)
    pr_d64 = Prism(6, Double64(1.0), Double64(1.5), complex(Double64(1.5)))
    @test_throws ArgumentError transition_matrix(pr_d64, Double64(λ), IITM(4, 8, 16, 16);
        backend = bk64)
    grs_d64 = GaussianRandomSphere(Double64(1.0), Double64(0.05),
        [(2, 0, Double64(0.4))], complex(Double64(1.311)))
    @test_throws ArgumentError transition_matrix(grs_d64, Double64(λ), IITM(4, 8, 16, 16);
        backend = bk64)
end
