@doc raw"""
```
transition_matrix_iitm(s::AbstractNFoldShape{N, T, CT}, λ, nₘₐₓ, Nr, Nϑ, Nφ; rₘᵢₙ) where {T, CT}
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
function transition_matrix_iitm(s::AbstractNFoldShape{N, T, CT}, λ, nₘₐₓ, Nr, Nϑ,
        Nφ; rₘᵢₙ = _iitm_default_rmin(s), backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution()) where {N, T, CT}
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

    if _iitm_fft_capable(CT)
        xφ = range(0, 2 * T(π) / N, length = Nφ + 1)[1:(end - 1)]
        wφ = 2 * T(π) / (N * Nφ)
    else
        xφ, wφ = gausslegendre(T, Nφ)
        @. xφ = (xφ + 1) * π / N
        @. wφ = π / N * wφ
    end

    fourier_workspace = _iitm_fft_capable(CT) ?
                        _azimuthal_fourier_workspace(CT, Nφ, Nϑ, nₘₐₓ;
                            prec = CT === Acb ? Arblib.precision(s.m) : 0) : nothing
    fourier_modes = _iitm_fft_capable(CT) ? _azimuthal_fourier_mode_bins(nₘₐₓ, N) : nothing

    it = collect(OrderDegreeIterator(nₘₐₓ))
    its = [collect(enumerate([x for x in it if (x[2] % N + N) % N == i]))
           for i in 0:(N - 1)]
    𝐓s = [zeros(CT, 2 * length(its[i]), 2 * length(its[i])) for i in 1:N]

    # Initialize T-Matrix with Mie / coated-sphere seed coefficients
    a, b = _iitm_seed_coeffs(s, k, rₘᵢₙ, nₘₐₓ)
    for (it, 𝐓) in zip(its, 𝐓s)
        for (j, (n, _)) in it
            𝐓[2j - 1, 2j - 1] = -b[n]
            𝐓[2j, 2j] = -a[n]
        end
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

    𝐔s = [zeros(CT, 3 * length(it), 3 * length(it)) for it in its]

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
    degrees_list = [[n for (_, (n, _)) in it] for it in its]
    my_blks = dist_cyclic_indices(1:length(𝐓s), dist)
    my_blk_set = dist_size(dist) > 1 ? Set(my_blks) : nothing
    ka_states = if backend isa KABackend
        sym = has_symmetric_plane(s)
        [my_blk_set === nothing || (idx in my_blk_set) ? begin
             𝐓_b, blk, degs_b = 𝐓s[idx], its[idx], degrees_list[idx]
             L_b = length(blk)
             P_b = Matrix{T}(undef, Nϑ, L_b)
             T_b = Matrix{T}(undef, Nϑ, L_b)
             D_b = Matrix{T}(undef, Nϑ, L_b)
             ords_b = Vector{Int}(undef, L_b)
             @inbounds for (j, (n, m)) in blk
                 An = A[n]
                 Ana = An * a½[n]
                 ords_b[j] = m
                 for i in 1:Nϑ
                     P_b[i, j] = An * πₘₙ[i, n, m]
                     T_b[i, j] = An * τ[i, n, m]
                     D_b[i, j] = Ana * d[i, n, m]
                 end
             end
             _ka_iitm_prepare_state(backend, 𝐓_b, P_b, T_b, D_b, degs_b, ords_b, sym, nₘₐₓ)
         end : nothing for idx in eachindex(𝐓s)]
    else
        nothing
    end

    sym_plane = has_symmetric_plane(s)
    packed_blks = [_iitm_pack_angular_block(πₘₙ, τ, d, it, Nϑ, T) for it in its]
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

        if ka_states !== nothing
            coeff_ε, coeff_εinv = fourier_coeffs
            cε_mat = parent(coeff_ε)
            cεi_mat = parent(coeff_εinv)
            scale_fac = (kr)^2 * N / (2 * T(π))
            w_sub = view(w, 1:Nϑ)
            for idx in my_blks
                st = ka_states[idx]
                _ka_iitm_assemble_U!(st, cε_mat, cεi_mat, w_sub, scale_fac, 2nₘₐₓ + 1)
                _ka_iitm_riccati_step!(st, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, wri, k)
            end
            copyto!(s_prev, s_curr)
            continue
        end

        # Calculate for each owned rem block
        scale_fac = (kr)^2 * T(N) / (2 * T(π))
        if !isnothing(fourier_coeffs)
            coeff_ε, coeff_εinv = fourier_coeffs
            _iitm_transpose_weighted_fourier!(wcε_buf, wcεinv_buf, coeff_ε, coeff_εinv, w, Nϑ, nₘₐₓ)
            for idx in my_blks
                𝐓, 𝐔, degs = 𝐓s[idx], 𝐔s[idx], degrees_list[idx]
                π_blk, τ_blk, d_blk, n_vec, m_vec = packed_blks[idx]
                _iitm_assemble_U_fourier!(𝐔, π_blk, τ_blk, d_blk, n_vec, m_vec,
                    wcε_buf, wcεinv_buf, A, a½, scale_fac, sym_plane, Nϑ, nₘₐₓ)
                𝐓 .= _iitm_riccati_step(CT, 𝐓, 𝐔, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, degs, wri, k)
            end
        else
            for idx in my_blks
                𝐓, 𝐔, it, degs = 𝐓s[idx], 𝐔s[idx], its[idx], degrees_list[idx]
                Threads.@threads for (q, (n′, m′)) in it
                    for (p, (n, m)) in it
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
                                U += w[i] * wφ[j] * cis((m′ - m) * φ) * (ε[j, i] - 1) * ΔU
                            end
                        end

                        U *= scale_fac * sig * A[n] * A[n′]
                        𝐔[(3p - 2):(3p), (3q - 2):(3q)] .= U
                    end
                end

                𝐓 .= _iitm_riccati_step(CT, 𝐓, 𝐔, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, degs, wri, k)
            end
        end

        copyto!(s_prev, s_curr)
    end

    if ka_states !== nothing
        for idx in my_blks
            𝐓s[idx] = _ka_iitm_download_T(ka_states[idx], CT)
        end
    end

    if my_blk_set !== nothing
        dist_allreduce_blocks!(𝐓s, my_blk_set, collect(eachindex(𝐓s)), dist)
    end

    for (𝐓, degs) in zip(𝐓s, degrees_list)
        _iitm_rescale_block!(𝐓, s_prev, degs)
    end

    return _iitm_gather_general(𝐓s, its, nₘₐₓ, CT)
end

@testitem "Generic FFT: Complex{Double64} Prism matches ComplexF64 reference" begin
    using TransitionMatrices: Prism, calc_T_iitm, calc_Csca, calc_Cext
    using DoubleFloats: Double64
    using GenericFFT   # weak dep: load it so the Complex{Double64} azimuthal FFT path is exercised

    # Reference: ComplexF64 (FFTW path)
    m_f64 = complex(1.5)
    p_f64 = Prism(4, 1.0, 1.5, m_f64)
    nₘₐₓ = 4
    Nr = 20
    Nϑ = 20
    Nφ = 16
    𝐓_ref = calc_T_iitm(p_f64, 2π, nₘₐₓ, Nr, Nϑ, Nφ)
    Csca_ref = calc_Csca(𝐓_ref)
    Cext_ref = calc_Cext(𝐓_ref)

    # GenericFFT path: Complex{Double64}
    m_d64 = complex(Double64(3) / 2)
    p_d64 = Prism(4, Double64(1), Double64(3) / 2, m_d64)
    𝐓_d64 = calc_T_iitm(p_d64, 2 * Double64(π), nₘₐₓ, Nr, Nϑ, Nφ)
    Csca_d64 = Float64(calc_Csca(𝐓_d64))
    Cext_d64 = Float64(calc_Cext(𝐓_d64))

    @test abs(Csca_d64 - Csca_ref) < 1e-10 * abs(Csca_ref)
    @test abs(Cext_d64 - Cext_ref) < 1e-10 * abs(Cext_ref)
end

@testitem "Generic FFT: Acb Prism matches ComplexF64 reference" begin
    using TransitionMatrices: Prism, calc_T_iitm, calc_Csca, calc_Cext, Acb, Arb

    # Reference: ComplexF64 (FFTW path)
    m_f64 = complex(1.5)
    p_f64 = Prism(4, 1.0, 1.5, m_f64)
    nₘₐₓ = 4
    Nr = 20
    Nϑ = 20
    Nφ = 16
    𝐓_ref = calc_T_iitm(p_f64, 2π, nₘₐₓ, Nr, Nϑ, Nφ)
    Csca_ref = calc_Csca(𝐓_ref)
    Cext_ref = calc_Cext(𝐓_ref)

    # Acb path: Arblib.dft!
    prec = 128
    m_acb = Acb(3, 0; prec = prec) / 2
    p_acb = Prism(4, Arb(1; prec = prec), Arb(3; prec = prec) / 2, m_acb)
    𝐓_acb = calc_T_iitm(p_acb, 2 * Arb(π; prec = prec), nₘₐₓ, Nr, Nϑ, Nφ)
    # calc_Csca/calc_Cext return Arb for Acb T-matrices
    Csca_acb = Float64(calc_Csca(𝐓_acb))
    Cext_acb = Float64(calc_Cext(𝐓_acb))

    @test abs(Csca_acb - Csca_ref) < 1e-8 * abs(Csca_ref)
    @test abs(Cext_acb - Cext_ref) < 1e-8 * abs(Cext_ref)
end

@testitem "Spheroids can be solved by the nfold-shape solver" begin
    struct FourFoldSpheroid{T, CT} <: AbstractNFoldShape{4, T, CT}
        s::Spheroid{T, CT}
        m::CT
    end

    TransitionMatrices.rmin(s::FourFoldSpheroid) = rmin(s.s)
    TransitionMatrices.rmax(s::FourFoldSpheroid) = rmax(s.s)
    TransitionMatrices.refractive_index(s::FourFoldSpheroid, x) = refractive_index(s.s, x)

    s = Spheroid(1.0, 2.0, complex(1.5))
    ss = FourFoldSpheroid(s, s.m)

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
