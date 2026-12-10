# Solve 𝐌 \ 𝐗 (= inv(𝐌) * 𝐗) through a factorization instead of forming the
# explicit inverse and an extra matrix product — cheaper and numerically
# cleaner on the IITM radial recursion's hot path. Arblib (Arb/Acb) matrices
# have no generic `\`/`lu`, so they fall back to their dedicated `inv`.
_iitm_ldiv(𝐌::AbstractMatrix{<:Union{Arb, Acb}}, 𝐗) = inv(𝐌) * 𝐗
_iitm_ldiv(𝐌, 𝐗) = 𝐌 \ 𝐗

# ── Diagonal order balancing for the IITM radial recursion ────────────────────
# For subwavelength scatterers (kr ≪ n), j_n(kr) decays factorially while y_n(kr)
# grows factorially, making the unscaled matrix `I - T * Q_hh` severely
# ill-conditioned across multipole orders n. Balancing each order n by
#   s_n = (‖J_n‖_F / ‖H_n‖_F)^(1/2)
# keeps J̃ = J S⁻¹, H̃ = H S, and T̃ = S⁻¹ T S⁻¹ O(1) across all orders while
# leaving G_n = (ik/2)(H_n J_nᵀ + J_n H_nᵀ) and Q invariant.
# Scales are stripped of ForwardDiff.Dual partials and Arb ball radii because the
# similarity transform is an exact algebraic identity for any positive diagonal S.
_iitm_scale_scalar(x) = x
_iitm_scale_scalar(x::ForwardDiff.Dual) = _iitm_scale_scalar(ForwardDiff.value(x))
_iitm_scale_scalar(x::Arb) = Arblib.midpoint(Arb, x)
_iitm_scale_scalar(x::Complex) = complex(_iitm_scale_scalar(real(x)), _iitm_scale_scalar(imag(x)))
_iitm_scale_scalar(x::Acb) = Acb(Arblib.midpoint(Arb, real(x)), Arblib.midpoint(Arb, imag(x)))

_iitm_scale_type(::Type{T}) where {T} = typeof(_iitm_scale_scalar(one(T)))
_iitm_exact_scale(s) = s
_iitm_exact_scale(s::Arb) = Arblib.midpoint(Arb, s)

_iitm_scale_min(::Type{Float64}) = 1e-290
_iitm_scale_min(::Type{Float32}) = Float32(1e-34)
_iitm_scale_min(::Type{T}) where {T} = zero(T)

function _iitm_safe_frob_norm(::Type{ST}, A) where {ST}
    # Compute Frobenius norm without squaring unscaled entries (avoids overflow/underflow
    # when entries exceed sqrt(floatmax) ≈ 1.3e154 or fall below sqrt(floatmin) ≈ 1.5e-154).
    m = zero(ST)
    @inbounds for v in A
        av = abs(_iitm_scale_scalar(v))
        if av > m
            m = av
        end
    end
    (iszero(m) || !isfinite(m)) && return m
    s2 = zero(ST)
    @inbounds for v in A
        s2 += abs2(_iitm_scale_scalar(v) / m)
    end
    return _iitm_exact_scale(m * sqrt(s2))
end

function _iitm_order_scale(::Type{T}, Jd, Hd) where {T}
    ST = _iitm_scale_type(T)
    jn = _iitm_safe_frob_norm(ST, Jd)
    hn = _iitm_safe_frob_norm(ST, Hd)
    (isfinite(jn) && isfinite(hn) && jn > zero(ST) && hn > zero(ST)) || return one(ST)
    # Use sqrt(jn) / sqrt(hn) instead of sqrt(jn / hn) so extreme ratios like 1e-160 / 1e162
    # do not underflow to zero before taking the square root.
    s = _iitm_exact_scale(sqrt(jn) / sqrt(hn))
    smin = _iitm_scale_min(ST)
    if isfinite(s) && s > smin
        return s
    end
    return iszero(smin) ? one(ST) : smin
end

function _iitm_rescale_axisym!(𝐓, ratio, nₘᵢₙ)
    nn = size(𝐓, 1) ÷ 2
    @inbounds for j in 1:nn
        rj = ratio[nₘᵢₙ + j - 1]
        c1, c2 = 2j - 1, 2j
        for i in 1:nn
            ri = ratio[nₘᵢₙ + i - 1]
            r1, r2 = 2i - 1, 2i
            𝐓[r1, c1] = (𝐓[r1, c1] * ri) * rj
            𝐓[r2, c1] = (𝐓[r2, c1] * ri) * rj
            𝐓[r1, c2] = (𝐓[r1, c2] * ri) * rj
            𝐓[r2, c2] = (𝐓[r2, c2] * ri) * rj
        end
    end
    return 𝐓
end

function _iitm_rescale_block!(𝐓, ratio, degrees)
    L = length(degrees)
    @inbounds for j in 1:L
        rj = ratio[degrees[j]]
        c1, c2 = 2j - 1, 2j
        for i in 1:L
            ri = ratio[degrees[i]]
            r1, r2 = 2i - 1, 2i
            𝐓[r1, c1] = (𝐓[r1, c1] * ri) * rj
            𝐓[r2, c1] = (𝐓[r2, c1] * ri) * rj
            𝐓[r1, c2] = (𝐓[r1, c2] * ri) * rj
            𝐓[r2, c2] = (𝐓[r2, c2] * ri) * rj
        end
    end
    return 𝐓
end

# ── Shared O(L²) block-diagonal IITM Riccati / Möbius kernels ────────────────
#
# Each mode's radial matrix 𝐉ᵈ[n] and 𝐇ᵈ[n] is a sparse 3×2 block
#   [b₁  0;  0  b₂;  0  b₃],
# and 𝐆ᵈ[n] = (ik/2)(𝐇ᵈ[n]·𝐉ᵈ[n]ᵀ + 𝐉ᵈ[n]·𝐇ᵈ[n]ᵀ) is a sparse 3×3 block with
# zero (1,2),(1,3),(2,1),(3,1) entries. Exploiting this block-diagonal structure
# reduces `𝐈 - wri·𝐔·𝐆`, `𝐉ᵀ·𝐐·𝐉/𝐇`, and the Möbius generator from dense O(L³)
# matrix multiplications to O(L²) with zero dense 𝐉/𝐇/𝐆 allocations.

function _iitm_G_blocks(𝐉ᵈ, 𝐇ᵈ, k)
    ik2 = im * k / 2
    return [(𝐇ᵈ[n] * transpose(𝐉ᵈ[n]) .+ 𝐉ᵈ[n] * transpose(𝐇ᵈ[n])) .* ik2
            for n in eachindex(𝐉ᵈ)]
end

function _iitm_build_R(::Type{CT}, 𝐔, 𝐆ᵈ, degs, wri) where {CT}
    L = length(degs)
    m = 3L
    𝐑 = Matrix{CT}(undef, m, m)
    @inbounds for j in 1:L
        g = 𝐆ᵈ[degs[j]]
        g11 = g[1, 1]
        g22 = g[2, 2]
        g23 = g[2, 3]
        g32 = g[3, 2]
        g33 = g[3, 3]
        c1, c2, c3 = 3j - 2, 3j - 1, 3j
        for r in 1:m
            u1, u2, u3 = 𝐔[r, c1], 𝐔[r, c2], 𝐔[r, c3]
            𝐑[r, c1] = -wri * (u1 * g11)
            𝐑[r, c2] = -wri * (u2 * g22 + u3 * g32)
            𝐑[r, c3] = -wri * (u2 * g23 + u3 * g33)
        end
    end
    @inbounds for r in 1:m
        𝐑[r, r] += one(CT)
    end
    return 𝐑
end

function _iitm_project_Q(::Type{CT}, 𝐐, 𝐉ᵈ, 𝐇ᵈ, s_vec, degs, k) where {CT}
    L = length(degs)
    n2 = 2L
    𝐐ⱼⱼ = Matrix{CT}(undef, n2, n2)
    𝐐ⱼₕ = Matrix{CT}(undef, n2, n2)
    𝐐ₕⱼ = Matrix{CT}(undef, n2, n2)
    𝐐ₕₕ = Matrix{CT}(undef, n2, n2)
    ik = im * k
    @inbounds for j in 1:L
        nj = degs[j]
        sj = s_vec[nj]
        Jj, Hj = 𝐉ᵈ[nj], 𝐇ᵈ[nj]
        jj1, jj2, jj3 = Jj[1, 1] / sj, Jj[2, 2] / sj, Jj[3, 2] / sj
        hj1, hj2, hj3 = Hj[1, 1] * sj, Hj[2, 2] * sj, Hj[3, 2] * sj
        c1, c2, c3 = 3j - 2, 3j - 1, 3j
        cj1, cj2 = 2j - 1, 2j
        for i in 1:L
            ni = degs[i]
            si = s_vec[ni]
            Ji, Hi = 𝐉ᵈ[ni], 𝐇ᵈ[ni]
            ji1, ji2, ji3 = Ji[1, 1] / si, Ji[2, 2] / si, Ji[3, 2] / si
            hi1, hi2, hi3 = Hi[1, 1] * si, Hi[2, 2] * si, Hi[3, 2] * si
            r1, r2, r3 = 3i - 2, 3i - 1, 3i
            ri1, ri2 = 2i - 1, 2i

            q11, q12, q13 = 𝐐[r1, c1], 𝐐[r1, c2], 𝐐[r1, c3]
            q21, q22, q23 = 𝐐[r2, c1], 𝐐[r2, c2], 𝐐[r2, c3]
            q31, q32, q33 = 𝐐[r3, c1], 𝐐[r3, c2], 𝐐[r3, c3]

            qj1_1, qj2_1 = q11 * jj1, q12 * jj2 + q13 * jj3
            qj1_2, qj2_2 = q21 * jj1, q22 * jj2 + q23 * jj3
            qj1_3, qj2_3 = q31 * jj1, q32 * jj2 + q33 * jj3

            qh1_1, qh2_1 = q11 * hj1, q12 * hj2 + q13 * hj3
            qh1_2, qh2_2 = q21 * hj1, q22 * hj2 + q23 * hj3
            qh1_3, qh2_3 = q31 * hj1, q32 * hj2 + q33 * hj3

            𝐐ⱼⱼ[ri1, cj1] = ik * (ji1 * qj1_1)
            𝐐ⱼⱼ[ri1, cj2] = ik * (ji1 * qj2_1)
            𝐐ⱼⱼ[ri2, cj1] = ik * (ji2 * qj1_2 + ji3 * qj1_3)
            𝐐ⱼⱼ[ri2, cj2] = ik * (ji2 * qj2_2 + ji3 * qj2_3)

            𝐐ⱼₕ[ri1, cj1] = ik * (ji1 * qh1_1)
            𝐐ⱼₕ[ri1, cj2] = ik * (ji1 * qh2_1)
            𝐐ⱼₕ[ri2, cj1] = ik * (ji2 * qh1_2 + ji3 * qh1_3)
            𝐐ⱼₕ[ri2, cj2] = ik * (ji2 * qh2_2 + ji3 * qh2_3)

            𝐐ₕⱼ[ri1, cj1] = ik * (hi1 * qj1_1)
            𝐐ₕⱼ[ri1, cj2] = ik * (hi1 * qj2_1)
            𝐐ₕⱼ[ri2, cj1] = ik * (hi2 * qj1_2 + hi3 * qj1_3)
            𝐐ₕⱼ[ri2, cj2] = ik * (hi2 * qj2_2 + hi3 * qj2_3)

            𝐐ₕₕ[ri1, cj1] = ik * (hi1 * qh1_1)
            𝐐ₕₕ[ri1, cj2] = ik * (hi1 * qh2_1)
            𝐐ₕₕ[ri2, cj1] = ik * (hi2 * qh1_2 + hi3 * qh1_3)
            𝐐ₕₕ[ri2, cj2] = ik * (hi2 * qh2_2 + hi3 * qh2_3)
        end
    end
    return 𝐐ⱼⱼ, 𝐐ⱼₕ, 𝐐ₕⱼ, 𝐐ₕₕ
end

function _iitm_mobius_Mblock(::Type{CT}, k, 𝐔, 𝐉ᵈ, 𝐇ᵈ, s_vec, degs, jac) where {CT}
    L = length(degs)
    n2 = 2L
    𝐐ⱼⱼ, 𝐐ⱼₕ, 𝐐ₕⱼ, 𝐐ₕₕ = _iitm_project_Q(CT, 𝐔, 𝐉ᵈ, 𝐇ᵈ, s_vec, degs, jac * k)
    M = Matrix{CT}(undef, 2n2, 2n2)
    @inbounds begin
        M[1:n2, 1:n2] .= .-𝐐ₕⱼ
        M[1:n2, (n2 + 1):(2n2)] .= .-𝐐ₕₕ
        M[(n2 + 1):(2n2), 1:n2] .= 𝐐ⱼⱼ
        M[(n2 + 1):(2n2), (n2 + 1):(2n2)] .= 𝐐ⱼₕ
    end
    return M
end

# Invariant-imbedding Riccati update via single-LU algebraic feedback elimination:
#   For α = i k, solves
#     (𝐈 - w·𝐔·𝐆 - α·w·𝐔·𝐇·𝐓·𝐇ᵀ) 𝐘 = w·𝐔·(𝐉 + 𝐇·𝐓)
#   and returns
#     𝐓_next = 𝐓 + α·(𝐉ᵀ + 𝐓·𝐇ᵀ) 𝐘,
#   which is algebraically identical to Johnson (1988) Eq. (97) / Bi et al. (2013)
#   Eq. (38) while needing only ONE 3L×3L factorization with 2L RHS columns
#   instead of two separate LU solves (adapted from Guanglang Xu (2026), MIT).
@inline _iitm_default_rmin(s::AbstractShape{T}) where {T} =
    (hasfield(typeof(s), :m) || s isa CoreShellShape) ? rmin(s) : zero(T)

function _iitm_seed_coeffs(s::AbstractShape{T, CT}, k, rₘᵢₙ, nₘₐₓ) where {T, CT}
    if rₘᵢₙ ≤ zero(T)
        return zeros(CT, nₘₐₓ), zeros(CT, nₘₐₓ)
    end
    if s isa CoreShellShape
        if _is_concentric_spherical_core(s)
            r_in = s.inner.a
            if rₘᵢₙ > r_in
                return bhcoat(T, k * r_in, k * rₘᵢₙ, s.inner.m, s.outer.m; nₘₐₓ = nₘₐₓ)
            else
                return bhmie(T, k * rₘᵢₙ, s.inner.m; nₘₐₓ = nₘₐₓ)
            end
        elseif hypot(s.center[1], s.center[2], s.center[3]) + rₘᵢₙ ≤ rmin(s.inner)
            return bhmie(T, k * rₘᵢₙ, s.inner.m; nₘₐₓ = nₘₐₓ)
        end
    end
    m_seed = hasfield(typeof(s), :m) ? s.m :
             refractive_index(s, (zero(T), zero(T), zero(T)))
    return bhmie(T, k * rₘᵢₙ, m_seed; nₘₐₓ = nₘₐₓ)
end

function _iitm_riccati_step(::Type{CT}, 𝐓, 𝐔, 𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, degs, wri,
        k) where {CT}
    _iitm_rescale_block!(𝐓, s_ratio, degs)
    L = length(degs)
    m = 3L
    n2 = 2L
    α = im * k

    𝐑 = _iitm_build_R(CT, 𝐔, 𝐆ᵈ, degs, wri)
    wUJ = Matrix{CT}(undef, m, n2)
    wUH = Matrix{CT}(undef, m, n2)
    @inbounds for j in 1:L
        nj = degs[j]
        sj = s_curr[nj]
        Jj, Hj = 𝐉ᵈ[nj], 𝐇ᵈ[nj]
        j1, j2, j3 = Jj[1, 1] / sj, Jj[2, 2] / sj, Jj[3, 2] / sj
        h1, h2, h3 = Hj[1, 1] * sj, Hj[2, 2] * sj, Hj[3, 2] * sj
        c1, c2, c3 = 3j - 2, 3j - 1, 3j
        k1, k2 = 2j - 1, 2j
        for r in 1:m
            u1, u2, u3 = 𝐔[r, c1], 𝐔[r, c2], 𝐔[r, c3]
            wUJ[r, k1] = wri * (u1 * j1)
            wUJ[r, k2] = wri * (u2 * j2 + u3 * j3)
            wUH[r, k1] = wri * (u1 * h1)
            wUH[r, k2] = wri * (u2 * h2 + u3 * h3)
        end
    end

    feedback = wUH * 𝐓
    @inbounds for j in 1:L
        nj = degs[j]
        sj = s_curr[nj]
        Hj = 𝐇ᵈ[nj]
        h1, h2, h3 = Hj[1, 1] * sj, Hj[2, 2] * sj, Hj[3, 2] * sj
        c1, c2, c3 = 3j - 2, 3j - 1, 3j
        k1, k2 = 2j - 1, 2j
        for r in 1:m
            f1, f2 = feedback[r, k1], feedback[r, k2]
            𝐑[r, c1] -= α * (f1 * h1)
            𝐑[r, c2] -= α * (f2 * h2)
            𝐑[r, c3] -= α * (f2 * h3)
        end
    end

    wUJ .+= feedback
    𝐘 = _iitm_ldiv(𝐑, wUJ)

    𝐉ᵀ𝐘 = Matrix{CT}(undef, n2, n2)
    𝐇ᵀ𝐘 = Matrix{CT}(undef, n2, n2)
    @inbounds for col in 1:n2
        for i in 1:L
            ni = degs[i]
            si = s_curr[ni]
            Ji, Hi = 𝐉ᵈ[ni], 𝐇ᵈ[ni]
            j1, j2, j3 = Ji[1, 1] / si, Ji[2, 2] / si, Ji[3, 2] / si
            h1, h2, h3 = Hi[1, 1] * si, Hi[2, 2] * si, Hi[3, 2] * si
            r1, r2, r3 = 3i - 2, 3i - 1, 3i
            k1, k2 = 2i - 1, 2i
            y1, y2, y3 = 𝐘[r1, col], 𝐘[r2, col], 𝐘[r3, col]
            𝐉ᵀ𝐘[k1, col] = j1 * y1
            𝐉ᵀ𝐘[k2, col] = j2 * y2 + j3 * y3
            𝐇ᵀ𝐘[k1, col] = h1 * y1
            𝐇ᵀ𝐘[k2, col] = h2 * y2 + h3 * y3
        end
    end

    return 𝐓 .+ α .* (𝐉ᵀ𝐘 .+ 𝐓 * 𝐇ᵀ𝐘)
end

function _iitm_repack_axisym!(Ts, nₘₐₓ)
    Threads.@threads for m in 0:nₘₐₓ
        T′ = similar(Ts[m + 1])
        nₘᵢₙ = max(1, m)
        nn = nₘₐₓ - nₘᵢₙ + 1
        @inbounds for n′ in 1:nn, n in 1:nn
            T′[n, n′] = Ts[m + 1][2n - 1, 2n′ - 1]
            T′[n, nn + n′] = Ts[m + 1][2n - 1, 2n′]
            T′[nn + n, n′] = Ts[m + 1][2n, 2n′ - 1]
            T′[nn + n, nn + n′] = Ts[m + 1][2n, 2n′]
        end
        Ts[m + 1] = T′
    end
    return Ts
end

# ── Fast Contiguous SIMD U-Matrix Assembly (shared by nfold.jl & arbitrary.jl)

function _iitm_pack_angular_block(πₘₙ, τ, d, it, Nϑ::Int, ::Type{T}) where {T}
    M = length(it)
    π_blk = Matrix{T}(undef, Nϑ, M)
    τ_blk = Matrix{T}(undef, Nϑ, M)
    d_blk = Matrix{T}(undef, Nϑ, M)
    n_vec = Vector{Int}(undef, M)
    m_vec = Vector{Int}(undef, M)
    @inbounds for (idx, (_, (n, m))) in enumerate(it)
        n_vec[idx] = n
        m_vec[idx] = m
        for i in 1:Nϑ
            π_blk[i, idx] = πₘₙ[i, n, m]
            τ_blk[i, idx] = τ[i, n, m]
            d_blk[i, idx] = d[i, n, m]
        end
    end
    return π_blk, τ_blk, d_blk, n_vec, m_vec
end

function _iitm_transpose_weighted_fourier!(wcε::Matrix{CT}, wcεinv::Matrix{CT},
        coeff_ε, coeff_εinv, w, Nϑ::Int, nₘₐₓ::Int) where {CT}
    cε_p = parent(coeff_ε)
    cεi_p = parent(coeff_εinv)
    nfreq = 4 * nₘₐₓ + 1
    @inbounds for f in 1:nfreq
        for i in 1:Nϑ
            wi = w[i]
            wcε[i, f] = wi * cε_p[f, i]
            wcεinv[i, f] = wi * cεi_p[f, i]
        end
    end
    return nothing
end

function _iitm_assemble_U_fourier!(𝐔::Matrix{CT}, π_blk::Matrix{T}, τ_blk::Matrix{T},
        d_blk::Matrix{T}, n_vec::Vector{Int}, m_vec::Vector{Int},
        wcε::Matrix{CT}, wcεinv::Matrix{CT}, A, a½,
        scale_fac::T, sym_plane::Bool, Nϑ::Int, nₘₐₓ::Int) where {T, CT}
    M = length(n_vec)
    freq_off = 2 * nₘₐₓ + 1
    zCT = zero(CT)
    Threads.@threads for q in 1:M
        @inbounds begin
            n′ = n_vec[q]
            m′ = m_vec[q]
            An′ = A[n′]
            a½n′ = a½[n′]
            q3 = 3q
            q1 = q3 - 2
            q2 = q3 - 1
            for p in 1:M
                n = n_vec[p]
                m = m_vec[p]
                sig = iseven(m + m′) ? one(T) : -one(T)
                pref = scale_fac * sig * A[n] * An′
                fidx = (m′ - m) + freq_off
                p3 = 3p
                p1 = p3 - 2
                p2 = p3 - 1

                if sym_plane
                    if iseven(n + m + n′ + m′)
                        u11 = zCT
                        u33 = zCT
                        @simd for i in 1:Nϑ
                            pptt = π_blk[i, p] * π_blk[i, q] + τ_blk[i, p] * τ_blk[i, q]
                            u11 += wcε[i, fidx] * pptt
                            u33 += wcεinv[i, fidx] * (d_blk[i, p] * d_blk[i, q])
                        end
                        p2c = T(2) * pref
                        v11 = p2c * u11
                        v33 = p2c * a½[n] * a½n′ * u33
                        𝐔[p1, q1] = v11; 𝐔[p1, q2] = zCT; 𝐔[p1, q3] = zCT
                        𝐔[p2, q1] = zCT; 𝐔[p2, q2] = v11; 𝐔[p2, q3] = zCT
                        𝐔[p3, q1] = zCT; 𝐔[p3, q2] = zCT; 𝐔[p3, q3] = v33
                    else
                        u12 = zCT
                        @simd for i in 1:Nϑ
                            pttp = π_blk[i, p] * τ_blk[i, q] + τ_blk[i, p] * π_blk[i, q]
                            u12 += wcε[i, fidx] * pttp
                        end
                        v21 = (T(2) * pref * im) * u12
                        𝐔[p1, q1] = zCT; 𝐔[p1, q2] = -v21; 𝐔[p1, q3] = zCT
                        𝐔[p2, q1] = v21; 𝐔[p2, q2] = zCT;  𝐔[p2, q3] = zCT
                        𝐔[p3, q1] = zCT; 𝐔[p3, q2] = zCT;  𝐔[p3, q3] = zCT
                    end
                else
                    u11 = zCT
                    u12 = zCT
                    u33 = zCT
                    @simd for i in 1:Nϑ
                        cε = wcε[i, fidx]
                        πp = π_blk[i, p]; πq = π_blk[i, q]
                        τp = τ_blk[i, p]; τq = τ_blk[i, q]
                        u11 += cε * (πp * πq + τp * τq)
                        u12 += cε * (πp * τq + τp * πq)
                        u33 += wcεinv[i, fidx] * (d_blk[i, p] * d_blk[i, q])
                    end
                    v11 = pref * u11
                    v21 = (pref * im) * u12
                    v33 = pref * a½[n] * a½n′ * u33
                    𝐔[p1, q1] = v11; 𝐔[p1, q2] = -v21; 𝐔[p1, q3] = zCT
                    𝐔[p2, q1] = v21; 𝐔[p2, q2] = v11;  𝐔[p2, q3] = zCT
                    𝐔[p3, q1] = zCT; 𝐔[p3, q2] = zCT;  𝐔[p3, q3] = v33
                end
            end
        end
    end
    return 𝐔
end

function _iitm_gather_general(Ts, its, nₘₐₓ, ::Type{CT}) where {CT}
    𝐓′ = OffsetArray(zeros(CT, 2nₘₐₓ + 1, nₘₐₓ, 2nₘₐₓ + 1, nₘₐₓ, 2, 2),
        (-nₘₐₓ):nₘₐₓ, 1:nₘₐₓ, (-nₘₐₓ):nₘₐₓ, 1:nₘₐₓ, 1:2, 1:2)
    for (𝐓, it) in zip(Ts, its)
        Threads.@threads for (j, (n′, m′)) in it
            @inbounds for (i, (n, m)) in it
                𝐓′[m, n, m′, n′, 1, 1] = 𝐓[2i - 1, 2j - 1]
                𝐓′[m, n, m′, n′, 1, 2] = 𝐓[2i - 1, 2j]
                𝐓′[m, n, m′, n′, 2, 1] = 𝐓[2i, 2j - 1]
                𝐓′[m, n, m′, n′, 2, 2] = 𝐓[2i, 2j]
            end
        end
    end
    return TransitionMatrix{CT, nₘₐₓ, typeof(𝐓′)}(𝐓′)
end

# Capability predicate: true when the FFT path is available for this complex type.
# ComplexF64 → FFTW (hard dep); Acb → Arblib.dft! (hard dep). Other Complex{<:AbstractFloat}
# (Double64/BigFloat) become capable only when GenericFFT is loaded — see
# `ext/TransitionMatricesGenericFFTExt.jl`; without it they use the direct azimuthal sum.
_iitm_fft_capable(::Type{ComplexF64}) = true  # FFTW
_iitm_fft_capable(::Type{Acb}) = true         # Arblib.dft!
_iitm_fft_capable(::Type) = false             # direct fallback (incl. generic float w/o GenericFFT)

struct _AzimuthalFourierWorkspace{CT, P}
    contrast::Matrix{CT}
    contrast_inv::Matrix{CT}
    spectrum::Matrix{CT}
    spectrum_inv::Matrix{CT}
    plan::P
    coeff::OffsetArray{CT, 2, Matrix{CT}}
    coeff_inv::OffsetArray{CT, 2, Matrix{CT}}
end

# Acb workspace: holds Flint-native AcbVector/AcbMatrix scratch so that
# no Arb/Flint allocations happen inside the radial loop.
struct _AcbFourierWorkspace
    col_in::Arblib.AcbVector
    col_out::Arblib.AcbVector
    coeff_mat::AcbMatrix
    coeff_inv_mat::AcbMatrix
    coeff::OffsetArray{Acb, 2, AcbMatrix}
    coeff_inv::OffsetArray{Acb, 2, AcbMatrix}
    unit::Acb   # cached `1` at the working precision (reused each radial step)
end

# ---------- FFTW plan cache (ComplexF64 only) ----------
const _AZIMUTHAL_FFT_PLAN_CACHE = Dict{Tuple{Int, Int}, Any}()
const _AZIMUTHAL_FFT_PLAN_CACHE_LOCK = ReentrantLock()

function _azimuthal_fft_plan(::Type{ComplexF64}, Nφ, Nϑ)
    key = (Nφ, Nϑ)
    lock(_AZIMUTHAL_FFT_PLAN_CACHE_LOCK)
    try
        return get!(_AZIMUTHAL_FFT_PLAN_CACHE, key) do
            FFTW.plan_fft(zeros(ComplexF64, Nφ, Nϑ), 1;
                flags = FFTW.ESTIMATE | FFTW.UNALIGNED)
        end
    finally
        unlock(_AZIMUTHAL_FFT_PLAN_CACHE_LOCK)
    end
end

# The GenericFFT plan for non-Float64 complex-float types lives in
# `ext/TransitionMatricesGenericFFTExt.jl` (GenericFFT is a weak dependency).

# ---------- Workspace constructors ----------

function _azimuthal_fourier_workspace(Nφ, Nϑ, nₘₐₓ; prec = 0)
    _azimuthal_fourier_workspace(ComplexF64, Nφ, Nϑ, nₘₐₓ)
end

function _azimuthal_fourier_workspace(::Type{CT}, Nφ, Nϑ, nₘₐₓ; prec = 0) where {CT <: Complex{<:AbstractFloat}}
    contrast = zeros(CT, Nφ, Nϑ)
    contrast_inv = zeros(CT, Nφ, Nϑ)
    spectrum = zeros(CT, Nφ, Nϑ)
    spectrum_inv = zeros(CT, Nφ, Nϑ)
    plan = _azimuthal_fft_plan(CT, Nφ, Nϑ)
    coeff = OffsetArray(zeros(CT, 4nₘₐₓ + 1, Nϑ), (-2nₘₐₓ):(2nₘₐₓ), 1:Nϑ)
    coeff_inv = OffsetArray(zeros(CT, 4nₘₐₓ + 1, Nϑ), (-2nₘₐₓ):(2nₘₐₓ), 1:Nϑ)
    return _AzimuthalFourierWorkspace{CT, typeof(plan)}(
        contrast, contrast_inv, spectrum, spectrum_inv, plan, coeff, coeff_inv)
end

# Acb workspace: preallocated AcbVector/AcbMatrix scratch; no Flint allocations
# inside the radial loop.
function _azimuthal_fourier_workspace(::Type{Acb}, Nφ, Nϑ, nₘₐₓ; prec)
    col_in = Arblib.AcbVector(Nφ; prec = prec)
    col_out = Arblib.AcbVector(Nφ; prec = prec)
    coeff_mat = AcbMatrix(4nₘₐₓ + 1, Nϑ; prec = prec)
    coeff_inv_mat = AcbMatrix(4nₘₐₓ + 1, Nϑ; prec = prec)
    coeff = OffsetArray(coeff_mat, (-2nₘₐₓ):(2nₘₐₓ), 1:Nϑ)
    coeff_inv = OffsetArray(coeff_inv_mat, (-2nₘₐₓ):(2nₘₐₓ), 1:Nϑ)
    unit = Acb(1; prec = prec)
    return _AcbFourierWorkspace(col_in, col_out, coeff_mat, coeff_inv_mat, coeff, coeff_inv, unit)
end

# ---------- Mode-bin helpers ----------

function _azimuthal_fourier_mode_bins(nₘₐₓ, period = 1)
    qs = [q for q in (-2nₘₐₓ):(2nₘₐₓ) if q % period == 0]
    bins = [q ÷ period for q in qs]
    return qs, bins
end

# ---------- Forward column DFT: ComplexF64 (FFTW) ----------
# FFTW plans support mul!(out, plan, in) in-place via AbstractFFTs.
function _apply_forward_dft!(spectrum::Matrix{ComplexF64},
        contrast::Matrix{ComplexF64},
        plan)
    mul!(spectrum, plan, contrast)
end

# The generic (non-ComplexF64) forward column DFT — used by the GenericFFT plan — lives in
# `ext/TransitionMatricesGenericFFTExt.jl` (GenericFFT is a weak dependency).

# ---------- Fourier coefficient extraction: generic Complex{<:AbstractFloat} ----------

function _azimuthal_fourier_coefficients(ε::AbstractMatrix{CT}, nₘₐₓ, wφ,
        workspace::_AzimuthalFourierWorkspace{CT},
        mode_bins) where {CT <: Complex{<:AbstractFloat}}
    Nφ, Nϑ = size(ε)
    qs, bins = mode_bins

    @. workspace.contrast = ε - 1
    @. workspace.contrast_inv = workspace.contrast / ε
    _apply_forward_dft!(workspace.spectrum, workspace.contrast, workspace.plan)
    _apply_forward_dft!(workspace.spectrum_inv, workspace.contrast_inv, workspace.plan)

    # Write into preallocated workspace arrays (no allocation).
    # Alias safety: callers consume coeff/coeff_inv before the next radial step.
    coeff = workspace.coeff
    coeff_inv = workspace.coeff_inv

    for i in 1:Nϑ
        for iq in eachindex(qs)
            q = qs[iq]
            idx = mod(-bins[iq], Nφ) + 1
            coeff[q, i] = wφ * workspace.spectrum[idx, i]
            coeff_inv[q, i] = wφ * workspace.spectrum_inv[idx, i]
        end
    end

    return coeff, coeff_inv
end

# ---------- Fourier coefficient extraction: Acb (Arblib.dft! backend) ----------
# Uses AcbMatrix (Arblib native) for the coeff arrays — Julia's Matrix{Acb} is
# unsafe due to GC interaction with the Flint memory model.
# Precision is inferred from the ε matrix elements at runtime.

function _azimuthal_fourier_coefficients(ε::AbstractMatrix{Acb}, nₘₐₓ, wφ,
        workspace::_AcbFourierWorkspace,
        mode_bins)
    Nφ, Nϑ = size(ε)
    qs, bins = mode_bins
    prec = Arblib.precision(ε[1, 1])

    # Reuse preallocated AcbVector/AcbMatrix scratch + cached unit (no Flint allocations).
    # Alias safety: callers consume coeff/coeff_inv before the next radial step.
    col_in = workspace.col_in
    col_out = workspace.col_out
    coeff = workspace.coeff
    coeff_inv = workspace.coeff_inv
    one_prec = workspace.unit

    for i in 1:Nϑ
        # contrast column: ε[j,i] - 1
        for j in 1:Nφ
            col_in[j] = ε[j, i] - one_prec
        end
        Arblib.dft!(col_out, col_in; len = Nφ, prec = prec)
        for iq in eachindex(qs)
            q = qs[iq]
            idx = mod(-bins[iq], Nφ) + 1
            coeff[q, i] = wφ * col_out[idx]
        end

        # contrast_inv column: (ε[j,i] - 1) / ε[j,i]
        for j in 1:Nφ
            col_in[j] = (ε[j, i] - one_prec) / ε[j, i]
        end
        Arblib.dft!(col_out, col_in; len = Nφ, prec = prec)
        for iq in eachindex(qs)
            q = qs[iq]
            idx = mod(-bins[iq], Nφ) + 1
            coeff_inv[q, i] = wφ * col_out[idx]
        end
    end

    return coeff, coeff_inv
end
