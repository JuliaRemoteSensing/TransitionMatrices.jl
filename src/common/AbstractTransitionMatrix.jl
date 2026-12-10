@doc raw"""
A general T-Matrix ``T_{m n m^{\prime} n^{\prime}}^{k l}`` stored in a 6-dimensional array, in the order ``(m, n, m^{\prime}, n^{\prime}, k, l)``.
"""
abstract type AbstractTransitionMatrix{CT, N} <: AbstractArray{CT, 6} end

"""
Get the maximum order of a T-Matrix.
"""
order(::AbstractTransitionMatrix{CT, N}) where {CT, N} = N

Base.size(::AbstractTransitionMatrix{CT, N}) where {CT, N} = (2N + 1, N, 2N + 1, N, 2, 2)
function Base.axes(::AbstractTransitionMatrix{CT, N}) where {CT, N}
    ((-N):N, 1:N, (-N):N, 1:N, 1:2, 1:2)
end

"""
Concrete type for a general T-Matrix.
"""
struct TransitionMatrix{CT, N, V <: AbstractArray{CT}} <: AbstractTransitionMatrix{CT, N}
    container::V
end

Base.getindex(tm::TransitionMatrix{CT, N}, idx) where {CT, N} = getindex(tm.container, idx)
function Base.getindex(tm::TransitionMatrix{CT, N}, idxs...) where {CT, N}
    getindex(tm.container, idxs...)
end

@doc raw"""
```
rotate(𝐓::AbstractTransitionMatrix{CT, N}, rot::Rotation{3})
```

Rotate the given T-Matrix `𝐓` by the Euler angle `rot` and generate a new T-Matrix.

For a general T-Matrix, Mishchenko et al. (2002), Eq. (5.29), is used as a fallback. A `TransitionMatrix` will be returned, which is the most general yet concrete type.

```math
T_{m n m^{\prime} n^{\prime}}^{p p′}(L ; \alpha, \beta, \gamma)=\sum_{m_1=-n}^n \sum_{m_2=-n^{\prime}}^{n^{\prime}} D_{m m_1}^n(\alpha, \beta, \gamma) T_{m_1 n m_2 n^{\prime}}^{p p′}(P) D_{m_2 m^{\prime}}^{n^{\prime}}(-\gamma,-\beta,-\alpha)\quad p,p′=1,2
```
"""
function rotate(𝐓::AbstractTransitionMatrix{CT, N}, rot::Rotation{3}) where {CT, N}
    # Get the Euler angle in Z-Y-Z order.
    zyz = RotZYZ(rot)
    α, β, γ = zyz.theta1, zyz.theta2, zyz.theta3

    # Calculate the wigner-d functions that will be used.
    d = OffsetArray(zeros(CT, 2N + 1, 2N + 1, N + 1), (-N):N, (-N):N, 0:N)
    for m in (-N):N
        for m′ in (-N):N
            sₘᵢₙ = max(abs(m), abs(m′))
            wigner_d_recursion!(view(d, m, m′, sₘᵢₙ:N), m, m′, N, β)
        end
    end

    # Calculate the coefficients used for wigner-D functions
    coeff = OffsetArray([cis(-(m * α + m′ * γ)) for m in (-N):N, m′ in (-N):N], (-N):N,
        (-N):N)

    # Build per-degree left/right Wigner-D rotation matrices and apply two-step
    # contraction D_L[n] * T_block * D_R[n′] in O(N⁵) instead of O(N⁶).
    D_L = [Matrix{CT}(undef, 2n + 1, 2n + 1) for n in 1:N]
    D_R = [Matrix{CT}(undef, 2n + 1, 2n + 1) for n in 1:N]
    @inbounds for n in 1:N
        DL = D_L[n]
        DR = D_R[n]
        for m₁ in (-n):n, m in (-n):n
            DL[m + n + 1, m₁ + n + 1] = coeff[m, m₁] * d[m, m₁, n]
        end
        for m′ in (-n):n, m₂ in (-n):n
            sig = iseven(m′ + m₂) ? 1 : -1
            DR[m₂ + n + 1, m′ + n + 1] = conj(coeff[m′, m₂]) * d[m₂, m′, n] * sig
        end
    end

    𝐓′ = similar(𝐓)
    fill!(𝐓′, 0)

    Threads.@threads for n′ in 1:N
        DR = D_R[n′]
        w′ = 2n′ + 1
        for n in 1:N
            DL = D_L[n]
            w = 2n + 1
            Tblk = Matrix{CT}(undef, w, w′)
            tmp = Matrix{CT}(undef, w, w′)
            out = Matrix{CT}(undef, w, w′)
            for p′ in 1:2, p in 1:2
                @inbounds for m₂ in (-n′):n′, m₁ in (-n):n
                    Tblk[m₁ + n + 1, m₂ + n′ + 1] = 𝐓[m₁, n, m₂, n′, p, p′]
                end
                mul!(tmp, DL, Tblk)
                mul!(out, tmp, DR)
                @inbounds for m′ in (-n′):n′, m in (-n):n
                    𝐓′[m, n, m′, n′, p, p′] = out[m + n + 1, m′ + n′ + 1]
                end
            end
        end
    end

    TransitionMatrix{CT, N, typeof(𝐓′)}(𝐓′)
end

@doc raw"""
```
amplitude_matrix(𝐓::AbstractTransitionMatrix{CT, N}, ϑᵢ, φᵢ, ϑₛ, φₛ; λ=2π)
```

Calculate the amplitude matrix of the given T-Matrix `𝐓` at the given incidence and scattering angles. 

Parameters:

- `𝐓`: the T-Matrix of the scatterer.
- `ϑᵢ`: the incidence zenith angle in radians.
- `φᵢ`: the incidence azimuthal angle in radians.
- `ϑₛ`: the scattering zenith angle in radians.
- `φₛ`: the scattering azimuthal angle in radians.
- `λ`: the wavelength of the incident wave in the host medium. Default to `2π`.

The angles `(ϑᵢ, φᵢ)` and `(ϑₛ, φₛ)` specify the propagation unit vectors
``\hat{\mathbf{n}}(\vartheta,\varphi) = (\sin\vartheta\cos\varphi, \sin\vartheta\sin\varphi, \cos\vartheta)``.
In particular:
- **Forward scattering** (``\hat{\mathbf{n}}^{\text{sca}} = \hat{\mathbf{n}}^{\text{inc}}``):
  `ϑₛ = ϑᵢ`, `φₛ = φᵢ`.
- **Exact backscattering** (``\hat{\mathbf{n}}^{\text{sca}} = -\hat{\mathbf{n}}^{\text{inc}}``):
  `ϑₛ = π - ϑᵢ`, `φₛ = mod(φᵢ + π, 2π)`.

Because `amplitude_matrix` divides by ``k_1 = 2\pi / \lambda``, the returned matrix ``\mathbf{S}``
has dimensions of **length** (in the same unit as `λ`), so the polarized backscattering cross
section for channel ``(p, q)`` (e.g. ``S_{11}`` for VV or ``S_{22}`` for HH) is
``\sigma_{\text{back},pq} = 4\pi |S_{pq}|^2`` (with no extra ``1/k_1^2`` factor). With the
default `λ = 2π` (``k_1 = 1``), the returned matrix is the dimensionless ``k_1 \mathbf{S}``.

For a general T-Matrix, Mishchenko et al. (2002), Eqs. (5.11)–(5.17), is used as a fallback.

```math
\begin{array}{l}
S_{11}\left(\hat{\mathbf{n}}^{\text {sca }}, \hat{\mathbf{n}}^{\text {inc }}\right)=\frac{1}{k_1} \sum_{n=1}^{\infty} \sum_{n^{\prime}=1}^{\infty} \sum_{m=-n}^n \sum_{m^{\prime}=-n^{\prime}}^{n^{\prime}} \alpha_{m n m^{\prime} n^{\prime}}\left[T_{m n m^{\prime} n^{\prime}}^{11} \pi_{m n}\left(\vartheta^{\text {sca }}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right)\right. \\
+T_{m n m^{\prime} n^{\prime}}^{21} \tau_{m n}\left(\vartheta^{\text {sca }}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\mathrm{inc}}\right)+T_{m n m^{\prime} n^{\prime}}^{12} \pi_{m n}\left(\vartheta^{\text {sca }}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\mathrm{inc}}\right) \\
\left.+T_{m n m^{\prime} n^{\prime}}^{22} \tau_{m n}\left(\vartheta^{\text {sca }}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right)\right] \exp \left[\mathrm{i}\left(m \varphi^{\text {sca }}-m^{\prime} \varphi^{\text {inc }}\right)\right] \text {, } \\
S_{12}\left(\hat{\mathbf{n}}^{\mathrm{sca}}, \hat{\mathbf{n}}^{\mathrm{inc}}\right)=\frac{1}{\mathrm{i} k_1} \sum_{n=1}^{\infty} \sum_{n^{\prime}=1}^{\infty} \sum_{m=-n}^n \sum_{m^{\prime}=-n^{\prime}}^{n^{\prime}} \alpha_{m n m^{\prime} n^{\prime}}\left[T_{m n m^{\prime} n^{\prime}}^{11} \pi_{m n}\left(\vartheta^{\mathrm{sca}}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\mathrm{inc}}\right)\right. \\
+T_{m n m^{\prime} n^{\prime}}^{21} \tau_{m n}\left(\vartheta^{\text {sca }}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\mathrm{inc}}\right)+T_{m n m^{\prime} n^{\prime}}^{12} \pi_{m n}\left(\vartheta^{\text {sca }}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right) \\
\left.+T_{m n m^{\prime} n^{\prime}}^{22} \tau_{m n}\left(\vartheta^{\text {sca }}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right)\right] \exp \left[\mathrm{i}\left(m \varphi^{\text {sca }}-m^{\prime} \varphi^{\text {inc }}\right)\right] \text {, } \\
S_{21}\left(\hat{\mathbf{n}}^{\mathrm{sca}}, \hat{\mathbf{n}}^{\mathrm{inc}}\right)=\frac{\mathrm{i}}{k_1} \sum_{n=1}^{\infty} \sum_{n^{\prime}=1}^{\infty} \sum_{m=-n}^n \sum_{m^{\prime}=-n^{\prime}}^{n^{\prime}} \alpha_{m n m^{\prime} n^{\prime}}\left[T_{m n m^{\prime} n^{\prime}}^{11} \tau_{m n}\left(\vartheta^{\mathrm{sca}}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\mathrm{inc}}\right)\right. \\
+T_{m n m^{\prime} n^{\prime}}^{21} \pi_{m n}\left(\vartheta^{\text {sca }}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\mathrm{inc}}\right)+T_{m n m^{\prime} n^{\prime}}^{12} \tau_{m n}\left(\vartheta^{\text {sca }}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right) \\
\left.+T_{m n m^{\prime} n^{\prime}}^{22} \pi_{m n}\left(\vartheta^{\text {sca }}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right)\right] \exp \left[\mathrm{i}\left(m \varphi^{\text {sca }}-m^{\prime} \varphi^{\text {inc }}\right)\right] \text {, } \\
S_{22}\left(\hat{\mathbf{n}}^{\text {sca }}, \hat{\mathbf{n}}^{\mathrm{inc}}\right)=\frac{1}{k_1} \sum_{n=1}^{\infty} \sum_{n^{\prime}=1}^{\infty} \sum_{m=-n}^n \sum_{m^{\prime}=-n^{\prime}}^{n^{\prime}} \alpha_{m n m^{\prime} n^{\prime}}\left[T_{m n m^{\prime} n^{\prime}}^{11} \tau_{m n}\left(\vartheta^{\text {sca }}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right)\right. \\
+T_{m n m^{\prime} n^{\prime}}^{21} \pi_{m n}\left(\vartheta^{\text {sca }}\right) \tau_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right)+T_{m n m^{\prime} n^{\prime}}^{12} \tau_{m n}\left(\vartheta^{\text {sca }}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right) \\
\left.+T_{m n m^{\prime} n^{\prime}}^{22} \pi_{m n}\left(\vartheta^{\text {sca }}\right) \pi_{m^{\prime} n^{\prime}}\left(\vartheta^{\text {inc }}\right)\right] \exp \left[\mathrm{i}\left(m \varphi^{\text {sca }}-m^{\prime} \varphi^{\text {inc }}\right)\right], \\
\end{array}
```

Where

```math
\begin{array}{l}
\alpha_{m n m^{\prime} n^{\prime}}=\mathrm{i}^{n^{\prime}-n-1}(-1)^{m+m^{\prime}}\left[\frac{(2 n+1)\left(2 n^{\prime}+1\right)}{n(n+1) n^{\prime}\left(n^{\prime}+1\right)}\right]^{1 / 2}, \\
\pi_{m n}(\vartheta)=\frac{m d_{0 m}^n(\vartheta)}{\sin \vartheta}, \quad \pi_{-m n}(\vartheta)=(-1)^{m+1} \pi_{m n}(\vartheta), \\
\tau_{m n}(\vartheta)=\frac{\mathrm{d} d_{0 m}^n(\vartheta)}{\mathrm{d} \vartheta}, \quad \tau_{-m n}(\vartheta)=(-1)^m \tau_{m n}(\vartheta)
\end{array}
```
"""
function amplitude_matrix(𝐓::AbstractTransitionMatrix{CT, N}, ϑᵢ, φᵢ, ϑₛ, φₛ;
        λ = 2π) where {CT, N}
    T = real(CT)
    k₁ = 2π / λ
    𝐒₁₁, 𝐒₁₂, 𝐒₂₁, 𝐒₂₂ = zero(CT), zero(CT), zero(CT), zero(CT)

    πᵢ = OffsetArray(zeros(T, 2N + 1, N + 1), (-N):N, 0:N)
    τᵢ = OffsetArray(zeros(T, 2N + 1, N + 1), (-N):N, 0:N)
    πₛ = OffsetArray(zeros(T, 2N + 1, N + 1), (-N):N, 0:N)
    τₛ = OffsetArray(zeros(T, 2N + 1, N + 1), (-N):N, 0:N)
    for m in 0:N
        wigner_d_recursion!(view(πᵢ, m, m:N),
            0, m, N, ϑᵢ;
            deriv = view(τᵢ, m, m:N))

        wigner_d_recursion!(view(πₛ, m, m:N),
            0, m, N, ϑₛ;
            deriv = view(τₛ, m, m:N))
    end

    for n in 1:N
        for m in 0:n
            πᵢ[m, n] = pi_func(T, m, n, ϑᵢ; d = πᵢ[m, n])
            πₛ[m, n] = pi_func(T, m, n, ϑₛ; d = πₛ[m, n])
            if m > 0
                πᵢ[-m, n] = (-1)^((m + 1) & 1) * πᵢ[m, n]
                πₛ[-m, n] = (-1)^((m + 1) & 1) * πₛ[m, n]
                τᵢ[-m, n] = (-1)^(m & 1) * τᵢ[m, n]
                τₛ[-m, n] = (-1)^(m & 1) * τₛ[m, n]
            end
        end
    end

    eₛ = OffsetArray([cis(m * φₛ) for m in (-N):N], (-N):N)
    eᵢ = OffsetArray([cis(-m′ * φᵢ) for m′ in (-N):N], (-N):N)

    for n′ in 1:N, n in 1:N

        αₙ = 1.0im^((n′ - n - 1) & 3) *
             √(T(2n + 1) * (2n′ + 1) / (n * (n + 1) * n′ * (n′ + 1)))
        for m′ in (-n′):n′
            eᵢm′ = eᵢ[m′]
            for m in (-n):n
                α = (-1.0)^((m + m′) & 1) * αₙ
                expiφ = eₛ[m] * eᵢm′
                𝐒₁₁ += α *
                       (𝐓[m, n, m′, n′, 1, 1] * πₛ[m, n] * πᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 1, 2] * πₛ[m, n] * τᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 1] * τₛ[m, n] * πᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 2] * τₛ[m, n] * τᵢ[m′, n′]) * expiφ

                𝐒₁₂ += α *
                       (𝐓[m, n, m′, n′, 1, 1] * πₛ[m, n] * τᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 1, 2] * πₛ[m, n] * πᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 1] * τₛ[m, n] * τᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 2] * τₛ[m, n] * πᵢ[m′, n′]) * expiφ

                𝐒₂₁ += α *
                       (𝐓[m, n, m′, n′, 1, 1] * τₛ[m, n] * πᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 1, 2] * τₛ[m, n] * τᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 1] * πₛ[m, n] * πᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 2] * πₛ[m, n] * τᵢ[m′, n′]) * expiφ

                𝐒₂₂ += α *
                       (𝐓[m, n, m′, n′, 1, 1] * τₛ[m, n] * τᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 1, 2] * τₛ[m, n] * πᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 1] * πₛ[m, n] * τᵢ[m′, n′] +
                        𝐓[m, n, m′, n′, 2, 2] * πₛ[m, n] * πᵢ[m′, n′]) * expiφ
            end
        end
    end

    return (@SMatrix [𝐒₁₁ 𝐒₁₂/1im; 𝐒₂₁*1im 𝐒₂₂]) ./ k₁
end

@doc raw"""
```
orientation_average(𝐓::AbstractTransitionMatrix{CT, N}, pₒ; Nα = 10, Nβ = 10, Nγ = 10) where {CT, N}
```

Calculate the orientation average of a transition matrix using numerical integration, given the orientation distribution function ``p_o(\alpha,\beta,\gamma)``. 

```math
\langle T_{m n m^{\prime} n^{\prime}}^{p p^{\prime}}(L)\rangle = \int_0^{2\pi}\mathrm{d}\alpha\int_0^{\pi}\mathrm{d}\beta\sin\beta\int_0^{2\pi}\mathrm{d}\gamma p_o(\alpha,\beta,\gamma) T_{m n m^{\prime} n^{\prime}}^{p p^{\prime}}(L; \alpha,\beta,\gamma)
```

Parameters:

- `𝐓`: the T-Matrix to be orientation averaged.
- `pₒ`: the orientation distribution function. Note that the ``\sin\beta`` part is already included.
- `Nα`: the number of points used in the numerical integration of ``\alpha``. Default to 10.
- `Nβ`: the number of points used in the numerical integration of ``\beta``. Default to 10.
- `Nγ`: the number of points used in the numerical integration of ``\gamma``. Default to 10.

!!! note

    This is the fallback method and does not utilize any symmetry, so it is expected to be slow. You should use specified versions of this function, or implement your own if there is no suited version for your combination of T-Matrix and orientation distribution function.

    You may also need to test the convergence of `Nα`, `Nβ` and `Nγ` manually. If any one is too small, there will be large errors in the results.
"""
function orientation_average(𝐓::AbstractTransitionMatrix{CT, N}, pₒ; Nα = 10, Nβ = 10,
        Nγ = 10) where {CT, N}
    T̄ = similar(𝐓)
    fill!(T̄, zero(CT))

    # Transform to [0, 2pi]
    xa, wa = gausslegendre(Nα)
    @. xa = (xa + 1) * π
    @. wa *= π

    # Integrate cos(beta) from -1 to 1
    xb, wb = gausslegendre(Nβ)
    # Get beta from cos(beta)
    xb = acos.(xb)

    # Transform to [0, 2pi]
    xc, wc = gausslegendre(Nγ)
    @. xc = (xc + 1) * π
    @. wc *= π

    for (α, wi) in zip(xa, wa)
        for (β, wj) in zip(xb, wb)
            for (γ, wk) in zip(xc, wc)
                𝐓αβγ = rotate(𝐓, RotZYZ(α, β, γ))
                @. T̄ += pₒ(α, β, γ) * 𝐓αβγ * wi * wj * wk
            end
        end
    end

    TransitionMatrix{CT, N, typeof(T̄)}(T̄)
end

@doc raw"""
```
scattering_cross_section(𝐓::AbstractTransitionMatrix{CT, N}, λ=2π) where {CT, N}
```

Calculate the scattering cross section per particle averaged over the uniform orientation distribution, according to Mishchenko et al. (2002), Eq. (5.140).

```math
\left\langle C_{\mathrm{sca}}\right\rangle=\frac{2 \pi}{k_1^2} \sum_{n=1}^{\infty} \sum_{m=-n}^n \sum_{n^{\prime}=1}^{\infty} \sum_{m^{\prime}=-n^{\prime}}^{n^{\prime}} \sum_{k=1}^2 \sum_{l=1}^2\left|T_{m n m^{\prime} n^{\prime}}^{k l}(P)\right|^2
```

Parameters:

- `𝐓`: the T-Matrix of the scatterer.
- `λ`: the wavelength of the incident wave in the host medium. Default to 2π.
"""
function scattering_cross_section(𝐓::AbstractTransitionMatrix{CT, N},
        λ = 2π) where {CT, N}
    return sum(abs2, 𝐓) * λ^2 / 2π
end

@doc raw"""
```
extinction_cross_section(𝐓::AbstractTransitionMatrix{CT, N}, λ=2π) where {CT, N}
```

Calculate the extinction cross section per particle averaged over the uniform orientation distribution, according to Mishchenko et al. (2002), Eq. (5.102).

```math
\left\langle C_{\mathrm{ext}}\right\rangle=-\frac{2 \pi}{k_1^2} \operatorname{Re} \sum_{n=1}^{\infty} \sum_{m=-n}^n\left[T_{m n m n}^{11}(P)+T_{m n m n}^{22}(P)\right]
```

Parameters:

- `𝐓`: the T-Matrix of the scatterer.
- `λ`: the wavelength of the incident wave in the host medium. Default to 2π.
"""
function extinction_cross_section(𝐓::AbstractTransitionMatrix{CT, N},
        λ = 2π) where {CT, N}
    Cᵉˣᵗ = zero(CT)

    for n in 1:N
        for m in (-n):n
            Cᵉˣᵗ += 𝐓[m, n, m, n, 1, 1] + 𝐓[m, n, m, n, 2, 2]
        end
    end

    -real(Cᵉˣᵗ) * λ^2 / 2π
end

"""
```
phase_matrix(𝐒::AbstractMatrix)
```

Calculate the phase matrix `𝐙` from the amplitude matrix `𝐒`, according to Mishchenko et al. (2002), Eqs. (2.106)–(2.121).
"""
function phase_matrix(𝐒::AbstractMatrix)
    𝐙₁₁ = 0.5 * (𝐒[1, 1] * 𝐒[1, 1]' + 𝐒[1, 2] * 𝐒[1, 2]' + 𝐒[2, 1] * 𝐒[2, 1]' +
           𝐒[2, 2] * 𝐒[2, 2]')
    𝐙₁₂ = 0.5 * (𝐒[1, 1] * 𝐒[1, 1]' - 𝐒[1, 2] * 𝐒[1, 2]' + 𝐒[2, 1] * 𝐒[2, 1]' -
           𝐒[2, 2] * 𝐒[2, 2]')
    𝐙₁₃ = -𝐒[1, 1] * 𝐒[1, 2]' - 𝐒[2, 2] * 𝐒[2, 1]'
    𝐙₁₄ = 1.0im * (𝐒[1, 1] * 𝐒[1, 2]' - 𝐒[2, 2] * 𝐒[2, 1]')
    𝐙₂₁ = 0.5 * (𝐒[1, 1] * 𝐒[1, 1]' + 𝐒[1, 2] * 𝐒[1, 2]' - 𝐒[2, 1] * 𝐒[2, 1]' -
           𝐒[2, 2] * 𝐒[2, 2]')
    𝐙₂₂ = 0.5 * (𝐒[1, 1] * 𝐒[1, 1]' - 𝐒[1, 2] * 𝐒[1, 2]' - 𝐒[2, 1] * 𝐒[2, 1]' +
           𝐒[2, 2] * 𝐒[2, 2]')
    𝐙₂₃ = -𝐒[1, 1] * 𝐒[1, 2]' + 𝐒[2, 2] * 𝐒[2, 1]'
    𝐙₂₄ = 1.0im * (𝐒[1, 1] * 𝐒[1, 2]' + 𝐒[2, 2] * 𝐒[2, 1]')
    𝐙₃₁ = -𝐒[1, 1] * 𝐒[2, 1]' - 𝐒[2, 2] * 𝐒[1, 2]'
    𝐙₃₂ = -𝐒[1, 1] * 𝐒[2, 1]' + 𝐒[2, 2] * 𝐒[1, 2]'
    𝐙₃₃ = 𝐒[1, 1] * 𝐒[2, 2]' + 𝐒[1, 2] * 𝐒[2, 1]'
    𝐙₃₄ = -1.0im * (𝐒[1, 1] * 𝐒[2, 2]' + 𝐒[2, 1] * 𝐒[1, 2]')
    𝐙₄₁ = 1.0im * (𝐒[2, 1] * 𝐒[1, 1]' + 𝐒[2, 2] * 𝐒[1, 2]')
    𝐙₄₂ = 1.0im * (𝐒[2, 1] * 𝐒[1, 1]' - 𝐒[2, 2] * 𝐒[1, 2]')
    𝐙₄₃ = -1.0im * (𝐒[2, 2] * 𝐒[1, 1]' - 𝐒[1, 2] * 𝐒[2, 1]')
    𝐙₄₄ = 𝐒[2, 2] * 𝐒[1, 1]' - 𝐒[1, 2] * 𝐒[2, 1]'

    𝐙 = @SMatrix [𝐙₁₁ 𝐙₁₂ 𝐙₁₃ 𝐙₁₄; 𝐙₂₁ 𝐙₂₂ 𝐙₂₃ 𝐙₂₄; 𝐙₃₁ 𝐙₃₂ 𝐙₃₃ 𝐙₃₄; 𝐙₄₁ 𝐙₄₂ 𝐙₄₃ 𝐙₄₄]
    return real.(𝐙)
end

@testitem "Can calculate phase matrix from amplitude scattering matrix" begin
    using TransitionMatrices

    @test all(phase_matrix([1+2im 2+3im; 0.2-0.5im 0.5-0.2im]) .≈
              [9.29 -4.0 -8.2 -0.79
               8.71 -4.0 -7.8 -1.21
               0.4 1.2 -1.0 -0.4
               2.8 -1.0 -2.8 1.2])
end

"""
```
albedo(𝐓::AbstractTransitionMatrix)
```

Calculate the single scattering albedo from the given T-Matrix.
"""
function albedo(𝐓::AbstractTransitionMatrix)
    scattering_cross_section(𝐓) / extinction_cross_section(𝐓)
end

@testitem "albedo of" begin
    using TransitionMatrices: Spheroid, transition_matrix, albedo

    @testset "non-absorbing scatterers should be equal to 1.0" begin
        s = Spheroid(1.5, 1.0, complex(1.311))
        𝐓 = transition_matrix(s, 2π, 5, 40)
        @test albedo(𝐓) ≈ 1.0
    end

    @testset "absorbing scatterers should be less than 1.0" begin
        s = Spheroid(1.5, 1.0, 1.5 + 0.01im)
        𝐓 = transition_matrix(s, 2π, 5, 40)
        @test albedo(𝐓) < 1.0
    end
end

"""
```
absorption_cross_section(𝐓::AbstractTransitionMatrix, λ=2π)
```

Calculate the absorption cross section from the given T-Matrix.
"""
function absorption_cross_section(𝐓::AbstractTransitionMatrix, λ = 2π)
    extinction_cross_section(𝐓, λ) - scattering_cross_section(𝐓, λ)
end

@testitem "absorption cross section of" begin
    using TransitionMatrices: Spheroid, transition_matrix, absorption_cross_section

    @testset "non-absorbing scatterers should be approximate to 0.0" begin
        s = Spheroid(1.5, 1.0, complex(1.311))
        𝐓 = transition_matrix(s, 2π, 5, 40)

        # The result may be slightly negative due to numerical errors
        @test abs(absorption_cross_section(𝐓)) < 1e-8
    end

    @testset "absorbing scatterers should be less than 1.0" begin
        s = Spheroid(1.5, 1.0, 1.5 + 0.01im)
        𝐓 = transition_matrix(s, 2π, 5, 40)
        @test absorption_cross_section(𝐓) > 0.0
    end
end

@doc raw"""
```
expansion_coefficients(𝐓::AbstractTransitionMatrix{CT, N}, λ) where {CT, N}
```

Calculate the expansion coefficients from an arbitrary T-Matrix, using Bi & Yang (2014), Eqs. (24)–(74).

Parameters:

- `𝐓`: The precalculated T-Matrix of a scatterer.
- `λ`: The wavelength.

Keyword arguments:

- `full`: Whether to return the full expansion coefficients (`β₃` to `β₆`). Default to `false`.
"""
function expansion_coefficients(𝐓::AbstractTransitionMatrix{CT, N}, λ;
        full = false, dist::AbstractDistribution = SerialDistribution()) where {CT, N}
    Cˢᶜᵃ = Float64(scattering_cross_section(𝐓, λ))
    λ = Float64(λ)

    # Streaming Bi & Yang (2014) contraction over full signed k ∈ (-2N):(2N)
    # with O(N³) per-worker B buffers and BLAS GEMM D-accumulation
    # (adapted from Guanglang Xu (2026), MIT License).
    M = N * (N + 2)
    F = Array{ComplexF64}(undef, M, M, 4)

    @debug "Calculating T..."
    Threads.@threads for n in 1:N
        @inbounds for m in (-n):n
            i = n * (n + 1) + m
            for n′ in 1:N, m′ in (-n′):n′
                j = n′ * (n′ + 1) + m′
                t11 = 𝐓[m, n, m′, n′, 1, 1]
                t12 = 𝐓[m, n, m′, n′, 1, 2]
                t21 = 𝐓[m, n, m′, n′, 2, 1]
                t22 = 𝐓[m, n, m′, n′, 2, 2]
                F[i, j, 1] = t11 + t12 + t21 + t22
                F[i, j, 2] = t11 + t12 - t21 - t22

                u11 = 𝐓[-m, n, -m′, n′, 1, 1]
                u12 = 𝐓[-m, n, -m′, n′, 1, 2]
                u21 = 𝐓[-m, n, -m′, n′, 2, 1]
                u22 = 𝐓[-m, n, -m′, n′, 2, 2]
                F[i, j, 3] = u11 - u12 - u21 + u22
                F[i, j, 4] = u11 - u12 + u21 - u22
            end
        end
    end

    phases = [(1.0im)^(i & 3) for i in (-N):N]
    inv_sqrt = [inv(√(Float64(2n + 1))) for n in 1:N]

    tid_offset = VERSION >= v"1.11" ? Threads.nthreads(:interactive) : 0
    nthreads = Threads.nthreads()

    @debug "Calculating B and D (streaming)..."
        worker_bytes = sizeof(ComplexF64) *
                       ((4N + 1) * N * (2N + 1) * 4 + N * N * (2N + 1) * 8 +
                        N * (2N + 1) + 4N + (4N + 1) * N)
        max_workers_by_mem = max(1, fld(512 * 1024 * 1024, max(1, worker_bytes)))
        my_Js = dist_cyclic_indices(0:(2N), dist)
        concurrency = max(1, min(nthreads, length(my_Js), max_workers_by_mem))
        Dpartials = [zeros(ComplexF64, N, N, 2N + 1, 8) for _ in 1:concurrency]
        jobs = Channel{Int}(max(1, length(my_Js)))
        for J in my_Js
            put!(jobs, J)
        end
        close(jobs)

        @sync for worker in 1:concurrency
            let worker = worker
                StableTasks.@spawnat worker + tid_offset begin
                    local B = zeros(ComplexF64, 4N + 1, N, 2N + 1, 4)
                    local C = zeros(ComplexF64, N, 2N + 1)
                    local A = zeros(ComplexF64, N, 4)
                    local Ybuf = Matrix{ComplexF64}(undef, 4N + 1, N)
                    local wbuf = Vector{Float64}(undef, 2N + 2)
                    local ss_loc = [√(Float64(2n + 1)) for n in 1:N]
                    local D_w = Dpartials[worker]

                    for J in jobs
                        fill!(B, zero(ComplexF64))
                        for n in max(1, J - N):N
                            npr = max(1, abs(n - J)):min(n + J, N)
                            mr = max(-n, 1 - J):min(n, 1 + J)
                            # Vectorized C[n′, m]: cg(n, m, J, 1-m, n′) * phases[n′-n] / √(2n′+1)
                            # Notice √(2n′+1) cancels inv_sqrt[n′] identically!
                            sgn_c = isodd(n - J + 1) ? -1.0 : 1.0
                            @inbounds for m in mr
                                mi = m + N + 1
                                for n′ in npr
                                    C[n′, mi] = zero(ComplexF64)
                                end
                                lo2, hi2 = wig3jj_all_j3!(wbuf, 2n, 2J, 2m, 2 * (1 - m))
                                lo2 > hi2 && continue
                                lo = lo2 >> 1
                                hi = min(hi2 >> 1, N)
                                for n′ in max(first(npr), lo):hi
                                    C[n′, mi] = (sgn_c * wbuf[n′ - lo + 1]) * phases[n′ - n + N + 1]
                                end
                            end
                            ni = n * (n + 1)
                            @inbounds for k in (-J):J
                                for n′ in npr
                                    A[n′, 1] = zero(ComplexF64)
                                    A[n′, 2] = zero(ComplexF64)
                                    A[n′, 3] = zero(ComplexF64)
                                    A[n′, 4] = zero(ComplexF64)
                                end
                                # Vectorized A[n′, 1:4] via wig3jj_all_j3! across ALL n′!
                                m1_lo = max(-n, -N - k)
                                m1_hi = min(n, N - k)
                                for m₁ in m1_lo:m1_hi
                                    lo2, hi2 = wig3jj_all_j3!(wbuf, 2n, 2J, 2m₁, 2k)
                                    lo2 > hi2 && continue
                                    lo = lo2 >> 1
                                    hi = min(hi2 >> 1, last(npr))
                                    n′_lo = max(first(npr), lo)
                                    n′_lo > hi && continue
                                    sgn_a = isodd(n - J + m₁ + k) ? -1.0 : 1.0
                                    idx_i = ni + m₁
                                    m1k = m₁ + k
                                    for n′ in n′_lo:hi
                                        cg = sgn_a * ss_loc[n′] * wbuf[n′ - lo + 1]
                                        idx_j = n′ * (n′ + 1) + m1k
                                        A[n′, 1] += cg * F[idx_i, idx_j, 1]
                                        A[n′, 2] += cg * F[idx_i, idx_j, 2]
                                        A[n′, 3] += cg * F[idx_i, idx_j, 3]
                                        A[n′, 4] += cg * F[idx_i, idx_j, 4]
                                    end
                                end
                                ki = k + 2N + 1
                                for m in mr
                                    b1 = zero(ComplexF64)
                                    b2 = zero(ComplexF64)
                                    b3 = zero(ComplexF64)
                                    b4 = zero(ComplexF64)
                                    mi = m + N + 1
                                    for n′ in npr
                                        c = C[n′, mi]
                                        b1 += c * A[n′, 1]
                                        b2 += c * A[n′, 2]
                                        b3 += c * A[n′, 3]
                                        b4 += c * A[n′, 4]
                                    end
                                    B[ki, n, mi, 1] = b1
                                    B[ki, n, mi, 2] = b2
                                    B[ki, n, mi, 3] = b3
                                    B[ki, n, mi, 4] = b4
                                end
                            end
                        end

                        # Accumulate conj(Xᵀ * conj(Y)) = X' * Y via BLAS GEMM, then
                        # conjugate D once at the end (avoids temporary conj.(Y) allocations).
                        kr = (2N + 1 - J):(2N + 1 + J)
                        len_k = 2J + 1
                        weight = ComplexF64(2J + 1)
                        for m in (-N):N
                            abs(m - 1) > J && continue
                            nr = max(1, abs(m), J - N):N
                            isempty(nr) && continue
                            mi = m + N + 1
                            for (dest, ch) in ((1, 3), (2, 2), (3, 1))
                                X = @view B[kr, nr, mi, ch]
                                mul!(view(D_w, nr, nr, mi, dest), adjoint(X), X, weight,
                                    one(ComplexF64))
                            end
                            mp = 2 - m
                            abs(mp) > N && continue
                            npr = max(1, abs(mp), J - N):N
                            isempty(npr) && continue
                            mpi = mp + N + 1
                            len_np = length(npr)
                            Yv = @view Ybuf[1:len_k, 1:len_np]
                            for (dest, left, right) in ((4, 1, 3), (5, 4, 2), (6, 3, 1),
                                                        (7, 2, 3), (8, 1, 4))
                                X = @view B[kr, nr, mi, left]
                                @inbounds for (jj, n′) in enumerate(npr)
                                    for kk in 1:len_k
                                        Yv[kk, jj] = B[2N + 2 + J - kk, n′, mpi, right]
                                    end
                                end
                                mul!(view(D_w, nr, npr, mi, dest), adjoint(X), Yv, weight,
                                    one(ComplexF64))
                            end
                        end
                    end
                end
            end
        end

        D = Dpartials[1]
        for worker in 2:concurrency
            D .+= Dpartials[worker]
        end
        dist_allreduce!(D, +, dist)
        conj!(D)

        @debug "Calculating g..."
        h_const = λ^2 / (Cˢᶜᵃ * 4 * π)
        ss = [√(Float64(2n + 1)) for n in 1:N]
        g_rows = [zeros(ComplexF64, 8, 2N + 1) for _ in 1:N]

        Threads.@threads for n in 1:N
            gn = g_rows[n]
            ssn = ss[n]
            w1 = Vector{Float64}(undef, 2N + 2)
            w2 = Vector{Float64}(undef, 2N + 2)
            wm = Vector{Float64}(undef, 2N + 2)
            sm = zeros(ComplexF64, 8, 2N + 1)

            @inbounds for n′ in 1:N
                l_lo = abs(n - n′)
                l_hi = n + n′
                ssnp = ss[n′]
                ratio_s = ssn / ssnp
                for l in l_lo:l_hi
                    li = l + 1
                    for ch in 1:8
                        sm[ch, li] = zero(ComplexF64)
                    end
                end

                # cg(n, 1, l, 0, n′) = (-1)^(n′ + 1) * ss[n′] * wig3jj(2n, 2n′, 2l, 2, -2, 0)
                lo1, hi1 = wig3jj_all_j3!(w1, 2n, 2n′, 2, -2)
                l1_lo = lo1 >> 1
                sgn1 = isodd(n′ + 1) ? -1.0 : 1.0

                mlim = min(n, n′)
                for m in (-mlim):mlim
                    mi = m + N + 1
                    d1 = D[n, n′, mi, 1]
                    d2 = D[n, n′, mi, 2]
                    d3 = D[n, n′, mi, 3]
                    (iszero(d1) && iszero(d2) && iszero(d3)) && continue
                    lom, him = wig3jj_all_j3!(wm, 2n, 2n′, 2m, -2m)
                    lom > him && continue
                    lm_lo = lom >> 1
                    lm_hi = him >> 1
                    fac = (isodd(n′ + m) ? -1.0 : 1.0) * ssnp
                    c1 = fac * d1; c2 = fac * d2; c3 = fac * d3
                    for l in lm_lo:lm_hi
                        w = wm[l - lm_lo + 1]
                        li = l + 1
                        sm[1, li] += w * c1
                        sm[2, li] += w * c2
                        sm[3, li] += w * c3
                    end
                end

                for l in l_lo:l_hi
                    cg1 = (lo1 <= 2l <= hi1) ? (sgn1 * ssnp * w1[l - l1_lo + 1]) : 0.0
                    hc1 = (2l + 1) * h_const * ratio_s * cg1
                    parity = isodd(n + n′ + l) ? -1.0 : 1.0
                    li = l + 1
                    gn[1, li] += hc1 * sm[1, li]
                    gn[2, li] += hc1 * parity * sm[2, li]
                    gn[3, li] += hc1 * sm[3, li]
                end

                if l_hi >= 2
                    lo2, hi2 = wig3jj_all_j3!(w2, 2n, 2n′, -2, -2)
                    l2_lo = lo2 >> 1
                    for m in max(-n, -n′ + 2):min(n, n′ + 2)
                        mi = m + N + 1
                        d4 = D[n, n′, mi, 4]; d5 = D[n, n′, mi, 5]
                        d6 = D[n, n′, mi, 6]; d7 = D[n, n′, mi, 7]; d8 = D[n, n′, mi, 8]
                        (iszero(d4) && iszero(d5) && iszero(d6) && iszero(d7) && iszero(d8)) && continue
                        lom, him = wig3jj_all_j3!(wm, 2n, 2n′, -2m, 2m - 4)
                        lom > him && continue
                        lm_base = lom >> 1
                        lm_lo = max(2, lm_base)
                        lm_hi = him >> 1
                        fac = (isodd(n′ - m) ? -1.0 : 1.0) * ssnp
                        c4 = fac * d4; c5 = fac * d5; c6 = fac * d6; c7 = fac * d7; c8 = fac * d8
                        for l in lm_lo:lm_hi
                            w = wm[l - lm_base + 1]
                            li = l + 1
                            sm[4, li] += w * c4
                            sm[5, li] += w * c5
                            sm[6, li] += w * c6
                            sm[7, li] += w * c7
                            sm[8, li] += w * c8
                        end
                    end
                    for l in max(2, l_lo):l_hi
                        cg1 = (lo1 <= 2l <= hi1) ? (sgn1 * ssnp * w1[l - l1_lo + 1]) : 0.0
                        cg2 = (lo2 <= 2l <= hi2) ? (sgn1 * ssnp * w2[l - l2_lo + 1]) : 0.0
                        h_val = (2l + 1) * h_const * ratio_s
                        hc1 = h_val * cg1
                        hc2 = h_val * cg2
                        parity = isodd(n + n′ + l) ? -1.0 : 1.0
                        li = l + 1
                        gn[4, li] += hc2 * sm[4, li]
                        gn[5, li] += hc2 * parity * sm[5, li]
                        gn[6, li] += hc2 * sm[6, li]
                        gn[7, li] -= hc1 * sm[7, li]
                        gn[8, li] -= hc1 * parity * sm[8, li]
                    end
                end
            end
        end

        g = g_rows[1]
        for n in 2:N
            g .+= g_rows[n]
        end

        α₁ = OffsetArray([0.5 * real(g[1, i] + 2g[2, i] + g[3, i]) for i in 1:(2N + 1)], 0:(2N))
        α₂ = OffsetArray([real(g[4, i] + g[5, i]) for i in 1:(2N + 1)], 0:(2N))
        α₃ = OffsetArray([real(g[4, i] - g[5, i]) for i in 1:(2N + 1)], 0:(2N))
        α₄ = OffsetArray([0.5 * real(g[1, i] - 2g[2, i] + g[3, i]) for i in 1:(2N + 1)], 0:(2N))
        β₁ = OffsetArray([real(g[7, i] + g[8, i]) for i in 1:(2N + 1)], 0:(2N))
        β₂ = OffsetArray([imag(g[7, i] - g[8, i]) for i in 1:(2N + 1)], 0:(2N))
        if full
            β₃ = OffsetArray([-imag(g[7, i] + g[8, i]) for i in 1:(2N + 1)], 0:(2N))
            β₄ = OffsetArray([-imag(g[4, i]) for i in 1:(2N + 1)], 0:(2N))
            β₅ = OffsetArray([0.5 * real(g[1, i] - g[3, i]) for i in 1:(2N + 1)], 0:(2N))
            β₆ = OffsetArray([real(g[7, i] - g[8, i]) for i in 1:(2N + 1)], 0:(2N))
            return α₁, α₂, α₃, α₄, β₁, β₂, β₃, β₄, β₅, β₆
        else
            return α₁, α₂, α₃, α₄, β₁, β₂
        end
end

@doc raw"""
```
asymmetry_parameter(𝐓, λ)
```

Calculate the asymmetry parameter from the given transition matrix, using Mishchenko et al. (2002), Eq. (4.92):

```math
\langle\cos\Theta\rangle=\frac{\alpha_1^1}{3}
```

"""
function asymmetry_parameter(𝐓::AbstractTransitionMatrix, λ)
    α₁, _ = expansion_coefficients(𝐓, λ)
    return α₁[1] / 3
end

@doc raw"""
```
scattering_matrix(𝐓, λ, θs; full = false)
```

Calculate expansion coefficients first and then calculate scattering matrix elements.
When `full = true`, returns all 10 independent elements
`[F₁₁, F₁₂, F₁₃, F₁₄, F₂₂, F₂₃, F₂₄, F₃₃, F₃₄, F₄₄]` including the chiral blocks.

Parameters:

- `𝐓`: The transition matrix.
- `λ`: The wavelength.
- `θs`: The scattering angles to be evaluated in degrees.
- `full`: Include the 4 chiral elements `F₁₃, F₁₄, F₂₃, F₂₄`. Default to `false`.
"""
function scattering_matrix(𝐓::AbstractTransitionMatrix, λ, θs::AbstractVector;
        full::Bool = false)
    # Preserve keyword-free dispatch to specialized O(N³) AxisymmetricTransitionMatrix path
    coeffs = full ? expansion_coefficients(𝐓, λ; full = true) : expansion_coefficients(𝐓, λ)
    return scattering_matrix(coeffs..., θs)
end

@doc raw"""
```
scattering_matrix(α₁, α₂, α₃, α₄, β₁, β₂, θs)
```

Calculate the scatterering matrix elements from the given expansion coefficients.

Parameters:

- `α₁`, `α₂`, `α₃`, `α₄`, `β₁`, `β₂`: The precalculated expansion coefficients.
- `θs`: The scattering angles to be evaluated in degrees.
"""
function scattering_matrix(α₁, α₂, α₃, α₄, β₁, β₂, θs::AbstractVector)
    lmax = length(α₁) - 1
    Nθ = length(θs)

    F = zeros(Nθ, 6)
    Nθ == 0 && return F
    lmax >= 2 || error("Error: sₘₐₓ < max(|m|, |n|)")
    ntasks = min(Threads.nthreads(), Nθ)
    chunk = cld(Nθ, ntasks)

    @sync for task in 1:ntasks
        first = (task - 1) * chunk + 1
        last = min(task * chunk, Nθ)
        let first = first, last = last
            Threads.@spawn begin
                d₀₀_buf = zeros(lmax + 1)
                d₂₂_buf = zeros(lmax - 1)
                d₂₋₂_buf = zeros(lmax - 1)
                d₀₂_buf = zeros(lmax - 1)

                for i in first:last
                    θ = deg2rad(θs[i])
                    _wigner_d_recursion_core!(d₀₀_buf, 0, 0, lmax, θ)
                    _wigner_d_recursion_core!(d₂₂_buf, 2, 2, lmax, θ)
                    _wigner_d_recursion_core!(d₂₋₂_buf, 2, -2, lmax, θ)
                    _wigner_d_recursion_core!(d₀₂_buf, 0, 2, lmax, θ)

                    F₁₁ = 0.0
                    F₂₂₊₃₃ = 0.0
                    F₂₂₋₃₃ = 0.0
                    F₄₄ = 0.0
                    F₁₂ = 0.0
                    F₃₄ = 0.0

                    @inbounds for l in 0:lmax
                        d₀₀ = d₀₀_buf[l + 1]
                        F₁₁ += α₁[l] * d₀₀
                        F₄₄ += α₄[l] * d₀₀
                    end
                    @inbounds for l in 2:lmax
                        idx = l - 1
                        d₂₂ = d₂₂_buf[idx]
                        d₂₋₂ = d₂₋₂_buf[idx]
                        d₀₂ = d₀₂_buf[idx]
                        F₂₂₊₃₃ += (α₂[l] + α₃[l]) * d₂₂
                        F₂₂₋₃₃ += (α₂[l] - α₃[l]) * d₂₋₂
                        F₁₂ -= β₁[l] * d₀₂
                        F₃₄ -= β₂[l] * d₀₂
                    end
                    F₂₂ = (F₂₂₊₃₃ + F₂₂₋₃₃) / 2
                    F₃₃ = F₂₂₊₃₃ - F₂₂

                    F[i, 1] = F₁₁
                    F[i, 2] = F₁₂
                    F[i, 3] = F₂₂
                    F[i, 4] = F₃₃
                    F[i, 5] = F₃₄
                    F[i, 6] = F₄₄
                end
            end
        end
    end

    return F
end

@doc raw"""
```
scattering_matrix(α₁, α₂, α₃, α₄, β₁, β₂, β₃, β₄, β₅, β₆, θs)
```

Calculate all 10 independent scatterering matrix elements (`F₁₁`, `F₁₂`, `F₁₃`, `F₁₄`, `F₂₂`, `F₂₃`, `F₂₄`, `F₃₃`, `F₃₄`, `F₄₄`) from the given expansion coefficients.

The scattering matrix can be expressed as:

```math
\mathbf{F}=\left[\begin{array}{cccc}
F_{11} & F_{12} & F_{13} & F_{14} \\
F_{12} & F_{22} & F_{23} & F_{24} \\
-F_{13} & -F_{23} & F_{33} & F_{34} \\
F_{14} & F_{24} & -F_{34} & F_{44}
\end{array}\right]
```

Parameters:

- `α₁`, `α₂`, `α₃`, `α₄`, `β₁`, `β₂`, `β₃`, `β₄`, `β₅`, `β₆`: The precalculated expansion coefficients.
- `θs`: The scattering angles to be evaluated in degrees.
"""
function scattering_matrix(α₁, α₂, α₃, α₄, β₁, β₂, β₃, β₄, β₅, β₆, θs::AbstractVector)
    lmax = length(α₁) - 1
    Nθ = length(θs)

    F = zeros(Nθ, 10)
    Nθ == 0 && return F
    lmax >= 2 || error("Error: sₘₐₓ < max(|m|, |n|)")
    ntasks = min(Threads.nthreads(), Nθ)
    chunk = cld(Nθ, ntasks)

    @sync for task in 1:ntasks
        first = (task - 1) * chunk + 1
        last = min(task * chunk, Nθ)
        let first = first, last = last
            Threads.@spawn begin
                d₀₀_buf = zeros(lmax + 1)
                d₂₂_buf = zeros(lmax - 1)
                d₂₋₂_buf = zeros(lmax - 1)
                d₀₂_buf = zeros(lmax - 1)
                d₂₀_buf = zeros(lmax - 1)

                for i in first:last
                    θ = deg2rad(θs[i])
                    _wigner_d_recursion_core!(d₀₀_buf, 0, 0, lmax, θ)
                    _wigner_d_recursion_core!(d₂₂_buf, 2, 2, lmax, θ)
                    _wigner_d_recursion_core!(d₂₋₂_buf, 2, -2, lmax, θ)
                    _wigner_d_recursion_core!(d₀₂_buf, 0, 2, lmax, θ)
                    _wigner_d_recursion_core!(d₂₀_buf, 2, 0, lmax, θ)

                    F₁₁ = 0.0
                    F₂₂₊₃₃ = 0.0
                    F₂₂₋₃₃ = 0.0
                    F₄₄ = 0.0
                    F₁₂ = 0.0
                    F₃₄ = 0.0
                    F₁₃ = 0.0
                    F₂₃ = 0.0
                    F₁₄ = 0.0
                    F₂₄ = 0.0

                    @inbounds for l in 0:lmax
                        d₀₀ = d₀₀_buf[l + 1]
                        F₁₁ += α₁[l] * d₀₀
                        F₄₄ += α₄[l] * d₀₀
                        F₁₄ += β₅[l] * d₀₀
                    end
                    @inbounds for l in 2:lmax
                        idx = l - 1
                        d₂₂ = d₂₂_buf[idx]
                        d₂₋₂ = d₂₋₂_buf[idx]
                        d₀₂ = d₀₂_buf[idx]
                        d₂₀ = d₂₀_buf[idx]
                        F₂₂₊₃₃ += (α₂[l] + α₃[l]) * d₂₂
                        F₂₂₋₃₃ += (α₂[l] - α₃[l]) * d₂₋₂
                        F₁₂ -= β₁[l] * d₀₂
                        F₃₄ -= β₂[l] * d₀₂
                        F₁₃ -= β₃[l] * d₀₂
                        F₂₃ += β₄[l] * d₂₂
                        F₂₄ -= β₆[l] * d₂₀
                    end
                    F₂₂ = (F₂₂₊₃₃ + F₂₂₋₃₃) / 2
                    F₃₃ = F₂₂₊₃₃ - F₂₂

                    F[i, 1] = F₁₁
                    F[i, 2] = F₁₂
                    F[i, 3] = F₁₃
                    F[i, 4] = F₁₄
                    F[i, 5] = F₂₂
                    F[i, 6] = F₂₃
                    F[i, 7] = F₂₄
                    F[i, 8] = F₃₃
                    F[i, 9] = F₃₄
                    F[i, 10] = F₄₄
                end
            end
        end
    end

    return F
end

@testitem "Can calculate full scattering matrix" begin
    s = Spheroid(1.0, 2.0, complex(1.311))
    λ = 2π
    𝐓 = transition_matrix(s, λ)
    T = TransitionMatrix{ComplexF64, size(𝐓, 2), typeof(𝐓)}(𝐓)
    coeffs = expansion_coefficients(T, λ; full = true)
    θs = collect(0:180)
    𝐅 = scattering_matrix(coeffs..., θs)

    @test size(𝐅) == (181, 10)
end

@testitem "expansion_coefficients preserves |k| > N modes and matches 10-element chiral Euler average" begin
    using Rotations: RotZYZ
    using TransitionMatrices: OffsetArray, gausslegendre, TransitionMatrix, Spheroid,
                              transition_matrix, rotate, expansion_coefficients,
                              scattering_matrix, scattering_cross_section,
                              amplitude_matrix, phase_matrix

    # 1. Pure |k| = |m′ - m| = 4 > N = 2 coupling must not be truncated
    N = 2
    arr1 = OffsetArray(zeros(ComplexF64, 2N + 1, N, 2N + 1, N, 2, 2),
        (-N):N, 1:N, (-N):N, 1:N, 1:2, 1:2)
    arr1[-2, 2, 2, 2, 1, 1] = 0.2 + 0.1im
    arr1[2, 2, -2, 2, 1, 1] = 0.2 + 0.1im
    T_k4 = TransitionMatrix{ComplexF64, N, typeof(arr1)}(arr1)
    c_k4 = expansion_coefficients(T_k4, 2π; full = true)
    @test isapprox(c_k4[1][0], 1.0; atol = 1e-13)

    # 2. General reciprocal chiral T-matrix (with |k|=3,4 and nonzero TE-TM coupling)
    #    must match independent numerical Euler-angle averaging on all 10 F elements
    arr = OffsetArray(zeros(ComplexF64, 2N + 1, N, 2N + 1, N, 2, 2),
        (-N):N, 1:N, (-N):N, 1:N, 1:2, 1:2)
    set_recip!(A, m, n, mp, np, p, q, val) = begin
        A[m, n, mp, np, p, q] = val
        A[-mp, np, -m, n, q, p] = ((-1)^(m + mp)) * val
    end
    for m in (-1):1
        set_recip!(arr, m, 1, m, 1, 1, 1, -0.25 + 0.10im)
        set_recip!(arr, m, 1, m, 1, 2, 2, -0.18 + 0.14im)
        set_recip!(arr, m, 1, m, 1, 1, 2, 0.11 + 0.07im)
    end
    for m in (-2):2
        set_recip!(arr, m, 2, m, 2, 1, 1, -0.12 + 0.05im)
        set_recip!(arr, m, 2, m, 2, 2, 2, -0.09 + 0.06im)
        set_recip!(arr, m, 2, m, 2, 1, 2, 0.04 - 0.05im)
    end
    set_recip!(arr, -2, 2, 2, 2, 1, 1, 0.15 + 0.08im)
    set_recip!(arr, -2, 2, 2, 2, 1, 2, -0.07 + 0.09im)
    set_recip!(arr, -1, 1, 2, 2, 1, 2, 0.06 + 0.04im)
    set_recip!(arr, 0, 1, 2, 2, 2, 1, -0.05 + 0.03im)

    T = TransitionMatrix{ComplexF64, N, typeof(arr)}(arr)
    λ = 2π
    Csca = scattering_cross_section(T, λ)
    θs_deg = [30.0, 60.0, 120.0, 150.0]
    F_ana = scattering_matrix(expansion_coefficients(T, λ; full = true)..., θs_deg)

    Nα, Nβ, Nγ = 10, 10, 10
    xs, ws = gausslegendre(Nβ)
    βs = acos.(xs)
    αs = [(j - 0.5) * 2π / Nα for j in 1:Nα]
    γs = [(j - 0.5) * 2π / Nγ for j in 1:Nγ]
    pairs = [(1, 1), (1, 2), (1, 3), (1, 4), (2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (4, 4)]
    for (idx, θ_deg) in enumerate(θs_deg)
        θ = deg2rad(θ_deg)
        Z_avg = zeros(4, 4)
        for α in αs, (β, wβ) in zip(βs, ws), γ in γs
            Tr = rotate(T, RotZYZ(α, β, γ))
            S = amplitude_matrix(Tr, 0.0, 0.0, θ, 0.0; λ = λ)
            Z_avg .+= (wβ / (2 * Nα * Nγ)) .* phase_matrix(S)
        end
        F_num = (4π / Csca) .* Z_avg
        for (k, (i, j)) in enumerate(pairs)
            @test isapprox(F_ana[idx, k], F_num[i, j]; atol = 1e-12)
        end
    end

    # 3. Rotation invariance: rotated axisymmetric T matches axisymmetric expansion_coefficients
    s = Spheroid(2.0, 1.0, complex(1.5, 0.02))
    T_axi = transition_matrix(s, λ, 6, 24)
    T_rot = rotate(T_axi, RotZYZ(0.3, 0.7, 0.5))
    for (a, b) in zip(expansion_coefficients(T_axi, λ), expansion_coefficients(T_rot, λ))
        @test isapprox(a, b; atol = 1e-12)
    end
end

@testitem "Real 3D chiral enantiomers (helical cluster and GaussianRandomSphere)" begin
    using Rotations: RotZYZ
    using TransitionMatrices: SVector, MieTransitionMatrix, GaussianRandomSphere,
                              SurfaceIntegral, transition_matrix, cluster_transition_matrix,
                              expansion_coefficients, scattering_matrix,
                              scattering_cross_section, extinction_cross_section,
                              asymmetry_parameter

    # 1. Helical 4-sphere chiral cluster (L vs mirror-reflected R across z = 0)
    λ_cl = π  # k = 2.0 for strong chiral signal
    pos_L = [SVector(0.0, 0.0, 0.0), SVector(0.95, 0.0, 0.0),
             SVector(0.95, 0.95, 0.45), SVector(0.15, 1.05, 1.25)]
    pos_R = [SVector(p[1], p[2], -p[3]) for p in pos_L]
    rads = [0.38, 0.44, 0.34, 0.41]
    m_cl = 1.55 + 0.02im
    Ts = [MieTransitionMatrix{ComplexF64, 5}(2π * r / λ_cl, m_cl) for r in rads]

    T_L = cluster_transition_matrix(Ts, pos_L, λ_cl, 8; linear_solver = :lu)
    T_R = cluster_transition_matrix(Ts, pos_R, λ_cl, 8; linear_solver = :lu)

    # Achiral scalars are identical between enantiomers
    @test isapprox(scattering_cross_section(T_L, λ_cl), scattering_cross_section(T_R, λ_cl); rtol = 1e-12)
    @test isapprox(extinction_cross_section(T_L, λ_cl), extinction_cross_section(T_R, λ_cl); rtol = 1e-12)
    @test isapprox(asymmetry_parameter(T_L, λ_cl), asymmetry_parameter(T_R, λ_cl); rtol = 1e-12)

    cL = expansion_coefficients(T_L, λ_cl; full = true)
    cR = expansion_coefficients(T_R, λ_cl; full = true)
    # Even coefficients α₁..α₄, β₁..β₂ are identical; chiral β₃..β₆ are non-zero and flip sign
    for i in 1:6
        @test maximum(abs, cL[i] .- cR[i]) / max(1e-15, maximum(abs, cL[i])) < 1e-11
    end
    for i in 7:10
        @test maximum(abs, cL[i]) > 5e-5
        @test maximum(abs, cL[i] .+ cR[i]) / maximum(abs, cL[i]) < 1e-10
    end

    # Full 10-element scattering_matrix(..., full = true):
    # columns = [F₁₁, F₁₂, F₁₃, F₁₄, F₂₂, F₂₃, F₂₄, F₃₃, F₃₄, F₄₄]
    θs = collect(0.0:15.0:180.0)
    FL = scattering_matrix(T_L, λ_cl, θs; full = true)
    FR = scattering_matrix(T_R, λ_cl, θs; full = true)
    @test size(FL) == (length(θs), 10)
    for col in (1, 2, 5, 8, 9, 10)  # achiral blocks invariant
        @test maximum(abs, FL[:, col] .- FR[:, col]) / max(1e-15, maximum(abs, FL[:, col])) < 1e-11
    end
    for col in (3, 4, 6, 7)         # chiral blocks F₁₃, F₁₄, F₂₃, F₂₄ flip sign (racemic sum = 0)
        @test maximum(abs, FL[:, col]) > 5e-5
        @test maximum(abs, FL[:, col] .+ FR[:, col]) / maximum(abs, FL[:, col]) < 1e-10
    end

    # 3D rigid rotation preserves ALL 10 coefficients including chiral β₃..β₆ signs
    rot = RotZYZ(0.6, 1.1, -0.4)
    T_L_rot = cluster_transition_matrix(Ts, [rot * p for p in pos_L], λ_cl, 8; linear_solver = :lu)
    cL_rot = expansion_coefficients(T_L_rot, λ_cl; full = true)
    for i in 1:10
        @test maximum(abs, cL_rot[i] .- cL[i]) / maximum(abs, cL[i]) < 1e-10
    end

    # 2. Chiral single-particle GaussianRandomSphere via SurfaceIntegral (mirror z -> -z)
    λ_g = 2π / 2.0
    triplets_L = [(2, 1, 0.8), (2, -2, -0.7), (3, 2, 0.7), (3, -1, 0.6), (3, 3, -0.6)]
    triplets_R = [(ℓ, ord, isodd(ℓ - abs(ord)) ? -val : val) for (ℓ, ord, val) in triplets_L]
    grs_L = GaussianRandomSphere(1.0, 0.18, triplets_L, 1.5 + 0.02im)
    grs_R = GaussianRandomSphere(1.0, 0.18, triplets_R, 1.5 + 0.02im)
    slv_sie = SurfaceIntegral(4; subdivisions = 2, node_order = 3, public_order = 6,
        near_order = 6, radiation_order = 6, linear_solver = :lu)
    cgL = expansion_coefficients(transition_matrix(grs_L, λ_g, slv_sie), λ_g; full = true)
    cgR = expansion_coefficients(transition_matrix(grs_R, λ_g, slv_sie), λ_g; full = true)
    for i in 7:10
        @test maximum(abs, cgL[i]) > 1e-5
        @test maximum(abs, cgL[i] .+ cgR[i]) / maximum(abs, cgL[i]) < 1e-10
    end
end
