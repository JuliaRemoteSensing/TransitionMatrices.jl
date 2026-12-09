# ── GPU / KA Acceleration for IITM (U-matrix assembly + Single-LU Riccati step) ─

# 1. Assemble 3L × 3L shell matrix 𝐔_dev on GPU from pre-uploaded angular tables
#    P_tab, T_tab, D_tab (Nϑ × L, scaled by A[n] and a½[n]) and shell Fourier
#    coefficients coeff_ε, coeff_εinv ((4nₘₐₓ+1 or 1) × Nϑ).
@kernel function _ka_iitm_assemble_U_kernel!(U_dev, @Const(P_tab), @Const(T_tab),
        @Const(D_tab), @Const(degs), @Const(ords),
        @Const(coeff_ε), @Const(coeff_εinv), @Const(w_ϑ),
        scale_fac::FT, freq_offset::Int32, sym::Bool,
        n_theta::Int32, is_axisym::Bool) where {FT <: AbstractFloat}
    p, q = @index(Global, NTuple)
    CT = Complex{FT}
    @inbounds begin
        n = degs[p]; m = ords[p]
        np = degs[q]; mp = ords[q]
        sig = iseven(m + mp) ? one(FT) : -one(FT)
        c = sym ? (iseven(n + m + np + mp) ? FT(2) : zero(FT)) : one(FT)
        ct = sym ? (FT(2) - c) : one(FT)
        fidx = is_axisym ? Int32(1) : (mp - m + freq_offset)

        u_diag = zero(CT)
        u_off = zero(CT)
        u_33 = zero(CT)
        for i in Int32(1):n_theta
            wi = w_ϑ[i]
            pp = P_tab[i, p]; pq = P_tab[i, q]
            tp = T_tab[i, p]; tq = T_tab[i, q]
            dp = D_tab[i, p]; dq = D_tab[i, q]
            cε = wi * coeff_ε[fidx, i]
            cεi = wi * coeff_εinv[fidx, i]
            u_diag += cε * (pp * pq + tp * tq)
            u_off += cε * (pp * tq + tp * pq)
            u_33 += cεi * (dp * dq)
        end

        fac = scale_fac * sig
        ud = (fac * c) * u_diag
        uo = (fac * ct) * (Complex{FT}(zero(FT), one(FT)) * u_off)
        u3 = (fac * c) * u_33

        r1 = Int32(3) * p - Int32(2)
        c1 = Int32(3) * q - Int32(2)
        U_dev[r1, c1] = ud
        U_dev[r1, c1 + Int32(1)] = -uo
        U_dev[r1, c1 + Int32(2)] = zero(CT)
        U_dev[r1 + Int32(1), c1] = uo
        U_dev[r1 + Int32(1), c1 + Int32(1)] = ud
        U_dev[r1 + Int32(1), c1 + Int32(2)] = zero(CT)
        U_dev[r1 + Int32(2), c1] = zero(CT)
        U_dev[r1 + Int32(2), c1 + Int32(1)] = zero(CT)
        U_dev[r1 + Int32(2), c1 + Int32(2)] = u3
    end
end

# 2. Diagonal order-balancing rescale of 2L × 2L T_dev in place: T[i,j] = (T[i,j] * si) * sj
#    Sequential multiplication + exact-zero guard avoids si*sj overflow -> 0*Inf = NaN in Float32.
@kernel function _ka_iitm_rescale_T_kernel!(T_dev, @Const(s_ratio), @Const(degs))
    i, j = @index(Global, NTuple)
    @inbounds begin
        si = s_ratio[degs[i]]
        sj = s_ratio[degs[j]]
        r1 = Int32(2) * i - Int32(1)
        c1 = Int32(2) * j - Int32(1)
        v11 = T_dev[r1, c1]
        v21 = T_dev[r1 + Int32(1), c1]
        v12 = T_dev[r1, c1 + Int32(1)]
        v22 = T_dev[r1 + Int32(1), c1 + Int32(1)]
        T_dev[r1, c1] = iszero(v11) ? v11 : (v11 * si) * sj
        T_dev[r1 + Int32(1), c1] = iszero(v21) ? v21 : (v21 * si) * sj
        T_dev[r1, c1 + Int32(1)] = iszero(v12) ? v12 : (v12 * si) * sj
        T_dev[r1 + Int32(1), c1 + Int32(1)] = iszero(v22) ? v22 : (v22 * si) * sj
    end
end

# 3. Build R_dev = I - w*U*G, wUJ_dev = w*U*J̃, wUH_dev = w*U*H̃ in ONE pass (ndrange = (3L, L))
@kernel function _ka_iitm_build_R_wU_kernel!(R_dev, wUJ_dev, wUH_dev,
        @Const(U_dev), @Const(J_vec), @Const(H_vec), @Const(G_vec),
        @Const(s_curr), @Const(degs), wri::FT) where {FT <: AbstractFloat}
    r, j = @index(Global, NTuple)
    CT = Complex{FT}
    @inbounds begin
        nj = degs[j]
        sj = s_curr[nj]
        inv_sj = inv(sj)
        j1 = J_vec[1, nj] * inv_sj
        j2 = J_vec[2, nj] * inv_sj
        j3 = J_vec[3, nj] * inv_sj
        h1 = H_vec[1, nj] * sj
        h2 = H_vec[2, nj] * sj
        h3 = H_vec[3, nj] * sj
        g11 = G_vec[1, nj]; g22 = G_vec[2, nj]
        g23 = G_vec[3, nj]; g32 = G_vec[4, nj]; g33 = G_vec[5, nj]

        c1 = Int32(3) * j - Int32(2)
        c2 = c1 + Int32(1)
        c3 = c1 + Int32(2)
        k1 = Int32(2) * j - Int32(1)
        k2 = k1 + Int32(1)

        u1 = U_dev[r, c1]; u2 = U_dev[r, c2]; u3 = U_dev[r, c3]

        wUJ_dev[r, k1] = wri * (u1 * j1)
        wUJ_dev[r, k2] = wri * (u2 * j2 + u3 * j3)
        wUH_dev[r, k1] = wri * (u1 * h1)
        wUH_dev[r, k2] = wri * (u2 * h2 + u3 * h3)

        R_dev[r, c1] = (r == c1 ? one(CT) : zero(CT)) - wri * (u1 * g11)
        R_dev[r, c2] = (r == c2 ? one(CT) : zero(CT)) - wri * (u2 * g22 + u3 * g32)
        R_dev[r, c3] = (r == c3 ? one(CT) : zero(CT)) - wri * (u2 * g23 + u3 * g33)
    end
end

# 4. Feedback update R_dev -= α * feedback * H̃ᵀ and rhs_dev = wUJ_dev + feedback (ndrange = (3L, L))
@kernel function _ka_iitm_feedback_update_kernel!(R_dev, rhs_dev,
        @Const(feedback_dev), @Const(H_vec), @Const(s_curr), @Const(degs),
        α::Complex{FT}) where {FT <: AbstractFloat}
    r, j = @index(Global, NTuple)
    @inbounds begin
        nj = degs[j]
        sj = s_curr[nj]
        h1 = H_vec[1, nj] * sj
        h2 = H_vec[2, nj] * sj
        h3 = H_vec[3, nj] * sj
        c1 = Int32(3) * j - Int32(2)
        k1 = Int32(2) * j - Int32(1)
        f1 = feedback_dev[r, k1]
        f2 = feedback_dev[r, k1 + Int32(1)]
        R_dev[r, c1] -= α * (f1 * h1)
        R_dev[r, c1 + Int32(1)] -= α * (f2 * h2)
        R_dev[r, c1 + Int32(2)] -= α * (f2 * h3)
        rhs_dev[r, k1] += f1
        rhs_dev[r, k1 + Int32(1)] += f2
    end
end

# 5. Project 3L × 2L Y_dev -> 2L × 2L J̃ᵀY and H̃ᵀY (ndrange = (L, 2L))
@kernel function _ka_iitm_project_Y_kernel!(JtY_dev, HtY_dev,
        @Const(Y_dev), @Const(J_vec), @Const(H_vec), @Const(s_curr), @Const(degs))
    i, col = @index(Global, NTuple)
    @inbounds begin
        ni = degs[i]
        si = s_curr[ni]
        inv_si = inv(si)
        j1 = J_vec[1, ni] * inv_si
        j2 = J_vec[2, ni] * inv_si
        j3 = J_vec[3, ni] * inv_si
        h1 = H_vec[1, ni] * si
        h2 = H_vec[2, ni] * si
        h3 = H_vec[3, ni] * si
        r1 = Int32(3) * i - Int32(2)
        k1 = Int32(2) * i - Int32(1)
        y1 = Y_dev[r1, col]
        y2 = Y_dev[r1 + Int32(1), col]
        y3 = Y_dev[r1 + Int32(2), col]
        JtY_dev[k1, col] = j1 * y1
        JtY_dev[k1 + Int32(1), col] = j2 * y2 + j3 * y3
        HtY_dev[k1, col] = h1 * y1
        HtY_dev[k1 + Int32(1), col] = h2 * y2 + h3 * y3
    end
end

# Dense solve on device when supported (CUDA/ROCm/CPU), with clean host LAPACK
# fallback on backends without native dense LU (such as Apple Silicon Metal).
function _ka_dense_solve(ka_backend::KernelAbstractions.Backend, R_dev, rhs_dev)
    if ka_backend isa KernelAbstractions.CPU
        return lu!(R_dev) \ rhs_dev
    end
    try
        return lu!(R_dev) \ rhs_dev
    catch
        synchronize(ka_backend)
        Y_host = lu!(Array(R_dev)) \ Array(rhs_dev)
        return _ka_upload(ka_backend, Y_host)
    end
end

struct _KAIITMBlockState{B, FT, AM, AR, AI}
    ka_backend::B
    L::Int
    n_theta::Int
    sym::Bool
    nₘₐₓ::Int
    T_dev::AM          # 2L × 2L Complex{FT}
    U_dev::AM          # 3L × 3L Complex{FT}
    R_dev::AM          # 3L × 3L Complex{FT}
    wUJ_dev::AM        # 3L × 2L Complex{FT}
    wUH_dev::AM        # 3L × 2L Complex{FT}
    fb_dev::AM         # 3L × 2L Complex{FT}
    JtY_dev::AM        # 2L × 2L Complex{FT}
    HtY_dev::AM        # 2L × 2L Complex{FT}
    P_tab::AR          # Nϑ × L FT
    T_tab::AR          # Nϑ × L FT
    D_tab::AR          # Nϑ × L FT
    degs::AI           # L Int32
    ords::AI           # L Int32
end

function TransitionMatrices._ka_iitm_prepare_state(bk::KABackend{B, FT},
        T0::AbstractMatrix, P_tab::AbstractMatrix, T_tab::AbstractMatrix,
        D_tab::AbstractMatrix, degs::AbstractVector{<:Integer},
        ords::AbstractVector{<:Integer}, sym::Bool,
        nₘₐₓ::Int) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    L = length(degs)
    n_theta = size(P_tab, 1)
    T_dev = _ka_upload(ka, CT.(T0))
    U_dev = allocate(ka, CT, 3L, 3L)
    R_dev = allocate(ka, CT, 3L, 3L)
    wUJ_dev = allocate(ka, CT, 3L, 2L)
    wUH_dev = allocate(ka, CT, 3L, 2L)
    fb_dev = allocate(ka, CT, 3L, 2L)
    JtY_dev = allocate(ka, CT, 2L, 2L)
    HtY_dev = allocate(ka, CT, 2L, 2L)
    P_dev = _ka_upload(ka, FT.(P_tab))
    Ttab_dev = _ka_upload(ka, FT.(T_tab))
    D_dev = _ka_upload(ka, FT.(D_tab))
    degs_dev = _ka_upload(ka, Int32.(degs))
    ords_dev = _ka_upload(ka, Int32.(ords))
    return _KAIITMBlockState{B, FT, typeof(T_dev), typeof(P_dev), typeof(degs_dev)}(
        ka, L, n_theta, sym, nₘₐₓ,
        T_dev, U_dev, R_dev, wUJ_dev, wUH_dev, fb_dev, JtY_dev, HtY_dev,
        P_dev, Ttab_dev, D_dev, degs_dev, ords_dev)
end

function TransitionMatrices._ka_iitm_assemble_U!(state::_KAIITMBlockState{B, FT},
        coeff_ε::AbstractMatrix, coeff_εinv::AbstractMatrix,
        w_ϑ::AbstractVector, scale_fac::Real, freq_offset::Int) where {B, FT}
    ka = state.ka_backend
    CT = Complex{FT}
    cε_dev = _ka_upload(ka, CT.(coeff_ε))
    cεi_dev = _ka_upload(ka, CT.(coeff_εinv))
    w_dev = _ka_upload(ka, FT.(w_ϑ))
    is_axisym = size(coeff_ε, 1) == 1
    _ka_iitm_assemble_U_kernel!(ka)(state.U_dev, state.P_tab, state.T_tab, state.D_tab,
        state.degs, state.ords, cε_dev, cεi_dev, w_dev,
        FT(scale_fac), Int32(freq_offset), state.sym, Int32(state.n_theta), is_axisym;
        ndrange = (state.L, state.L))
    return state.U_dev
end

function TransitionMatrices._ka_iitm_riccati_step!(state::_KAIITMBlockState{B, FT},
        𝐉ᵈ, 𝐇ᵈ, 𝐆ᵈ, s_curr, s_ratio, wri::Real, k::Real) where {B, FT}
    ka = state.ka_backend
    CT = Complex{FT}
    L = state.L
    nₘₐₓ = state.nₘₐₓ

    J_host = Matrix{CT}(undef, 3, nₘₐₓ)
    H_host = Matrix{CT}(undef, 3, nₘₐₓ)
    G_host = Matrix{CT}(undef, 5, nₘₐₓ)
    @inbounds for n in 1:nₘₐₓ
        Jn = 𝐉ᵈ[n]; Hn = 𝐇ᵈ[n]; Gn = 𝐆ᵈ[n]
        J_host[1, n] = CT(Jn[1, 1]); J_host[2, n] = CT(Jn[2, 2]); J_host[3, n] = CT(Jn[3, 2])
        H_host[1, n] = CT(Hn[1, 1]); H_host[2, n] = CT(Hn[2, 2]); H_host[3, n] = CT(Hn[3, 2])
        G_host[1, n] = CT(Gn[1, 1]); G_host[2, n] = CT(Gn[2, 2])
        G_host[3, n] = CT(Gn[2, 3]); G_host[4, n] = CT(Gn[3, 2]); G_host[5, n] = CT(Gn[3, 3])
    end

    J_dev = _ka_upload(ka, J_host)
    H_dev = _ka_upload(ka, H_host)
    G_dev = _ka_upload(ka, G_host)
    sc_dev = _ka_upload(ka, FT.(s_curr))
    sr_dev = _ka_upload(ka, FT.(s_ratio))

    _ka_iitm_rescale_T_kernel!(ka)(state.T_dev, sr_dev, state.degs; ndrange = (L, L))
    _ka_iitm_build_R_wU_kernel!(ka)(state.R_dev, state.wUJ_dev, state.wUH_dev,
        state.U_dev, J_dev, H_dev, G_dev, sc_dev, state.degs, FT(wri);
        ndrange = (3L, L))

    mul!(state.fb_dev, state.wUH_dev, state.T_dev)
    α = Complex{FT}(zero(FT), FT(k))
    _ka_iitm_feedback_update_kernel!(ka)(state.R_dev, state.wUJ_dev, state.fb_dev,
        H_dev, sc_dev, state.degs, α; ndrange = (3L, L))

    Y_dev = _ka_dense_solve(ka, state.R_dev, state.wUJ_dev)
    _ka_iitm_project_Y_kernel!(ka)(state.JtY_dev, state.HtY_dev, Y_dev,
        J_dev, H_dev, sc_dev, state.degs; ndrange = (L, 2L))

    # T_dev += α * JtY_dev + α * (T_dev * HtY_dev)
    tmp_T = copy(state.T_dev)
    mul!(state.T_dev, tmp_T, state.HtY_dev, α, one(CT))
    state.T_dev .+= α .* state.JtY_dev
    return state.T_dev
end

function TransitionMatrices._ka_iitm_set_U!(state::_KAIITMBlockState{B, FT},
        U_host::AbstractMatrix) where {B, FT}
    copyto!(state.U_dev, Complex{FT}.(U_host))
    return state.U_dev
end

function TransitionMatrices._ka_iitm_download_T(state::_KAIITMBlockState,
        ::Type{CT}) where {CT}
    synchronize(state.ka_backend)
    return CT.(Array(state.T_dev))
end

# ── GPU / KA Acceleration for ConformalIITM Möbius RK4 Step ──────────────────

@kernel function _ka_add_diag_one_kernel!(A)
    d = @index(Global)
    CT = eltype(A)
    @inbounds A[d, d] += one(CT)
end

struct _KAMobiusBlockState{B, FT, AM, AI}
    ka_backend::B
    L::Int
    T_dev::AM     # 2L × 2L Complex{FT}
    tmp_dev::AM   # 4L × 4L Complex{FT}
    K2_dev::AM    # 4L × 4L Complex{FT}
    K3_dev::AM    # 4L × 4L Complex{FT}
    K4_dev::AM    # 4L × 4L Complex{FT}
    Φ_dev::AM     # 4L × 4L Complex{FT}
    num_dev::AM   # 2L × 2L Complex{FT}
    den_dev::AM   # 2L × 2L Complex{FT}
    degs::AI      # L Int32
end

function TransitionMatrices._ka_mobius_prepare_state(bk::KABackend{B, FT},
        T0::AbstractMatrix,
        degs::AbstractVector{<:Integer}) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    L = length(degs)
    T_dev = _ka_upload(ka, CT.(T0))
    degs_dev = _ka_upload(ka, Int32.(degs))
    return _KAMobiusBlockState{B, FT, typeof(T_dev), typeof(degs_dev)}(
        ka, L, T_dev,
        allocate(ka, CT, 4L, 4L), allocate(ka, CT, 4L, 4L),
        allocate(ka, CT, 4L, 4L), allocate(ka, CT, 4L, 4L),
        allocate(ka, CT, 4L, 4L), allocate(ka, CT, 2L, 2L),
        allocate(ka, CT, 2L, 2L), degs_dev)
end

function TransitionMatrices._ka_mobius_step!(state::_KAMobiusBlockState{B, FT},
        Ma_host::AbstractMatrix, Mm_host::AbstractMatrix, Mb_host::AbstractMatrix,
        s_ratio, h::Real) where {B, FT}
    ka = state.ka_backend
    CT = Complex{FT}
    L = state.L
    n4 = 4L
    h_ft = FT(h)
    h2 = FT(0.5) * h_ft
    h6 = h_ft / FT(6)

    sr_dev = _ka_upload(ka, FT.(s_ratio))
    _ka_iitm_rescale_T_kernel!(ka)(state.T_dev, sr_dev, state.degs; ndrange = (L, L))

    Ma = _ka_upload(ka, CT.(Ma_host))
    Mm = _ka_upload(ka, CT.(Mm_host))
    Mb = _ka_upload(ka, CT.(Mb_host))

    add1! = _ka_add_diag_one_kernel!(ka)

    # K2 = Mm * (I + (h/2)*Ma)
    state.tmp_dev .= h2 .* Ma
    add1!(state.tmp_dev; ndrange = n4)
    mul!(state.K2_dev, Mm, state.tmp_dev)

    # K3 = Mm * (I + (h/2)*K2)
    state.tmp_dev .= h2 .* state.K2_dev
    add1!(state.tmp_dev; ndrange = n4)
    mul!(state.K3_dev, Mm, state.tmp_dev)

    # K4 = Mb * (I + h*K3)
    state.tmp_dev .= h_ft .* state.K3_dev
    add1!(state.tmp_dev; ndrange = n4)
    mul!(state.K4_dev, Mb, state.tmp_dev)

    # Φ = I + (h/6) * (Ma + 2*K2 + 2*K3 + K4)
    state.Φ_dev .= h6 .* (Ma .+ FT(2) .* state.K2_dev .+ FT(2) .* state.K3_dev .+ state.K4_dev)
    add1!(state.Φ_dev; ndrange = n4)

    n2 = 2L
    Φ11 = @view state.Φ_dev[1:n2, 1:n2]
    Φ12 = @view state.Φ_dev[1:n2, (n2 + 1):n4]
    Φ21 = @view state.Φ_dev[(n2 + 1):n4, 1:n2]
    Φ22 = @view state.Φ_dev[(n2 + 1):n4, (n2 + 1):n4]

    mul!(state.num_dev, Φ22, state.T_dev)
    state.num_dev .+= Φ21
    mul!(state.den_dev, Φ12, state.T_dev)
    state.den_dev .+= Φ11

    # T_next = num / den = (den' \ num')'
    den_t = copy(adjoint(state.den_dev))
    num_t = copy(adjoint(state.num_dev))
    sol_t = _ka_dense_solve(ka, den_t, num_t)
    copyto!(state.T_dev, adjoint(sol_t))
    return state.T_dev
end

function TransitionMatrices._ka_mobius_download_T(state::_KAMobiusBlockState,
        ::Type{CT}) where {CT}
    synchronize(state.ka_backend)
    return CT.(Array(state.T_dev))
end

