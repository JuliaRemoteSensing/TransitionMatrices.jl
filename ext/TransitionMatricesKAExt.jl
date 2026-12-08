module TransitionMatricesKAExt

using KernelAbstractions
using KernelAbstractions: @kernel, @index, @inbounds, allocate, synchronize
using LinearAlgebra: I, inv, lu!, norm, mul!
using TransitionMatrices
using TransitionMatrices: KABackend, _SIESingleInterfaceAction, _SIEPublicRule,
                          _sie_block_gmres

# ── gpu_backend constructor ──────────────────────────────────────────────────

function TransitionMatrices.gpu_backend(ka_backend::KernelAbstractions.Backend;
        precision = nothing)
    FT = if precision === nothing
        KernelAbstractions.supports_float64(ka_backend) ? Float64 : Float32
    else
        (precision === Float32 || precision === Float64) ||
            throw(ArgumentError("precision must be Float32 or Float64, got $(repr(precision))"))
        if precision === Float64 && !KernelAbstractions.supports_float64(ka_backend)
            throw(ArgumentError(
                "Backend $(typeof(ka_backend)) does not support Float64; pass `precision = Float32` or omit `precision`"))
        end
        precision
    end
    return KABackend(ka_backend, FT)
end

# ── Helper: upload CPU array to KA backend device ────────────────────────────

function _ka_upload(backend::KernelAbstractions.Backend, A::AbstractArray{T}) where {T}
    D = allocate(backend, T, size(A))
    copyto!(D, A)
    return D
end

# ── Pure-FT device math helpers (zero Float64 literals for Metal compatibility) ─

# Pure-FT scaled complex reciprocal (avoids Base.inv(::ComplexF32) widening to Float64 on Metal).
@inline function _ka_cinv(z::Complex{FT}) where {FT <: AbstractFloat}
    a = real(z)
    b = imag(z)
    if abs(a) ≥ abs(b)
        t = b / a
        d = a + b * t
        return Complex{FT}(one(FT) / d, -t / d)
    else
        t = a / b
        d = b + a * t
        return Complex{FT}(t / d, -one(FT) / d)
    end
end

@inline function _ka_complex_expm1(z::Complex{FT}) where {FT <: AbstractFloat}
    a = real(z)
    b = imag(z)
    cb = cos(b)
    sb = sin(b)
    sh = sin(FT(0.5) * b)
    re = expm1(a) * cb - FT(2) * sh * sh
    im_v = exp(a) * sb
    return Complex{FT}(re, im_v)
end

@inline function _ka_exp_moments(z::Complex{FT}) where {FT <: AbstractFloat}
    if abs(z) < one(FT)
        s0 = zero(Complex{FT})
        s1 = zero(Complex{FT})
        s2 = zero(Complex{FT})
        term = one(Complex{FT})
        nterms = FT === Float32 ? 14 : 31
        for deg in 0:nterms
            s0 += term / FT(deg + 1)
            s1 += term / FT(deg + 2)
            s2 += term / FT(deg + 3)
            term = term * z / FT(deg + 1)
        end
        return s0, s1, s2
    else
        ez = exp(z)
        invz = _ka_cinv(z)
        m0 = _ka_complex_expm1(z) * invz
        m1 = (ez - m0) * invz
        m2 = (ez - FT(2) * m1) * invz
        return m0, m1, m2
    end
end

@inline function _ka_regional_radial_factors(r::FT, k::FT,
        m_out::Complex{FT}, m_in::Complex{FT}, inv4pi::FT) where {FT <: AbstractFloat}
    if imag(m_out) ≤ imag(m_in)
        anchor = m_out
        other = m_in
        sgn = one(FT)
    else
        anchor = m_in
        other = m_out
        sgn = -one(FT)
    end
    Δm = other - anchor
    phase = k * anchor * r
    arg = Complex{FT}(zero(FT), one(FT)) * (k * Δm * r)
    m0, m1, m2 = _ka_exp_moments(arg)
    e_phase = exp(Complex{FT}(zero(FT), one(FT)) * phase)
    a_first = Δm * (anchor * m0 + Δm * m1)
    first_term = -sgn * a_first
    second_term = sgn * (a_first - Complex{FT}(zero(FT), one(FT)) * k * r * Δm *
                  (anchor * anchor * m0 + FT(2) * anchor * Δm * m1 + Δm * Δm * m2))
    ε_delta = (m_in - m_out) * (m_in + m_out)
    grad_diff = e_phase * first_term * (k * k * inv4pi)
    grad_weighted = ε_delta * e_phase *
                    (Complex{FT}(zero(FT), one(FT)) * phase - one(FT)) * (inv4pi / (r * r)) +
                    other * other * grad_diff
    q_id = e_phase * (ε_delta + other * other * sgn * _ka_complex_expm1(arg) +
                      first_term) * (inv4pi / r)
    q_rad = e_phase * second_term * (inv4pi / r)
    return grad_weighted, grad_diff, q_id, q_rad
end

@inline function _ka_cross_radial_factors(r::FT, k::FT,
        m_shell::Complex{FT}, inv4pi::FT) where {FT <: AbstractFloat}
    ks = k * m_shell
    phase = ks * r
    im_u = Complex{FT}(zero(FT), one(FT))
    e_4π = exp(im_u * phase) * inv4pi
    first = e_4π * (im_u * phase - one(FT))
    second = e_4π * (FT(3) - FT(3) * im_u * phase - phase * phase)
    inv_r2 = inv(r * r)
    inv_ks2r3 = _ka_cinv(phase * phase) / r
    grad_w = first * inv_r2
    q_id = e_4π / r + first * inv_ks2r3
    q_rad = second * inv_ks2r3
    return grad_w, q_id, q_rad
end

# ── Portable GPU Kernels ─────────────────────────────────────────────────────

# 1. Interpolate nodal tangent traces X (4*N_nodes × nrhs) to weighted source
#    Cartesian densities Je, Jh (N_pub × 3 × nrhs).
@kernel function _ka_interp_densities_kernel!(Je, Jh, @Const(X),
        @Const(t1_s), @Const(t2_s), @Const(basis), @Const(weights_s),
        p2::Int32, q2::Int32)
    sidx, rhs = @index(Global, NTuple)
    FT = eltype(weights_s)
    CT = Complex{FT}
    pi = (sidx - Int32(1)) ÷ q2
    qi = (sidx - Int32(1)) - pi * q2 + Int32(1)
    base_node = pi * p2
    ws = weights_s[sidx]

    ex = zero(CT); ey = zero(CT); ez = zero(CT)
    hx = zero(CT); hy = zero(CT); hz = zero(CT)
    @inbounds for j in Int32(1):p2
        b = basis[qi, j]
        sj = base_node + j
        r1 = Int32(4) * sj - Int32(3)
        x1 = X[r1, rhs]
        x2 = X[r1 + Int32(1), rhs]
        x3 = X[r1 + Int32(2), rhs]
        x4 = X[r1 + Int32(3), rhs]
        t1x = t1_s[sj, 1]; t1y = t1_s[sj, 2]; t1z = t1_s[sj, 3]
        t2x = t2_s[sj, 1]; t2y = t2_s[sj, 2]; t2z = t2_s[sj, 3]
        ex += b * (x1 * t1x + x2 * t2x)
        ey += b * (x1 * t1y + x2 * t2y)
        ez += b * (x1 * t1z + x2 * t2z)
        hx += b * (x3 * t1x + x4 * t2x)
        hy += b * (x3 * t1y + x4 * t2y)
        hz += b * (x3 * t1z + x4 * t2z)
    end
    @inbounds begin
        Je[sidx, 1, rhs] = ws * ex
        Je[sidx, 2, rhs] = ws * ey
        Je[sidx, 3, rhs] = ws * ez
        Jh[sidx, 1, rhs] = ws * hx
        Jh[sidx, 2, rhs] = ws * hy
        Jh[sidx, 3, rhs] = ws * hz
    end
end

# 2. Public-rule regional normalized Müller far-field kernel over all N_pub sources.
@kernel function _ka_regional_far_kernel!(Y, @Const(X), @Const(Je), @Const(Jh),
        @Const(pos_t), @Const(norm_t), @Const(t1_t), @Const(t2_t),
        @Const(pos_s), @Const(norm_s),
        k::FT, m_out::Complex{FT}, m_in::Complex{FT},
        c_e1::Complex{FT}, c_e2::Complex{FT}, c_h1::Complex{FT},
        r_cut::FT, inv4pi::FT, n_pub::Int32) where {FT <: AbstractFloat}
    ti, rhs = @index(Global, NTuple)
    CT = Complex{FT}
    @inbounds begin
        xtx = pos_t[ti, 1]; xty = pos_t[ti, 2]; xtz = pos_t[ti, 3]
        ntx = norm_t[ti, 1]; nty = norm_t[ti, 2]; ntz = norm_t[ti, 3]
        t1x = t1_t[ti, 1]; t1y = t1_t[ti, 2]; t1z = t1_t[ti, 3]
        t2x = t2_t[ti, 1]; t2y = t2_t[ti, 2]; t2z = t2_t[ti, 3]
    end

    a1 = zero(CT); a2 = zero(CT); a3 = zero(CT); a4 = zero(CT)
    @inbounds for sidx in Int32(1):n_pub
        dx_r = xtx - pos_s[sidx, 1]
        dy_r = xty - pos_s[sidx, 2]
        dz_r = xtz - pos_s[sidx, 3]
        r = sqrt(dx_r * dx_r + dy_r * dy_r + dz_r * dz_r)
        if r > r_cut
            inv_r = inv(r)
            dx = dx_r * inv_r; dy = dy_r * inv_r; dz = dz_r * inv_r
            nsx = norm_s[sidx, 1]; nsy = norm_s[sidx, 2]; nsz = norm_s[sidx, 3]

            gw, gd, qid, qrad = _ka_regional_radial_factors(r, k, m_out, m_in, inv4pi)

            nt_d = ntx * dx + nty * dy + ntz * dz
            t1_d = t1x * dx + t1y * dy + t1z * dz
            t2_d = t2x * dx + t2y * dy + t2z * dz

            # Magnetic kernel tangent vectors (projected orthogonal to n_s)
            m1x = t1_d * ntx - nt_d * t1x
            m1y = t1_d * nty - nt_d * t1y
            m1z = t1_d * ntz - nt_d * t1z
            m1_ns = m1x * nsx + m1y * nsy + m1z * nsz
            m1x -= m1_ns * nsx; m1y -= m1_ns * nsy; m1z -= m1_ns * nsz

            m2x = t2_d * ntx - nt_d * t2x
            m2y = t2_d * nty - nt_d * t2y
            m2z = t2_d * ntz - nt_d * t2z
            m2_ns = m2x * nsx + m2y * nsy + m2z * nsz
            m2x -= m2_ns * nsx; m2y -= m2_ns * nsy; m2z -= m2_ns * nsz

            # Electric dyadic kernel rows (projected orthogonal to n_s)
            q1x = -(qid * t2x + (qrad * t2_d) * dx)
            q1y = -(qid * t2y + (qrad * t2_d) * dy)
            q1z = -(qid * t2z + (qrad * t2_d) * dz)
            q1_ns = q1x * nsx + q1y * nsy + q1z * nsz
            q1x -= q1_ns * nsx; q1y -= q1_ns * nsy; q1z -= q1_ns * nsz

            q2x = qid * t1x + (qrad * t1_d) * dx
            q2y = qid * t1y + (qrad * t1_d) * dy
            q2z = qid * t1z + (qrad * t1_d) * dz
            q2_ns = q2x * nsx + q2y * nsy + q2z * nsz
            q2x -= q2_ns * nsx; q2y -= q2_ns * nsy; q2z -= q2_ns * nsz

            jex = Je[sidx, 1, rhs]; jey = Je[sidx, 2, rhs]; jez = Je[sidx, 3, rhs]
            jhx = Jh[sidx, 1, rhs]; jhy = Jh[sidx, 2, rhs]; jhz = Jh[sidx, 3, rhs]

            m1_je = m1x * jex + m1y * jey + m1z * jez
            m2_je = m2x * jex + m2y * jey + m2z * jez
            m1_jh = m1x * jhx + m1y * jhy + m1z * jhz
            m2_jh = m2x * jhx + m2y * jhy + m2z * jhz
            q1_je = q1x * jex + q1y * jey + q1z * jez
            q2_je = q2x * jex + q2y * jey + q2z * jez
            q1_jh = q1x * jhx + q1y * jhy + q1z * jhz
            q2_jh = q2x * jhx + q2y * jhy + q2z * jhz

            a1 += c_e1 * (gw * m1_je) + c_e2 * q1_jh
            a2 += c_e1 * (gw * m2_je) + c_e2 * q2_jh
            a3 += c_h1 * q1_je + gd * m1_jh
            a4 += c_h1 * q2_je + gd * m2_jh
        end
    end

    @inbounds begin
        r1 = Int32(4) * ti - Int32(3)
        Y[r1, rhs] = X[r1, rhs] + a1
        Y[r1 + Int32(1), rhs] = X[r1 + Int32(1), rhs] + a2
        Y[r1 + Int32(2), rhs] = X[r1 + Int32(2), rhs] + a3
        Y[r1 + Int32(3), rhs] = X[r1 + Int32(3), rhs] + a4
    end
end

# 3. Sparse Duffy near/self difference correction kernel (CSR over target nodes).
@kernel function _ka_near_corr_kernel!(Y, @Const(X),
        @Const(near_offsets), @Const(near_patches), @Const(near_blocks),
        w_patch::Int32)
    ti, rhs = @index(Global, NTuple)
    CT = eltype(Y)
    @inbounds begin
        lo = near_offsets[ti]
        hi = near_offsets[ti + Int32(1)] - Int32(1)
        s1 = zero(CT); s2 = zero(CT); s3 = zero(CT); s4 = zero(CT)
        for idx in lo:hi
            c0 = (near_patches[idx] - Int32(1)) * w_patch
            for j in Int32(1):w_patch
                xj = X[c0 + j, rhs]
                s1 += near_blocks[1, j, idx] * xj
                s2 += near_blocks[2, j, idx] * xj
                s3 += near_blocks[3, j, idx] * xj
                s4 += near_blocks[4, j, idx] * xj
            end
        end
        r1 = Int32(4) * ti - Int32(3)
        Y[r1, rhs] += s1
        Y[r1 + Int32(1), rhs] += s2
        Y[r1 + Int32(2), rhs] += s3
        Y[r1 + Int32(3), rhs] += s4
    end
end

# 4. Separated two-interface cross-coupling kernel (adds into Y_tgt).
@kernel function _ka_cross_kernel!(Y_tgt, @Const(Je), @Const(Jh),
        @Const(pos_t), @Const(norm_t), @Const(t1_t), @Const(t2_t),
        @Const(pos_s), @Const(norm_s),
        k::FT, m_shell::Complex{FT},
        c_e1::Complex{FT}, c_e2::Complex{FT}, c_h1::Complex{FT}, c_h2::Complex{FT},
        inv4pi::FT, n_pub::Int32) where {FT <: AbstractFloat}
    ti, rhs = @index(Global, NTuple)
    CT = Complex{FT}
    @inbounds begin
        xtx = pos_t[ti, 1]; xty = pos_t[ti, 2]; xtz = pos_t[ti, 3]
        ntx = norm_t[ti, 1]; nty = norm_t[ti, 2]; ntz = norm_t[ti, 3]
        t1x = t1_t[ti, 1]; t1y = t1_t[ti, 2]; t1z = t1_t[ti, 3]
        t2x = t2_t[ti, 1]; t2y = t2_t[ti, 2]; t2z = t2_t[ti, 3]
    end
    a1 = zero(CT); a2 = zero(CT); a3 = zero(CT); a4 = zero(CT)
    @inbounds for sidx in Int32(1):n_pub
        dx_r = xtx - pos_s[sidx, 1]
        dy_r = xty - pos_s[sidx, 2]
        dz_r = xtz - pos_s[sidx, 3]
        r = sqrt(dx_r * dx_r + dy_r * dy_r + dz_r * dz_r)
        inv_r = inv(r)
        dx = dx_r * inv_r; dy = dy_r * inv_r; dz = dz_r * inv_r
        nsx = norm_s[sidx, 1]; nsy = norm_s[sidx, 2]; nsz = norm_s[sidx, 3]

        gw, qid, qrad = _ka_cross_radial_factors(r, k, m_shell, inv4pi)

        nt_d = ntx * dx + nty * dy + ntz * dz
        t1_d = t1x * dx + t1y * dy + t1z * dz
        t2_d = t2x * dx + t2y * dy + t2z * dz

        m1x = t1_d * ntx - nt_d * t1x
        m1y = t1_d * nty - nt_d * t1y
        m1z = t1_d * ntz - nt_d * t1z
        m1_ns = m1x * nsx + m1y * nsy + m1z * nsz
        m1x -= m1_ns * nsx; m1y -= m1_ns * nsy; m1z -= m1_ns * nsz

        m2x = t2_d * ntx - nt_d * t2x
        m2y = t2_d * nty - nt_d * t2y
        m2z = t2_d * ntz - nt_d * t2z
        m2_ns = m2x * nsx + m2y * nsy + m2z * nsz
        m2x -= m2_ns * nsx; m2y -= m2_ns * nsy; m2z -= m2_ns * nsz

        q1x = -(qid * t2x + (qrad * t2_d) * dx)
        q1y = -(qid * t2y + (qrad * t2_d) * dy)
        q1z = -(qid * t2z + (qrad * t2_d) * dz)
        q1_ns = q1x * nsx + q1y * nsy + q1z * nsz
        q1x -= q1_ns * nsx; q1y -= q1_ns * nsy; q1z -= q1_ns * nsz

        q2x = qid * t1x + (qrad * t1_d) * dx
        q2y = qid * t1y + (qrad * t1_d) * dy
        q2z = qid * t1z + (qrad * t1_d) * dz
        q2_ns = q2x * nsx + q2y * nsy + q2z * nsz
        q2x -= q2_ns * nsx; q2y -= q2_ns * nsy; q2z -= q2_ns * nsz

        jex = Je[sidx, 1, rhs]; jey = Je[sidx, 2, rhs]; jez = Je[sidx, 3, rhs]
        jhx = Jh[sidx, 1, rhs]; jhy = Jh[sidx, 2, rhs]; jhz = Jh[sidx, 3, rhs]

        m1_je = m1x * jex + m1y * jey + m1z * jez
        m2_je = m2x * jex + m2y * jey + m2z * jez
        m1_jh = m1x * jhx + m1y * jhy + m1z * jhz
        m2_jh = m2x * jhx + m2y * jhy + m2z * jhz
        q1_je = q1x * jex + q1y * jey + q1z * jez
        q2_je = q2x * jex + q2y * jey + q2z * jez
        q1_jh = q1x * jhx + q1y * jhy + q1z * jhz
        q2_jh = q2x * jhx + q2y * jhy + q2z * jhz

        a1 += c_e1 * (gw * m1_je) + c_e2 * q1_jh
        a2 += c_e1 * (gw * m2_je) + c_e2 * q2_jh
        a3 += c_h1 * q1_je + c_h2 * (gw * m1_jh)
        a4 += c_h1 * q2_je + c_h2 * (gw * m2_jh)
    end
    @inbounds begin
        r1 = Int32(4) * ti - Int32(3)
        Y_tgt[r1, rhs] += a1
        Y_tgt[r1 + Int32(1), rhs] += a2
        Y_tgt[r1 + Int32(2), rhs] += a3
        Y_tgt[r1 + Int32(3), rhs] += a4
    end
end

# 5. Patch-Jacobi right preconditioner kernel (pre-inverted 4p² × 4p² blocks).
@kernel function _ka_patch_jacobi_kernel!(Y, @Const(X), @Const(patch_inv), w_patch::Int32)
    pi, row, rhs = @index(Global, NTuple)
    CT = eltype(Y)
    base = (pi - Int32(1)) * w_patch
    acc = zero(CT)
    @inbounds for col in Int32(1):w_patch
        acc += patch_inv[row, col, pi] * X[base + col, rhs]
    end
    @inbounds Y[base + row, rhs] = acc
end

# ── Device Action & Preconditioner Structs ───────────────────────────────────

struct _KAPatchJacobi{B, FT, A3}
    ka_backend::B
    patch_inv::A3    # w_patch × w_patch × n_patches (Complex{FT})
    n_patches::Int
    w_patch::Int
end

function (P::_KAPatchJacobi{B, FT})(X_host::AbstractMatrix{ComplexF64}) where {B, FT}
    CT = Complex{FT}
    X_dev = _ka_upload(P.ka_backend, CT.(X_host))
    Y_dev = allocate(P.ka_backend, CT, size(X_dev))
    nrhs = size(X_dev, 2)
    _ka_patch_jacobi_kernel!(P.ka_backend)(Y_dev, X_dev, P.patch_inv, Int32(P.w_patch);
        ndrange = (P.n_patches, P.w_patch, nrhs))
    synchronize(P.ka_backend)
    return ComplexF64.(Array(Y_dev))
end

struct _KASingleInterfaceAction{B, FT, AM, AV, AI, AB, P}
    ka_backend::B
    n_nodes::Int
    n_pub::Int
    p2::Int
    q2::Int
    w_patch::Int
    k::FT
    m_out::Complex{FT}
    m_in::Complex{FT}
    c_e1::Complex{FT}
    c_e2::Complex{FT}
    c_h1::Complex{FT}
    scale_radius::FT
    pos_t::AM
    norm_t::AM
    t1_t::AM
    t2_t::AM
    pos_s::AM
    norm_s::AM
    weights_s::AV
    basis::AM
    near_offsets::AI
    near_patches::AI
    near_blocks::AB
    precond::P
end

function _ka_pack_vec3(::Type{FT}, vecs) where {FT}
    n = length(vecs)
    M = Matrix{FT}(undef, n, 3)
    @inbounds for i in 1:n
        v = vecs[i]
        M[i, 1] = FT(v[1])
        M[i, 2] = FT(v[2])
        M[i, 3] = FT(v[3])
    end
    return M
end

function TransitionMatrices._ka_build_sie_action(bk::KABackend{B, FT},
        cpu_op::_SIESingleInterfaceAction) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    mesh = cpu_op.mesh
    pub = cpu_op.pub
    n_nodes = length(mesh.positions)
    n_pub = length(pub.positions)
    p2 = mesh.order^2
    q2 = pub.order^2
    w_patch = 4 * p2
    n_patches = length(mesh.patches)

    pos_t = _ka_upload(ka, _ka_pack_vec3(FT, mesh.positions))
    norm_t = _ka_upload(ka, _ka_pack_vec3(FT, mesh.normals))
    t1_t = _ka_upload(ka, _ka_pack_vec3(FT, mesh.t1))
    t2_t = _ka_upload(ka, _ka_pack_vec3(FT, mesh.t2))
    pos_s = _ka_upload(ka, _ka_pack_vec3(FT, pub.positions))
    norm_s = _ka_upload(ka, _ka_pack_vec3(FT, pub.normals))
    weights_s = _ka_upload(ka, FT.(pub.weights))
    basis = _ka_upload(ka, FT.(pub.basis))

    # Pack sparse near-patch difference corrections into CSR device arrays
    n_near = sum(length, cpu_op.near_corrs)
    offs = Vector{Int32}(undef, n_nodes + 1)
    patches = Vector{Int32}(undef, max(1, n_near))
    blocks = zeros(CT, 4, w_patch, max(1, n_near))
    cur = Int32(1)
    for ti in 1:n_nodes
        offs[ti] = cur
        for corr in cpu_op.near_corrs[ti]
            patches[cur] = Int32(corr.patch_idx)
            @inbounds for j in 1:w_patch, r in 1:4
                blocks[r, j, cur] = CT(corr.block[r, j])
            end
            cur += Int32(1)
        end
    end
    offs[n_nodes + 1] = cur

    # Compute normalized Müller coefficients in ComplexF64 on host and verify finiteness in FT
    denom64 = cpu_op.m_out * cpu_op.m_out + cpu_op.m_in * cpu_op.m_in
    c_e1 = CT(2.0 / denom64)
    c_e2 = CT((2.0im * cpu_op.k) / denom64)
    c_h1 = CT(-im * cpu_op.k)
    all(isfinite, (c_e1, c_e2, c_h1)) ||
        throw(ArgumentError("Normalized Müller coefficients overflowed device precision $FT"))

    # Pre-invert diagonal patch LU blocks on CPU once, upload to device once
    inv_host = Array{CT, 3}(undef, w_patch, w_patch, n_patches)
    eye_w = Matrix{ComplexF64}(I, w_patch, w_patch)
    for pi in 1:n_patches
        inv_host[:, :, pi] .= CT.(cpu_op.precond.patch_lu[pi] \ eye_w)
    end
    patch_inv_dev = _ka_upload(ka, inv_host)
    precond = _KAPatchJacobi{B, FT, typeof(patch_inv_dev)}(
        ka, patch_inv_dev, n_patches, w_patch)

    return _KASingleInterfaceAction(
        ka, n_nodes, n_pub, p2, q2, w_patch,
        FT(cpu_op.k), CT(cpu_op.m_out), CT(cpu_op.m_in), c_e1, c_e2, c_h1,
        FT(mesh.scale_radius),
        pos_t, norm_t, t1_t, t2_t, pos_s, norm_s, weights_s, basis,
        _ka_upload(ka, offs), _ka_upload(ka, patches), _ka_upload(ka, blocks),
        precond)
end

function _ka_apply_single_dev!(Y_dev, X_dev, op::_KASingleInterfaceAction{B, FT}) where {B, FT}
    ka = op.ka_backend
    CT = Complex{FT}
    if op.m_out == op.m_in
        copyto!(Y_dev, X_dev)
        return Y_dev
    end
    nrhs = size(X_dev, 2)
    Je = allocate(ka, CT, op.n_pub, 3, nrhs)
    Jh = allocate(ka, CT, op.n_pub, 3, nrhs)

    _ka_interp_densities_kernel!(ka)(Je, Jh, X_dev, op.t1_t, op.t2_t, op.basis,
        op.weights_s, Int32(op.p2), Int32(op.q2); ndrange = (op.n_pub, nrhs))

    r_cut = FT(1e-14) * op.scale_radius
    inv4pi = inv(FT(4) * FT(π))

    _ka_regional_far_kernel!(ka)(Y_dev, X_dev, Je, Jh,
        op.pos_t, op.norm_t, op.t1_t, op.t2_t, op.pos_s, op.norm_s,
        op.k, op.m_out, op.m_in, op.c_e1, op.c_e2, op.c_h1, r_cut, inv4pi,
        Int32(op.n_pub); ndrange = (op.n_nodes, nrhs))

    _ka_near_corr_kernel!(ka)(Y_dev, X_dev,
        op.near_offsets, op.near_patches, op.near_blocks, Int32(op.w_patch);
        ndrange = (op.n_nodes, nrhs))
    return Y_dev
end

function (op::_KASingleInterfaceAction{B, FT})(X_host::AbstractMatrix{ComplexF64}) where {B, FT}
    CT = Complex{FT}
    X_dev = _ka_upload(op.ka_backend, CT.(X_host))
    Y_dev = allocate(op.ka_backend, CT, size(X_dev))
    _ka_apply_single_dev!(Y_dev, X_dev, op)
    synchronize(op.ka_backend)
    return ComplexF64.(Array(Y_dev))
end

# ── Two-Interface Device Action & Preconditioner ─────────────────────────────

struct _KATwoInterfacePrecond{P1, P2}
    p_out::P1
    p_in::P2
    d0::Int
end

function (P::_KATwoInterfacePrecond)(X::AbstractMatrix{ComplexF64})
    Y = Matrix{ComplexF64}(undef, size(X))
    d0 = P.d0
    Y[1:d0, :] .= P.p_out(view(X, 1:d0, :))
    Y[(d0 + 1):end, :] .= P.p_in(view(X, (d0 + 1):size(X, 1), :))
    return Y
end

struct _KATwoInterfaceAction{B, FT, O1, O2, AM, AV, P}
    ka_backend::B
    out_op::O1
    in_op::O2
    out_pos_c::AM
    out_norm_c::AM
    out_w_c::AV
    out_basis_c::AM
    out_q2_c::Int
    in_pos_c::AM
    in_norm_c::AM
    in_w_c::AV
    in_basis_c::AM
    in_q2_c::Int
    k::FT
    m_shell::Complex{FT}
    c_e1_o::Complex{FT}
    c_e2_o::Complex{FT}
    c_h1_o::Complex{FT}
    c_e1_i::Complex{FT}
    c_e2_i::Complex{FT}
    c_h1_i::Complex{FT}
    d0::Int
    precond::P
end

function TransitionMatrices._ka_build_sie_two_interface_action(bk::KABackend{B, FT},
        out_cpu::_SIESingleInterfaceAction, in_cpu::_SIESingleInterfaceAction,
        out_cross::_SIEPublicRule, in_cross::_SIEPublicRule,
        k::Float64, m_shell::ComplexF64, m_core::ComplexF64,
        d0::Int) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    ms2_64 = m_shell * m_shell
    scale_o64 = 2.0 * ms2_64 / (one(ComplexF64) + ms2_64)
    scale_i64 = 2.0 * ms2_64 / (ms2_64 + m_core * m_core)
    c_e1_o = CT(-scale_o64)
    c_e2_o = CT(-scale_o64 * (im * k))
    c_h1_o = CT(im * k * ms2_64)
    c_e1_i = CT(scale_i64)
    c_e2_i = CT(scale_i64 * (im * k))
    c_h1_i = CT(-im * k * ms2_64)
    all(isfinite, (c_e1_o, c_e2_o, c_h1_o, c_e1_i, c_e2_i, c_h1_i)) ||
        throw(ArgumentError("Cross-interface Müller coefficients overflowed device precision $FT"))

    out_op = TransitionMatrices._ka_build_sie_action(bk, out_cpu)
    in_op = TransitionMatrices._ka_build_sie_action(bk, in_cpu)
    precond = _KATwoInterfacePrecond(out_op.precond, in_op.precond, d0)
    return _KATwoInterfaceAction(
        ka, out_op, in_op,
        _ka_upload(ka, _ka_pack_vec3(FT, out_cross.positions)),
        _ka_upload(ka, _ka_pack_vec3(FT, out_cross.normals)),
        _ka_upload(ka, FT.(out_cross.weights)),
        _ka_upload(ka, FT.(out_cross.basis)),
        out_cross.order^2,
        _ka_upload(ka, _ka_pack_vec3(FT, in_cross.positions)),
        _ka_upload(ka, _ka_pack_vec3(FT, in_cross.normals)),
        _ka_upload(ka, FT.(in_cross.weights)),
        _ka_upload(ka, FT.(in_cross.basis)),
        in_cross.order^2,
        FT(k), CT(m_shell), c_e1_o, c_e2_o, c_h1_o, c_e1_i, c_e2_i, c_h1_i, d0, precond)
end

function (op::_KATwoInterfaceAction{B, FT})(X_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = op.ka_backend
    CT = Complex{FT}
    d0 = op.d0
    d_tot, nrhs = size(X_host)
    d1 = d_tot - d0

    X_out = _ka_upload(ka, CT.(view(X_host, 1:d0, :)))
    X_in = _ka_upload(ka, CT.(view(X_host, (d0 + 1):d_tot, :)))
    Y_out = allocate(ka, CT, d0, nrhs)
    Y_in = allocate(ka, CT, d1, nrhs)

    _ka_apply_single_dev!(Y_out, X_out, op.out_op)
    _ka_apply_single_dev!(Y_in, X_in, op.in_op)

    inv4pi = inv(FT(4) * FT(π))

    # Cross outer <- inner (sgn = -1)
    n_in_c = length(op.in_w_c)
    Je_in = allocate(ka, CT, n_in_c, 3, nrhs)
    Jh_in = allocate(ka, CT, n_in_c, 3, nrhs)
    _ka_interp_densities_kernel!(ka)(Je_in, Jh_in, X_in, op.in_op.t1_t, op.in_op.t2_t,
        op.in_basis_c, op.in_w_c, Int32(op.in_op.p2), Int32(op.in_q2_c);
        ndrange = (n_in_c, nrhs))
    _ka_cross_kernel!(ka)(Y_out, Je_in, Jh_in,
        op.out_op.pos_t, op.out_op.norm_t, op.out_op.t1_t, op.out_op.t2_t,
        op.in_pos_c, op.in_norm_c, op.k, op.m_shell,
        op.c_e1_o, op.c_e2_o, op.c_h1_o, -one(CT),
        inv4pi, Int32(n_in_c); ndrange = (op.out_op.n_nodes, nrhs))

    # Cross inner <- outer (sgn = +1)
    n_out_c = length(op.out_w_c)
    Je_out = allocate(ka, CT, n_out_c, 3, nrhs)
    Jh_out = allocate(ka, CT, n_out_c, 3, nrhs)
    _ka_interp_densities_kernel!(ka)(Je_out, Jh_out, X_out, op.out_op.t1_t, op.out_op.t2_t,
        op.out_basis_c, op.out_w_c, Int32(op.out_op.p2), Int32(op.out_q2_c);
        ndrange = (n_out_c, nrhs))
    _ka_cross_kernel!(ka)(Y_in, Je_out, Jh_out,
        op.in_op.pos_t, op.in_op.norm_t, op.in_op.t1_t, op.in_op.t2_t,
        op.out_pos_c, op.out_norm_c, op.k, op.m_shell,
        op.c_e1_i, op.c_e2_i, op.c_h1_i, one(CT),
        inv4pi, Int32(n_out_c); ndrange = (op.in_op.n_nodes, nrhs))

    synchronize(ka)
    Y_host = Matrix{ComplexF64}(undef, d_tot, nrhs)
    Y_host[1:d0, :] .= ComplexF64.(Array(Y_out))
    Y_host[(d0 + 1):d_tot, :] .= ComplexF64.(Array(Y_in))
    return Y_host
end

function TransitionMatrices._sie_solve_rhs(
        op::Union{_KASingleInterfaceAction{B, FT}, _KATwoInterfaceAction{B, FT}},
        rhs::Matrix{ComplexF64};
        gmres_tol::Float64 = FT === Float32 ? 1e-5 : 1e-8,
        gmres_restart::Int = 40, gmres_maxiter::Int = 200,
        block_size::Int = 16) where {B, FT}
    rows, ncols = size(rhs)
    sol = Matrix{ComplexF64}(undef, rows, ncols)
    for first in 1:block_size:ncols
        last = min(first + block_size - 1, ncols)
        blk = Matrix{ComplexF64}(view(rhs, :, first:last))
        X_blk, _, _ = _sie_block_gmres(op, blk; precond = op.precond,
            restart = gmres_restart, maxiter = gmres_maxiter, tol = gmres_tol)
        sol[:, first:last] .= X_blk
    end
    return sol
end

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

end # module TransitionMatricesKAExt
