module TransitionMatricesKAExt

using KernelAbstractions
using KernelAbstractions: @kernel, @index, @inbounds, allocate, synchronize
using LinearAlgebra: I, inv, lu!, norm, mul!
using TransitionMatrices
using TransitionMatrices: KABackend, _SIESingleInterfaceAction, _SIEPublicRule,
                          _SIEMLFMAAction, _ClusterDirectAction, _ClusterFMMAction,
                          _FactoredTranslator, _MonomerOp, _sie_block_gmres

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

# ── GPU / KA Acceleration for Octree MLFMA (linear_solver = :mlfma) ──────────

# 1. Leaf-near regional Müller kernel over octree leaf-neighbor sources only.
@kernel function _ka_mlfma_leaf_near_kernel!(Y, @Const(X), @Const(Je), @Const(Jh),
        @Const(pos_t), @Const(norm_t), @Const(t1_t), @Const(t2_t),
        @Const(pos_s), @Const(norm_s),
        @Const(node_near_grp), @Const(near_src_offs), @Const(near_src_ids),
        k::FT, m_out::Complex{FT}, m_in::Complex{FT},
        c_e1::Complex{FT}, c_e2::Complex{FT}, c_h1::Complex{FT},
        r_cut::FT, inv4pi::FT) where {FT <: AbstractFloat}
    ti, rhs = @index(Global, NTuple)
    CT = Complex{FT}
    @inbounds begin
        g = node_near_grp[ti]
        xtx = pos_t[ti, 1]; xty = pos_t[ti, 2]; xtz = pos_t[ti, 3]
        ntx = norm_t[ti, 1]; nty = norm_t[ti, 2]; ntz = norm_t[ti, 3]
        t1x = t1_t[ti, 1]; t1y = t1_t[ti, 2]; t1z = t1_t[ti, 3]
        t2x = t2_t[ti, 1]; t2y = t2_t[ti, 2]; t2z = t2_t[ti, 3]
        a1 = zero(CT); a2 = zero(CT); a3 = zero(CT); a4 = zero(CT)
        if g > Int32(0)
            lo = near_src_offs[g]
            hi = near_src_offs[g + Int32(1)] - Int32(1)
            for idx in lo:hi
                sidx = near_src_ids[idx]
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
                    a3 += c_h1 * q1_je + gd * m1_jh
                    a4 += c_h1 * q2_je + gd * m2_jh
                end
            end
        end
        r1 = Int32(4) * ti - Int32(3)
        Y[r1, rhs] = X[r1, rhs] + a1
        Y[r1 + Int32(1), rhs] = X[r1 + Int32(1), rhs] + a2
        Y[r1 + Int32(2), rhs] = X[r1 + Int32(2), rhs] + a3
        Y[r1 + Int32(3), rhs] = X[r1 + Int32(3), rhs] + a4
    end
end

# 2. Leaf aggregation into 2-component transverse outgoing spectra (projects Je/Jh
#    onto source tangent plane on the fly; cols 1:nrhs = Je, (nrhs+1):2nrhs = Jh).
@kernel function _ka_mlfma_leaf_agg_kernel!(spec_leaf, @Const(Je), @Const(Jh),
        @Const(pos_s), @Const(norm_s), @Const(leaf_ctrs),
        @Const(leaf_src_offs), @Const(leaf_src_ids),
        @Const(dirs), @Const(e1s), @Const(e2s),
        wave::FT, nrhs::Int32) where {FT <: AbstractFloat}
    q, b, c = @index(Global, NTuple)
    CT = Complex{FT}
    @inbounds begin
        dx_d = dirs[q, 1]; dy_d = dirs[q, 2]; dz_d = dirs[q, 3]
        cx = leaf_ctrs[b, 1]; cy = leaf_ctrs[b, 2]; cz = leaf_ctrs[b, 3]
        lo = leaf_src_offs[b]
        hi = leaf_src_offs[b + Int32(1)] - Int32(1)
        is_h = c > nrhs
        rhs = is_h ? (c - nrhs) : c
        vx = zero(CT); vy = zero(CT); vz = zero(CT)
        for idx in lo:hi
            si = leaf_src_ids[idx]
            ang = -wave * (dx_d * (pos_s[si, 1] - cx) +
                           dy_d * (pos_s[si, 2] - cy) +
                           dz_d * (pos_s[si, 3] - cz))
            ph = Complex{FT}(cos(ang), sin(ang))
            nsx = norm_s[si, 1]; nsy = norm_s[si, 2]; nsz = norm_s[si, 3]
            jx = is_h ? Jh[si, 1, rhs] : Je[si, 1, rhs]
            jy = is_h ? Jh[si, 2, rhs] : Je[si, 2, rhs]
            jz = is_h ? Jh[si, 3, rhs] : Je[si, 3, rhs]
            jn = jx * nsx + jy * nsy + jz * nsz
            vx += ph * (jx - jn * nsx)
            vy += ph * (jy - jn * nsy)
            vz += ph * (jz - jn * nsz)
        end
        c2 = Int32(2) * (c - Int32(1))
        spec_leaf[q, c2 + Int32(1), b] = e1s[q, 1] * vx + e1s[q, 2] * vy + e1s[q, 3] * vz
        spec_leaf[q, c2 + Int32(2), b] = e2s[q, 1] * vx + e2s[q, 2] * vy + e2s[q, 3] * vz
    end
end

# 3. Target-CSR Rokhlin diagonal translation kernel (ndrange = (n_q, n_boxes, trans_ch)).
@kernel function _ka_mlfma_translate_kernel!(inc_lvl, @Const(cur_spec),
        @Const(transfers), @Const(tr_offs), @Const(tr_sids), @Const(tr_rows))
    q, tid, ch = @index(Global, NTuple)
    CT = eltype(inc_lvl)
    @inbounds begin
        lo = tr_offs[tid]
        hi = tr_offs[tid + Int32(1)] - Int32(1)
        acc = zero(CT)
        for idx in lo:hi
            acc += cur_spec[q, ch, tr_sids[idx]] * transfers[q, tr_rows[idx]]
        end
        inc_lvl[q, ch, tid] = acc
    end
end

# 4a. Separable spherical resampling Stage 1: lift 2-comp transverse -> 3-comp
#     Cartesian (+ optional conj shift on downward) + forward azimuthal DFT.
@kernel function _ka_mlfma_phi_fwd_kernel!(buf_fin, @Const(src_spec),
        @Const(se1), @Const(se2), @Const(F_fwd), @Const(phases),
        @Const(box_src_id), @Const(box_rel_id),
        as::Int32, c_off::Int32, transpose_op::Bool)
    mi, jp, bi, c = @index(Global, NTuple)
    CT = eltype(buf_fin)
    @inbounds begin
        sb = box_src_id[bi]
        ridx = box_rel_id[bi]
        c2 = Int32(2) * (c_off + c - Int32(1))
        q0 = (jp - Int32(1)) * as
        s1 = zero(CT); s2 = zero(CT); s3 = zero(CT)
        for ja in Int32(1):as
            q = q0 + ja
            f = F_fwd[mi, ja]
            v1 = src_spec[q, c2 + Int32(1), sb]
            v2 = src_spec[q, c2 + Int32(2), sb]
            if transpose_op
                phc = conj(phases[q, ridx])
                v1 *= phc
                v2 *= phc
            end
            s1 += f * (se1[q, 1] * v1 + se2[q, 1] * v2)
            s2 += f * (se1[q, 2] * v1 + se2[q, 2] * v2)
            s3 += f * (se1[q, 3] * v1 + se2[q, 3] * v2)
        end
        buf_fin[mi, jp, 1, bi, c] = s1
        buf_fin[mi, jp, 2, bi, c] = s2
        buf_fin[mi, jp, 3, bi, c] = s3
    end
end

# 4b. Separable spherical resampling Stage 2: polar Legendre projection.
@kernel function _ka_mlfma_theta_proj_kernel!(buf_fout, @Const(buf_fin),
        @Const(mats), ps::Int32)
    mi, ip, bi, c = @index(Global, NTuple)
    CT = eltype(buf_fout)
    @inbounds begin
        s1 = zero(CT); s2 = zero(CT); s3 = zero(CT)
        for jp in Int32(1):ps
            mval = mats[ip, jp, mi]
            s1 += mval * buf_fin[mi, jp, 1, bi, c]
            s2 += mval * buf_fin[mi, jp, 2, bi, c]
            s3 += mval * buf_fin[mi, jp, 3, bi, c]
        end
        buf_fout[mi, ip, 1, bi, c] = s1
        buf_fout[mi, ip, 2, bi, c] = s2
        buf_fout[mi, ip, 3, bi, c] = s3
    end
end

# 4c. Separable spherical resampling Stage 3: inverse azimuthal DFT + optional
#     upward shift + transverse frame projection + scatter-free accumulation.
@kernel function _ka_mlfma_phi_inv_accum_kernel!(dst_spec, @Const(buf_fout),
        @Const(de1), @Const(de2), @Const(F_inv), @Const(phases),
        @Const(dst_offs), @Const(dst_work_ids), @Const(dst_rel_ids),
        ad::Int32, n_modes::Int32, c_off::Int32, transpose_op::Bool)
    ja, ip, db, c = @index(Global, NTuple)
    CT = eltype(dst_spec)
    @inbounds begin
        q = (ip - Int32(1)) * ad + ja
        e1x = de1[q, 1]; e1y = de1[q, 2]; e1z = de1[q, 3]
        e2x = de2[q, 1]; e2y = de2[q, 2]; e2z = de2[q, 3]
        lo = dst_offs[db]
        hi = dst_offs[db + Int32(1)] - Int32(1)
        a1 = zero(CT); a2 = zero(CT)
        for idx in lo:hi
            bi = dst_work_ids[idx]
            vx = zero(CT); vy = zero(CT); vz = zero(CT)
            for mi in Int32(1):n_modes
                f = F_inv[ja, mi]
                vx += f * buf_fout[mi, ip, 1, bi, c]
                vy += f * buf_fout[mi, ip, 2, bi, c]
                vz += f * buf_fout[mi, ip, 3, bi, c]
            end
            if !transpose_op
                ph = phases[q, dst_rel_ids[idx]]
                vx *= ph; vy *= ph; vz *= ph
            end
            a1 += e1x * vx + e1y * vy + e1z * vz
            a2 += e2x * vx + e2y * vy + e2z * vz
        end
        c2 = Int32(2) * (c_off + c - Int32(1))
        if transpose_op
            dst_spec[q, c2 + Int32(1), db] += a1
            dst_spec[q, c2 + Int32(2), db] += a2
        else
            dst_spec[q, c2 + Int32(1), db] = a1
            dst_spec[q, c2 + Int32(2), db] = a2
        end
    end
end

# 5. Fused leaf disaggregation + normalized Müller far-field combination into Y_dev.
@kernel function _ka_mlfma_disagg_combine_kernel!(Y,
        @Const(inc_out), @Const(inc_in),
        @Const(pos_t), @Const(t1_t), @Const(t2_t),
        @Const(node_leaf), @Const(leaf_ctrs),
        @Const(dirs_out), @Const(e1_out), @Const(e2_out),
        @Const(dirs_in), @Const(e1_in), @Const(e2_in),
        wave_out::FT, wave_in::FT, k::FT,
        m_out2::Complex{FT}, m_in2::Complex{FT},
        c_e1::Complex{FT}, c_e2::Complex{FT}, c_h1::Complex{FT},
        q_out::Int32, q_in::Int32, nrhs::Int32) where {FT <: AbstractFloat}
    ti, rhs = @index(Global, NTuple)
    CT = Complex{FT}
    @inbounds begin
        b = node_leaf[ti]
        dx_t = pos_t[ti, 1] - leaf_ctrs[b, 1]
        dy_t = pos_t[ti, 2] - leaf_ctrs[b, 2]
        dz_t = pos_t[ti, 3] - leaf_ctrs[b, 3]
        ce = Int32(2) * (rhs - Int32(1))
        ch = Int32(2) * (rhs + nrhs - Int32(1))

        # Exterior medium leaf disaggregation (for Je and Jh)
        iwo = Complex{FT}(zero(FT), wave_out)
        n2o = (wave_out / k) * (wave_out / k)
        coe_x = zero(CT); coe_y = zero(CT); coe_z = zero(CT)
        coh_x = zero(CT); coh_y = zero(CT); coh_z = zero(CT)
        toe_x = zero(CT); toe_y = zero(CT); toe_z = zero(CT)
        toh_x = zero(CT); toh_y = zero(CT); toh_z = zero(CT)
        for q in Int32(1):q_out
            ang = wave_out * (dx_t * dirs_out[q, 1] + dy_t * dirs_out[q, 2] + dz_t * dirs_out[q, 3])
            ph = Complex{FT}(cos(ang), sin(ang))
            e1x = e1_out[q, 1]; e1y = e1_out[q, 2]; e1z = e1_out[q, 3]
            e2x = e2_out[q, 1]; e2y = e2_out[q, 2]; e2z = e2_out[q, 3]

            v1e = inc_out[q, ce + Int32(1), b] * ph
            v2e = inc_out[q, ce + Int32(2), b] * ph
            c1e = -iwo * v2e; c2e = iwo * v1e
            coe_x += c1e * e1x + c2e * e2x
            coe_y += c1e * e1y + c2e * e2y
            coe_z += c1e * e1z + c2e * e2z
            toe_x += n2o * (v1e * e1x + v2e * e2x)
            toe_y += n2o * (v1e * e1y + v2e * e2y)
            toe_z += n2o * (v1e * e1z + v2e * e2z)

            v1h = inc_out[q, ch + Int32(1), b] * ph
            v2h = inc_out[q, ch + Int32(2), b] * ph
            c1h = -iwo * v2h; c2h = iwo * v1h
            coh_x += c1h * e1x + c2h * e2x
            coh_y += c1h * e1y + c2h * e2y
            coh_z += c1h * e1z + c2h * e2z
            toh_x += n2o * (v1h * e1x + v2h * e2x)
            toh_y += n2o * (v1h * e1y + v2h * e2y)
            toh_z += n2o * (v1h * e1z + v2h * e2z)
        end

        # Interior medium leaf disaggregation (for Je and Jh)
        iwi = Complex{FT}(zero(FT), wave_in)
        n2i = (wave_in / k) * (wave_in / k)
        cie_x = zero(CT); cie_y = zero(CT); cie_z = zero(CT)
        cih_x = zero(CT); cih_y = zero(CT); cih_z = zero(CT)
        tie_x = zero(CT); tie_y = zero(CT); tie_z = zero(CT)
        tih_x = zero(CT); tih_y = zero(CT); tih_z = zero(CT)
        for q in Int32(1):q_in
            ang = wave_in * (dx_t * dirs_in[q, 1] + dy_t * dirs_in[q, 2] + dz_t * dirs_in[q, 3])
            ph = Complex{FT}(cos(ang), sin(ang))
            e1x = e1_in[q, 1]; e1y = e1_in[q, 2]; e1z = e1_in[q, 3]
            e2x = e2_in[q, 1]; e2y = e2_in[q, 2]; e2z = e2_in[q, 3]

            v1e = inc_in[q, ce + Int32(1), b] * ph
            v2e = inc_in[q, ce + Int32(2), b] * ph
            c1e = -iwi * v2e; c2e = iwi * v1e
            cie_x += c1e * e1x + c2e * e2x
            cie_y += c1e * e1y + c2e * e2y
            cie_z += c1e * e1z + c2e * e2z
            tie_x += n2i * (v1e * e1x + v2e * e2x)
            tie_y += n2i * (v1e * e1y + v2e * e2y)
            tie_z += n2i * (v1e * e1z + v2e * e2z)

            v1h = inc_in[q, ch + Int32(1), b] * ph
            v2h = inc_in[q, ch + Int32(2), b] * ph
            c1h = -iwi * v2h; c2h = iwi * v1h
            cih_x += c1h * e1x + c2h * e2x
            cih_y += c1h * e1y + c2h * e2y
            cih_z += c1h * e1z + c2h * e2z
            tih_x += n2i * (v1h * e1x + v2h * e2x)
            tih_y += n2i * (v1h * e1y + v2h * e2y)
            tih_z += n2i * (v1h * e1z + v2h * e2z)
        end

        vex = c_e1 * (m_in2 * cie_x - m_out2 * coe_x) + c_e2 * (tih_x - toh_x)
        vey = c_e1 * (m_in2 * cie_y - m_out2 * coe_y) + c_e2 * (tih_y - toh_y)
        vez = c_e1 * (m_in2 * cie_z - m_out2 * coe_z) + c_e2 * (tih_z - toh_z)

        vhx = c_h1 * (tie_x - toe_x) + (cih_x - coh_x)
        vhy = c_h1 * (tie_y - toe_y) + (cih_y - coh_y)
        vhz = c_h1 * (tie_z - toe_z) + (cih_z - coh_z)

        t1x = t1_t[ti, 1]; t1y = t1_t[ti, 2]; t1z = t1_t[ti, 3]
        t2x = t2_t[ti, 1]; t2y = t2_t[ti, 2]; t2z = t2_t[ti, 3]

        r1 = Int32(4) * ti - Int32(3)
        Y[r1, rhs] += -(t2x * vex + t2y * vey + t2z * vez)
        Y[r1 + Int32(1), rhs] += t1x * vex + t1y * vey + t1z * vez
        Y[r1 + Int32(2), rhs] += -(t2x * vhx + t2y * vhy + t2z * vhz)
        Y[r1 + Int32(3), rhs] += t1x * vhx + t1y * vhy + t1z * vhz
    end
end

# ── GPU MLFMA Plan & Action Structs ──────────────────────────────────────────

struct _KAMLFMALevel{FT, AR, AC, AI}
    polar::Int
    azimuth::Int
    n_q::Int
    n_boxes::Int
    dirs::AR        # n_q × 3 FT
    e1s::AR         # n_q × 3 FT
    e2s::AR         # n_q × 3 FT
    transfers::AC   # n_q × n_tr Complex{FT}
    tr_offs::AI     # (n_boxes + 1) Int32
    tr_sids::AI     # total_tr Int32
    tr_rows::AI     # total_tr Int32
end

struct _KAMLFMAResample{AC, A3, AI}
    n_modes::Int
    n_child::Int
    n_parent::Int
    F_fwd_up::AC        # n_modes × a_child
    F_inv_up::AC        # a_parent × n_modes
    mats_up::A3         # p_parent × p_child × n_modes
    F_fwd_dn::AC        # n_modes × a_parent
    F_inv_dn::AC        # a_child × n_modes
    mats_dn::A3         # p_child × p_parent × n_modes
    phases::AC          # q_parent × n_rels
    up_src_id::AI       # n_child -> cid (1:n_child)
    up_rel_id::AI       # n_child -> rel_idx
    up_dst_offs::AI     # (n_parent + 1) CSR offsets into children
    up_dst_work::AI     # child work indices per parent
    up_dst_rel::AI      # rel_idx per child in parent CSR
    dn_src_id::AI       # n_child -> pid
    dn_rel_id::AI       # n_child -> rel_idx
    dn_dst_offs::AI     # (n_child + 1) trivial 1:(n_child+1)
    dn_dst_work::AI     # 1:n_child
    dn_dst_rel::AI      # n_child -> rel_idx
end

struct _KAMLFMAPlan{FT, L, R}
    wave::FT
    depth::Int
    levels::Dict{Int, L}
    resamples::Dict{Int, R}
end

function _ka_upload_mlfma_plan(ka::KernelAbstractions.Backend, ::Type{FT},
        plan) where {FT <: AbstractFloat}
    CT = Complex{FT}
    depth = plan.tree.depth
    levels_pairs = Pair{Int, Any}[]
    res_pairs = Pair{Int, Any}[]

    for lvl in 2:depth
        g = plan.levels[lvl]
        n_q = length(g.dirs)
        n_b = length(g.tgt_translations)
        n_tr = length(g.transfers)
        tr_mat = zeros(CT, n_q, max(1, n_tr))
        for j in 1:n_tr
            tr_mat[:, j] .= CT.(g.transfers[j])
        end
        tot = sum(length, g.tgt_translations)
        offs = Vector{Int32}(undef, n_b + 1)
        sids = Vector{Int32}(undef, max(1, tot))
        rows = Vector{Int32}(undef, max(1, tot))
        cur = Int32(1)
        for tid in 1:n_b
            offs[tid] = cur
            for (sid, r_idx) in g.tgt_translations[tid]
                sids[cur] = Int32(sid)
                rows[cur] = Int32(r_idx)
                cur += Int32(1)
            end
        end
        offs[n_b + 1] = cur

        dirs_d = _ka_upload(ka, _ka_pack_vec3(FT, g.dirs))
        e1_d = _ka_upload(ka, _ka_pack_vec3(FT, g.e1s))
        e2_d = _ka_upload(ka, _ka_pack_vec3(FT, g.e2s))
        tr_d = _ka_upload(ka, tr_mat)
        offs_d = _ka_upload(ka, offs)
        sids_d = _ka_upload(ka, sids)
        rows_d = _ka_upload(ka, rows)
        push!(levels_pairs, lvl => _KAMLFMALevel{FT, typeof(dirs_d), typeof(tr_d), typeof(offs_d)}(
            g.polar, g.azimuth, n_q, n_b, dirs_d, e1_d, e2_d, tr_d, offs_d, sids_d, rows_d))
    end

    for lvl in 3:depth
        cg = plan.levels[lvl]
        pg = plan.levels[lvl - 1]
        modes = plan.interp_modes[lvl]
        nm = length(modes)
        ac, pc = cg.azimuth, cg.polar
        ap, pp = pg.azimuth, pg.polar

        # Separable DFT matrices (upward net scale = 1/ac; downward net scale = 1/ac too!)
        F_fwd_up = Matrix{CT}(undef, nm, ac)
        F_inv_up = Matrix{CT}(undef, ap, nm)
        F_fwd_dn = Matrix{CT}(undef, nm, ap)
        F_inv_dn = Matrix{CT}(undef, ac, nm)
        @inbounds for (mi, m) in enumerate(modes)
            for ja in 1:ac
                ang = -2π * m * (ja - 1) / ac
                F_fwd_up[mi, ja] = CT(cos(ang), sin(ang))
                ang_i = 2π * m * (ja - 1) / ac
                F_inv_dn[ja, mi] = CT(cos(ang_i) / ac, sin(ang_i) / ac)
            end
            for ja in 1:ap
                ang = -2π * m * (ja - 1) / ap
                F_fwd_dn[mi, ja] = CT(cos(ang), sin(ang))
                ang_i = 2π * m * (ja - 1) / ap
                F_inv_up[ja, mi] = CT(cos(ang_i) / ac, sin(ang_i) / ac)
            end
        end

        mats_up_h = Array{CT, 3}(undef, pp, pc, nm)
        mats_dn_h = Array{CT, 3}(undef, pc, pp, nm)
        for mi in 1:nm
            mats_up_h[:, :, mi] .= CT.(plan.interp_mats[lvl][mi])
            mats_dn_h[:, :, mi] .= CT.(plan.interp_mats_t[lvl][mi])
        end

        rels = plan.shifts[lvl]
        n_rels = length(rels)
        qp = length(pg.dirs)
        ph_mat = Matrix{CT}(undef, qp, n_rels)
        for ridx in 1:n_rels
            ph_mat[:, ridx] .= CT.(rels[ridx].phase)
        end

        poc = plan.parent_of_child[lvl]
        cop = plan.children_of_parent[lvl]
        nc = length(poc)
        np = length(cop)
        up_src = Int32[cid for cid in 1:nc]
        up_rel = Int32[poc[cid][2] for cid in 1:nc]
        dn_src = Int32[poc[cid][1] for cid in 1:nc]
        dn_rel = up_rel

        up_offs = Vector{Int32}(undef, np + 1)
        up_work = Vector{Int32}(undef, nc)
        up_drel = Vector{Int32}(undef, nc)
        cur = Int32(1)
        for pid in 1:np
            up_offs[pid] = cur
            for (cid, ridx) in cop[pid]
                up_work[cur] = Int32(cid)
                up_drel[cur] = Int32(ridx)
                cur += Int32(1)
            end
        end
        up_offs[np + 1] = cur

        dn_offs = Int32[i for i in 1:(nc + 1)]
        dn_work = Int32[i for i in 1:nc]

        ffu_d = _ka_upload(ka, F_fwd_up)
        mu_d = _ka_upload(ka, mats_up_h)
        us_d = _ka_upload(ka, up_src)
        push!(res_pairs, lvl => _KAMLFMAResample{typeof(ffu_d), typeof(mu_d), typeof(us_d)}(
            nm, nc, np,
            ffu_d, _ka_upload(ka, F_inv_up), mu_d,
            _ka_upload(ka, F_fwd_dn), _ka_upload(ka, F_inv_dn), _ka_upload(ka, mats_dn_h),
            _ka_upload(ka, ph_mat),
            us_d, _ka_upload(ka, up_rel),
            _ka_upload(ka, up_offs), _ka_upload(ka, up_work), _ka_upload(ka, up_drel),
            _ka_upload(ka, dn_src), _ka_upload(ka, dn_rel),
            _ka_upload(ka, dn_offs), _ka_upload(ka, dn_work), _ka_upload(ka, dn_rel)))
    end

    Ltype = typeof(levels_pairs[1].second)
    levels_dev = Dict{Int, Ltype}(k => v::Ltype for (k, v) in levels_pairs)
    Rtype = isempty(res_pairs) ? Nothing : typeof(res_pairs[1].second)
    res_dev = isempty(res_pairs) ? Dict{Int, Rtype}() :
              Dict{Int, Rtype}(k => v::Rtype for (k, v) in res_pairs)
    return _KAMLFMAPlan{FT, Ltype, Rtype}(FT(plan.wave), depth, levels_dev, res_dev)
end

struct _KASIEMLFMAAction{B, FT, AM, AV, AI, AB, P, MP}
    ka_backend::B
    n_nodes::Int
    n_pub::Int
    p2::Int
    q2::Int
    w_patch::Int
    k::FT
    m_out::Complex{FT}
    m_in::Complex{FT}
    m_out2::Complex{FT}
    m_in2::Complex{FT}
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
    leaf_ctrs::AM
    leaf_src_offs::AI
    leaf_src_ids::AI
    node_leaf::AI
    node_near_grp::AI
    near_src_offs::AI
    near_src_ids::AI
    out_plan::MP
    in_plan::MP
    precond::P
end

function TransitionMatrices._ka_build_mlfma_action(bk::KABackend{B, FT},
        cpu_op::_SIEMLFMAAction) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    mesh = cpu_op.mesh
    pub = cpu_op.pub
    tree = cpu_op.tree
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

    # Sparse Duffy near-patch difference corrections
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

    # Octree leaf source CSR & node -> leaf map
    leaf = tree.levels[tree.depth]
    nb_leaf = length(leaf.coords)
    leaf_ctrs = _ka_upload(ka, _ka_pack_vec3(FT, leaf.centers))
    tot_ls = sum(length, leaf.source_groups)
    ls_offs = Vector{Int32}(undef, nb_leaf + 1)
    ls_ids = Vector{Int32}(undef, max(1, tot_ls))
    cur = Int32(1)
    for b in 1:nb_leaf
        ls_offs[b] = cur
        for si in leaf.source_groups[b]
            ls_ids[cur] = Int32(si)
            cur += Int32(1)
        end
    end
    ls_offs[nb_leaf + 1] = cur

    node_leaf = zeros(Int32, n_nodes)
    for b in 1:nb_leaf
        for ti in leaf.target_groups[b]
            node_leaf[ti] = Int32(b)
        end
    end

    # Octree leaf-near source CSR & node -> near group map
    n_grp = length(tree.near)
    node_ngrp = zeros(Int32, n_nodes)
    tot_ns = sum(p -> length(p[2]), tree.near; init = 0)
    ns_offs = Vector{Int32}(undef, n_grp + 1)
    ns_ids = Vector{Int32}(undef, max(1, tot_ns))
    cur = Int32(1)
    for g in 1:n_grp
        tids, sids = tree.near[g]
        ns_offs[g] = cur
        for ti in tids
            node_ngrp[ti] = Int32(g)
        end
        for si in sids
            ns_ids[cur] = Int32(si)
            cur += Int32(1)
        end
    end
    ns_offs[n_grp + 1] = cur

    # Normalized Müller coefficients in ComplexF64 on host -> verify finiteness in FT
    m_out2_64 = cpu_op.m_out * cpu_op.m_out
    m_in2_64 = cpu_op.m_in * cpu_op.m_in
    denom64 = m_out2_64 + m_in2_64
    c_e1 = CT(2.0 / denom64)
    c_e2 = CT((2.0im * cpu_op.k) / denom64)
    c_h1 = CT(-im * cpu_op.k)
    all(isfinite, (c_e1, c_e2, c_h1)) ||
        throw(ArgumentError("Normalized Müller coefficients overflowed device precision $FT"))

    # Pre-invert Patch-Jacobi diagonal blocks once
    inv_host = Array{CT, 3}(undef, w_patch, w_patch, n_patches)
    eye_w = Matrix{ComplexF64}(I, w_patch, w_patch)
    for pi in 1:n_patches
        inv_host[:, :, pi] .= CT.(cpu_op.precond.patch_lu[pi] \ eye_w)
    end
    patch_inv_dev = _ka_upload(ka, inv_host)
    precond = _KAPatchJacobi{B, FT, typeof(patch_inv_dev)}(
        ka, patch_inv_dev, n_patches, w_patch)

    out_plan_d = _ka_upload_mlfma_plan(ka, FT, cpu_op.out_plan)
    in_plan_d = _ka_upload_mlfma_plan(ka, FT, cpu_op.in_plan)

    return _KASIEMLFMAAction(
        ka, n_nodes, n_pub, p2, q2, w_patch,
        FT(cpu_op.k), CT(cpu_op.m_out), CT(cpu_op.m_in), CT(m_out2_64), CT(m_in2_64),
        c_e1, c_e2, c_h1, FT(mesh.scale_radius),
        pos_t, norm_t, t1_t, t2_t, pos_s, norm_s, weights_s, basis,
        _ka_upload(ka, offs), _ka_upload(ka, patches), _ka_upload(ka, blocks),
        leaf_ctrs, _ka_upload(ka, ls_offs), _ka_upload(ka, ls_ids),
        _ka_upload(ka, node_leaf), _ka_upload(ka, node_ngrp),
        _ka_upload(ka, ns_offs), _ka_upload(ka, ns_ids),
        out_plan_d, in_plan_d, precond)
end

function _ka_mlfma_sweep_dev(ka::KernelAbstractions.Backend, ::Type{FT},
        plan::_KAMLFMAPlan{FT}, Je, Jh, pos_s, norm_s, leaf_ctrs,
        leaf_src_offs, leaf_src_ids, nrhs::Int) where {FT <: AbstractFloat}
    CT = Complex{FT}
    depth = plan.depth
    ncol = 2 * nrhs
    trans_ch = 2 * ncol

    # 1. Leaf aggregation
    lleaf = plan.levels[depth]
    spec_leaf = allocate(ka, CT, lleaf.n_q, trans_ch, lleaf.n_boxes)
    _ka_mlfma_leaf_agg_kernel!(ka)(spec_leaf, Je, Jh, pos_s, norm_s, leaf_ctrs,
        leaf_src_offs, leaf_src_ids, lleaf.dirs, lleaf.e1s, lleaf.e2s,
        plan.wave, Int32(nrhs); ndrange = (lleaf.n_q, lleaf.n_boxes, ncol))

    spectra = Dict{Int, typeof(spec_leaf)}(depth => spec_leaf)
    incoming = Dict{Int, typeof(spec_leaf)}()

    # 2. Upward resampling (channel-tiled to cap scratch VRAM <= 64 MiB) + translations
    for lvl in depth:-1:2
        cur_spec = spectra[lvl]
        gl = plan.levels[lvl]
        if lvl > 2
            pl = plan.levels[lvl - 1]
            res = plan.resamples[lvl]
            p_spec = allocate(ka, CT, pl.n_q, trans_ch, pl.n_boxes)
            bytes_per_col = sizeof(CT) * 3 * res.n_modes * (gl.polar + pl.polar) * res.n_child
            c_tile = clamp(fld(64 * 1024 * 1024, max(1, bytes_per_col)), 1, ncol)
            buf_fin = allocate(ka, CT, res.n_modes, gl.polar, 3, res.n_child, c_tile)
            buf_fout = allocate(ka, CT, res.n_modes, pl.polar, 3, res.n_child, c_tile)
            for c_first in 1:c_tile:ncol
                nc = min(c_tile, ncol - c_first + 1)
                c_off = Int32(c_first - 1)
                _ka_mlfma_phi_fwd_kernel!(ka)(buf_fin, cur_spec, gl.e1s, gl.e2s,
                    res.F_fwd_up, res.phases, res.up_src_id, res.up_rel_id,
                    Int32(gl.azimuth), c_off, false;
                    ndrange = (res.n_modes, gl.polar, res.n_child, nc))
                _ka_mlfma_theta_proj_kernel!(ka)(buf_fout, buf_fin, res.mats_up,
                    Int32(gl.polar);
                    ndrange = (res.n_modes, pl.polar, res.n_child, nc))
                _ka_mlfma_phi_inv_accum_kernel!(ka)(p_spec, buf_fout, pl.e1s, pl.e2s,
                    res.F_inv_up, res.phases, res.up_dst_offs, res.up_dst_work,
                    res.up_dst_rel, Int32(pl.azimuth), Int32(res.n_modes), c_off, false;
                    ndrange = (pl.azimuth, pl.polar, pl.n_boxes, nc))
            end
            spectra[lvl - 1] = p_spec
        end

        inc_lvl = allocate(ka, CT, gl.n_q, trans_ch, gl.n_boxes)
        _ka_mlfma_translate_kernel!(ka)(inc_lvl, cur_spec, gl.transfers,
            gl.tr_offs, gl.tr_sids, gl.tr_rows;
            ndrange = (gl.n_q, gl.n_boxes, trans_ch))
        incoming[lvl] = inc_lvl
        delete!(spectra, lvl)
    end

    # 3. Downward anterpolation (channel-tiled to cap scratch VRAM <= 64 MiB)
    for lvl in 3:depth
        pl = plan.levels[lvl - 1]
        cl = plan.levels[lvl]
        res = plan.resamples[lvl]
        p_inc = incoming[lvl - 1]
        c_inc = incoming[lvl]

        bytes_per_col = sizeof(CT) * 3 * res.n_modes * (pl.polar + cl.polar) * res.n_child
        c_tile = clamp(fld(64 * 1024 * 1024, max(1, bytes_per_col)), 1, ncol)
        buf_fin = allocate(ka, CT, res.n_modes, pl.polar, 3, res.n_child, c_tile)
        buf_fout = allocate(ka, CT, res.n_modes, cl.polar, 3, res.n_child, c_tile)
        for c_first in 1:c_tile:ncol
            nc = min(c_tile, ncol - c_first + 1)
            c_off = Int32(c_first - 1)
            _ka_mlfma_phi_fwd_kernel!(ka)(buf_fin, p_inc, pl.e1s, pl.e2s,
                res.F_fwd_dn, res.phases, res.dn_src_id, res.dn_rel_id,
                Int32(pl.azimuth), c_off, true;
                ndrange = (res.n_modes, pl.polar, res.n_child, nc))
            _ka_mlfma_theta_proj_kernel!(ka)(buf_fout, buf_fin, res.mats_dn,
                Int32(pl.polar);
                ndrange = (res.n_modes, cl.polar, res.n_child, nc))
            _ka_mlfma_phi_inv_accum_kernel!(ka)(c_inc, buf_fout, cl.e1s, cl.e2s,
                res.F_inv_dn, res.phases, res.dn_dst_offs, res.dn_dst_work,
                res.dn_dst_rel, Int32(cl.azimuth), Int32(res.n_modes), c_off, true;
                ndrange = (cl.azimuth, cl.polar, cl.n_boxes, nc))
        end
        delete!(incoming, lvl - 1)
    end

    return incoming[depth]
end

function (op::_KASIEMLFMAAction{B, FT})(X_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = op.ka_backend
    CT = Complex{FT}
    nrhs = size(X_host, 2)
    X_dev = _ka_upload(ka, CT.(X_host))
    Y_dev = allocate(ka, CT, size(X_dev))
    Je = allocate(ka, CT, op.n_pub, 3, nrhs)
    Jh = allocate(ka, CT, op.n_pub, 3, nrhs)

    # 1. Interpolate weighted surface densities on GPU
    _ka_interp_densities_kernel!(ka)(Je, Jh, X_dev, op.t1_t, op.t2_t, op.basis,
        op.weights_s, Int32(op.p2), Int32(op.q2); ndrange = (op.n_pub, nrhs))

    # 2. Octree leaf-near regional interaction + identity term + sparse Duffy correction
    r_cut = FT(1e-14) * op.scale_radius
    inv4pi = inv(FT(4) * FT(π))
    _ka_mlfma_leaf_near_kernel!(ka)(Y_dev, X_dev, Je, Jh,
        op.pos_t, op.norm_t, op.t1_t, op.t2_t, op.pos_s, op.norm_s,
        op.node_near_grp, op.near_src_offs, op.near_src_ids,
        op.k, op.m_out, op.m_in, op.c_e1, op.c_e2, op.c_h1, r_cut, inv4pi;
        ndrange = (op.n_nodes, nrhs))
    _ka_near_corr_kernel!(ka)(Y_dev, X_dev,
        op.near_offsets, op.near_patches, op.near_blocks, Int32(op.w_patch);
        ndrange = (op.n_nodes, nrhs))

    # 3. Two-medium MLFMA upward -> translation -> downward sweeps on GPU
    inc_out = _ka_mlfma_sweep_dev(ka, FT, op.out_plan, Je, Jh, op.pos_s, op.norm_s,
        op.leaf_ctrs, op.leaf_src_offs, op.leaf_src_ids, nrhs)
    inc_in = _ka_mlfma_sweep_dev(ka, FT, op.in_plan, Je, Jh, op.pos_s, op.norm_s,
        op.leaf_ctrs, op.leaf_src_offs, op.leaf_src_ids, nrhs)

    # 4. Fused leaf disaggregation + normalized Müller far-field combination on GPU
    lo_lvl = op.out_plan.levels[op.out_plan.depth]
    li_lvl = op.in_plan.levels[op.in_plan.depth]
    _ka_mlfma_disagg_combine_kernel!(ka)(Y_dev, inc_out, inc_in,
        op.pos_t, op.t1_t, op.t2_t, op.node_leaf, op.leaf_ctrs,
        lo_lvl.dirs, lo_lvl.e1s, lo_lvl.e2s,
        li_lvl.dirs, li_lvl.e1s, li_lvl.e2s,
        op.out_plan.wave, op.in_plan.wave, op.k,
        op.m_out2, op.m_in2, op.c_e1, op.c_e2, op.c_h1,
        Int32(lo_lvl.n_q), Int32(li_lvl.n_q), Int32(nrhs);
        ndrange = (op.n_nodes, nrhs))

    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end

function TransitionMatrices._sie_solve_rhs(
        op::Union{_KASingleInterfaceAction{B, FT}, _KATwoInterfaceAction{B, FT},
            _KASIEMLFMAAction{B, FT}},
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

# ── GPU / KA Acceleration for Multi-Particle Cluster T-Matrix (:gmres & :fmm) ─
#
# Unified 3-kernel batched O(N³) Rotation-Axial-Rotation engine powering BOTH:
#   - `_KAClusterDirectAction` (all pairwise monomer edges on GPU)
#   - `_KAClusterFMMAction`    (octree M2M -> M2L -> L2L + near-field + leaf Block-Jacobi)
# Scratch arrays are edge-tiled to cap peak GPU VRAM at <= 64 MiB.

# 1. Rotate source node vectors into each edge's axial frame (ndrange = (M_src, n_e, K))
@kernel function _ka_cluster_rot_in_kernel!(X_rot, @Const(X_src),
        @Const(D_mat), @Const(deg_tab), @Const(ord_tab),
        @Const(src_offs), @Const(src_ords),
        @Const(edge_src), @Const(edge_tr), @Const(edge_rev), @Const(tr_skip_rot),
        e_off::Int32)
    mode_j, ei, c = @index(Global, NTuple)
    CT = eltype(X_rot)
    @inbounds begin
        e = e_off + ei
        n = deg_tab[mode_j]
        s_id = edge_src[e]
        if n > src_ords[s_id]
            X_rot[mode_j, 1, ei, c] = zero(CT)
            X_rot[mode_j, 2, ei, c] = zero(CT)
        else
            m = ord_tab[mode_j]
            base_s = src_offs[s_id]
            deg_off = (n - Int32(1)) * (n + Int32(1))
            tid = edge_tr[e]
            if tr_skip_rot[tid] != UInt8(0)
                r0 = base_s + Int32(2) * (deg_off + m + n)
                X_rot[mode_j, 1, ei, c] = X_src[r0 + Int32(1), c]
                X_rot[mode_j, 2, ei, c] = X_src[r0 + Int32(2), c]
            else
                w = Int32(2) * n + Int32(1)
                col_m = m + n + Int32(1)
                am = zero(CT); an = zero(CT)
                for q in Int32(1):w
                    d_conj = conj(D_mat[q, col_m, n, tid])
                    r0 = base_s + Int32(2) * (deg_off + q - Int32(1))
                    am += d_conj * X_src[r0 + Int32(1), c]
                    an += d_conj * X_src[r0 + Int32(2), c]
                end
                X_rot[mode_j, 1, ei, c] = am
                X_rot[mode_j, 2, ei, c] = an
            end
        end
    end
end

# 2. Apply axial (A_m, B_m) in rotated frame (ndrange = (M_dst, n_e, K))
@kernel function _ka_cluster_axial_kernel!(Y_rot, @Const(X_rot),
        @Const(A_mat), @Const(B_mat), @Const(deg_tab), @Const(ord_tab),
        @Const(src_ords), @Const(dst_ords),
        @Const(edge_src), @Const(edge_dst), @Const(edge_tr),
        @Const(edge_rev), @Const(tr_axial_neg), e_off::Int32)
    mode_i, ei, c = @index(Global, NTuple)
    CT = eltype(Y_rot)
    FT = real(CT)
    @inbounds begin
        e = e_off + ei
        ν = deg_tab[mode_i]
        d_id = edge_dst[e]
        if ν > dst_ords[d_id]
            Y_rot[mode_i, 1, ei, c] = zero(CT)
            Y_rot[mode_i, 2, ei, c] = zero(CT)
        else
            m = ord_tab[mode_i]
            ma = abs(m)
            ns_max = src_ords[edge_src[e]]
            tid = edge_tr[e]
            rev = edge_rev[e] != UInt8(0)
            ax_neg = tr_axial_neg[tid] != UInt8(0)
            sgn_B_m = m < Int32(0) ? -one(FT) : one(FT)
            lo = ma > Int32(1) ? ma : Int32(1)
            ym = zero(CT); yn = zero(CT)
            for n in lo:ns_max
                mj = (n - Int32(1)) * (n + Int32(1)) + m + n + Int32(1)
                xm = X_rot[mj, 1, ei, c]
                xn = X_rot[mj, 2, ei, c]
                par = isodd(n + ν) ? -one(FT) : one(FT)
                if rev
                    a_raw = A_mat[n, ν, ma + Int32(1), tid]
                    b_raw = B_mat[n, ν, ma + Int32(1), tid]
                    if ax_neg
                        ae = par * a_raw
                        be = (par * sgn_B_m) * b_raw
                    else
                        ae = a_raw
                        be = (-sgn_B_m) * b_raw
                    end
                else
                    a_raw = A_mat[ν, n, ma + Int32(1), tid]
                    b_raw = B_mat[ν, n, ma + Int32(1), tid]
                    if ax_neg
                        ae = par * a_raw
                        be = (-par * sgn_B_m) * b_raw
                    else
                        ae = a_raw
                        be = sgn_B_m * b_raw
                    end
                end
                ym += ae * xm + be * xn
                yn += be * xm + ae * xn
            end
            Y_rot[mode_i, 1, ei, c] = ym
            Y_rot[mode_i, 2, ei, c] = yn
        end
    end
end

# 3. Rotate destination back to lab frame & accumulate over each target's CSR incoming edges
#    within current tile [e_off+1, e_off+n_e] (ndrange = (M_dst, n_dst_nodes, K))
@kernel function _ka_cluster_rot_out_accum_kernel!(Y_dst, @Const(Y_rot),
        @Const(D_mat), @Const(deg_tab), @Const(ord_tab),
        @Const(dst_offs), @Const(dst_ords),
        @Const(in_offs), @Const(in_edges), @Const(edge_tr), @Const(tr_skip_rot),
        e_lo::Int32, e_hi::Int32)
    mode_i, d_id, c = @index(Global, NTuple)
    CT = eltype(Y_dst)
    @inbounds begin
        ν = deg_tab[mode_i]
        if ν ≤ dst_ords[d_id]
            m = ord_tab[mode_i]
            row_m = m + ν + Int32(1)
            deg_off = (ν - Int32(1)) * (ν + Int32(1))
            w = Int32(2) * ν + Int32(1)
            lo = in_offs[d_id]
            hi = in_offs[d_id + Int32(1)] - Int32(1)
            am = zero(CT); an = zero(CT)
            for idx in lo:hi
                e = in_edges[idx]
                if e_lo ≤ e ≤ e_hi
                    ei = e - e_lo + Int32(1)
                    tid = edge_tr[e]
                    if tr_skip_rot[tid] != UInt8(0)
                        am += Y_rot[mode_i, 1, ei, c]
                        an += Y_rot[mode_i, 2, ei, c]
                    else
                        for q in Int32(1):w
                            dq = D_mat[row_m, q, ν, tid]
                            mq = deg_off + q
                            am += dq * Y_rot[mq, 1, ei, c]
                            an += dq * Y_rot[mq, 2, ei, c]
                        end
                    end
                end
            end
            r0 = dst_offs[d_id] + Int32(2) * (mode_i - Int32(1))
            Y_dst[r0 + Int32(1), c] += am
            Y_dst[r0 + Int32(2), c] += an
        end
    end
end

# 4. Monomer T-matrix application: Y = P - T_diag * H (diagonal Mie or dense general monomers)
@kernel function _ka_cluster_apply_monomers_kernel!(Y, @Const(P), @Const(H),
        @Const(row_monomer), @Const(row_local), @Const(mon_offs), @Const(mon_dims),
        @Const(mon_is_mie), @Const(mie_diag), @Const(dense_offs), @Const(dense_vals))
    r, c = @index(Global, NTuple)
    CT = eltype(Y)
    @inbounds begin
        mi = row_monomer[r]
        if mon_is_mie[mi] != UInt8(0)
            Y[r, c] = P[r, c] - mie_diag[r] * H[r, c]
        else
            lr = row_local[r]
            dim = mon_dims[mi]
            base_h = mon_offs[mi]
            base_d = dense_offs[mi]
            acc = zero(CT)
            for j in Int32(1):dim
                acc += dense_vals[base_d + (j - Int32(1)) * dim + lr] * H[base_h + j, c]
            end
            Y[r, c] = P[r, c] - acc
        end
    end
end

# 5. Leaf Block-Jacobi preconditioner kernel on GPU (ndrange = (d_tot, K))
@kernel function _ka_cluster_leaf_precond_kernel!(Y, @Const(X),
        @Const(row_leaf), @Const(row_leaf_pos), @Const(leaf_inv_offs),
        @Const(leaf_dims), @Const(leaf_row_map), @Const(leaf_inv_vals))
    r, c = @index(Global, NTuple)
    CT = eltype(Y)
    @inbounds begin
        li = row_leaf[r]
        lr = row_leaf_pos[r]
        dim = leaf_dims[li]
        inv_off = leaf_inv_offs[li]
        map_off = leaf_row_map[li]
        acc = zero(CT)
        for j in Int32(1):dim
            src_r = leaf_row_map[map_off + j]
            acc += leaf_inv_vals[inv_off + (j - Int32(1)) * dim + lr] * X[src_r, c]
        end
        Y[r, c] = acc
    end
end

struct _KAClusterEdgeBatch{FT, AC, AI, AU}
    n_edges::Int
    n_dst_nodes::Int
    M_src::Int
    M_dst::Int
    D_mat::AC       # (2N+1, 2N+1, N, n_trs)
    A_mat::AC       # (N, N, N+1, n_trs)
    B_mat::AC       # (N, N, N+1, n_trs)
    deg_src::AI
    ord_src::AI
    deg_dst::AI
    ord_dst::AI
    src_offs::AI    # 0-based row offsets
    src_ords::AI
    dst_offs::AI    # 0-based row offsets
    dst_ords::AI
    edge_src::AI
    edge_dst::AI
    edge_tr::AI
    edge_rev::AU
    tr_skip_rot::AU
    tr_axial_neg::AU
    in_offs::AI     # target CSR offsets
    in_edges::AI    # target CSR edge indices
end

function _ka_mode_tables(N::Int)
    M = N * (N + 2)
    degs = Vector{Int32}(undef, M)
    ords = Vector{Int32}(undef, M)
    idx = 0
    for n in 1:N, m in (-n):n
        idx += 1
        degs[idx] = Int32(n)
        ords[idx] = Int32(m)
    end
    return degs, ords
end

function _ka_upload_edge_batch(ka::KernelAbstractions.Backend, ::Type{FT},
        trs::Vector{_FactoredTranslator},
        edges::Vector{Tuple{Int, Int, Int, Bool}}, # (src_id, dst_id, tr_idx, rev)
        src_offs_h::Vector{Int32}, src_ords_h::Vector{Int32},
        dst_offs_h::Vector{Int32}, dst_ords_h::Vector{Int32}) where {FT <: AbstractFloat}
    CT = Complex{FT}
    n_trs = length(trs)
    n_edges = length(edges)
    n_dst = length(dst_ords_h)
    N_src_max = isempty(src_ords_h) ? 1 : Int(maximum(src_ords_h))
    N_dst_max = isempty(dst_ords_h) ? 1 : Int(maximum(dst_ords_h))
    N_max = max(N_src_max, N_dst_max)

    D_h = zeros(CT, 2 * N_max + 1, 2 * N_max + 1, N_max, max(1, n_trs))
    A_h = zeros(CT, N_max, N_max, N_max + 1, max(1, n_trs))
    B_h = zeros(CT, N_max, N_max, N_max + 1, max(1, n_trs))
    skip_rot_h = zeros(UInt8, max(1, n_trs))
    ax_neg_h = zeros(UInt8, max(1, n_trs))

    for (tid, tr) in enumerate(trs)
        if tr.is_axial_pos || tr.is_axial_neg
            skip_rot_h[tid] = UInt8(1)
            ax_neg_h[tid] = tr.is_axial_neg ? UInt8(1) : UInt8(0)
        else
            D_src_or_dst = length(tr.D_dst) ≥ length(tr.D_src) ? tr.D_dst : tr.D_src
            for n in eachindex(D_src_or_dst)
                w = 2n + 1
                D_h[1:w, 1:w, n, tid] .= CT.(D_src_or_dst[n])
            end
        end
        for m in 0:(length(tr.A_pos) - 1)
            lo = max(1, m)
            Am = tr.A_pos[m + 1]
            Bm = tr.B_pos[m + 1]
            nd, ns = size(Am)
            A_h[lo:(lo + nd - 1), lo:(lo + ns - 1), m + 1, tid] .= CT.(Am)
            B_h[lo:(lo + nd - 1), lo:(lo + ns - 1), m + 1, tid] .= CT.(Bm)
        end
    end

    e_src = Int32[e[1] for e in edges]
    e_dst = Int32[e[2] for e in edges]
    e_tr  = Int32[e[3] for e in edges]
    e_rev = UInt8[e[4] ? UInt8(1) : UInt8(0) for e in edges]
    if isempty(edges)
        e_src = Int32[1]; e_dst = Int32[1]; e_tr = Int32[1]; e_rev = UInt8[0]
    end

    # Target-CSR incoming edge lists
    buckets = [Int32[] for _ in 1:n_dst]
    for (ei, e) in enumerate(edges)
        push!(buckets[e[2]], Int32(ei))
    end
    in_offs_h = Vector{Int32}(undef, n_dst + 1)
    in_edges_h = Vector{Int32}(undef, max(1, n_edges))
    cur = Int32(1)
    for d in 1:n_dst
        in_offs_h[d] = cur
        for ei in buckets[d]
            in_edges_h[cur] = ei
            cur += Int32(1)
        end
    end
    in_offs_h[n_dst + 1] = cur

    deg_s, ord_s = _ka_mode_tables(N_src_max)
    deg_d, ord_d = _ka_mode_tables(N_dst_max)

    D_d = _ka_upload(ka, D_h)
    is_d = _ka_upload(ka, deg_s)
    sr_d = _ka_upload(ka, skip_rot_h)
    return _KAClusterEdgeBatch{FT, typeof(D_d), typeof(is_d), typeof(sr_d)}(
        n_edges, n_dst, N_src_max * (N_src_max + 2), N_dst_max * (N_dst_max + 2),
        D_d, _ka_upload(ka, A_h), _ka_upload(ka, B_h),
        is_d, _ka_upload(ka, ord_s), _ka_upload(ka, deg_d), _ka_upload(ka, ord_d),
        _ka_upload(ka, src_offs_h), _ka_upload(ka, src_ords_h),
        _ka_upload(ka, dst_offs_h), _ka_upload(ka, dst_ords_h),
        _ka_upload(ka, e_src), _ka_upload(ka, e_dst), _ka_upload(ka, e_tr),
        _ka_upload(ka, e_rev), sr_d, _ka_upload(ka, ax_neg_h),
        _ka_upload(ka, in_offs_h), _ka_upload(ka, in_edges_h))
end

function _ka_apply_edge_batch!(ka::KernelAbstractions.Backend, ::Type{FT},
        Y_dst, batch::_KAClusterEdgeBatch{FT}, X_src) where {FT <: AbstractFloat}
    batch.n_edges == 0 && return Y_dst
    CT = Complex{FT}
    K = size(X_src, 2)
    bytes_per_edge = sizeof(CT) * 2 * (batch.M_src + batch.M_dst) * K
    e_tile = clamp(fld(64 * 1024 * 1024, max(1, bytes_per_edge)), 1, batch.n_edges)
    X_rot = allocate(ka, CT, batch.M_src, 2, e_tile, K)
    Y_rot = allocate(ka, CT, batch.M_dst, 2, e_tile, K)

    for e_first in 1:e_tile:batch.n_edges
        n_e = min(e_tile, batch.n_edges - e_first + 1)
        e_off = Int32(e_first - 1)
        _ka_cluster_rot_in_kernel!(ka)(X_rot, X_src, batch.D_mat,
            batch.deg_src, batch.ord_src, batch.src_offs, batch.src_ords,
            batch.edge_src, batch.edge_tr, batch.edge_rev, batch.tr_skip_rot, e_off;
            ndrange = (batch.M_src, n_e, K))
        _ka_cluster_axial_kernel!(ka)(Y_rot, X_rot, batch.A_mat, batch.B_mat,
            batch.deg_dst, batch.ord_dst, batch.src_ords, batch.dst_ords,
            batch.edge_src, batch.edge_dst, batch.edge_tr, batch.edge_rev,
            batch.tr_axial_neg, e_off;
            ndrange = (batch.M_dst, n_e, K))
        _ka_cluster_rot_out_accum_kernel!(ka)(Y_dst, Y_rot, batch.D_mat,
            batch.deg_dst, batch.ord_dst, batch.dst_offs, batch.dst_ords,
            batch.in_offs, batch.in_edges, batch.edge_tr, batch.tr_skip_rot,
            Int32(e_first), Int32(e_first + n_e - 1);
            ndrange = (batch.M_dst, batch.n_dst_nodes, K))
    end
    return Y_dst
end

struct _KAClusterMonomers{FT, AV, AI, AU}
    d_tot::Int
    row_monomer::AI
    row_local::AI
    mon_offs::AI
    mon_dims::AI
    mon_is_mie::AU
    mie_diag::AV
    dense_offs::AI
    dense_vals::AV
end

function _ka_upload_monomers(ka::KernelAbstractions.Backend, ::Type{FT},
        ops::Vector{_MonomerOp}, ranges::Vector{UnitRange{Int}}) where {FT <: AbstractFloat}
    CT = Complex{FT}
    Np = length(ops)
    d_tot = last(ranges[end])
    row_mon = Vector{Int32}(undef, d_tot)
    row_loc = Vector{Int32}(undef, d_tot)
    mon_offs = Int32[Int32(first(rg) - 1) for rg in ranges]
    mon_dims = Int32[Int32(op.dim) for op in ops]
    mon_mie = UInt8[op.kind === :mie ? UInt8(1) : UInt8(0) for op in ops]
    mie_diag = zeros(CT, d_tot)
    dense_offs = zeros(Int32, Np)
    tot_dense = sum(op -> op.kind === :mie ? 0 : op.dim * op.dim, ops; init = 0)
    dense_vals = zeros(CT, max(1, tot_dense))
    cur_d = 0
    for i in 1:Np
        rg = ranges[i]
        for (lr, r) in enumerate(rg)
            row_mon[r] = Int32(i)
            row_loc[r] = Int32(lr)
        end
        if ops[i].kind === :mie
            mie_diag[rg] .= CT.(ops[i].diag)
        else
            dense_offs[i] = Int32(cur_d)
            len = ops[i].dim * ops[i].dim
            dense_vals[(cur_d + 1):(cur_d + len)] .= CT.(vec(ops[i].dense))
            cur_d += len
        end
    end
    md_d = _ka_upload(ka, mie_diag)
    rm_d = _ka_upload(ka, row_mon)
    mm_d = _ka_upload(ka, mon_mie)
    return _KAClusterMonomers{FT, typeof(md_d), typeof(rm_d), typeof(mm_d)}(
        d_tot, rm_d, _ka_upload(ka, row_loc), _ka_upload(ka, mon_offs),
        _ka_upload(ka, mon_dims), mm_d, md_d, _ka_upload(ka, dense_offs),
        _ka_upload(ka, dense_vals))
end

struct _KAClusterDirectAction{B, FT, EB, MN}
    ka_backend::B
    d_tot::Int
    batch::EB
    monomers::MN
end

function TransitionMatrices._ka_build_cluster_direct_action(bk::KABackend{B, FT},
        cpu_act::_ClusterDirectAction) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    Np = length(cpu_act.ops)
    offs = Int32[Int32(first(rg) - 1) for rg in cpu_act.ranges]
    ords = Int32[Int32(op.N) for op in cpu_act.ops]
    trs = _FactoredTranslator[]
    edges = Tuple{Int, Int, Int, Bool}[]
    for ((i, j), tr) in cpu_act.pair_tr
        push!(trs, tr)
        tid = length(trs)
        push!(edges, (j, i, tid, false))
        push!(edges, (i, j, tid, true))
    end
    batch = _ka_upload_edge_batch(ka, FT, trs, edges, offs, ords, offs, ords)
    mon = _ka_upload_monomers(ka, FT, cpu_act.ops, cpu_act.ranges)
    return _KAClusterDirectAction{B, FT, typeof(batch), typeof(mon)}(ka, mon.d_tot, batch, mon)
end

function (act::_KAClusterDirectAction{B, FT})(P_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = act.ka_backend
    CT = Complex{FT}
    K = size(P_host, 2)
    P_dev = _ka_upload(ka, CT.(P_host))
    H_dev = KernelAbstractions.zeros(ka, CT, act.d_tot, K)
    Y_dev = allocate(ka, CT, act.d_tot, K)
    _ka_apply_edge_batch!(ka, FT, H_dev, act.batch, P_dev)
    mon = act.monomers
    _ka_cluster_apply_monomers_kernel!(ka)(Y_dev, P_dev, H_dev,
        mon.row_monomer, mon.row_local, mon.mon_offs, mon.mon_dims,
        mon.mon_is_mie, mon.mie_diag, mon.dense_offs, mon.dense_vals;
        ndrange = (act.d_tot, K))
    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end

struct _KAClusterLeafPrecond{B, FT, AV, AI}
    ka_backend::B
    d_tot::Int
    row_leaf::AI
    row_leaf_pos::AI
    leaf_inv_offs::AI
    leaf_dims::AI
    leaf_row_map::AI
    leaf_inv_vals::AV
end

function (P::_KAClusterLeafPrecond{B, FT})(X_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = P.ka_backend
    CT = Complex{FT}
    K = size(X_host, 2)
    X_dev = _ka_upload(ka, CT.(X_host))
    Y_dev = allocate(ka, CT, P.d_tot, K)
    _ka_cluster_leaf_precond_kernel!(ka)(Y_dev, X_dev,
        P.row_leaf, P.row_leaf_pos, P.leaf_inv_offs, P.leaf_dims,
        P.leaf_row_map, P.leaf_inv_vals;
        ndrange = (P.d_tot, K))
    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end

struct _KAClusterFMMAction{B, FT, EB, MN, PR}
    ka_backend::B
    has_far::Bool
    d_tot::Int
    box_d_tot::Int
    m2m_leaf::EB
    m2m_levels::Vector{EB}   # bottom-up level batches
    m2l_batch::EB
    l2l_levels::Vector{EB}   # top-down level batches
    l2l_leaf::EB
    near_batch::EB
    monomers::MN
    precond::PR
end

function TransitionMatrices._ka_build_cluster_fmm_action(bk::KABackend{B, FT},
        cpu_fmm::_ClusterFMMAction) where {B <: KernelAbstractions.Backend, FT <: AbstractFloat}
    ka = bk.backend
    CT = Complex{FT}
    n_boxes = length(cpu_fmm.nodes)
    has_far = cpu_fmm.has_far

    mon_offs = Int32[Int32(first(rg) - 1) for rg in cpu_fmm.ranges]
    mon_ords = Int32[Int32(op.N) for op in cpu_fmm.ops]

    # 1. Near-field monomer batch (always built)
    near_trs = _FactoredTranslator[]
    near_edges = Tuple{Int, Int, Int, Bool}[]
    for ((a, b), tr) in cpu_fmm.near_tr
        push!(near_trs, tr)
        tid = length(near_trs)
        push!(near_edges, (b, a, tid, false))
        push!(near_edges, (a, b, tid, true))
    end
    near_batch = _ka_upload_edge_batch(ka, FT, near_trs, near_edges,
        mon_offs, mon_ords, mon_offs, mon_ords)
    EBType = typeof(near_batch)

    # 2. Far-field M2M / M2L / L2L batches (only uploaded when has_far == true)
    if has_far
        box_ords = Int32[Int32(nd.order) for nd in cpu_fmm.nodes]
        box_offs = Vector{Int32}(undef, n_boxes)
        cur_b = 0
        for id in 1:n_boxes
            box_offs[id] = Int32(cur_b)
            cur_b += 2 * cpu_fmm.nodes[id].order * (cpu_fmm.nodes[id].order + 2)
        end
        box_d_tot = cur_b

        m2m_leaf_edges = Tuple{Int, Int, Int, Bool}[]
        l2l_leaf_edges = Tuple{Int, Int, Int, Bool}[]
        for lid in cpu_fmm.leaf_ids
            for i in cpu_fmm.nodes[lid].monomers
                push!(m2m_leaf_edges, (i, lid, i, false))
                push!(l2l_leaf_edges, (lid, i, i, true))
            end
        end
        m2m_leaf = _ka_upload_edge_batch(ka, FT, cpu_fmm.m2m_monomer, m2m_leaf_edges,
            mon_offs, mon_ords, box_offs, box_ords)
        l2l_leaf = _ka_upload_edge_batch(ka, FT, cpu_fmm.m2m_monomer, l2l_leaf_edges,
            box_offs, box_ords, mon_offs, mon_ords)

        depth_of = zeros(Int, n_boxes)
        for id in cpu_fmm.preorder
            pid = cpu_fmm.nodes[id].parent
            depth_of[id] = pid == 0 ? 0 : depth_of[pid] + 1
        end
        max_depth = maximum(depth_of)
        m2m_levels = EBType[]
        l2l_levels = EBType[]
        for lvl in max_depth:-1:1
            trs_l = _FactoredTranslator[]
            e_up = Tuple{Int, Int, Int, Bool}[]
            for id in 1:n_boxes
                depth_of[id] == lvl || continue
                pid = cpu_fmm.nodes[id].parent
                pid == 0 && continue
                push!(trs_l, cpu_fmm.m2m_child[id])
                push!(e_up, (id, pid, length(trs_l), false))
            end
            isempty(e_up) && continue
            push!(m2m_levels, _ka_upload_edge_batch(ka, FT, trs_l, e_up,
                box_offs, box_ords, box_offs, box_ords))
        end
        for lvl in 1:max_depth
            trs_l = _FactoredTranslator[]
            e_dn = Tuple{Int, Int, Int, Bool}[]
            for id in 1:n_boxes
                depth_of[id] == lvl || continue
                pid = cpu_fmm.nodes[id].parent
                pid == 0 && continue
                push!(trs_l, cpu_fmm.m2m_child[id])
                push!(e_dn, (pid, id, length(trs_l), true))
            end
            isempty(e_dn) && continue
            push!(l2l_levels, _ka_upload_edge_batch(ka, FT, trs_l, e_dn,
                box_offs, box_ords, box_offs, box_ords))
        end

        m2l_trs = _FactoredTranslator[]
        m2l_edges = Tuple{Int, Int, Int, Bool}[]
        for ((a, b), tr) in cpu_fmm.m2l_tr
            push!(m2l_trs, tr)
            tid = length(m2l_trs)
            push!(m2l_edges, (b, a, tid, false))
            push!(m2l_edges, (a, b, tid, true))
        end
        m2l_batch = _ka_upload_edge_batch(ka, FT, m2l_trs, m2l_edges,
            box_offs, box_ords, box_offs, box_ords)
    else
        box_d_tot = 0
        m2m_leaf = near_batch
        l2l_leaf = near_batch
        m2l_batch = near_batch
        m2m_levels = EBType[]
        l2l_levels = EBType[]
    end

    # 3. Monomers & pre-inverted GPU leaf Block-Jacobi preconditioner
    mon = _ka_upload_monomers(ka, FT, cpu_fmm.ops, cpu_fmm.ranges)
    pc_cpu = cpu_fmm.precond
    n_leaves = length(pc_cpu.leaf_monomers)
    row_leaf = Vector{Int32}(undef, mon.d_tot)
    row_leaf_pos = Vector{Int32}(undef, mon.d_tot)
    leaf_dims = Vector{Int32}(undef, n_leaves)
    leaf_inv_offs = Vector{Int32}(undef, n_leaves)
    leaf_row_map = Vector{Int32}(undef, n_leaves + mon.d_tot)
    tot_inv = 0
    cur_map = n_leaves
    for li in 1:n_leaves
        leaf_row_map[li] = Int32(cur_map)
        dim = 0
        for mi in pc_cpu.leaf_monomers[li]
            for r in pc_cpu.monomer_ranges[mi]
                dim += 1
                cur_map += 1
                leaf_row_map[cur_map] = Int32(r)
                row_leaf[r] = Int32(li)
                row_leaf_pos[r] = Int32(dim)
            end
        end
        leaf_dims[li] = Int32(dim)
        leaf_inv_offs[li] = Int32(tot_inv)
        tot_inv += dim * dim
    end
    leaf_inv_vals = Vector{CT}(undef, max(1, tot_inv))
    for li in 1:n_leaves
        dim = Int(leaf_dims[li])
        inv_blk = pc_cpu.leaf_lu[li] \ Matrix{ComplexF64}(I, dim, dim)
        off = Int(leaf_inv_offs[li])
        leaf_inv_vals[(off + 1):(off + dim * dim)] .= CT.(vec(inv_blk))
    end
    liv_d = _ka_upload(ka, leaf_inv_vals)
    rl_d = _ka_upload(ka, row_leaf)
    precond = _KAClusterLeafPrecond{B, FT, typeof(liv_d), typeof(rl_d)}(
        ka, mon.d_tot, rl_d, _ka_upload(ka, row_leaf_pos),
        _ka_upload(ka, leaf_inv_offs), _ka_upload(ka, leaf_dims),
        _ka_upload(ka, leaf_row_map), liv_d)

    return _KAClusterFMMAction{B, FT, EBType, typeof(mon), typeof(precond)}(
        ka, has_far, mon.d_tot, box_d_tot, m2m_leaf, m2m_levels, m2l_batch, l2l_levels,
        l2l_leaf, near_batch, mon, precond)
end

function (fmm::_KAClusterFMMAction{B, FT})(P_host::AbstractMatrix{ComplexF64}) where {B, FT}
    ka = fmm.ka_backend
    CT = Complex{FT}
    K = size(P_host, 2)
    P_dev = _ka_upload(ka, CT.(P_host))
    H_dev = KernelAbstractions.zeros(ka, CT, fmm.d_tot, K)
    Y_dev = allocate(ka, CT, fmm.d_tot, K)

    if fmm.has_far
        M_dev = KernelAbstractions.zeros(ka, CT, fmm.box_d_tot, K)
        L_dev = KernelAbstractions.zeros(ka, CT, fmm.box_d_tot, K)
        _ka_apply_edge_batch!(ka, FT, M_dev, fmm.m2m_leaf, P_dev)
        for lvl_batch in fmm.m2m_levels
            _ka_apply_edge_batch!(ka, FT, M_dev, lvl_batch, M_dev)
        end
        _ka_apply_edge_batch!(ka, FT, L_dev, fmm.m2l_batch, M_dev)
        for lvl_batch in fmm.l2l_levels
            _ka_apply_edge_batch!(ka, FT, L_dev, lvl_batch, L_dev)
        end
        _ka_apply_edge_batch!(ka, FT, H_dev, fmm.l2l_leaf, L_dev)
    end
    _ka_apply_edge_batch!(ka, FT, H_dev, fmm.near_batch, P_dev)
    mon = fmm.monomers
    _ka_cluster_apply_monomers_kernel!(ka)(Y_dev, P_dev, H_dev,
        mon.row_monomer, mon.row_local, mon.mon_offs, mon.mon_dims,
        mon.mon_is_mie, mon.mie_diag, mon.dense_offs, mon.dense_vals;
        ndrange = (fmm.d_tot, K))

    synchronize(ka)
    return ComplexF64.(Array(Y_dev))
end

end # module TransitionMatricesKAExt
