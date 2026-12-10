# ── Cubed-sphere high-order Chebyshev surface meshes & Duffy quadrature ───────
#
# Adapted from Guanglang Xu (2026), "An adaptive surface-integral T-matrix
# method for light scattering by irregular dielectric particles" (MIT License,
# zenodo.24000896).

# Analytical radial_value_and_gradient for built-in smooth star-shaped geometries
# (GaussianRandomSphere already defines radial_value_and_gradient in shapes/gaussian_sphere.jl).

function radial_value_and_gradient(s::Spheroid{T}, û) where {T}
    TF = float(promote_type(T, eltype(û)))
    u = SVector{3, TF}(TF(û[1]), TF(û[2]), TF(û[3]))
    un = hypot(u[1], u[2], u[3])
    un > zero(TF) || throw(ArgumentError("Direction vector must be non-zero"))
    u = u / un
    ia2 = inv(TF(s.a)^2)
    ic2 = inv(TF(s.c)^2)
    w = SVector{3, TF}(u[1] * ia2, u[2] * ia2, u[3] * ic2)
    inv_r2 = u[1] * w[1] + u[2] * w[2] + u[3] * w[3]
    r = inv(sqrt(inv_r2))
    r3 = r^3
    g = -r3 * (w - inv_r2 * u)
    return r, g
end

radial_value(s::Spheroid, û) = first(radial_value_and_gradient(s, û))

function radial_value_and_gradient(s::Chebyshev{T}, û) where {T}
    TF = float(promote_type(T, eltype(û)))
    u = SVector{3, TF}(TF(û[1]), TF(û[2]), TF(û[3]))
    un = hypot(u[1], u[2], u[3])
    un > zero(TF) || throw(ArgumentError("Direction vector must be non-zero"))
    u = u / un
    # r(ϑ) = r₀ (1 + ε cos(n ϑ)) = r₀ (1 + ε Tₙ(u_z))
    # Use atan(hypot(ux, uy), uz) so poles u = (0, 0, ±1) stay Dual-finite (no acos(±1) NaN).
    ρ_u = hypot(u[1], u[2])
    ϑ = _sie_primal(ρ_u) > 0.0 ? atan(ρ_u, u[3]) : (_sie_primal(u[3]) ≥ 0.0 ? zero(TF) : TF(π))
    n = s.n
    r₀ = TF(s.r₀)
    ε = TF(s.ε)
    r = r₀ * (one(TF) + ε * cos(n * ϑ))
    # dr/d(cos ϑ) = r₀ ε * n sin(n ϑ) / sin(ϑ)
    sϑ = sin(ϑ)
    dT = if sϑ < sqrt(eps(TF))
        u[3] ≥ zero(TF) ? TF(n * n) : (isodd(n) ? TF(n * n) : -TF(n * n))
    else
        n * sin(n * ϑ) / sϑ
    end
    dr_duz = r₀ * ε * dT
    # Tangential gradient of u_z on the unit sphere is e_z - u_z û
    g = dr_duz * SVector{3, TF}(-u[3] * u[1], -u[3] * u[2], one(TF) - u[3] * u[3])
    return r, g
end

radial_value(s::Chebyshev, û) = first(radial_value_and_gradient(s, û))

@inline function _sie_cross3(a::SVector{3}, b::SVector{3})
    return SVector(a[2] * b[3] - a[3] * b[2],
                   a[3] * b[1] - a[1] * b[3],
                   a[1] * b[2] - a[2] * b[1])
end

@inline function _sie_dot3(a::SVector{3}, b::SVector{3})
    return a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
end

@inline _sie_norm3(a::SVector{3, T}) where {T} = hypot(a[1], a[2], a[3])
@inline _sie_primal(x::Real) = Float64(ForwardDiff.value(x))
@inline _sie_primal3(a::SVector{3}) = SVector{3, Float64}(
    _sie_primal(a[1]), _sie_primal(a[2]), _sie_primal(a[3]))

function _sie_chebyshev_nodes(order::Int)
    order ≥ 2 || throw(ArgumentError("Patch node order must be ≥ 2"))
    return [cos((2k - 1) * π / (2 * order)) for k in 1:order]
end

function _sie_barycentric_matrix(nodes::Vector{Float64}, queries::Vector{Float64})
    n = length(nodes)
    m = length(queries)
    w = ones(Float64, n)
    for i in 1:n
        p = 1.0
        for j in 1:n
            i == j && continue
            p *= nodes[i] - nodes[j]
        end
        w[i] = inv(p)
    end
    w ./= maximum(abs, w)
    B = Matrix{Float64}(undef, m, n)
    for qi in 1:m
        q = queries[qi]
        exact = 0
        for j in 1:n
            if q == nodes[j]
                exact = j
                break
            end
        end
        if exact != 0
            for j in 1:n
                B[qi, j] = j == exact ? 1.0 : 0.0
            end
        else
            s = 0.0
            for j in 1:n
                v = w[j] / (q - nodes[j])
                B[qi, j] = v
                s += v
            end
            inv_s = inv(s)
            for j in 1:n
                B[qi, j] *= inv_s
            end
        end
    end
    return B
end

struct _SIEPatch{S, RT <: Real}
    shape::S
    center_offset::SVector{3, RT}
    face_normal::SVector{3, Float64}
    axis1::SVector{3, Float64}
    axis2::SVector{3, Float64}
    u0::Float64
    u1::Float64
    v0::Float64
    v1::Float64
    patch_center::SVector{3, Float64}
    bound_radius::Float64
end

# Fast patch evaluation returning only (pos, n̂, jac), skipping unused tangent frame (t1, t2)
@inline function _sie_eval_patch_pos_n_jac(p::_SIEPatch{S, RT}, u::Float64, v::Float64) where {S, RT}
    cube = p.face_normal + u * p.axis1 + v * p.axis2
    inv_len = inv(_sie_norm3(cube))
    dir = cube * inv_len
    d1 = (p.axis1 - dir * _sie_dot3(dir, p.axis1)) * inv_len
    d2 = (p.axis2 - dir * _sie_dot3(dir, p.axis2)) * inv_len
    r, grad = radial_value_and_gradient(p.shape, dir)
    rT = RT(r)
    gT = SVector{3, RT}(RT(grad[1]), RT(grad[2]), RT(grad[3]))
    dr1 = _sie_dot3(gT, d1)
    dr2 = _sie_dot3(gT, d2)
    dp1 = rT * d1 + dr1 * dir
    dp2 = rT * d2 + dr2 * dir
    raw_n = _sie_cross3(dp1, dp2)
    jac = _sie_norm3(raw_n)
    n̂ = raw_n * inv(jac)
    pos = p.center_offset + rT * dir
    return pos, n̂, jac
end

function _sie_eval_patch(p::_SIEPatch{S, RT}, u::Float64, v::Float64) where {S, RT}
    cube = p.face_normal + u * p.axis1 + v * p.axis2
    len = _sie_norm3(cube)
    inv_len = inv(len)
    dir = cube * inv_len
    d1 = (p.axis1 - dir * _sie_dot3(dir, p.axis1)) * inv_len
    d2 = (p.axis2 - dir * _sie_dot3(dir, p.axis2)) * inv_len
    r, grad = radial_value_and_gradient(p.shape, dir)
    rT = RT(r)
    gT = SVector{3, RT}(RT(grad[1]), RT(grad[2]), RT(grad[3]))
    dr1 = _sie_dot3(gT, d1)
    dr2 = _sie_dot3(gT, d2)
    dp1 = rT * d1 + dr1 * dir
    dp2 = rT * d2 + dr2 * dir
    raw_n = _sie_cross3(dp1, dp2)
    jac = _sie_norm3(raw_n)
    n̂ = raw_n / jac
    t1 = dp1 / _sie_norm3(dp1)
    t2 = _sie_cross3(n̂, t1)
    pos = p.center_offset + rT * dir
    return pos, n̂, jac, t1, t2
end

function _sie_project_target(p::_SIEPatch, target::SVector{3})
    rel = _sie_primal3(target) - _sie_primal3(p.center_offset)
    denom = _sie_dot3(rel, p.face_normal)
    if denom ≤ 0.0
        return 0.5 * (p.u0 + p.u1), 0.5 * (p.v0 + p.v1)
    end
    u = clamp(_sie_dot3(rel, p.axis1) / denom, p.u0, p.u1)
    v = clamp(_sie_dot3(rel, p.axis2) / denom, p.v0, p.v1)
    return u, v
end

struct _SIEMesh{S, RT <: Real}
    shape::S
    center_offset::SVector{3, RT}
    subdivisions::Int
    order::Int
    local_nodes::Vector{Float64}
    patches::Vector{_SIEPatch{S, RT}}
    positions::Vector{SVector{3, RT}}
    normals::Vector{SVector{3, RT}}
    t1::Vector{SVector{3, RT}}
    t2::Vector{SVector{3, RT}}
    scale_radius::Float64
end

const _CUBE_FACES = (
    (SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), SVector(0.0, 0.0, 1.0)),
    (SVector(-1.0, 0.0, 0.0), SVector(0.0, -1.0, 0.0), SVector(0.0, 0.0, 1.0)),
    (SVector(0.0, 1.0, 0.0), SVector(-1.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0)),
    (SVector(0.0, -1.0, 0.0), SVector(1.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0)),
    (SVector(0.0, 0.0, 1.0), SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0)),
    (SVector(0.0, 0.0, -1.0), SVector(1.0, 0.0, 0.0), SVector(0.0, -1.0, 0.0)),
)

function _sie_build_mesh(s::AbstractShape{TS}, subdivisions::Int, order::Int;
        center_offset::SVector{3} = SVector(0.0, 0.0, 0.0)) where {TS}
    subdivisions ≥ 1 || throw(ArgumentError("subdivisions must be ≥ 1"))
    order ≥ 2 || throw(ArgumentError("node order must be ≥ 2"))
    # Preserve Float64 for non-Dual shapes (e.g. BigFloat/Double64) in forward SIE solves,
    # while propagating ForwardDiff.Dual tangents during SIELinearization.
    RT = (TS <: ForwardDiff.Dual || eltype(center_offset) <: ForwardDiff.Dual) ?
         float(promote_type(TS, eltype(center_offset), Float64)) : Float64
    c_off = SVector{3, RT}(RT(center_offset[1]), RT(center_offset[2]), RT(center_offset[3]))
    local_nodes = _sie_chebyshev_nodes(order)
    edges = range(-1.0, 1.0; length = subdivisions + 1)
    patches = _SIEPatch{typeof(s), RT}[]
    sizehint!(patches, 6 * subdivisions^2)

    for (fn, a1, a2) in _CUBE_FACES
        for j in 1:subdivisions, i in 1:subdivisions
            u0, u1 = edges[i], edges[i + 1]
            v0, v1 = edges[j], edges[j + 1]
            um, vm = 0.5 * (u0 + u1), 0.5 * (v0 + v1)
            tmp = _SIEPatch{typeof(s), RT}(s, c_off, fn, a1, a2, u0, u1, v0, v1,
                SVector(0.0, 0.0, 0.0), 1.0)
            pc_raw, _, _, _, _ = _sie_eval_patch(tmp, um, vm)
            pc = _sie_primal3(pc_raw)
            # Tight patch bounding radius sampled on a 5×5 subgrid with 1.15 safety factor
            rmax_p = 0.0
            for sv in range(v0, v1; length = 5), su in range(u0, u1; length = 5)
                pt_raw, _, _, _, _ = _sie_eval_patch(tmp, su, sv)
                d = _sie_norm3(_sie_primal3(pt_raw) - pc)
                d > rmax_p && (rmax_p = d)
            end
            push!(patches, _SIEPatch{typeof(s), RT}(s, c_off, fn, a1, a2, u0, u1, v0, v1,
                pc, 1.15 * rmax_p))
        end
    end

    n_nodes = length(patches) * order^2
    positions = Vector{SVector{3, RT}}(undef, n_nodes)
    normals = Vector{SVector{3, RT}}(undef, n_nodes)
    t1s = Vector{SVector{3, RT}}(undef, n_nodes)
    t2s = Vector{SVector{3, RT}}(undef, n_nodes)
    idx = 0
    for p in patches
        um, hu = 0.5 * (p.u0 + p.u1), 0.5 * (p.u1 - p.u0)
        vm, hv = 0.5 * (p.v0 + p.v1), 0.5 * (p.v1 - p.v0)
        for lu in local_nodes, lv in local_nodes
            idx += 1
            pos, n̂, _, t1, t2 = _sie_eval_patch(p, um + hu * lu, vm + hv * lv)
            positions[idx] = pos
            normals[idx] = n̂
            t1s[idx] = t1
            t2s[idx] = t2
        end
    end
    return _SIEMesh{typeof(s), RT}(s, c_off, subdivisions, order, local_nodes, patches,
        positions, normals, t1s, t2s, _sie_primal(rmax(s)))
end

struct _SIEPublicRule{RT <: Real}
    order::Int
    interp_1d::Matrix{Float64}
    basis::Matrix{Float64}          # (q^2, p^2): maps local Chebyshev nodes -> Gauss nodes
    positions::Vector{SVector{3, RT}}
    normals::Vector{SVector{3, RT}}
    weights::Vector{RT}
end

function _sie_public_rule(mesh::_SIEMesh{S, RT}, q_order::Int) where {S, RT}
    (q_order ≥ 2 && iseven(q_order)) ||
        throw(ArgumentError("Public quadrature order must be an even integer ≥ 2"))
    xg, wg = gausslegendre(Float64, q_order)
    interp = _sie_barycentric_matrix(mesh.local_nodes, xg)
    p = mesh.order
    q2 = q_order^2
    p2 = p^2
    # Ordering matches `(lu, lv)` in `_sie_build_mesh` (lv fastest, lu outer)
    basis = Matrix{Float64}(undef, q2, p2)
    qi = 0
    for iu in 1:q_order, iv in 1:q_order
        qi += 1
        pj = 0
        for ju in 1:p, jv in 1:p
            pj += 1
            basis[qi, pj] = interp[iu, ju] * interp[iv, jv]
        end
    end

    n_pts = length(mesh.patches) * q2
    positions = Vector{SVector{3, RT}}(undef, n_pts)
    normals = Vector{SVector{3, RT}}(undef, n_pts)
    weights = Vector{RT}(undef, n_pts)
    idx = 0
    for patch in mesh.patches
        um, hu = 0.5 * (patch.u0 + patch.u1), 0.5 * (patch.u1 - patch.u0)
        vm, hv = 0.5 * (patch.v0 + patch.v1), 0.5 * (patch.v1 - patch.v0)
        area_scale = hu * hv
        for iu in 1:q_order, iv in 1:q_order
            idx += 1
            pos, n̂, jac, _, _ = _sie_eval_patch(patch, um + hu * xg[iu], vm + hv * xg[iv])
            positions[idx] = pos
            normals[idx] = n̂
            weights[idx] = wg[iu] * wg[iv] * area_scale * jac
        end
    end
    return _SIEPublicRule{RT}(q_order, interp, basis, positions, normals, weights)
end

# ── Duffy polar-graded quadrature on a rectangle around projected origin ──────

function _sie_triangle_angular_rule(f1::Float64, f2::Float64, s1::Float64, s2::Float64,
        xg::Vector{Float64}, wg::Vector{Float64})
    e1, e2 = s1 - f1, s2 - f2
    len2 = e1 * e1 + e2 * e2
    center = clamp(-(f1 * e1 + f2 * e2) / len2, 0.0, 1.0)
    width = max(abs(f1 * s2 - f2 * s1) / len2, eps(Float64))
    edges = Float64[0.0, 1.0, center]
    step = width
    while step < 1.0
        push!(edges, max(0.0, center - step))
        push!(edges, min(1.0, center + step))
        step *= 4.0
    end
    sort!(edges)
    unique!(edges)
    angles = Float64[]
    measures = Float64[]
    for k in 1:(length(edges) - 1)
        lo, hi = edges[k], edges[k + 1]
        hi - lo ≤ 0.0 && continue
        mid = 0.5 * (lo + hi)
        half = 0.5 * (hi - lo)
        for (x, w) in zip(xg, wg)
            push!(angles, mid + half * x)
            push!(measures, half * w)
        end
    end
    return angles, measures
end

function _sie_duffy_rule(p::_SIEPatch, u_orig::Float64, v_orig::Float64,
        near_order::Int, dist_ratio::Float64)
    xg, wg = gausslegendre(Float64, near_order)
    edges = Float64[0.0]
    if 0.0 < dist_ratio < 1.0
        e = dist_ratio
        while e < 1.0
            push!(edges, e)
            e *= 4.0
        end
    end
    push!(edges, 1.0)

    r_nodes = Float64[]
    r_weights = Float64[]
    for k in 1:(length(edges) - 1)
        lo, hi = edges[k], edges[k + 1]
        mid, half = 0.5 * (lo + hi), 0.5 * (hi - lo)
        for (x, w) in zip(xg, wg)
            push!(r_nodes, mid + half * x)
            push!(r_weights, half * w)
        end
    end

    corners = ((p.u0, p.v0), (p.u1, p.v0), (p.u1, p.v1), (p.u0, p.v1))
    us = Float64[]
    vs = Float64[]
    ws = Float64[]
    for ci in 1:4
        c1 = corners[ci]
        c2 = corners[mod1(ci + 1, 4)]
        f1, f2 = c1[1] - u_orig, c1[2] - v_orig
        s1, s2 = c2[1] - u_orig, c2[2] - v_orig
        det = abs(f1 * s2 - f2 * s1)
        det == 0.0 && continue
        angs, aw = _sie_triangle_angular_rule(f1, f2, s1, s2, xg, wg)
        for (rn, rw) in zip(r_nodes, r_weights)
            rw_r = det * rw * rn
            for (ang, w_ang) in zip(angs, aw)
                ray_u = (1.0 - ang) * f1 + ang * s1
                ray_v = (1.0 - ang) * f2 + ang * s2
                push!(us, u_orig + rn * ray_u)
                push!(vs, v_orig + rn * ray_v)
                push!(ws, rw_r * w_ang)
            end
        end
    end
    return us, vs, ws
end

function _sie_near_patch_lists(mesh::_SIEMesh, near_factor::Float64)
    n_t = length(mesh.positions)
    n_p = length(mesh.patches)
    near_lists = [Int[] for _ in 1:n_t]
    n_p == 0 && return near_lists

    max_r = maximum(p.bound_radius for p in mesh.patches)
    cell_width = near_factor * max_r
    inv_cw = inv(cell_width)
    bins = Dict{NTuple{3, Int}, Vector{Int}}()
    for pi in 1:n_p
        c = mesh.patches[pi].patch_center
        key = (floor(Int, c[1] * inv_cw), floor(Int, c[2] * inv_cw), floor(Int, c[3] * inv_cw))
        push!(get!(bins, key, Int[]), pi)
    end

    for ti in 1:n_t
        pt = _sie_primal3(mesh.positions[ti])
        gx = floor(Int, pt[1] * inv_cw)
        gy = floor(Int, pt[2] * inv_cw)
        gz = floor(Int, pt[3] * inv_cw)
        lst = near_lists[ti]
        for dz in -1:1, dy in -1:1, dx in -1:1
            cands = get(bins, (gx + dx, gy + dy, gz + dz), nothing)
            cands === nothing && continue
            for pi in cands
                patch = mesh.patches[pi]
                if _sie_norm3(patch.patch_center - pt) ≤ near_factor * patch.bound_radius
                    push!(lst, pi)
                end
            end
        end
        sort!(lst)
    end
    return near_lists
end
