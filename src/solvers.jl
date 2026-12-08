# ── Two-layer solver API ──────────────────────────────────────────────────────
#
# The T-matrix of an axisymmetric scatterer can be obtained by several methods
# (classic EBCM, the cancellation-free `stable` EBCM, the Sh-matrix moment
# separation, IITM), each with its own discretization knobs. This file unifies
# them behind one verb, `transition_matrix(s, λ, solver)`, organized into two
# clearly separated layers:
#
#   • Fixed solution  — a solver carrying an explicit discretization; one build.
#       transition_matrix(s, λ, EBCM(nₘₐₓ, Ng; stable))
#       transition_matrix(s, λ, IITM(nₘₐₓ, Nr, Nϑ))
#       transition_matrix(s, λ, ShMatrix(nₘₐₓ, Ng))
#
#   • Iterative solver — wraps a method + convergence policy and sweeps the
#     discretization until the scattering/extinction efficiencies stabilize.
#       transition_matrix(s, λ, Iterative(EBCM; stable, threshold, …))
#
# Each fixed solver dispatches to the underlying implementation unchanged; the
# iterative driver reuses `routine_mishchenko` and the `m=0` efficiency probes.

"""
    AbstractSolver

Supertype of every T-matrix solver. A solver is either a fixed-discretization
solver ([`EBCM`](@ref), [`IITM`](@ref), [`ShMatrix`](@ref) — subtypes of
`AbstractFixedSolver`) or an [`Iterative`](@ref) wrapper that converges one.
"""
abstract type AbstractSolver end

"Supertype of fixed-discretization solvers (one build, no iteration)."
abstract type AbstractFixedSolver <: AbstractSolver end

# ── Fixed solvers ─────────────────────────────────────────────────────────────
"""
    EBCM(nₘₐₓ, Ng; stable = false)

Fixed-discretization Extended Boundary Condition Method solver: truncation order
`nₘₐₓ` and `Ng` Gauss–Legendre quadrature points. `stable = true` assembles the
`𝐔` matrix with the cancellation-free `F⁺` formulation (spheroids only). Used as
`transition_matrix(s, λ, EBCM(nₘₐₓ, Ng))`.
"""
struct EBCM <: AbstractFixedSolver
    nₘₐₓ::Int
    Ng::Int
    stable::Bool
end
EBCM(nₘₐₓ::Integer, Ng::Integer; stable::Bool = false) = EBCM(Int(nₘₐₓ), Int(Ng), stable)

"""
    IITM(nₘₐₓ, Nr, Nϑ; rₘᵢₙ = nothing)
    IITM(nₘₐₓ, Nr, Nϑ, Nφ; rₘᵢₙ = nothing)

Fixed-discretization invariant-imbedding (IITM) solver: order `nₘₐₓ`, `Nr` radial
and `Nϑ` zenithal quadrature points (plus `Nφ` azimuthal points for arbitrary /
N-fold shapes). `rₘᵢₙ` defaults to `rmin(s)` when left `nothing`.
"""
struct IITM{F} <: AbstractFixedSolver
    nₘₐₓ::Int
    Nr::Int
    Nϑ::Int
    Nφ::Union{Nothing, Int}
    rₘᵢₙ::F
end
function IITM(nₘₐₓ::Integer, Nr::Integer, Nϑ::Integer; rₘᵢₙ = nothing)
    IITM(Int(nₘₐₓ), Int(Nr), Int(Nϑ), nothing, rₘᵢₙ)
end
function IITM(nₘₐₓ::Integer, Nr::Integer, Nϑ::Integer, Nφ::Integer; rₘᵢₙ = nothing)
    IITM(Int(nₘₐₓ), Int(Nr), Int(Nϑ), Int(Nφ), rₘᵢₙ)
end

"""
    ConformalIITM(nₘₐₓ, Nr, Nϑ; rₘᵢₙ = nothing, radial = :mobius,
                  sqrt_sub = true, radial_panels = true, radial_sqrt = false)

Boundary-conformal invariant-imbedding T-matrix solver (Wu & Xiong,
arXiv:2606.21063): replaces global quadrature across discontinuous particle
boundaries with analytic azimuthal arc integrals (for faceted `Prism` and
`Bullet` shapes), tangency-split zenithal Gauss panels (`Nϑ` points per panel),
and either 4th-order Möbius RK4 (`radial = :mobius`, default) or 1st-order
Riccati (`radial = :riccati`) radial stepping (`Nr` steps/points per panel).

Supported shapes: `Spheroid`, `Cylinder`, `Prism`, and `Bullet`.
"""
struct ConformalIITM{F} <: AbstractFixedSolver
    nₘₐₓ::Int
    Nr::Int
    Nϑ::Int
    rₘᵢₙ::F
    radial::Symbol
    sqrt_sub::Bool
    radial_panels::Bool
    radial_sqrt::Bool
end
function ConformalIITM(nₘₐₓ::Integer, Nr::Integer, Nϑ::Integer;
        rₘᵢₙ = nothing, radial::Symbol = :mobius, sqrt_sub::Bool = true,
        radial_panels::Bool = true, radial_sqrt::Bool = false)
    ConformalIITM(Int(nₘₐₓ), Int(Nr), Int(Nϑ), rₘᵢₙ, radial, sqrt_sub,
        radial_panels, radial_sqrt)
end

"""
    SurfaceIntegral(nₘₐₓ; subdivisions = 2, inner_subdivisions = subdivisions,
                    node_order = 5, public_order = 8, near_order = 10,
                    cross_order = 10, radiation_order = max(public_order, 10),
                    near_factor = 1.6, linear_solver = :lu,
                    gmres_tol = nothing, gmres_restart = 40, gmres_maxiter = 200,
                    block_size = 16, mlfma_depth = 3, mlfma_digits = nothing)

Fixed-discretization high-order normalized Müller Surface Integral Equation
(SIE) T-matrix solver (adapted from Guanglang Xu (2026), MIT License).

Discretizes smooth star-shaped surfaces (`Spheroid`, `Chebyshev`,
`GaussianRandomSphere`, and two-interface `CoreShellShape`) using 6-face
cubed-sphere high-order Chebyshev patches with Duffy polar-graded self/near
singular quadrature, solves the second-kind normalized Müller system, and
projects surface traces onto Mishchenko VSWFs to return a `TransitionMatrix`.

`linear_solver` selects the backend:
- `:lu` (default): dense `O(N²)` assembly + direct `ComplexF64` LU factorization;
- `:mixed_lu`: dense assembly + `ComplexF32` LU factorization with `ComplexF64`
  iterative refinement (half the factorization memory, full `Float64` accuracy);
- `:gmres`: matrix-free direct far-field action + Patch-Jacobi right
  preconditioner + rank-deflated Block-GMRES (supports `backend = gpu_backend(...)`
  via `KernelAbstractions.jl` on CUDA, AMDGPU, Metal, and CPU);
- `:mlfma`: octree Multilevel Fast Multipole Algorithm (`O(N log N)` far-field
  action) + Patch-Jacobi + Block-GMRES (also supports `backend = gpu_backend(...)`
  via `KernelAbstractions.jl`). Requires a single-interface scatterer
  with strictly positive real refractive index (`real(m) > 0, imag(m) == 0`),
  `2 ≤ mlfma_depth ≤ 8`, and `3 ≤ mlfma_digits ≤ 10` (automatically falls back
  to the exact direct regional action in the subwavelength low-frequency regime).

When `gmres_tol = nothing` (default), automatically selects `1e-8` on `Float64`
backends, `1e-5` (`:gmres`) or `5e-4` (`:mlfma`) on `Float32` backends (e.g.
Metal), and `1e-12` for `:mixed_lu`. Similarly, when `mlfma_digits = nothing`
(default), automatically selects `6` on `Float64` backends and `4` on `Float32`
backends (the stable Rokhlin Hankel truncation limit in `Float32`). Explicitly
requesting a tighter `gmres_tol` or `mlfma_digits > 4` on a `Float32` backend
throws an `ArgumentError`.
"""
struct SurfaceIntegral <: AbstractFixedSolver
    nₘₐₓ::Int
    subdivisions::Int
    inner_subdivisions::Int
    node_order::Int
    public_order::Int
    near_order::Int
    cross_order::Int
    radiation_order::Int
    near_factor::Float64
    linear_solver::Symbol
    gmres_tol::Union{Nothing, Float64}
    gmres_restart::Int
    gmres_maxiter::Int
    block_size::Int
    mlfma_depth::Int
    mlfma_digits::Union{Nothing, Int}
end

function SurfaceIntegral(nₘₐₓ::Integer;
        subdivisions::Integer = 2,
        inner_subdivisions::Integer = subdivisions,
        node_order::Integer = 5,
        public_order::Integer = 8,
        near_order::Integer = 10,
        cross_order::Integer = 10,
        radiation_order::Integer = max(Int(public_order), 10),
        near_factor::Real = 1.6,
        linear_solver::Symbol = :lu,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        mlfma_depth::Integer = 3,
        mlfma_digits::Union{Nothing, Integer} = nothing)
    tol = gmres_tol === nothing ? nothing : Float64(gmres_tol)
    dig = mlfma_digits === nothing ? nothing : Int(mlfma_digits)
    return SurfaceIntegral(Int(nₘₐₓ), Int(subdivisions), Int(inner_subdivisions),
        Int(node_order), Int(public_order), Int(near_order), Int(cross_order),
        Int(radiation_order), Float64(near_factor), linear_solver,
        tol, Int(gmres_restart), Int(gmres_maxiter), Int(block_size),
        Int(mlfma_depth), dig)
end

"""
    AdaptiveSurfaceIntegral(; nₛₜₐᵣₜ = 0, nₘₐₓ = 0, step = 2,
                            subdivisions = 2, inner_subdivisions = subdivisions,
                            node_order = 5, public_order = 8, near_order = 10,
                            cross_order = 10, radiation_order = max(public_order, 10),
                            near_factor = 1.6,
                            rtol_Csca = 1e-4, rtol_Cext = 1e-4, atol_g = 1e-4,
                            strict = false, linear_solver = :lu,
                            gmres_tol = nothing, gmres_restart = 40,
                            gmres_maxiter = 200, block_size = 16,
                            mlfma_depth = 3, mlfma_digits = nothing)

Adaptive modal-order high-order normalized Müller SIE T-matrix solver.
Prepares the surface operator once (dense LU with `linear_solver = :lu`,
mixed-precision LU with `:mixed_lu`, matrix-free direct with `:gmres`, or octree
MLFMA with `:mlfma`, which requires a single-interface scatterer with strictly
positive real refractive index, `2 ≤ mlfma_depth ≤ 8`, and `3 ≤ mlfma_digits ≤ 10`)
and incrementally extends the modal order `nₛₜₐᵣₜ, nₛₜₐᵣₜ + step, …, nₘₐₓ`,
reusing all previously solved surface response columns and lower-order `𝐓`
blocks until `Csca`, `Cext`, and `g` converge within `(rtol_Csca, rtol_Cext, atol_g)`.

When `gmres_tol = nothing` (default), automatically selects `1e-8` on `Float64`
backends, `1e-5` on `Float32` backends (e.g. Metal), and `1e-12` for `:mixed_lu`.
When `mlfma_digits = nothing` (default), automatically selects `6` on `Float64`
backends and `4` on `Float32` backends.

If the modal order budget `nₘₐₓ` is exhausted without verifying convergence
(including single-stage `nₛₜₐᵣₜ == nₘₐₓ`), emits a warning and returns the
highest-order T-matrix when `strict = false`, or throws an error when
`strict = true`.
"""
struct AdaptiveSurfaceIntegral <: AbstractSolver
    nₛₜₐᵣₜ::Int
    nₘₐₓ::Int
    step::Int
    subdivisions::Int
    inner_subdivisions::Int
    node_order::Int
    public_order::Int
    near_order::Int
    cross_order::Int
    radiation_order::Int
    near_factor::Float64
    rtol_Csca::Float64
    rtol_Cext::Float64
    atol_g::Float64
    strict::Bool
    linear_solver::Symbol
    gmres_tol::Union{Nothing, Float64}
    gmres_restart::Int
    gmres_maxiter::Int
    block_size::Int
    mlfma_depth::Int
    mlfma_digits::Union{Nothing, Int}
end

function AdaptiveSurfaceIntegral(;
        nₛₜₐᵣₜ::Integer = 0,
        nₘₐₓ::Integer = 0,
        step::Integer = 2,
        subdivisions::Integer = 2,
        inner_subdivisions::Integer = subdivisions,
        node_order::Integer = 5,
        public_order::Integer = 8,
        near_order::Integer = 10,
        cross_order::Integer = 10,
        radiation_order::Integer = max(Int(public_order), 10),
        near_factor::Real = 1.6,
        rtol_Csca::Real = 1e-4,
        rtol_Cext::Real = 1e-4,
        atol_g::Real = 1e-4,
        strict::Bool = false,
        linear_solver::Symbol = :lu,
        gmres_tol::Union{Nothing, Real} = nothing,
        gmres_restart::Integer = 40,
        gmres_maxiter::Integer = 200,
        block_size::Integer = 16,
        mlfma_depth::Integer = 3,
        mlfma_digits::Union{Nothing, Integer} = nothing)
    tol = gmres_tol === nothing ? nothing : Float64(gmres_tol)
    dig = mlfma_digits === nothing ? nothing : Int(mlfma_digits)
    return AdaptiveSurfaceIntegral(Int(nₛₜₐᵣₜ), Int(nₘₐₓ), Int(step),
        Int(subdivisions), Int(inner_subdivisions), Int(node_order),
        Int(public_order), Int(near_order), Int(cross_order),
        Int(radiation_order), Float64(near_factor), Float64(rtol_Csca),
        Float64(rtol_Cext), Float64(atol_g), strict, linear_solver,
        tol, Int(gmres_restart), Int(gmres_maxiter), Int(block_size),
        Int(mlfma_depth), dig)
end

"""
    ShMatrix(nₘₐₓ, Ng; B = nothing, momtype = nothing, store = nothing)

Fixed-discretization Sh-matrix (moment-separation) solver. `B` is the number of
radial power-series terms; `momtype`/`store` control the moment precision (see
[`prepare_sh`](@ref); `nothing` selects the defaults). As a single build,
`transition_matrix(s, λ, ShMatrix(nₘₐₓ, Ng))`; for a parameter sweep,
`transition_matrix(s, λs, mᵣs, ShMatrix(nₘₐₓ, Ng))` prepares once and reuses.
"""
struct ShMatrix <: AbstractFixedSolver
    nₘₐₓ::Int
    Ng::Int
    B::Union{Nothing, Int}
    momtype::Union{Nothing, Type}
    store::Union{Nothing, Type}
end
function ShMatrix(nₘₐₓ::Integer, Ng::Integer; B = nothing, momtype = nothing,
        store = nothing)
    ShMatrix(Int(nₘₐₓ), Int(Ng), B, momtype, store)
end

# ── Reusable SIE operator preparation ────────────────────────────────────────
"""
    prepare_sie(s::AbstractShape, λ, slv::Union{SurfaceIntegral, AdaptiveSurfaceIntegral};
                backend = CPUBackend()) -> SIEPreparation

Assemble and factorize/upload the normalized Müller SIE operator for shape `s`
at wavelength `λ` once, returning a reusable [`SIEPreparation`](@ref) handle.
Call `transition_matrix(prep, nₘₐₓ)` to compute T-matrices for one or more
modal orders without rebuilding the mesh or re-uploading GPU buffers.
"""
function prepare_sie(s::AbstractShape, λ,
        slv::Union{SurfaceIntegral, AdaptiveSurfaceIntegral};
        backend::AbstractComputeBackend = CPUBackend())
    eff_tol, eff_digits = _sie_validate_gmres_opts(slv.linear_solver, slv.gmres_tol,
        slv.gmres_restart, slv.gmres_maxiter, slv.block_size, slv.mlfma_depth,
        slv.mlfma_digits, backend)
    outer_mesh, m_shell, solver_op, d_out, d_tot, k = _sie_build_and_factor(s, λ;
        subdivisions = slv.subdivisions,
        inner_subdivisions = slv.inner_subdivisions,
        node_order = slv.node_order,
        public_order = slv.public_order,
        near_order = slv.near_order,
        cross_order = slv.cross_order,
        near_factor = slv.near_factor,
        linear_solver = slv.linear_solver,
        mlfma_depth = slv.mlfma_depth,
        mlfma_digits = eff_digits,
        backend = backend)
    return SIEPreparation(s, Float64(λ), k, outer_mesh, m_shell, solver_op, d_out, d_tot,
        slv.radiation_order, slv.linear_solver, eff_tol, slv.gmres_restart,
        slv.gmres_maxiter, slv.block_size, backend)
end

function transition_matrix(prep::SIEPreparation, nₘₐₓ::Integer;
        dist::AbstractDistribution = SerialDistribution())
    return _sie_solve_from_prep(prep, Int(nₘₐₓ); dist)
end

# ── Fixed dispatch (thin shims over the existing implementations) ─────────────
function transition_matrix(s::AbstractShape, λ, slv::SurfaceIntegral;
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    return transition_matrix_sie(s, λ, slv.nₘₐₓ;
        subdivisions = slv.subdivisions,
        inner_subdivisions = slv.inner_subdivisions,
        node_order = slv.node_order,
        public_order = slv.public_order,
        near_order = slv.near_order,
        cross_order = slv.cross_order,
        radiation_order = slv.radiation_order,
        near_factor = slv.near_factor,
        linear_solver = slv.linear_solver,
        gmres_tol = slv.gmres_tol,
        gmres_restart = slv.gmres_restart,
        gmres_maxiter = slv.gmres_maxiter,
        block_size = slv.block_size,
        mlfma_depth = slv.mlfma_depth,
        mlfma_digits = slv.mlfma_digits,
        backend = backend,
        dist = dist)
end

function transition_matrix(s::AbstractShape, λ, slv::AdaptiveSurfaceIntegral;
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    return transition_matrix_sie_adaptive(s, λ;
        nₛₜₐᵣₜ = slv.nₛₜₐᵣₜ,
        nₘₐₓ = slv.nₘₐₓ,
        step = slv.step,
        subdivisions = slv.subdivisions,
        inner_subdivisions = slv.inner_subdivisions,
        node_order = slv.node_order,
        public_order = slv.public_order,
        near_order = slv.near_order,
        cross_order = slv.cross_order,
        radiation_order = slv.radiation_order,
        near_factor = slv.near_factor,
        rtol_Csca = slv.rtol_Csca,
        rtol_Cext = slv.rtol_Cext,
        atol_g = slv.atol_g,
        strict = slv.strict,
        linear_solver = slv.linear_solver,
        gmres_tol = slv.gmres_tol,
        gmres_restart = slv.gmres_restart,
        gmres_maxiter = slv.gmres_maxiter,
        block_size = slv.block_size,
        mlfma_depth = slv.mlfma_depth,
        mlfma_digits = slv.mlfma_digits,
        backend = backend,
        dist = dist)
end

function transition_matrix(s::AbstractAxisymmetricShape, λ, slv::EBCM;
        dist::AbstractDistribution = SerialDistribution())
    return transition_matrix(s, λ, slv.nₘₐₓ, slv.Ng; stable = slv.stable, dist)
end

function transition_matrix(s::AbstractShape, λ, slv::IITM;
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    rₘᵢₙ = slv.rₘᵢₙ === nothing ? rmin(s) : slv.rₘᵢₙ
    if slv.Nφ === nothing
        return transition_matrix_iitm(s, λ, slv.nₘₐₓ, slv.Nr, slv.Nϑ; rₘᵢₙ, backend, dist)
    elseif s isa AbstractNFoldShape
        return transition_matrix_iitm(s, λ, slv.nₘₐₓ, slv.Nr, slv.Nϑ, slv.Nφ;
            rₘᵢₙ, backend, dist)
    else
        dist_size(dist) == 1 || throw(ArgumentError(
            "Distributed execution (`dist_size(dist) > 1`) for IITM supports axisymmetric and N-fold shapes; pass `SerialDistribution()` for general arbitrary shapes"))
        return transition_matrix_iitm(s, λ, slv.nₘₐₓ, slv.Nr, slv.Nϑ, slv.Nφ; rₘᵢₙ, backend)
    end
end

function transition_matrix(s::Union{Spheroid, Cylinder}, λ, slv::ConformalIITM;
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    rₘᵢₙ = slv.rₘᵢₙ === nothing ? rmin(s) : slv.rₘᵢₙ
    return _transition_matrix_conformal_axisym(s, λ, slv.nₘₐₓ, slv.Nr, slv.Nϑ;
        rₘᵢₙ, radial = slv.radial, sqrt_sub = slv.sqrt_sub,
        radial_panels = slv.radial_panels, radial_sqrt = slv.radial_sqrt,
        backend, dist)
end

function transition_matrix(s::Union{Prism, Bullet}, λ, slv::ConformalIITM;
        backend::AbstractComputeBackend = CPUBackend(),
        dist::AbstractDistribution = SerialDistribution())
    rₘᵢₙ = slv.rₘᵢₙ === nothing ? rmin(s) : slv.rₘᵢₙ
    return _transition_matrix_conformal_nfold(s, λ, slv.nₘₐₓ, slv.Nr, slv.Nϑ;
        rₘᵢₙ, radial = slv.radial, sqrt_sub = slv.sqrt_sub,
        radial_panels = slv.radial_panels, radial_sqrt = slv.radial_sqrt,
        backend, dist)
end

function transition_matrix(s::AbstractAxisymmetricShape{T}, λ, slv::ShMatrix) where {T}
    B = slv.B === nothing ? max(30, slv.nₘₐₓ + 15) : slv.B
    store = slv.store === nothing ? T : slv.store
    prep = prepare_sh(s, slv.nₘₐₓ, slv.Ng; B, momtype = slv.momtype, store)
    return transition_matrix(prep, λ)
end

# Sh-matrix parameter sweep: prepare once, reconstruct at each (λ, mᵣ).
function transition_matrix(s::AbstractAxisymmetricShape{T}, λs::AbstractVector, mᵣs,
        slv::ShMatrix) where {T}
    B = slv.B === nothing ? max(30, slv.nₘₐₓ + 15) : slv.B
    store = slv.store === nothing ? T : slv.store
    prep = prepare_sh(s, slv.nₘₐₓ, slv.Ng; B, momtype = slv.momtype, store)
    return transition_matrix_spectrum(prep, λs, mᵣs)
end

# ── Iterative solver ──────────────────────────────────────────────────────────
@doc raw"""
    ConvergencePolicy(; threshold, ndgs, maxiter, nₘₐₓ_only, nₛₜₐᵣₜ, Ngₛₜₐᵣₜ, routine_generator)

Convergence settings for an [`Iterative`](@ref) solver. `threshold` is the
relative `Qsca`/`Qext` tolerance, `ndgs` the quadrature points added per order,
`nₛₜₐᵣₜ`/`Ngₛₜₐᵣₜ` the starting resolution (`0` ⇒ auto from ``k \cdot r_{\max}``),
`nₘₐₓ_only` stops once `nₘₐₓ` converges, and `routine_generator` builds the
stepping routine (default `routine_mishchenko`).
"""
struct ConvergencePolicy{G}
    threshold::Float64
    ndgs::Int
    maxiter::Int
    nₘₐₓ_only::Bool
    nₛₜₐᵣₜ::Int
    Ngₛₜₐᵣₜ::Int
    routine_generator::G
end
function ConvergencePolicy(; threshold = 1.0e-4, ndgs = 4, maxiter = 20,
        nₘₐₓ_only = false, nₛₜₐᵣₜ = 0, Ngₛₜₐᵣₜ = 0,
        routine_generator = routine_mishchenko)
    ConvergencePolicy(Float64(threshold), Int(ndgs), Int(maxiter), nₘₐₓ_only,
        Int(nₛₜₐᵣₜ), Int(Ngₛₜₐᵣₜ), routine_generator)
end

"""
    Iterative(EBCM; stable = false, threshold = 1e-4, ndgs = 4, maxiter = 20, …)

Iterative solver that sweeps the discretization of a fixed-solver method until
convergence. Currently the EBCM method is supported, including `stable = true`:

```julia
transition_matrix(s, λ, Iterative(EBCM))                  # classic, auto-converged
transition_matrix(s, λ, Iterative(EBCM; stable = true))   # stabilized + auto-converged
```

The non-resolution method options (e.g. `stable`) and the [`ConvergencePolicy`](@ref)
keywords are passed together; the method is named by its fixed-solver type.
"""
struct Iterative{F <: AbstractFixedSolver, O <: NamedTuple, P <: ConvergencePolicy} <:
       AbstractSolver
    opts::O
    policy::P
end

function Iterative(::Type{EBCM}; stable::Bool = false, kwargs...)
    opts = (; stable)
    policy = ConvergencePolicy(; kwargs...)
    return Iterative{EBCM, typeof(opts), typeof(policy)}(opts, policy)
end

# Generic driver: resolution-agnostic. Each method provides the four hooks below.
function transition_matrix(s::AbstractAxisymmetricShape, λ, it::Iterative)
    pol = it.policy
    routine = pol.routine_generator(pol.threshold, pol.ndgs, pol.nₘₐₓ_only)
    fixed = _solver_initial(it, s, λ)
    for _ in 1:(pol.maxiter)
        pr = _solver_probe(it, s, λ, fixed)
        nxt = _solver_step(it, fixed, pr.Qsca, pr.Qext, routine)
        nxt === nothing && return _solver_assemble(it, s, λ, fixed, pr.state)
        fixed = nxt
    end
    error("transition_matrix: failed to converge in $(pol.maxiter) iterations")
end

# ── Iterative interface — EBCM specialization (cheap m=0 probe) ───────────────
function _solver_initial(it::Iterative{EBCM}, s, λ)
    it.opts.stable && !(s isa Spheroid) &&
        throw(ArgumentError("Iterative(EBCM; stable=true) is only valid for spheroids: the \
              cancellation-free F⁺ integrands rely on the spheroid surface making \
              the divergent Laurent terms integrate to zero (Somerville et al. (2013))."))
    pol = it.policy
    nₛₜₐᵣₜ = pol.nₛₜₐᵣₜ
    if nₛₜₐᵣₜ == 0
        kr = 2π * rmax(s) / λ
        nₛₜₐᵣₜ = max(4, ceil(Int, kr + 4.05 * ∛kr))
    end
    Ng = pol.Ngₛₜₐᵣₜ == 0 ? nₛₜₐᵣₜ * pol.ndgs : pol.Ngₛₜₐᵣₜ
    return EBCM(nₛₜₐᵣₜ, Ng; stable = it.opts.stable)
end

function _solver_probe(it::Iterative{EBCM}, s, λ, f::EBCM)
    T₀,
    cache = transition_matrix_m₀(s, λ, f.nₘₐₓ, f.Ng; reuse = true,
        stable = it.opts.stable)
    return (; Qsca = scattering_efficiency_m₀(T₀), Qext = extinction_efficiency_m₀(T₀),
        state = (; T₀, cache))
end

function _solver_step(it::Iterative{EBCM}, f::EBCM, Qsca, Qext, routine)
    nₘₐₓ′, Ng′ = routine(f.nₘₐₓ, f.Ng, Qsca, Qext)
    return nₘₐₓ′ == -1 ? nothing : EBCM(nₘₐₓ′, Ng′; stable = f.stable)
end

function _solver_assemble(it::Iterative{EBCM}, s::AbstractAxisymmetricShape{T, CT}, λ,
        f::EBCM, state) where {T, CT}
    𝐓 = Vector{Matrix{CT}}(undef, f.nₘₐₓ + 1)
    𝐓[1] = state.T₀
    for m in 1:(f.nₘₐₓ)
        𝐓[m + 1] = transition_matrix_m(m, s, λ, f.nₘₐₓ, f.Ng; cache = state.cache,
            stable = it.opts.stable)
    end
    return AxisymmetricTransitionMatrix{CT, f.nₘₐₓ, typeof(𝐓), T}(𝐓)
end

# ── Iterative interface — generic fallback (extensibility seam) ───────────────
# Any iterable method without a cheap probe can converge via a full-T build and
# the decoupled cross-section probes. Not exercised in v1 (only EBCM is iterable);
# this is where `Iterative(IITM)` for axisymmetric shapes will plug in.
function _solver_probe(it::Iterative, s, λ, fixed::AbstractFixedSolver)
    𝐓 = transition_matrix(s, λ, fixed)
    return (; Qsca = scattering_cross_section(𝐓, λ), Qext = extinction_cross_section(𝐓, λ),
        state = (; 𝐓))
end
_solver_assemble(::Iterative, s, λ, ::AbstractFixedSolver, state) = state.𝐓

# ── Bare entry: no solver ⇒ auto-converged classic EBCM ───────────────────────
"""
    transition_matrix(s::AbstractAxisymmetricShape, λ)

Compute the T-matrix of an axisymmetric scatterer at wavelength `λ`, automatically
converging the truncation order and quadrature with classic EBCM. Equivalent to
`transition_matrix(s, λ, Iterative(EBCM))`. For a stabilized or fixed build, or
another method, pass an explicit solver (see [`AbstractSolver`](@ref)).
"""
function transition_matrix(s::AbstractAxisymmetricShape, λ)
    transition_matrix(s, λ, Iterative(EBCM))
end

@testitem "Fixed solver dispatch matches the underlying implementations" begin
    using TransitionMatrices: Spheroid, Cylinder, transition_matrix_iitm, prepare_sh,
                              calc_Csca
    λ = 2π
    s = Spheroid{Float64, ComplexF64}(2.0, 1.0, 1.5 + 0.02im)

    # EBCM fixed solver === the 4-arg call (same computation)
    @test transition_matrix(s, λ, EBCM(8, 64)).𝐓 == transition_matrix(s, λ, 8, 64).𝐓

    # EBCM stable fixed solver === the 4-arg stable call
    sp = Spheroid{Float64, ComplexF64}(2.5198421, 10.079368, 1.55 + 0.01im)
    @test transition_matrix(sp, λ, EBCM(20, 240; stable = true)).𝐓 ==
          transition_matrix(sp, λ, 20, 240; stable = true).𝐓

    # ShMatrix fixed solver === prepare_sh + assemble
    prep = prepare_sh(s, 8, 64)
    @test calc_Csca(transition_matrix(s, λ, ShMatrix(8, 64))) ≈
          calc_Csca(transition_matrix(prep, λ))

    # IITM fixed solver === transition_matrix_iitm
    c = Cylinder{Float64, ComplexF64}(1.0, 2.0, 1.5 + 0.02im)
    @test transition_matrix(c, λ, IITM(6, 16, 20)).𝐓 ==
          transition_matrix_iitm(c, λ, 6, 16, 20).𝐓
end

@testitem "Iterative(EBCM) auto-converges and equals the bare call" begin
    using TransitionMatrices: Spheroid, calc_Csca, calc_Cext
    λ = 2π
    s = Spheroid{Float64, ComplexF64}(2.0, 1.0, 1.5 + 0.02im)

    Ti = transition_matrix(s, λ, Iterative(EBCM))
    Tb = transition_matrix(s, λ)                       # bare === Iterative(EBCM)
    @test calc_Csca(Ti) == calc_Csca(Tb)

    Tf = transition_matrix(s, λ, EBCM(16, 200))        # high-resolution reference
    @test calc_Csca(Ti)≈calc_Csca(Tf) rtol=1e-3
    @test calc_Cext(Ti)≈calc_Cext(Tf) rtol=1e-3

    Tt = transition_matrix(s, λ, Iterative(EBCM; threshold = 1e-7))
    @test calc_Csca(Tt)≈calc_Csca(Tf) rtol=1e-5
end

@testitem "Iterative(EBCM; stable=true) converges a high-aspect spheroid" begin
    using TransitionMatrices: Spheroid, Cylinder, calc_Csca
    λ = 2π
    sp = Spheroid{Float64, ComplexF64}(2.5198421, 10.079368, 1.55 + 0.01im)

    Tst = transition_matrix(sp, λ, Iterative(EBCM; stable = true, threshold = 1e-6))
    Tref = transition_matrix(sp, λ, EBCM(28, 400; stable = true))
    @test calc_Csca(Tst)≈calc_Csca(Tref) rtol=1e-3

    # stable iterative is gated to spheroids
    c = Cylinder{Float64, ComplexF64}(1.0, 2.0, 1.5 + 0.02im)
    @test_throws ArgumentError transition_matrix(c, λ, Iterative(EBCM; stable = true))
end
