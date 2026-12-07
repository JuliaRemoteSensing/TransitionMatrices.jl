# Benchmark suite for TransitionMatrices.jl.
#
# This file follows the de-facto Julia convention: it defines a single global
# `const SUITE::BenchmarkGroup`. The same file is consumed by both
# PkgBenchmark.jl (`benchmarkpkg`, `judge`) and AirspeedVelocity.jl
# (`benchpkg`), so no tooling lock-in is introduced.
#
# Run locally with `just bench`, or directly:
#   julia --project=benchmark -e 'include("benchmark/runbenchmarks.jl")'
#
# Groups
#   special_functions  – Riccati-Bessel and Wigner-d recursions (inner kernels)
#   ebcm               – EBCM blocks, fixed-order, and auto-converging solves
#   iitm               – Invariant Imbedding T-Matrix (axisymmetric + N-fold)
#   postprocessing     – far-field observables from a precomputed T-matrix
#   near_field         – external field reconstruction (VSWF) from a T-matrix
#   linearization      – analytical Jacobian (baseline for the inv→lu work)
#   precision          – Float64 vs Double64 on the same EBCM block

using BenchmarkTools
using TransitionMatrices
using DoubleFloats: Double64   # weak dep of TransitionMatrices; load explicitly for the precision benchmark

const SUITE = BenchmarkGroup()

# --------------------------------------------------------------------------
# Representative scatterers. With λ = 2π the size parameter is x = k·rmax = rmax.
# A mildly absorbing refractive index (1.5 + 0.02im) keeps the problems
# well-conditioned in Float64 while exercising the complex paths.
# --------------------------------------------------------------------------
const λ = 2π
const SPHEROID = Spheroid(2.0, 1.0, complex(1.5, 0.02))
const CYLINDER = Cylinder(1.0, 2.0, complex(1.5, 0.02))
const CHEBYSHEV = Chebyshev(1.0, 0.1, 4, complex(1.5, 0.02))
const PRISM = Prism(6, 1.0, 2.0, complex(1.5, 0.02))

# A reference T-matrix shared by the post-processing benchmarks. Built once at
# suite-load time so its cost stays out of the per-sample timings.
const T_REF = transition_matrix(SPHEROID, λ, 8, 32)
const ROT_REF = RotZYZ(0.3, 0.7, 0.5)
const T_GENERAL = rotate(T_REF, ROT_REF)
const θs = collect(range(0, π; length = 181))

# Compatibility shims so PR-vs-main benchmarks work across the Ricatti -> Riccati rename.
const _EST_RICCATI_EXTRA = isdefined(TransitionMatrices, :estimate_riccatibesselj_extra_terms) ?
                           TransitionMatrices.estimate_riccatibesselj_extra_terms :
                           TransitionMatrices.estimate_ricattibesselj_extra_terms
const _RICCATI_J = isdefined(TransitionMatrices, :riccatibesselj) ?
                   TransitionMatrices.riccatibesselj :
                   TransitionMatrices.ricattibesselj

# --------------------------------------------------------------------------
# Special functions — the innermost recursions, sized by truncation order.
# --------------------------------------------------------------------------
let g = SUITE["special_functions"] = BenchmarkGroup(["math", "recurrence"])
    for nmax in (20, 50, 100)
        x = float(nmax)  # argument near the order: the demanding regime
        nextra = _EST_RICCATI_EXTRA(nmax, x)
        g["riccatibesselj_n$nmax"] = @benchmarkable $_RICCATI_J(
            $nmax,
            $nextra,
            $x)
    end
    for smax in (20, 50, 100)
        g["wigner_d_recursion_s$smax"] = @benchmarkable TransitionMatrices.wigner_d_recursion(
            0,
            2,
            $smax,
            0.7;
            deriv = true)
    end
end

# --------------------------------------------------------------------------
# EBCM — block construction, fixed-order solves, and end-to-end convergence.
# --------------------------------------------------------------------------
let g = SUITE["ebcm"] = BenchmarkGroup(["core", "linalg"])
    # The m = 0 block is the per-iteration hot path of the convergence loop.
    for nmax in (8, 12, 16)
        Ng = 4nmax
        g["m0_block_n$nmax"] = @benchmarkable transition_matrix_m₀($SPHEROID, $λ, $nmax, $Ng)
    end

    # Full fixed-order T-matrix across the three axisymmetric shape families.
    g["full_spheroid"] = @benchmarkable transition_matrix($SPHEROID, $λ, 8, 32)
    g["full_cylinder"] = @benchmarkable transition_matrix($CYLINDER, $λ, 8, 32)
    g["full_chebyshev"] = @benchmarkable transition_matrix($CHEBYSHEV, $λ, 8, 32)

    # Realistic user call: automatic nmax/Ng convergence from scratch.
    g["auto_converge_spheroid"] = @benchmarkable calc_T($SPHEROID, $λ) seconds=30

    # Stabilized spheroid path (Somerville F⁺) vs the standard assembly, for a
    # high-aspect prolate (h=4, xmax≈10) where the standard Float64 integrands
    # lose precision. Matched (nₘₐₓ, Ng) so the ratio is the stabilization cost.
    let prolate = Spheroid(2.5198421, 10.079368, complex(1.55, 0.01))
        g["highaspect_std_n24"] = @benchmarkable transition_matrix($prolate, $λ, 24, 240)
        g["highaspect_stable_n24"] = @benchmarkable transition_matrix($prolate, $λ, 24,
            240; stable = true)
    end
end

# --------------------------------------------------------------------------
# Sh-matrix — moment-separation parameter sweeps. `prepare_sh` does the geometry
# quadrature once; each subsequent (λ, mᵣ) point is then a cheap coefficient×
# moment reconstruction. Contrasting the per-point cost with the from-scratch
# assembly is the whole point of the method.
# --------------------------------------------------------------------------
let g = SUITE["sh_matrix"] = BenchmarkGroup(["sweep", "moment"])
    prep = prepare_sh(SPHEROID, 8, 32; B = 30)
    g["prepare_n8"] = @benchmarkable prepare_sh($SPHEROID, 8, 32; B = 30) seconds=30
    g["sweep_point_n8"] = @benchmarkable transition_matrix($prep, $λ, $(SPHEROID.m))
    g["fresh_assembly_n8"] = @benchmarkable transition_matrix($SPHEROID, $λ, 8, 32)
end

# --------------------------------------------------------------------------
# IITM — the numerically stable solver; the GPU/N-fold work targets this path.
# --------------------------------------------------------------------------
let g = SUITE["iitm"] = BenchmarkGroup(["core", "linalg"])
    g["axisym_spheroid"] = @benchmarkable calc_T_iitm($SPHEROID, $λ, 6, 20, 24) seconds=60
    g["nfold_prism6"] = @benchmarkable calc_T_iitm($PRISM, $λ, 6, 10, 24, 24) seconds=60
    g["conformal_spheroid"] = @benchmarkable transition_matrix($SPHEROID, $λ,
        ConformalIITM(6, 8, 12)) seconds=60
    g["conformal_prism6"] = @benchmarkable transition_matrix($PRISM, $λ,
        ConformalIITM(4, 6, 8)) seconds=60
end

# --------------------------------------------------------------------------
# Post-processing — far-field observables from a precomputed T-matrix.
# The analytic vs numerical orientation average contrast is intentional: it
# documents the (already implemented) speedup of Mishchenko's closed form.
# --------------------------------------------------------------------------
let g = SUITE["postprocessing"] = BenchmarkGroup(["farfield"])
    g["amplitude_matrix"] = @benchmarkable amplitude_matrix($T_REF, 0.0, 0.0, π / 4, 0.0;
        λ = $λ)
    g["amplitude_matrix_general"] = @benchmarkable amplitude_matrix($T_GENERAL, 0.3, 0.2,
        1.1, 0.8; λ = $λ)
    g["rotate_n8"] = @benchmarkable rotate($T_REF, $ROT_REF)
    g["expansion_coefficients"] = @benchmarkable expansion_coefficients($T_REF, $λ)
    g["expansion_coefficients_general"] = @benchmarkable expansion_coefficients($T_GENERAL,
        $λ) seconds=30
    g["scattering_matrix"] = @benchmarkable scattering_matrix($T_REF, $λ, $θs)
    g["extinction_cross_section"] = @benchmarkable extinction_cross_section($T_REF, $λ)
    g["scattering_cross_section"] = @benchmarkable scattering_cross_section($T_REF, $λ)
    g["orientation_average_analytic"] = @benchmarkable RandomOrientationTransitionMatrix($T_REF)
    g["orientation_average_numerical"] = @benchmarkable orientation_average($T_REF,
        (α, β, γ) -> 1 / (8π^2);
        Nα = 20, Nβ = 20,
        Nγ = 1) seconds=30
end

# --------------------------------------------------------------------------
# Near-field — external field reconstruction from a precomputed T-matrix.
# `scattering_coefficients` is the per-incidence cost (the (p,q)=𝐓(a,b) apply);
# `scattered_field` is the per-point cost that dominates a dense field grid, so
# it is benchmarked with (p,q) precomputed (reused across points in practice).
# --------------------------------------------------------------------------
let g = SUITE["near_field"] = BenchmarkGroup(["nearfield"])
    pt = [4.0, 0.0, 3.0]   # outside the spheroid's circumscribing sphere (r > 2)
    p, q = scattering_coefficients(T_REF, 0.0, 0.0, 1.0 + 0im, 0.0im)
    g["scattering_coefficients"] = @benchmarkable scattering_coefficients($T_REF, 0.0, 0.0,
        1.0 + 0im, 0.0im)
    g["scattered_field_point"] = @benchmarkable scattered_field($p, $q, $λ, $pt)
    g["total_field_point"] = @benchmarkable total_field($T_REF, $λ, 0.0, 0.0, 1.0 + 0im,
        0.0im, $pt)
end

# --------------------------------------------------------------------------
# Linearization — analytical EBCM Jacobian. This is the direct baseline for
# the planned `inv(𝐐)` → `lu`/factorization-reuse optimization.
# --------------------------------------------------------------------------
let g = SUITE["linearization"] = BenchmarkGroup(["jacobian"])
    x₀ = [2.0, 1.0, 1.5, 0.02, 2π]
    vars = (:a, :c, :mᵣ, :mᵢ, :λ)
    config = (; nₘₐₓ = 6, Ng = 24)
    problem = LinearizationProblem(x₀; variables = vars) do x
        (; shape = Spheroid(x[1], x[2], complex(x[3], x[4])), λ = x[5])
    end
    g["ebcm_analytic_jacobian"] = @benchmarkable linearize_transition_matrix($problem,
        EBCMLinearization();
        config = $config) seconds=30
end

# --------------------------------------------------------------------------
# Precision — same EBCM block in Float64 vs Double64, to quantify the cost of
# the precision-escalation path the roadmap proposes to automate.
# --------------------------------------------------------------------------
let g = SUITE["precision"] = BenchmarkGroup(["multiprecision"])
    spheroid_d64 = Spheroid(Double64(2.0), Double64(1.0),
        Complex{Double64}(Double64(1.5), Double64(0.02)))
    g["ebcm_m0_Float64"] = @benchmarkable transition_matrix_m₀($SPHEROID, $λ, 8, 32)
    g["ebcm_m0_Double64"] = @benchmarkable transition_matrix_m₀($spheroid_d64,
        2 * Double64(π), 8, 32) seconds=30
end

# --------------------------------------------------------------------------
# Reuse tuned parameters when available so CI/repeat runs stay comparable.
# --------------------------------------------------------------------------
let paramspath = joinpath(@__DIR__, "params.json")
    if isfile(paramspath)
        loadparams!(SUITE, BenchmarkTools.load(paramspath)[1], :evals, :samples)
    end
end

SUITE
