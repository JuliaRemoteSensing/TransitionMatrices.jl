# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.9.0] - 2026-12-10

### Added

- **Boundary-matching solvers & posterior residual diagnostics (`src/PMM/`)**
  (integrated from `BoundaryTMatrixMethods.jl`, PR #38):
  - `SVM`, `PMM`, and `PMMGuidedIITM` (`<: AbstractFixedSolver`) dispatching
    `transition_matrix(shape, λ, slv)` and composing with `ClusterTMatrix`.
  - Low-level boundary system, residual diagnostics, and applicability gate API:
    `BoundarySystemM`, `ResidualDiagnostics`, `PmmApplicability`,
    `CorrectionResult`, `SelectionResult`, `boundary_system_m`, `svm_tmatrix`,
    `pmm_tmatrix`, `solve_svm_block`, `solve_pmm_block`, `boundary_residual`,
    `projected_boundary_residual`, `residual_diagnostics`,
    `diagnose_pmm_applicability`, `residual_corrected_iitm`,
    `pmm_residual_corrected_tmatrix`, `pmm_guided_iitm`, `auto_tmatrix`,
    `trust_blend_tmatrix`, `truncate_tmatrix`, `relative_tmatrix_error`,
    `mueller_relative_error`, and `cross_section_relative_errors`.

### Changed & Improved

- **Pure-Julia `Wigxjpf v0.4` integration & lock-free vectorized recurrences (PR #39)**:
  - Upgraded `Wigxjpf` compat from `0.3` to `0.4` (pure Julia, removing the
    `Wigxjpf_jll` binary dependency and removing global `_WIGXJPF_LOCK`
    serialization across threads and processes).
  - Vectorized `AxisymmetricTransitionMatrix.jl`, `AbstractTransitionMatrix.jl`,
    and `_build_cluster_gaunt_tables` (`STMM/translation.jl`) with
    Schulten–Gordon `wig3jj_all_j3!` sweeps (`expansion_coefficients` 11×–85×
    faster for axisymmetric particles, 4.5× faster for general 3D particles;
    `scattering_matrix` 9× faster).
- **Contiguous 3-scalar SIMD `IITM` & `ConformalIITM` `U`-matrix assembly (PR #39, #40)**:
  - Pre-packed contiguous angular tables and transposed quadrature-weighted
    Fourier tables in `src/IITM/{fourier,nfold,arbitrary,conformal}.jl`
    (`iitm/nfold_prism6` ~30× faster; `ConformalIITM` 1.9×–2.7× faster on
    faceted bullets).
- **Zero-allocation STMM translator & QR-first Block-GMRES (PR #39, #40)**:
  - Added `@atomic`-published per-thread `_TranslatorScratch` workspace in
    `src/STMM/translation.jl` and `LAPACK.trcon!`-guarded Householder QR
    least-squares in `src/SIE/iterative.jl` (~2× speedup on 16-sphere STMM
    `:gmres` and `:fmm`).
- **Streamlined `SIE` radial kernels & patch geometry (PR #39, #40)**:
  - Eliminated duplicate `_sie_complex_expm1` work in `src/SIE/kernels.jl` and
    added `@inline _sie_eval_patch_pos_n_jac` skipping unused tangent frames on
    Duffy quadrature points.
- **Zero-FLINT regular `Float64` factorial and `SuperSpheroid` volume (PR #39)**:
  - Added precomputed `Float64` factorial table (`0..170`) and pure-Julia
    Lanczos `lgamma` (`0 B` allocations on `Float64`; arbitrary-precision
    `Arblib` paths preserved for `Double64`/`Float128`/`BigFloat`/`Arb`).

## [0.8.0] - 2026-12-09

### Added

- **High-order Normalized Müller Surface Integral Equation (`src/SIE/`)**:
  - `SurfaceIntegral` and `AdaptiveSurfaceIntegral` solvers, `prepare_sie` /
    `SIEPreparation`, `GaussianRandomSphere`, and two-interface eccentric
    `CoreShellShape` with cubed-sphere Nyström discretization, Duffy singular
    quadrature, `:lu`, `:mixed_lu`, matrix-free Block-GMRES `:gmres`, and
    octree diagonal plane-wave `:mlfma`.
  - **Implicit-adjoint differentiable SIE (`SIELinearization`)**: computes exact
    T-matrix and observable (`Csca`, `Cext`, `Cabs`, `albedo`, `g`) gradients
    for smooth shapes (`Spheroid`, `Chebyshev`, `GaussianRandomSphere`,
    eccentric `CoreShellShape`) with a single `ComplexF64` LU factorization plus
    one forward and one adjoint solve regardless of parameter count.
- **Multi-particle Superposition T-Matrix Method (`src/STMM/`)**:
  - `ClusterShape`, `ClusterTMatrix`, `cluster_transition_matrix`,
    `cluster_scattering_properties`, and `vswf_translation_matrix` for arbitrary
    heterogeneous and rotated non-spherical monomers.
  - `O(N³)` Mackowski/Chew scalar-to-vector axial recurrence, Rotation–Axial–Rotation
    `:gmres`, MSTM v4 spatial octree multipole `:fmm` with leaf Block-Jacobi
    preconditioning, FaSTMM diagonal plane-wave `:mlfma`, and Fibonacci QMC
    plane-wave orientation averaging (cross-validated against official Fortran
    MSTM v4.0.2).
- **Portable GPU (`ext/TransitionMatricesKAExt/`) & Distributed MPI (`ext/TransitionMatricesMPIExt.jl`)**:
  - Zero-core-dependency `KernelAbstractions.jl` backend (`gpu_backend`,
    `KABackend`) supporting Apple Metal, NVIDIA CUDA, AMD ROCm, and KA-CPU across
    SIE (`:gmres` and `Float64` `:mlfma`), `IITM`, `ConformalIITM`, and STMM
    (including SMUTHI-style `O(N_p N²)` VRAM on-the-fly GPU pairwise coupling and
    `Float64` `:fmm`).
  - Zero-core-dependency `MPI.jl` distribution (`mpi_distribution`,
    `MPIDistribution`) across EBCM, IITM, `ConformalIITM`, SIE, STMM, and
    streaming `expansion_coefficients`, orthogonally composable with GPU backends.
- **Transparent solver recommendation (`recommend_solver`)**: returns concrete,
  inspectable `AbstractFixedSolver` instances (with optional `explain = true`)
  for all built-in shapes, `ClusterShape`, and arbitrary external `AbstractShape`
  implementations.
- **Full chiral scattering matrix convenience**: `scattering_matrix(𝐓, λ, θs; full = true)`
  returns all 10 independent Mueller elements including `F₁₃, F₁₄, F₂₃, F₂₄`,
  backed by real 3D chiral enantiomer parity tests.

### Fixed

- Preserved `|k| > N` azimuthal modes and streaming memory efficiency in general
  `expansion_coefficients` (Bi & Yang 2014).
- Replaced raw `factorial(2sₘᵢₙ)` ratio in `wigner_d_recursion!` with an
  overflow-free interleaved half-angle binomial product so high-order rotations
  (`s ≥ 86`) stay finite across `Float64`, `Double64`, `Arb`, and `Dual`.
- Added promoting constructors on `Spheroid`, `Chebyshev`, `GaussianRandomSphere`,
  and `CoreShellShape` for single-variable `ForwardDiff.Dual` differentiation.

## [0.7.0] - 2026-12-08

### Added

- **Standard HDF5 `.tmat.h5` T-matrix I/O** (`export_tmatrix`, `load_tmatrix`)
  via a zero-core-cost `HDF5.jl` weak dependency and package extension
  (`TransitionMatricesHDF5Ext`), implementing the community-standard v1 format
  (Asadova et al., JQSRT 333, 109310 (2025); arXiv:2408.10727v3) for both
  single-frequency and spectral-sweep T-matrices, with optional `euler_angles`,
  per-sweep 3D `/computation/analytical_zeros`, mode metadata, and reciprocity /
  constitutive-parameter validation.
- **Boundary-conformal IITM solver (`ConformalIITM`) and `Bullet` shape**:
  upstreams the boundary-conformal angular/radial quadrature and 4th-order
  Möbius RK4 radial march (Wu & Xiong, arXiv:2606.21063) for `Spheroid`,
  `Cylinder`, `Prism`, and the new `N`-fold pyramid-capped `Bullet` shape.
- Citation for the accompanying paper, Y. Xiong and Z. Wu, *Comput. Phys.
  Commun.* 110439 (2026),
  [doi:10.1016/j.cpc.2026.110439](https://doi.org/10.1016/j.cpc.2026.110439),
  in `CITATION.bib`, the README, and the documentation.
- Export `calc_g` alongside the other `calc_*` short aliases, and add complete
  docstrings for the `AbstractShape` interface, `variables`, `rebuild`, and
  `SuperSpheroid`/`SuperEllipsoid`/`SuperSpheroidRevolved` in the API reference.
- `AGENTS.md` documenting repository verification commands and Unicode math
  coding conventions.

### Changed

- **(Breaking)** Unified `Prism{4}` containment (`abs(x) ≤ a/√2 - abs(y)`) with
  the documented `φ = 0` lateral-edge convention shared by generic `Prism{N}`
  and `Bullet{N}` (rotates `Prism{4}` by `π/4` relative to `v0.6.0` so
  `Bullet(N, a, Lc, 0, m) ≡ Prism(N, a, Lc, m)` holds for every `N`).
- **(Breaking)** Unified public Unicode math naming: `ShPreparation.nₘₐₓ`
  (formerly `nmax`), `internal_coefficients` / `internal_field` keyword `nₘₐₓ`
  (formerly `nmax`), and internal `riccatibessel*` spelling (formerly
  `ricattibessel*`).
- **Performance**:
  - Reduced `rotate` from `O(N⁶)` to `O(N⁵)` via two-step BLAS contractions
    (~46× faster on `orientation_average_numerical`).
  - Reduced IITM and `IITMLinearization` `𝐈 - wri·𝐔·𝐆`, `𝐉ᵀ·𝐐·𝐉/𝐇`, and
    Möbius generator assembly from dense `O(L³)` to sparse `O(L²)` block-diagonal
    kernels (1.3–1.4× faster IITM), plus per-block RK4 workspace reuse in
    `ConformalIITM`.
  - BLAS-accelerated `Float32`/`Float64` EBCM `𝐏`/`𝐔` off-diagonal surface
    integrals via real GEMMs (~5× faster on high-aspect `nₘₐₓ = 24` spheroids),
    computed Wigner-d tables over the symmetric half-hemisphere `1:ng`, and
    removed unused `χₛ`/`χₛ′` evaluation from `ebcm_matrices_m₀`.
  - Tightened Clebsch–Gordan bounds and fused inner loops in
    `expansion_coefficients`, exploited `(n, n′)` symmetry for `D₀₀`/`D₀₋₀` in
    the axisymmetric path, precomputed 1D `cis` tables in `amplitude_matrix`,
    and switched `_F⁺_coeffs` `γ`/`β` tables to `O(qmax)` recurrence (~1.3×
    faster stabilized EBCM).
- **Dependencies & CI**: require `GenericLinearAlgebra >= 0.4.2` (fixing
  Julia 1.13 precompilation), expand CI matrix to Julia 1.10 (LTS), 1.12, 1
  (1.13 stable across Linux/macOS/Windows), and nightly, watch `ext/**` in CI
  and Benchmark workflows, and document `BLAS.set_num_threads(1)` for
  multi-threaded IITM/ConformalIITM runs.
- Clarified scattering conventions in docstrings and docs: forward vs exact
  backscattering spherical angles (`ϑₛ = π - ϑᵢ`, `φₛ = mod(φᵢ + π, 2π)`),
  `amplitude_matrix` length scaling and polarized channel backscattering cross
  section `σ_back,pq = 4π|S_pq|²`, the `exp(-iωt)` (`Im(m) >= 0`) sign
  convention, and solver recommendations for plasmonic nanoparticles.

### Fixed

- Added overflow-safe per-order diagonal balancing (`_iitm_order_scale`) across
  all IITM solvers (`axisymmetric`, `nfold`, `arbitrary`, `ConformalIITM`) and
  `IITMLinearization`, fixing `Float64` breakdown at small `kr` and high `nₘₐₓ`.
- Switched `bhmie`, `bhcoat`, and `_bhmie_linearized` from unstable upward `ψₙ`
  recursion to downward `riccatibesselj!` + `riccatibessely!` with properly
  sized downward `Dₙ` arrays (`max(nₘₐₓ, |mx|) + 15`) and zero-order /
  zero-size guards.
- Fixed `riccatibesselj!` seed singularities at both `x = Float64(π/2)` and
  multiples of `π`.
- Fixed detached `derivative` docstring in `src/linearization.jl`, stale return
  types in IITM docstrings, sign-convention docstring in `stabilization.jl`,
  and LaTeX typos across docstrings.

## [0.6.0] - 2026-06-10

### Added

- **Near-field reconstruction API** for incident, scattered, total, and internal
  fields, with Cartesian VSWF origin handling and a rendered near-field example.
- **Super-spheroid / super-ellipsoid shape families** for Bi & Lin dust-style
  models: `SuperSpheroid`, `SuperEllipsoid`, and `SuperSpheroidRevolved`.
- **Generic FFT support for n-fold IITM** via a package extension, enabling the
  azimuthal FFT path for generic complex element types when `GenericFFT` is
  loaded.
- Expanded documentation: theory, usage, performance, API, methods/references,
  and example index pages.

### Changed

- **(Breaking)** `DoubleFloats`, `Quadmath`, and `GenericFFT` are now weak
  dependencies loaded through package extensions. `Double64`, `Float128`, and
  `ComplexF128` are no longer re-exported by `TransitionMatrices`; load them with
  `using DoubleFloats` or `using Quadmath` when those precision types are needed.
- Benchmark and test environments explicitly load optional precision packages
  used by their weak-dependency coverage.

### Fixed

- Regular VSWFs and internal near-field reconstruction now return finite values
  at the Cartesian origin.
- Near-field example plots now normalize by the local incident-field magnitude,
  so the displayed quantity is an enhancement ratio independent of incident
  polarization amplitude.

## [0.5.0] - 2026-06-05

### Added

- **Sh-matrix moment-separation method** for fast parameter sweeps:
  `prepare_sh`, `transition_matrix(prep, λ, mᵣ)`, and `transition_matrix_spectrum`.
  The geometry quadrature is computed once and reused, so wavelength /
  refractive-index sweeps are cheap; for spheroids it also reproduces the
  high-aspect stabilization analytically. Works for any axisymmetric shape.
- **Two-layer solver API**: fixed-discretization solvers `EBCM`, `IITM`,
  `ShMatrix`, and the `Iterative` convergence wrapper (with `ConvergencePolicy`),
  selected via `transition_matrix(s, λ, solver)`.
- **Stabilized high-aspect-ratio spheroids** (`stable = true`): the
  cancellation-free `F⁺` formulation of Somerville, Auguié & Le Ru (2013),
  available as `EBCM(nₘₐₓ, Ng; stable = true)` and, auto-converged, as
  `Iterative(EBCM; stable = true)`.
- **Performance benchmark suite** and a PR benchmark CI workflow
  (AirspeedVelocity).
- **`examples/` folder** with six runnable Pluto notebooks — shapes gallery,
  solver landscape, angular scattering & polarization, orientation averaging,
  and spectral sensitivity, plus a rain-radar observables example adapted from
  [`@xiongyuup`](https://github.com/xiongyuup)'s
  [PR #3](https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/pull/3)
  with water/ice refractive-index fits and a multi-frequency
  brightness-temperature lookup — rendered into the documentation site.
- **Optional radiative-transfer workflow example** with synthetic WRF-like
  NetCDF generation and a WRF-style dual-pol radar pipeline under
  `examples/radiative_transfer/`.

### Changed

- **(Breaking)** Solver selection moves to solver objects passed to
  `transition_matrix(s, λ, solver)`. The keyword-based auto-converge
  `transition_matrix(s, λ; threshold, …)` is replaced by
  `Iterative(EBCM; threshold, …)`. The bare `transition_matrix(s, λ)` /
  `calc_T(s, λ)` is unchanged (auto-converged classic EBCM).
- Performance: factor `𝐐` once and reuse it across Jacobian slices instead of an
  explicit `inv`; the IITM radial recursion solves `M \ X` instead of forming
  `inv(M)`; the Sh-matrix precompute is optimized (coefficient precompute, folded
  convolution, precision split, and an analytic-zeroing fast path for spheroids).
- Documentation: the API reference now filters internal (underscore-prefixed)
  docstrings and uses `checkdocs = :exported`.

### Fixed

- `prepare_sh` requires an even `Ng` only for shapes with an equatorial symmetry
  plane (non-symmetric shapes accept odd `Ng`).
- `transition_matrix_spectrum` validates that `λs` and `mᵣs` have matching lengths
  instead of silently truncating to the shorter one.
- `ricattibessely` handles `nₘₐₓ = 1`.
- `cbrt` on `Double64` (DoubleFloats v1.9 returns a tuple).

## [0.4.0] - 2026-06-04

- Performance optimizations and the analytical linearization framework
  (`LinearizationProblem`, `linearize_transition_matrix`, with Mie / EBCM / IITM
  backends). See [#7](https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/pull/7).

## [0.3.1] - 2026-01-18

- Raise the `Wigxjpf` compatibility bound to v0.2; CI configuration updates.

## [0.3.0] - 2025-04-03

- Compatible with Julia 1.13.
- Removed `ArbNumerics` from the dependencies; its types are no longer
  re-exported (use `Arblib`'s `Arb`/`Acb`).

## [0.2.0] - 2023-04-02

- Early development release.

## [0.1.0] - 2023-03-17

- Initial release.

[Unreleased]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.7.0...HEAD
[0.7.0]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.3.1...v0.4.0
[0.3.1]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/releases/tag/v0.1.0
