# TransitionMatrices.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaRemoteSensing.github.io/TransitionMatrices.jl/dev/)
[![Build Status](https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaRemoteSensing/TransitionMatrices.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.cpc.2026.110439-blue.svg)](https://doi.org/10.1016/j.cpc.2026.110439)
[![Coverage](https://codecov.io/gh/JuliaRemoteSensing/TransitionMatrices.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaRemoteSensing/TransitionMatrices.jl)
[![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/JuliaRemoteSensing/TransitionMatrices.jl)

The transition matrix method, or **T-Matrix method**, is one of the most powerful and widely used tools for rigorously computing electromagnetic scattering by single and compounded particles. `TransitionMatrices.jl` is a generic, arbitrary-precision Julia implementation focused on this method.

📖 **[Documentation](https://JuliaRemoteSensing.github.io/TransitionMatrices.jl/dev/)**

## Installation

`TransitionMatrices.jl` requires Julia ≥ 1.10. In the Julia REPL's package mode (press `]`):

```julia-repl
pkg> add TransitionMatrices
```

To track the development version, or if the package is not yet in your registry, add it by URL:

```julia-repl
pkg> add https://github.com/JuliaRemoteSensing/TransitionMatrices.jl
```

## Quick start

```julia
using TransitionMatrices

# A prolate spheroid: semi-axes a = 1, c = 2, relative refractive index m = 1.5 + 0.01im
s = Spheroid(1.0, 2.0, 1.5 + 0.01im)

# Auto-converged (classic EBCM) T-matrix at wavelength λ = 2π
𝐓 = transition_matrix(s, 2π)

# Orientation-averaged far-field observables
Qsca = scattering_cross_section(𝐓, 2π)
Qext = extinction_cross_section(𝐓, 2π)
ω    = albedo(𝐓)
g    = asymmetry_parameter(𝐓, 2π)
```

## Features

- Calculate the T-Matrix of various types of scatterers
  - Homogeneous spheres (via `bhmie`) and coated spheres (via `bhcoat`)
  - Homogeneous axisymmetric shapes (via EBCM, stabilized `F⁺` EBCM, Sh-matrix, boundary-matching `SVM`/`PMM`/`PMMGuidedIITM` + `boundary_residual` diagnostics, IITM, and `ConformalIITM`)
    - Spheroids, Cylinders, Chebyshev particles, and revolved super-spheroids (`SuperSpheroidRevolved`)
  - Non-axisymmetric, faceted, and internally inhomogeneous shapes (via IITM, `ConformalIITM`, `SurfaceIntegral`, and `AdaptiveSurfaceIntegral`)
    - Regular `N`-fold prisms (`Prism`), pyramid-capped bullets (`Bullet`), `SuperSpheroid`, `SuperEllipsoid`, `GaussianRandomSphere`, and two-interface `CoreShellShape`
  - Multi-particle clusters & arbitrary non-spherical aggregates (`src/STMM/`: `ClusterShape`, `ClusterTMatrix`, `cluster_transition_matrix`, `cluster_scattering_properties`, `vswf_translation_matrix`)
    - Exact `O(N³)` Mackowski/Chew axial recurrence, Rotation–Axial–Rotation `:gmres`, SMUTHI-style `O(N_p N²)` VRAM on-the-fly GPU coupling, MSTM v4 octree `:fmm`, FaSTMM diagonal plane-wave `:mlfma`, and Fibonacci QMC plane-wave orientation averaging
  - Transparent solver recommendation via `recommend_solver(shape, λ; backend, rtol, explain)`
  - Seamless geometry & physical dielectric companion via [`ParticleModels.jl`](https://github.com/JuliaRemoteSensing/ParticleModels.jl)
- Portable GPU (`KernelAbstractions.jl`: Apple Metal, CUDA, AMDGPU) and distributed MPI (`MPI.jl`) extensions with zero core dependencies
- Calculate far-field scattering properties and near-field maps using the T-Matrix
  - Cross sections, single scattering albedo (SSA), and asymmetry parameter
  - Amplitude, phase (Mueller), and orientation-averaged scattering matrices (including full 10-element chiral matrices via `full = true`)
  - Incident, scattered, total, and internal electromagnetic near fields
- Standard HDF5 `.tmat.h5` export and import (`export_tmatrix`, `load_tmatrix`)
  via the optional `HDF5.jl` extension (compatible with TERMS, `treams`, and the
  community T-matrix data format v1)
- Compute Jacobians through the linearization framework
  - Numerical automatic differentiation for user-defined scalar workflows via `ForwardDiff.jl`
  - Analytical Mie linearization for size, refractive-index, and wavelength variables
  - Analytical EBCM slices for spheroids, cylinders, and Chebyshev particles
  - Analytical fixed-geometry IITM material/wavelength slices for axisymmetric,
    n-fold, and arbitrary-shape solvers
  - Implicit-adjoint SIE linearization (`SIELinearization`) for smooth non-axisymmetric shapes and eccentric core-shell particles

## Method Overview & Relationships

```mermaid
flowchart TB
    subgraph Input["1. Scatterer Definition"]
        direction LR
        PM["ParticleModels.jl<br/>(Optional Geometry &amp; Dielectrics)"] -.->|weakdep ext| SH["AbstractShape<br/>Spheroid · Cylinder · Chebyshev<br/>Prism · Bullet · SuperSpheroid<br/>GaussianRandomSphere · CoreShellShape"]
        CL["ClusterShape / ParticleEnsemble<br/>(Multi-Particle Aggregates)"]
    end

    REC["recommend_solver(shape, λ; backend, rtol)"]
    SH --> REC

    subgraph Single["2. Single-Particle T-Matrix Solvers"]
        direction LR
        MIE["Mie / Coated Sphere<br/>bhmie · bhcoat"]
        EBCM["EBCM &amp; Sh-Matrix<br/>EBCM(stable=true F⁺)<br/>ShMatrix (fast λ/m sweeps)"]
        PMM["Boundary Matching<br/>SVM · PMM<br/>boundary_residual gate"]
        IITM["Invariant Imbedding<br/>IITM · ConformalIITM<br/>(large / faceted / inhomogeneous)"]
        SIE["Surface Integral (Müller)<br/>SurfaceIntegral · AdaptiveSIE<br/>(:lu · :gmres · :mlfma)"]

        PMM -->|"residual-gated refinement (PMMGuidedIITM)<br/>&amp; selector fallback (auto_tmatrix)"| IITM
        MIE -.->|"inscribed-sphere seed"| IITM
        SIE -.->|"hybrid IITM feedback"| IITM
    end

    REC --> MIE & EBCM & IITM & SIE
    SH --> PMM

    subgraph Multi["3. Multi-Particle Superposition (STMM)"]
        STMM["ClusterTMatrix / cluster_transition_matrix<br/>:lu · :gmres · :fmm (MSTM) · :mlfma (FaSTMM)<br/>SMUTHI GPU · cluster_scattering_properties (QMC)"]
    end

    Single -->|"monomer T-matrices (deduplicated &amp; rotated)"| STMM
    CL --> STMM

    subgraph Post["4. Outputs, Derivatives &amp; Backends"]
        direction LR
        OBS["Far-Field Observables<br/>Cext · Csca · Cabs · ω · g<br/>scattering_matrix · orientation_average"]
        NF["Near-Field<br/>vswf · total_field<br/>internal_field (via shape/EBCM)"]
        LIN["Differentiable T-Matrix<br/>Mie · EBCM · IITM · SIE<br/>Linearization / Jacobians"]
        IO["Backends &amp; I/O<br/>CPU · GPU (KA) · MPI<br/>Double64 · Float128 · Arb (Mie/EBCM/IITM/SIE)<br/>HDF5 (.tmat.h5)"]
    end

    Single --> OBS & NF & LIN & IO
    STMM --> OBS & IO
```

Compared to existing packages, `TransitionMatrices.jl` is special in that it is generic and supports various floating-point types, e.g.:

- `Float64` and `BigFloat` from [`Base`](https://docs.julialang.org/en/v1/base/)
- `Double64` from [`DoubleFloats.jl`](https://github.com/JuliaMath/DoubleFloats.jl) when `DoubleFloats` is loaded
- `Float128` from [`Quadmath.jl`](https://github.com/JuliaMath/Quadmath.jl) when `Quadmath` is loaded
- `Arb` and `Acb` from [`Arblib.jl`](https://github.com/kalmarek/Arblib.jl)

By using higher-precision floating-point types, the maximum size parameter that can be handled is greatly improved.

The precision types `Arb` and `Acb` are re-exported by `TransitionMatrices.jl`.
The `DoubleFloats.jl` and `Quadmath.jl` precision types are optional: load them
explicitly with `using DoubleFloats` or `using Quadmath` before constructing
`Double64`, `Float128`, or `ComplexF128` values.

The `0.7` compatibility line supports Julia ≥ 1.10 (tested through Julia 1.13
and nightly), keeps `DoubleFloats.jl`, `Quadmath.jl`, `GenericFFT.jl`, and
`HDF5.jl` as optional package extensions, and requires
`GenericLinearAlgebra.jl >= 0.4.2`.

## How to cite

If you use `TransitionMatrices.jl` in your research, please cite the accompanying
paper:

> Y. Xiong and Z. Wu, *TransitionMatrices.jl: An Open-Source IITM-Based Framework
> for Electromagnetic Scattering Simulation of Nonspherical Atmospheric Particles
> and Remote-Sensing Forward Modeling*, Comput. Phys. Commun. **330**, 110439 (2027),
> [doi:10.1016/j.cpc.2026.110439](https://doi.org/10.1016/j.cpc.2026.110439)

BibTeX entries for the paper and the software are provided in
[`CITATION.bib`](CITATION.bib). Please also cite the original publication(s)
for the specific method you use; see
[Methods & references](#methods--references) below.

## Methods & references

Each solver and numerical trick follows the published literature below; the
in-source docstrings and comments point to the specific equations used.

**T-Matrix framework & far-field conventions**

- P. C. Waterman, *Symmetry, unitarity, and geometry in electromagnetic
  scattering*, [Phys. Rev. D **3**, 825–839 (1971)](https://doi.org/10.1103/PhysRevD.3.825)
  — the null-field / EBCM origin of the T-Matrix method.
- M. I. Mishchenko, L. D. Travis & A. A. Lacis, *Scattering, Absorption, and
  Emission of Light by Small Particles*, Cambridge University Press (2002) — the
  amplitude / phase / scattering matrices, cross sections, asymmetry parameter,
  T-Matrix rotation, analytic random-orientation average, and the Wigner-d
  recursions (the pervasive `Eq. (x.y)` references throughout the source).

**Mie & coated spheres** (`bhmie`, `bhcoat`)

- C. F. Bohren & D. R. Huffman, *Absorption and Scattering of Light by Small
  Particles*, Wiley (1983) — the `bhmie` and `bhcoat` algorithms. The Mie
  T-Matrix uses Mishchenko et al. (2002), Eqs. (5.42)–(5.44).

**EBCM for axisymmetric shapes** (spheroids, cylinders, Chebyshev particles)

- P. C. Waterman (1971), above.
- M. I. Mishchenko & L. D. Travis, *Capabilities and limitations of a current
  FORTRAN implementation of the T-matrix method for randomly oriented,
  rotationally symmetric scatterers*, JQSRT **60**, 309–324 (1998) — the automatic
  convergence procedure (`routine_mishchenko`: the choice of `nₘₐₓ` and the
  Gauss division `Ng`), which the axisymmetric assembly is translated from.

**Numerically stable EBCM — the F⁺ formulation** (`stable = true`)

- W. R. C. Somerville, B. Auguié & E. C. Le Ru, *Severe loss of precision in
  calculations of T-matrix integrals*, JQSRT **113**, 524 (2012) — the
  catastrophic-cancellation diagnosis.
- W. R. C. Somerville, B. Auguié & E. C. Le Ru, JQSRT **123**, 153 (2013),
  [doi:10.1016/j.jqsrt.2012.07.017](https://doi.org/10.1016/j.jqsrt.2012.07.017)
  — the cancellation-free `F⁺_{nk}(s,x)` projection (their Eq. 45–62, Table 2)
  used for high-aspect-ratio spheroids.

**Sh-matrix moment separation** (`prepare_sh`, fast `(λ, mᵣ)` sweeps)

- The separation of the size / material parameters from the particle geometry is
  the *parameter separation* of V. G. Farafonov, V. B. Il'in & M. S. Prokopjeva,
  *Light scattering by multilayered nonspherical particles: a set of methods*,
  JQSRT **79–80**, 599–626 (2003),
  [doi:10.1016/S0022-4073(02)00310-2](https://doi.org/10.1016/S0022-4073(02)00310-2);
  the "Sh-matrix" name and formalism are due to D. Petrov, Yu. Shkuratov, E. Zubko
  & G. Videen, *Sh-matrices method as applied to scattering by particles with
  layered structure*, JQSRT **106**, 437–454 (2007),
  [doi:10.1016/j.jqsrt.2007.01.027](https://doi.org/10.1016/j.jqsrt.2007.01.027)
  (extended in Petrov, Shkuratov & Videen, *The Sh-matrices method applied to
  light scattering by small lenses*, JQSRT **110**, 1448–1459 (2009),
  [doi:10.1016/j.jqsrt.2009.01.016](https://doi.org/10.1016/j.jqsrt.2009.01.016)).
- The term-by-term radial integration reuses the `F⁺` projection of Somerville
  et al. (2013) and the Riccati–Bessel power series of
  [DLMF §10.53](https://dlmf.nist.gov/10.53).

**Boundary-matching methods (SVM / PMM) & residual diagnostics** (`SVM`, `PMM`, `PMMGuidedIITM`, `boundary_residual`, `diagnose_pmm_applicability`)

- T. Oguchi, *Attenuation and phase rotation of radio waves due to rain:
  Calculations at 19.3 and 34.8 GHz*, Radio Sci. **8**(1), 31–38 (1973),
  [doi:10.1029/RS008i001p00031](https://doi.org/10.1029/RS008i001p00031) —
  classic point-matching method for axisymmetric scatterers.
- J. A. Morrison & M.-J. Cross, *Scattering of a plane electromagnetic wave by
  axisymmetric raindrops*, Bell Syst. Tech. J. **53**(6), 955–1019 (1974),
  [doi:10.1002/j.1538-7305.1974.tb02778.x](https://doi.org/10.1002/j.1538-7305.1974.tb02778.x)
  — least-squares point-matching formulation for axisymmetric particles.
- S. Asano & G. Yamamoto, *Light scattering by a spheroidal particle*,
  Appl. Opt. **14**(1), 29–49 (1975),
  [doi:10.1364/AO.14.000029](https://doi.org/10.1364/AO.14.000029), and
  N. V. Voshchinnikov & V. G. Farafonov, *Optical properties of spheroidal
  particles*, Astrophys. Space Sci. **204**, 19–86 (1993),
  [doi:10.1007/BF00658095](https://doi.org/10.1007/BF00658095) — separation of
  variables method (SVM).
- T. A. Nieminen, H. Rubinsztein-Dunlop & N. R. Heckenberg, *Calculation of the
  T-matrix: general considerations and application of the point-matching method*,
  JQSRT **79–80**, 1019–1029 (2003),
  [doi:10.1016/S0022-4073(02)00336-9](https://doi.org/10.1016/S0022-4073(02)00336-9)
  — weighted point-matching T-matrix computation and boundary residual checks.

**Invariant Imbedding T-Matrix (IITM)** (axisymmetric, N-fold, and arbitrary shapes)

- B. R. Johnson, *Invariant imbedding T matrix approach to electromagnetic
  scattering*, [Appl. Opt. **27**, 4861–4873 (1988)](https://opg.optica.org/ao/abstract.cfm?uri=ao-27-23-4861)
  — Eq. (97).
- L. Bi, P. Yang, G. W. Kattawar & M. I. Mishchenko, *Efficient implementation of
  the invariant imbedding T-matrix method and the separation of variables method
  applied to large nonspherical inhomogeneous particles*, JQSRT **116**, 169–183
  (2013) — Eq. (38).
- A. Doicu & T. Wriedt, *The Invariant Imbedding T Matrix Approach*, in *The
  Generalized Multipole Technique for Light Scattering* (Springer, 2018),
  [doi:10.1007/978-3-319-74890-0_2](https://doi.org/10.1007/978-3-319-74890-0_2)
  — Eq. (2.40).
- B. Sun, L. Bi, P. Yang, M. Kahnert & G. Kattawar, *Invariant Imbedding T-matrix
  Method for Light Scattering by Nonspherical and Inhomogeneous Particles*,
  Elsevier (2019) — Eq. (4.2.36).
- S. Hu (胡帅), *Research on the Numerical Computational Models and Application of
  the Scattering Properties of Nonspherical Atmospheric Particles*, PhD
  dissertation, National University of Defense Technology (2018) — Eq. (5.71).
- Z. Wu & Y. Xiong, *Boundary-conformal integration for the invariant-imbedding
  T-matrix method: high-order convergence for faceted particles*,
  [arXiv:2606.21063](https://arxiv.org/abs/2606.21063) (2026) — the
  `ConformalIITM` angular/radial quadrature and 4th-order Möbius radial march.

**Surface-Integral T-Matrix (SIE)** (`SurfaceIntegral`, `AdaptiveSurfaceIntegral`)

- C. Müller, *Foundations of the Mathematical Theory of Electromagnetic Waves*,
  Springer (1969) — the second-kind Müller surface integral equation.
- G. Xu, *Adaptive surface-integral T-matrix programs for irregular and
  internally inhomogeneous dielectric particles* (companion to *An adaptive
  surface-integral T-matrix method for light scattering by irregular dielectric
  particles*), Zenodo (2026),
  [doi:10.5281/zenodo.24000896](https://doi.org/10.5281/zenodo.24000896)
  (MIT License, Copyright (c) 2026 Guanglang Xu) — the high-order cubed-sphere
  normalized Müller SIE solver, Duffy singular quadrature, two-interface
  coupling, incremental adaptive T-matrix construction, single-LU IITM feedback
  elimination, and streaming analytical orientation-averaging contractions.
- J. M. Song & W. C. Chew, *Multilevel fast-multipole algorithm for solving
  combined field integral equations of electromagnetic scattering*, Microw.
  Opt. Technol. Lett. **10**(1), 14–19 (1995),
  [doi:10.1002/mop.4650100107](https://doi.org/10.1002/mop.4650100107) — the
  octree multilevel fast multipole algorithm (`linear_solver = :mlfma`).

**Multi-particle cluster / superposition T-Matrix** (`ClusterShape`, `ClusterTMatrix`, `cluster_transition_matrix`, `vswf_translation_matrix`)

- W. C. Chew, *Recurrence relations for three-dimensional scalar addition
  theorem*, J. Electromagn. Waves Appl. **6**(2), 133–142 (1992),
  [doi:10.1163/156939392X01075](https://doi.org/10.1163/156939392X01075) — the
  `O(N³)` scalar axial translation recurrence.
- D. W. Mackowski, *Calculation of total cross sections of multiple-sphere
  clusters*, J. Opt. Soc. Am. A **11**(11), 2851–2861 (1994),
  [doi:10.1364/JOSAA.11.002851](https://doi.org/10.1364/JOSAA.11.002851) — axial
  VSWF translation recurrences and multiple-sphere superposition formalism.
- D. W. Mackowski & M. I. Mishchenko, *Calculation of the T matrix and the
  scattering matrix for ensembles of spheres*, J. Opt. Soc. Am. A **13**(11),
  2266–2278 (1996),
  [doi:10.1364/JOSAA.13.002266](https://doi.org/10.1364/JOSAA.13.002266) —
  cluster T-matrix assembly and rotation–axial–rotation translation
  factorization.
- D. W. Mackowski & M. I. Mishchenko, *A multiple sphere T-matrix Fortran code
  for use on parallel computer clusters*, JQSRT **112**(13), 2182–2192 (2011),
  [doi:10.1016/j.jqsrt.2011.02.019](https://doi.org/10.1016/j.jqsrt.2011.02.019),
  and D. W. Mackowski, *MSTM Version 4.0*
  ([`dmckwski/MSTM`](https://github.com/dmckwski/MSTM)) — hierarchical octree
  multilevel translation (`linear_solver = :fmm`) and reference validation.
- A. Egel, K. M. Czajkowski, D. Theobald, K. Ladutenko, A. S. Kuznetsov &
  L. Pattelli, *SMUTHI: A python package for the simulation of light scattering
  by multiple particles near or between planar interfaces*, JQSRT **273**,
  107846 (2021),
  [doi:10.1016/j.jqsrt.2021.107846](https://doi.org/10.1016/j.jqsrt.2021.107846)
  — 1D radial lookup-table on-the-fly GPU pairwise VSWF coupling (`O(N_p N²)`
  VRAM).
- J. Markkanen & A. J. Yuffa, *Fast superposition T-matrix solution for
  clusters with arbitrarily-shaped constituent particles*, JQSRT **189**,
  181–188 (2017),
  [doi:10.1016/j.jqsrt.2016.11.004](https://doi.org/10.1016/j.jqsrt.2016.11.004)
  — diagonal plane-wave MLFMA (`linear_solver = :mlfma`) and large-cluster
  plane-wave orientation averaging (`cluster_scattering_properties`).

**Standard HDF5 T-matrix data format** (`export_tmatrix`, `load_tmatrix`)

- N. Asadova, K. Achouri, K. Arjas, B. Auguié, R. Aydin, A. Baron,
  D. Beutel, B. Bodermann, K. Boussaoud, S. Burger, M. Choi, K. M. Czajkowski,
  A. B. Evlyukhin, A. Fazel-Najafabadi, I. Fernandez-Corbaton, P. Garg,
  D. Globosits, U. Hohenester, H. Kim, S. Kim, P. Lalanne, E. C. Le Ru,
  J. Meyer, N. T. Nguyen, L. Pattelli, L. Pflug, C. Rockstuhl, J. Seidel,
  S. Schwieger, M. S. Sidorenko, P. Törmä, T. J. Sturges, B. Stout,
  M. Vavilin, and T. Weiss, *T-matrix representation of optical scattering
  response: Suggestion for a data format*, JQSRT **333**, 109310 (2025),
  [arXiv:2408.10727v3](https://arxiv.org/abs/2408.10727).

**Far-field observables & orientation averaging**

- Mishchenko et al. (2002) — cross sections (Eqs. (5.102), (5.107), (5.140), (5.141)),
  phase matrix (Eqs. (2.106)–(2.121)), asymmetry parameter (Eq. (4.92)), and the
  analytic random-orientation T-Matrix (Eq. (5.96)).
- L. Bi & P. Yang, *Accurate simulation of the optical properties of atmospheric
  ice crystals with the invariant imbedding T-matrix method*, JQSRT **138**, 17–35
  (2014), [doi:10.1016/j.jqsrt.2014.01.013](https://doi.org/10.1016/j.jqsrt.2014.01.013)
  — the scattering-matrix expansion coefficients for a general T-Matrix (Eqs. (24)–(74)).

**Shapes**

- A. Mugnai & W. J. Wiscombe, *Scattering from nonspherical Chebyshev particles. 1*,
  [Appl. Opt. **25**, 1235 (1986)](https://opg.optica.org/ao/abstract.cfm?uri=ao-25-7-1235)
  — the Chebyshev-particle definition `r(ϑ) = r₀(1 + ε·Tₙ(cos ϑ))`.
- K. Muinonen, T. Nousiainen, P. Fast, K. Lumme & J. I. Peltoniemi, *Light
  scattering by Gaussian random particles: Ray optics approximation*, JQSRT
  **55**, 577–601 (1996),
  [doi:10.1016/0022-4073(96)00003-9](https://doi.org/10.1016/0022-4073(96)00003-9)
  — the log-Gaussian random sphere (`GaussianRandomSphere`).

**Linearization & Jacobians**

- R. Spurr, J. Wang, J. Zeng & M. I. Mishchenko, *Linearized T-matrix and Mie
  scattering computations*, JQSRT (2012).
- F. Xu & A. B. Davis, *Derivatives of light scattering properties of a
  nonspherical particle computed with the T-matrix method*, Opt. Lett. **36**(22),
  4464–4466 (2011), [doi:10.1364/OL.36.004464](https://doi.org/10.1364/OL.36.004464).
- B. Sun, M. Gao, L. Bi & R. Spurr, *Analytical Jacobians of single scattering
  optical properties using the invariant imbedding T-matrix method*, Opt. Express
  **29**(6), 9635–9669 (2021), [doi:10.1364/OE.421886](https://doi.org/10.1364/OE.421886).
- M. Gao & B. Sun, *Improvement and application of linearized invariant imbedding
  T-matrix scattering method*, JQSRT **290**, 108322 (2022),
  [doi:10.1016/j.jqsrt.2022.108322](https://doi.org/10.1016/j.jqsrt.2022.108322).

**Numerical kernels (via dependencies)**

- Wigner 3-j symbols via `Wigxjpf.jl`: H. T. Johansson & C. Forssén, *Fast and
  accurate evaluation of Wigner 3j, 6j, and 9j symbols using prime factorization
  and multiword integer arithmetic*, SIAM J. Sci. Comput. **38**(1), A376–A384 (2016).
- Gauss–Legendre quadrature via
  [`FastGaussQuadrature.jl`](https://github.com/JuliaApproximation/FastGaussQuadrature.jl).
