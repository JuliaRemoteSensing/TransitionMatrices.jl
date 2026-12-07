# TransitionMatrices.jl — Project Guidelines

## Version Control
- This repository is managed with **Jujutsu (`jj`)** over a Git backend (seeing `detached HEAD` in `git` is normal).
- Prefer `jj status`, `jj diff`, `jj commit`, `jj bookmark`, and `jj git push` for VCS operations.

## Build, Test, and Docs Verification
- Always pass `--startup-file=no` when invoking Julia so user `startup.jl` packages (`Revise`, `OhMyREPL`, etc.) do not mutate `Project.toml`.
- Full test suite (Julia 1.13+):
  ```bash
  julia +1.13 --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
  ```
- Coverage run:
  ```bash
  just clean && julia +1.13 --startup-file=no --project=. -e 'using Pkg; Pkg.test(; coverage=true)'
  ```
- Doctests & Documenter build:
  ```bash
  julia +1.13 --startup-file=no --project=docs -e 'using Documenter: DocMeta, doctest; using TransitionMatrices; DocMeta.setdocmeta!(TransitionMatrices, :DocTestSetup, :(using TransitionMatrices); recursive=true); doctest(TransitionMatrices); ENV["DOCUMENTER_SKIP_DEPLOY"]="true"; include("docs/make.jl")' && just clean
  ```

## Code Style & Naming Conventions (Unicode Math)
- **Orders, bounds, and grids**: use Unicode subscripts `nₘₐₓ`, `nₘᵢₙ`, `nₑₓₜᵣₐ`, `rₘᵢₙ`, `rₘₐₓ`, `Nϑ`, `Nφ` across Julia code, struct fields, and keyword arguments. (External file-format schema keys such as HDF5 `"nmax"` / `"Ntheta"` stay ASCII per the external specification.)
- **Angles & field components**: use `ϑ` (polar/zenith angle) and `φ` (azimuthal angle), with spherical components `Er`, `Eϑ`, `Eφ`; use `Θ` (or `θs` for backward-compatible arrays) for scattering angles.
- **Angular functions**: use `πₘₙ` (standard Greek `π` + subscript `ₘₙ`) rather than math-italic `𝜋` (U+1D70B) to avoid visual confusion with `Base.π`.
- **Matrices**: use bold Unicode symbols `𝐓`, `𝐒`, `𝐙`, `𝐅`, `𝐏`, `𝐔`, `𝐐`, `𝐉`, `𝐇`, `𝐆` for core mathematical operators.
- **Spelling**: use `Riccati` (`riccatibesselj!`, `riccatibessely!`, `estimate_riccatibesselj_extra_terms`).
- **Internal calls & tests**: omit redundant `TransitionMatrices.` prefixes inside package source files; use canonical full function names (`transition_matrix`, `scattering_cross_section`, etc.) rather than `calc_*` aliases outside `test/compat.jl`.
