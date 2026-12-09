# ── Compute Backend Abstraction (CPU & Portable GPU via KernelAbstractions) ──
#
# Core package keeps zero GPU dependencies: `CPUBackend()` is the default
# zero-overhead CPU backend, while `KABackend(ka_backend, FT)` / `gpu_backend`
# are activated via the weak-dependency extension `TransitionMatricesKAExt`
# whenever `KernelAbstractions.jl` (and e.g. `Metal.jl`, `CUDA.jl`, `AMDGPU.jl`)
# is loaded.

"""
    AbstractComputeBackend

Abstract supertype for compute execution backends (`CPUBackend`, `KABackend`).
Pass `backend = ...` to [`prepare_sie`](@ref) or `transition_matrix` with
[`SurfaceIntegral`](@ref) / [`AdaptiveSurfaceIntegral`](@ref).
"""
abstract type AbstractComputeBackend end

"""
    CPUBackend() <: AbstractComputeBackend

Default multi-threaded CPU execution backend (zero overhead, `Float64`/`ComplexF64`).
"""
struct CPUBackend <: AbstractComputeBackend end

"""
    KABackend{B, FT <: AbstractFloat} <: AbstractComputeBackend

Portable `KernelAbstractions.jl` execution backend wrapping any KA backend `B`
(such as `Metal.MetalBackend()`, `CUDA.CUDABackend()`, `AMDGPU.ROCBackend()`,
or `KernelAbstractions.CPU()`) with floating-point precision `FT` (`Float32` or
`Float64`). Construct via [`gpu_backend`](@ref) once `KernelAbstractions` is
loaded.
"""
struct KABackend{B, FT <: AbstractFloat} <: AbstractComputeBackend
    backend::B
end

KABackend(backend::B, ::Type{FT}) where {B, FT <: AbstractFloat} = KABackend{B, FT}(backend)

backend_precision(::CPUBackend) = Float64
backend_precision(::KABackend{B, FT}) where {B, FT} = FT

"""
    gpu_backend(ka_backend; precision = nothing) -> KABackend

Wrap any `KernelAbstractions.Backend` (e.g. `Metal.MetalBackend()`,
`CUDA.CUDABackend()`, `AMDGPU.ROCBackend()`, `KernelAbstractions.CPU()`) as a
`TransitionMatrices` compute backend.

When `precision === nothing`, automatically selects `Float64` if the device
supports 64-bit floating-point arithmetic (`KernelAbstractions.supports_float64`),
and `Float32` otherwise (for example, Apple Silicon `MetalBackend()`). Only
`Float32` and `Float64` are supported. When `gmres_tol = nothing` (the default),
`Float32` backends automatically use `1e-5` while `Float64` backends use `1e-8`;
explicitly passing `gmres_tol < 1e-5` on a `Float32` backend throws an
`ArgumentError`.

Requires `using KernelAbstractions` to load `TransitionMatricesKAExt`.
"""
function gpu_backend(ka_backend; precision = nothing)
    error("gpu_backend requires the KernelAbstractions extension: run `using KernelAbstractions` first.")
end

function _ka_build_sie_action(backend::KABackend, cpu_op)
    error("KABackend requires the KernelAbstractions extension: run `using KernelAbstractions` first.")
end

function _ka_build_sie_two_interface_action(backend::KABackend, out_op, in_op,
        out_cross, in_cross, k, m_shell, m_core, d0)
    error("KABackend requires the KernelAbstractions extension: run `using KernelAbstractions` first.")
end

function _ka_build_mlfma_action end

function _ka_iitm_prepare_state(backend::KABackend, T0, P_tab, T_tab, D_tab,
        degs, ords, sym, nₘₐₓ)
    error("KABackend requires the KernelAbstractions extension: run `using KernelAbstractions` first.")
end

function _ka_iitm_assemble_U! end
function _ka_iitm_set_U! end
function _ka_iitm_riccati_step! end
function _ka_iitm_download_T end

function _ka_mobius_prepare_state end
function _ka_mobius_step! end
function _ka_mobius_download_T end

function _ka_build_cluster_direct_action(backend::KABackend, cpu_act)
    error("KABackend requires the KernelAbstractions extension: run `using KernelAbstractions` first.")
end

function _ka_build_cluster_smuthi_action(backend::KABackend, ops, ranges, positions, k::Float64)
    error("KABackend requires the KernelAbstractions extension: run `using KernelAbstractions` first.")
end

function _ka_build_cluster_fmm_action(backend::KABackend, cpu_fmm)
    error("KABackend requires the KernelAbstractions extension: run `using KernelAbstractions` first.")
end
