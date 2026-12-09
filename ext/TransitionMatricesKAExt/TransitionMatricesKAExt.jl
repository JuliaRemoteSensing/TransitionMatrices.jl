module TransitionMatricesKAExt

using KernelAbstractions
using KernelAbstractions: @kernel, @index, @inbounds, allocate, synchronize
using LinearAlgebra: I, inv, lu!, norm, mul!
using TransitionMatrices
using TransitionMatrices: KABackend, SVector, _SIESingleInterfaceAction, _SIEPublicRule,
                          _SIEMLFMAAction, _ClusterDirectAction, _ClusterFMMAction,
                          _FactoredTranslator, _MonomerOp, _sie_block_gmres,
                          _build_cluster_gaunt_tables, riccatibesselj, riccatibessely,
                          estimate_riccatibesselj_extra_terms

include("common.jl")
include("sie_direct.jl")
include("iitm.jl")
include("sie_mlfma.jl")
include("stmm_factored.jl")
include("stmm_gaunt.jl")

end # module TransitionMatricesKAExt
