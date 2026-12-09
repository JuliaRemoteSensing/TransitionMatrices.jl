module TransitionMatricesKAExt

using KernelAbstractions
using KernelAbstractions: @kernel, @index, @inbounds, allocate, synchronize
using LinearAlgebra: I, inv, lu!, norm, mul!
using TransitionMatrices
using TransitionMatrices: KABackend, _SIESingleInterfaceAction, _SIEPublicRule,
                          _SIEMLFMAAction, _ClusterDirectAction, _ClusterFMMAction,
                          _FactoredTranslator, _MonomerOp, _sie_block_gmres

include("common.jl")
include("sie_direct.jl")
include("iitm.jl")
include("sie_mlfma.jl")
include("cluster.jl")

end # module TransitionMatricesKAExt
