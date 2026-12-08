module TransitionMatricesMPIExt

using MPI
using TransitionMatrices
using TransitionMatrices: MPIDistribution

TransitionMatrices.mpi_distribution(comm::MPI.Comm) = MPIDistribution{typeof(comm)}(comm)

TransitionMatrices.dist_rank(d::MPIDistribution{<:MPI.Comm}) = MPI.Comm_rank(d.comm)
TransitionMatrices.dist_size(d::MPIDistribution{<:MPI.Comm}) = MPI.Comm_size(d.comm)

function TransitionMatrices.dist_allreduce!(buf::AbstractArray, op,
        d::MPIDistribution{<:MPI.Comm})
    MPI.Comm_size(d.comm) == 1 && return buf
    MPI.Allreduce!(buf, op, d.comm)
    return buf
end

function TransitionMatrices.dist_allgather_cols!(dst::Matrix{T}, src::Matrix{T},
        col_counts::Vector{Int}, d::MPIDistribution{<:MPI.Comm}) where {T}
    if MPI.Comm_size(d.comm) == 1
        copyto!(dst, src)
        return dst
    end
    nrows = size(dst, 1)
    size(src, 1) == nrows ||
        throw(DimensionMismatch("Row count mismatch between dst ($nrows) and src ($(size(src, 1)))"))
    elem_counts = Cint[nrows * c for c in col_counts]
    MPI.Allgatherv!(vec(src), MPI.VBuffer(vec(dst), elem_counts), d.comm)
    return dst
end

end # module TransitionMatricesMPIExt
