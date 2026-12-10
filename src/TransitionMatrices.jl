module TransitionMatrices

using Arblib
using Arblib: ArbLike, AcbLike, ArbVectorLike, AcbVectorLike, ArbMatrixLike, AcbMatrixLike
using FastGaussQuadrature: FastGaussQuadrature
import FFTW
using ForwardDiff: ForwardDiff
using GenericLinearAlgebra: Diagonal, GenericLinearAlgebra, cond, inv
using LinearAlgebra: I, LU, dot, lu, lu!, mul!, norm, qr
using OffsetArrays: OffsetArray
using Rotations: Angle2d, Rotation, RotMatrix2, RotZYZ
using StableTasks: StableTasks
using StaticArrays: SVector, SMatrix, SArray, @SVector, @SMatrix, @SArray
using TestItems: @testitem
using Wigxjpf: wig3jj, wig3jj_all_j3!, wig_table_init, wig_table_free, wig_temp_init,
               wig_thread_temp_init, wig_temp_free

const 𝐈 = GenericLinearAlgebra.I

include("compat/index.jl")
include("backend.jl")
include("parallel.jl")
include("special_functions/index.jl")
include("common/index.jl")
include("shapes/index.jl")
include("linearization.jl")

include("Mie/index.jl")
include("EBCM/index.jl")
include("IITM/index.jl")
include("SIE/index.jl")
include("solvers.jl")
include("PMM/index.jl")
include("STMM/index.jl")
include("recommend.jl")
include("io.jl")

# Various types of transition matrices
export AbstractTransitionMatrix, TransitionMatrix, RandomOrientationTransitionMatrix,
       AxisymmetricTransitionMatrix, MieTransitionMatrix

# Linearization framework
export AbstractLinearizationBackend, MieLinearization, EBCMLinearization, IITMLinearization,
       SIELinearization,
       LinearizationProblem, LinearizationResult, LinearizationSupport,
       UnsupportedLinearization, variables, rebuild, derivative, supports_linearization,
       linearize_transition_matrix, linearize_observable

# Near-field reconstruction
export vswf, vswf_cartesian, scattering_coefficients, incident_field, scattered_field,
       total_field, internal_coefficients, internal_field

# Utility functions
export OrderDegreeIterator, rotate, amplitude_matrix, phase_matrix, scattering_matrix,
       expansion_coefficients,
       orientation_average, scattering_cross_section, extinction_cross_section,
       absorption_cross_section,
       albedo, asymmetry_parameter,
       transition_matrix, transition_matrix_m, transition_matrix_m₀,
       transition_matrix_iitm, prepare_sh, transition_matrix_spectrum,
       ShPreparation, prepare_sie, SIEPreparation,
       AbstractComputeBackend, CPUBackend, KABackend, gpu_backend,
       AbstractDistribution, SerialDistribution, MPIDistribution, mpi_distribution,
       AbstractSolver, AbstractFixedSolver, EBCM, IITM, ConformalIITM, ShMatrix,
       SurfaceIntegral, AdaptiveSurfaceIntegral, ClusterTMatrix,
       SVM, PMM, PMMGuidedIITM,
       BoundarySystemM, ResidualDiagnostics, PmmApplicability,
       CorrectionResult, SelectionResult,
       boundary_system_m, svm_tmatrix, pmm_tmatrix, solve_svm_block, solve_pmm_block,
       boundary_residual, projected_boundary_residual, residual_diagnostics,
       diagnose_pmm_applicability, residual_corrected_iitm,
       pmm_residual_corrected_tmatrix, pmm_guided_iitm, auto_tmatrix,
       trust_blend_tmatrix, truncate_tmatrix,
       relative_tmatrix_error, mueller_relative_error, cross_section_relative_errors,
       cluster_transition_matrix, cluster_scattering_properties, vswf_translation_matrix,
       recommend_solver,
       Iterative, ConvergencePolicy,
       export_tmatrix, load_tmatrix

# Utility functions (short names)
const calc_T = transition_matrix
const calc_T_iitm = transition_matrix_iitm
const calc_S = amplitude_matrix
const calc_Z = phase_matrix
const calc_F = scattering_matrix
const calc_g = asymmetry_parameter
const calc_ω = albedo
const calc_Cext = extinction_cross_section
const calc_Csca = scattering_cross_section
const calc_Cabs = absorption_cross_section

export calc_T, calc_T_iitm, calc_S, calc_Z, calc_F, calc_g, calc_ω,
       calc_Csca, calc_Cext, calc_Cabs

# Shape related exports
export AbstractShape, AbstractAxisymmetricShape, AbstractNFoldShape, volume,
       volume_equivalent_radius, has_symmetric_plane, refractive_index,
       rmin, rmax, Spheroid, Cylinder, Chebyshev, Prism, Bullet,
       SuperSpheroid, SuperEllipsoid, SuperSpheroidRevolved,
       GaussianRandomSphere, CoreShellShape, ClusterShape,
       radial_value, radial_value_and_gradient

# Re-exports. Double64 / Float128 / ComplexF128 are NOT re-exported — DoubleFloats and
# Quadmath are weak dependencies; `using DoubleFloats` / `using Quadmath` to access them.
export RotZYZ, Arb, Acb

end
