module DGSEM

import ..Parameters as P
import ..Parameters as P
import ..DG
import ..Parallels
import ..Examples
import ..Models
import ..Surfaces
import ..Grids
import ..Sources
import ..FiniteElements
import ..CGSEM

using StaticArrays
using SparseArrays
using LinearAlgebra
using SparseArrays
using BandedMatrices
using FillArrays
using GPUArrays
using KernelAbstractions
using KernelAbstractions: @atomic, @atomicswap, @atomicreplace
using KernelAbstractions.Extras: @unroll
using MPI



include("LinAlg.jl")
include("Means.jl")
include("VolumeFlux.jl")
include("VectorInvariantFlux.jl")
include("LocalFlux.jl")
include("FluxSelect.jl")
include("Rotation.jl")
include("RiemannNonLin.jl")
include("FluxVolumeNonLin.jl")
include("Fcn.jl")
include("JacCommon.jl")
include("JacHDG.jl")
include("JacTwoSidedSplit.jl")
include("JacOneSided.jl")
include("FcnLin.jl")
include("Orography.jl")
include("GeoPot.jl")
include("Cache.jl")
include("Condensation.jl")
include("BoundaryLayer.jl")
include("Diffusion3D.jl")
include("HyperViscosity.jl")
include("Radiation.jl")

end
