module Examples

import ..Parameters as P
import ..Grids
import ..Thermodynamics
import ..FiniteElements
import ..Models

using NLsolve
using StaticArrays
using KernelAbstractions

abstract type VelocityForm end
struct VelocityC <: VelocityForm end
struct VelocityS <: VelocityForm end

include("parameters.jl")
include("initial.jl")
include("force.jl")
include("topography.jl")
include("InitProfileBryanFritsch.jl")
include("InitialConditions.jl")
include("InitialKernel.jl")

function InitialProfile!(backend,FTB,Model,Problem,Param,Phys,VelForm)
  # Initial values
  if Problem == "GalewskySphere"
    @show "GalewskySphere"  
    Profile = Examples.GalewskyExample()(Param,Phys,VelForm)
    Model.InitialProfile = Profile
  elseif Problem == "HaurwitzSphere"
    Profile = Examples.HaurwitzExample()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "ModonCollision"
    Profile = Examples.ModonCollisionExample()(Param,Phys)
    Model.InitialProfile = Profile  
  elseif Problem == "BickleyJet"
    Profile = Examples.BickleyJetExample()(Param,Phys)
    Model.InitialProfile = Profile  
  elseif Problem == "LinearGravity"
    Profile = Examples.LinearGravityExample()(Param,Phys)
    Model.InitialProfile = Profile  
  elseif Problem == "InertiaGravityShortCart" || Problem == "InertiaGravityLongCart"
    Profile = Examples.InertiaGravityExample()(Param,Phys)
    Model.InitialProfile = Profile  
  elseif Problem == "LinearBlob"
    Profile = Examples.LinearBlob()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "LinearBlobCart"
    Profile = Examples.LinearBlobCart()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "Advection"
    Profile = Examples.Advec()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "AdvectionSphereSpherical"
    Profile = Examples.AdvectionSphereSpherical()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "BaroWaveDryCart" 
    Profile = Examples.BaroWaveDryCart()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "BaroWaveDrySphere" || Problem == "BaroWaveHillDrySphere"
    Profile = Examples.BaroWaveDryExample()(Param,Phys,VelForm)
    Model.InitialProfile = Profile
  elseif Problem == "BaroWaveMoistSphere"
    Profile = Examples.BaroWaveMoistExample()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "SchaerSphericalSphere"
    Profile = Examples.SchaerSphereExample()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "GapSphere"
    Profile = Examples.GapSphereExample()(Param,Phys,VelForm)
    Model.InitialProfile = Profile
  elseif Problem == "VortexSphere"
    Profile = Examples.VortexSphereExample()(Param,Phys,VelForm)
    Model.InitialProfile = Profile
  elseif Problem == "HeldSuarezDrySphere" || Problem == "HeldSuarezDrySphereOro" ||
    Problem == "FriersonSphere"
    Profile, = Examples.HeldSuarezDryExample()(Param,Phys,Model.RhoPos,Model.uPos,Model.vPos,
      Model.wPos,Model.RhoThPos,Model.pAuxPos,VelForm)
    Model.InitialProfile = Profile
  elseif Problem == "HeldSuarezMoistCart"
    Profile, Force = Examples.HeldSuarezMoistCartExample()(Param,Phys;Friction=!Model.SurfaceFluxMom)
    Model.InitialProfile = Profile
    Model.Force = Force
  elseif Problem == "HeldSuarezMoistSphere" || Problem == "HeldSuarezMoistSphereOro"
    # Rayleigh friction of Held-Suarez only without surface drag (Thatcher and Jablonowski 2016)
    # initial state of Thatcher and Jablonowski (2016, Appendix A) without orography
    Profile, Force = Examples.HeldSuarezMoistExample()(Param,Phys;Friction=!Model.SurfaceFluxMom)
    if Problem == "HeldSuarezMoistSphereOro"
      Profile = Examples.StratifiedSphereExample()(Param,Phys)
    end
    Model.InitialProfile = Profile
    Model.Force = Force
  elseif Problem == "Stratified" || Problem == "HillAgnesiXCart" || Problem == "HillSchaerCart" ||
    Problem == "HillAgnesiYCart" || Problem == "HillGaussCart"
    Profile = Examples.StratifiedExample()(Param,Phys)
    Model.InitialProfile = Profile
    @show "Stratified"
  elseif Problem == "ColumnCart" || Problem == "ColumnThetaCart"
    Profile = Examples.ColumnCartExample()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "RotorCart"
    Profile = Examples.RotorCartExample()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "NeutralCart"
    Profile = Examples.NeutralCartExample()(Param,Phys)
    Model.InitialProfile = Profile
    @show "NeutralCartExample"
  elseif Problem == "WarmBubble2DXCart"
    Profile = Examples.WarmBubbleCartExample()(Param,Phys)
    Model.InitialProfile = Profile
  elseif Problem == "BryanFritschCart"
    ProfileBFCPU = TestRes(Phys)
    ProfileBF = KernelAbstractions.zeros(backend,FTB,size(ProfileBFCPU))
    copyto!(ProfileBF,ProfileBFCPU)
    Profile = Examples.BryanFritsch()(Param,Phys,ProfileBF)
    Model.InitialProfile = Profile
  end
end


end
