abstract type EquationType end
    
struct ShallowWater  <: EquationType end
struct Advection  <: EquationType end
struct CompressibleShallow  <: EquationType end
struct CompressibleDeep  <: EquationType  end

# Frame of the CGSEM velocity: components (u,v,w) in the local spherical frame,
# or the tangential velocity in Cartesian components (ux,uy,uz) at uzPos together
# with the radial velocity w (no rotation matrix, the frame is the normal X/|X|)
abstract type VelocityFrame end
struct SphericalFrame <: VelocityFrame end
struct CartesianFrame <: VelocityFrame
  uzPos::Int
end

abstract type State end
struct ShallowWaterState  <: State  end
struct ShallowWaterStateDG  <: State  end
struct Dry  <: State  end
struct DryDG  <: State  end
struct DryTotalEnergy  <: State  end
struct DryInternalEnergy  <: State  end
struct Moist  <: State end
struct MoistInternalEnergy  <: State  end
struct MoistTotalEnergy  <: State  end
struct IceInternalEnergy  <: State  end


function (::ShallowWaterStateDG)(Phys)
  @inline function Pressure(RhoTh)
    FT = eltype(RhoTh)
    p = FT(0.5) * Phys.Grav * RhoTh^2
  end
  return Pressure
end
  
function (::ShallowWaterState)(Phys)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    p = FT(0.5) * Phys.Grav * U[5]^2
    T = FT(0.0)
    PotT = U[5] / U[1]
    Thermo[1] = p
    Thermo[2] = T
    Thermo[3] = PotT
  end
  return Pressure
end 

function (::DryDG)(Phys)
  @inline function Pressure(RhoTh)
    FT = eltype(RhoTh)
    p = Phys.p0 * fast_powGPU(Phys.Rd * RhoTh / Phys.p0, FT(1) / (FT(1) - Phys.kappa))
    return p
  end
  @inline function dPresdRhoTh(RhoTh)
    FT = eltype(RhoTh)
    dpdRhoTh = FT(1) / (FT(1) - Phys.kappa) * Phys.Rd * (Phys.Rd * RhoTh / Phys.p0)^(Phys.kappa / (FT(1) - Phys.kappa))
    return dpdRhoTh
  end
  @inline function dPresdRho()
    dpdRho = eltype(Phys.Rd)(0)
    return dpdRho
  end
  @inline function ExnerPressure(RhoTh)
    FT = eltype(RhoTh)
    p = Phys.p0 * fast_powGPU(Phys.Rd * RhoTh / Phys.p0, Phys.Rd / Phys.Cvd)
    return p
  end
  return Pressure,dPresdRhoTh,dPresdRho,ExnerPressure
end

# Dry internal energy for DG: rho e = rho cv T without offset (the entropy conservative
# fluxes take log means of T), p = Rd / Cvd rho e, dp / drho = 0
struct DryInternalEnergyDG  <: State end

function (::DryInternalEnergyDG)(Phys)
  @inline function Pressure(RhoE)
    return Phys.Rd / Phys.Cvd * RhoE
  end
  @inline function dPresdRhoE(RhoE)
    return Phys.Rd / Phys.Cvd
  end
  @inline function dPresdRho()
    return eltype(Phys.Rd)(0)
  end
  return Pressure,dPresdRhoE,dPresdRho
end

# Moist pressure law of Moist (CGSEM) for DG: pressure and temperature from rho, rho theta,
# rho q_v and rho q_c; dPresdRhoTh with the dry kappa as in Moist
struct MoistDG  <: State end

function (::MoistDG)(Phys)
  @inline function Pressure(Rho,RhoTh,RhoV,RhoC)
    FT = eltype(RhoTh)
    RhoD = Rho - RhoV - RhoC
    Cpml = Phys.Cpd * RhoD + Phys.Cpv * RhoV + Phys.Cpl * RhoC
    Rm  = Phys.Rd * RhoD + Phys.Rv * RhoV
    kappaM = Rm / Cpml
    p = fast_powGPU(Phys.Rd * RhoTh / fast_powGPU(Phys.p0, kappaM), FT(1) / (FT(1) - kappaM))
    return p, p / Rm
  end
  @inline function dPresdRhoTh(RhoTh)
    FT = eltype(RhoTh)
    dpdRhoTh = FT(1) / (FT(1) - Phys.kappa) * Phys.Rd * (Phys.Rd * RhoTh / Phys.p0)^(Phys.kappa / (FT(1) - Phys.kappa))
    return dpdRhoTh
  end
  @inline function dPresdRho()
    dpdRho = eltype(Phys.Rd)(0)
    return dpdRho
  end
  return Pressure,dPresdRhoTh,dPresdRho
end

function (::Dry)(Phys)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    p = Phys.p0 * fast_powGPU(Phys.Rd * U[5] / Phys.p0, FT(1) / (FT(1) - Phys.kappa))
    TLoc = p / (Phys.Rd * U[1])
    PotT = (Phys.p0/p)^(Phys.Rd/Phys.Cpd)*TLoc
    Thermo[1] = p
    Thermo[2] = TLoc
    Thermo[3] = PotT
  end
  @inline function dPresdRhoTh(RhoTh)
    FT = eltype(RhoTh)
    dpdRhoTh = FT(1) / (FT(1) - Phys.kappa) * Phys.Rd * (Phys.Rd * RhoTh / Phys.p0)^(Phys.kappa / (FT(1) - Phys.kappa))
    return dpdRhoTh
  end  
  @inline function dPresdRho()
    dpdRho = eltype(Phys.Rd)(0)
    return dpdRho
  end
  return Pressure,dPresdRhoTh,dPresdRho
end 

function (::DryTotalEnergy)(Phys)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    KE = FT(0.5) * (U[2]^2 + U[3]^2 + FT(0.5) * (wL^2 + wR^2))
    IE = U[5] - U[1] * (KE + Phys.Grav * z)
    TLoc = Thermodynamics.fTempIE(U[1],IE,Phys)
    p = Phys.Rd * U[1] * TLoc
    PotT = (Phys.p0 / p)^(Phys.Rd / Phys.Cpd) * TLoc
    Thermo[1] = p
    Thermo[2] = TLoc
    Thermo[3] = PotT
  end
  @inline function dPresdRhoE(RhoE)
    dpdRhoE = Phys.Rd / Phys.Cvd
    return dpdRhoE
  end  
  @inline function dPresdRho()
    dpdRho = Phys.Rd * Phys.Cpd * Phys.T0 / Phys.Cvd
    return dpdRho
  end
  return Pressure,dPresdRhoE,dPresdRho
end 

function (::DryInternalEnergy)(Phys)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    TLoc = Thermodynamics.fTempIE(U[1],U[5],Phys)
    p = Phys.Rd * U[1] * TLoc
    PotT = (Phys.p0 / p)^(Phys.Rd / Phys.Cpd) * TLoc
    Thermo[1] = p
    Thermo[2] = TLoc
    Thermo[3] = PotT
  end
  @inline function dPresdRhoIE(RhoE)
    dpdRhoE = Phys.Rd / Phys.Cvd
    return dpdRhoE
  end
  @inline function dPresdRho()
    dpdRho = Phys.Rd * Phys.Cpd * Phys.T0 / Phys.Cvd 
    return dpdRho
  end
  return Pressure,dPresdRhoIE,dPresdRho
end

function (::Moist)(Phys,RhoPos,ThPos,RhoVPos,RhoCPos)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    RhoV = U[RhoVPos]
    RhoC = U[RhoCPos]
    RhoD = U[RhoPos] - RhoV - RhoC
    Cpml = Phys.Cpd * RhoD + Phys.Cpv * RhoV + Phys.Cpl * RhoC
    Rm  = Phys.Rd * RhoD + Phys.Rv * RhoV
    kappaM = Rm / Cpml
    p = (Phys.Rd * U[ThPos] / Phys.p0^kappaM)^(FT(1) / (FT(1) - kappaM))
    TLoc = p / Rm
    PotT = (Phys.p0/p)^kappaM * TLoc
    Thermo[1] = p
    Thermo[2] = TLoc
    Thermo[3] = PotT
  end
  # dry kappa for the Jacobian, kappaM of the moist pressure differs by about one percent
  @inline function dPresdRhoTh(RhoTh)
    FT = eltype(RhoTh)
    dpdRhoTh = FT(1) / (FT(1) - Phys.kappa) * Phys.Rd * (Phys.Rd * RhoTh / Phys.p0)^(Phys.kappa / (FT(1) - Phys.kappa))
    return dpdRhoTh
  end  
  @inline function dPresdRho()
    dpdRho = eltype(Phys.Rd)(0)
    return dpdRho
  end
  return Pressure,dPresdRhoTh,dPresdRho
end

function (::MoistInternalEnergy)(Phys,RhoPos,RhoIEPos,RhoTPos)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    TLoc = T
    RhoV, RhoC, TLoc = SaturationAdjustmentIEW(U[RhoPos],U[RhoIEPos],U[RhoTPos],TLoc,Phys)
    p = ((U[RhoPos] - RhoV - RhoC) * Phys.Rd + RhoV * Phys.Rv) * TLoc
    PotT = (Phys.p0 / p)^(Phys.Rd / Phys.Cpd) * TLoc
    Thermo[1] = p
    Thermo[2] = TLoc
    Thermo[3] = PotT
    Thermo[5] = RhoV
    Thermo[6] = RhoC
  end
  @inline function dPresdRhoIE(RhoE)
    dpdRhoE = Phys.Rd / Phys.Cvd
    return dpdRhoE
  end
  @inline function dPresdRho()
    dpdRho = Phys.Rd * Phys.Cpd * Phys.T0 / Phys.Cvd 
    return dpdRho
  end
  return Pressure,dPresdRhoIE,dPresdRho
end

function (::MoistInternalEnergy)(Phys,RhoPos,RhoIEPos,RhoVPos,RhoCPos)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    Rho = U[RhoPos]
    RhoV = U[RhoVPos]
    RhoC = U[RhoCPos]
    RhoIE = U[RhoIEPos]
    TLoc = Thermodynamics.fTempIE(Rho,RhoIE,RhoV,RhoC,Phys)
    p = ((U[RhoPos] - RhoV - RhoC) * Phys.Rd + RhoV * Phys.Rv) * TLoc
    PotT = (Phys.p0 / p)^(Phys.Rd / Phys.Cpd) * TLoc
    Thermo[1] = p
    Thermo[2] = TLoc
    Thermo[3] = PotT
  end
  @inline function dPresdRhoIE(RhoE)
    dpdRhoE = Phys.Rd / Phys.Cvd
    return dpdRhoE
  end
  @inline function dPresdRho()
    dpdRho = Phys.Rd * Phys.Cpd * Phys.T0 / Phys.Cvd
    return dpdRho
  end
  return Pressure,dPresdRhoIE,dPresdRho
end


function (::MoistTotalEnergy)(Phys,RhoPos,RhoEPos,RhoTPos)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    TLoc = T
    KE = FT(0.5) * (U[2]^2 + U[3]^2 + FT(0.5) * (wL^2 + wR^2))
    IE = U[5] - U[1] * (KE + Phys.Grav * z)
    RhoV, RhoC, TLoc = SaturationAdjustmentIEW(U[RhoPos],IE,U[RhoTPos],TLoc,Phys)
    p = ((U[RhoPos] - RhoV - RhoC) * Phys.Rd + RhoV * Phys.Rv) * TLoc
    PotT = (Phys.p0 / p)^(Phys.Rd / Phys.Cpd) * TLoc
    Thermo[1] = p
    Thermo[2] = TLoc
    Thermo[3] = PotT
    Thermo[5] = RhoV
    Thermo[6] = RhoC
  end
  @inline function dPresdRhoE(RhoE)
    dpdRhoE = Phys.Rd / Phys.Cvd
    return dpdRhoE
  end
  @inline function dPresdRho()
    dpdRho = Phys.Rd * Phys.Cpd * Phys.T0 / Phys.Cvd
    return dpdRho
  end
  return Pressure,dPresdRhoE,dPresdRho
end


function (::IceInternalEnergy)(Phys,RhoPos,RhoIEPos,RhoTPos)
  @inline function Pressure(Thermo,U,wL,wR,z;T=300.0)
    FT = eltype(U)
    @inbounds RhoV, RhoC, RhoI, T = SaturationAdjustmentIEI(U[RhoPos],U[RhoIEPos],U[RhoTPos],T,Phys)
    p = ((U[RhoPos] - RhoV - RhoC - RhoI) * Phys.Rd + RhoV * Phys.Rv) * T
    PotT = (Phys.p0/p)^(Phys.Rd/Phys.Cpd)*T
    @inbounds Thermo[1] = p
    @inbounds Thermo[2] = T
    @inbounds Thermo[3] = PotT
    @inbounds Thermo[5] = RhoV
    @inbounds Thermo[6] = RhoC
    @inbounds Thermo[7] = RhoI
  end
  @inline function dPresdRhoIE(RhoE)
    dpdRhoE = Phys.Rd / Phys.Cvd
    return dpdRhoE
  end
  return Pressure,dPresdRhoIE
end

# we may be hitting a slow path:
# https://stackoverflow.com/questions/14687665/very-slow-stdpow-for-bases-very-close-to-1
@inline fast_powGPU(x::FT, y::FT) where {FT <: AbstractFloat} = exp(y * log(x))
