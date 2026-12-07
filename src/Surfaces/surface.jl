abstract type SurfaceValues end
abstract type SurfaceFluxValues end

Base.@kwdef struct DefaultSurface <: SurfaceValues end

function (::DefaultSurface)(Phys,Param,uPos,vPos,wPos)
  @inline function SurfaceValues(SD,xS,U,p)
    SD[TSurfPos] = Param.TSurf
    SD[RhoVSurfPos] = Param.RhoVSurf
  end  
  return SurfaceValues
end  

Base.@kwdef struct HeldSuarezMoistSurface <: SurfaceValues end

function (::HeldSuarezMoistSurface)(Phys,Param,uPos,vPos,wPos)
  @inline function SurfaceValues(SD,xS,U,p)
    FT = eltype(xS)
    Lon = xS[1]
    Lat = xS[2]
    TSurf = Param.DeltaTS * exp(-FT(0.5) * Lat^2 / Param.DeltaLat^2) + Param.TSMin
    p_vs = Thermodynamics.fpws(TSurf,Phys)
    SD[RhoVSurfPos] = p_vs / (Phys.Rv * TSurf)
    SD[TSurfPos] = TSurf
  end  
  return SurfaceValues
end  
# sea surface of TJ16 in the doubly periodic box, xS = (x, y), latitude phi(y) (Examples.LatitudeBox)
Base.@kwdef struct HeldSuarezMoistCartSurface <: SurfaceValues end

function (::HeldSuarezMoistCartSurface)(Phys,Param,uPos,vPos,wPos)
  @inline function SurfaceValues(SD,xS,U,p)
    FT = eltype(SD)
    Lat = FT(0.5 * pi) - abs(FT(pi) * xS[2] / Param.Ly - FT(0.5 * pi))
    TSurf = Param.DeltaTS * exp(-FT(0.5) * Lat^2 / Param.DeltaLat^2) + Param.TSMin
    p_vs = Thermodynamics.fpws(TSurf,Phys)
    SD[RhoVSurfPos] = p_vs / (Phys.Rv * TSurf)
    SD[TSurfPos] = TSurf
  end
  return SurfaceValues
end
Base.@kwdef struct HeldSuarezMoistSurfaceFlux <: SurfaceFluxValues end

function (::HeldSuarezMoistSurfaceFlux)(Phys,Param,uPos,vPos,wPos)
  @inline function SurfaceFluxValues(SD,z,U,p,nS,z0M,z0H,LandClass)
    FT = eltype(U)
    SD[UaPos] = UzCoefficientGPU(U[uPos],U[vPos],U[wPos],nS)
    SD[uStarPos] = sqrt(FT(Param.CM)) * SD[UaPos]
    SD[CMPos] = FT(Param.CM)
    SD[CTPos] = FT(Param.CE)
    SD[CHPos] = FT(Param.CH)
  end
  return SurfaceFluxValues
end  

# bulk coefficients of Reed and Jablonowski (2012): C_d = 7e-4 + 6.5e-5 |v| (2e-3 above 20 m/s),
# C_E = C_H = 1.1e-3; the moist Held-Suarez aquaplanet of Thatcher and Jablonowski (2016) uses
# C_E = C_H = 4.4e-3 (CE)
Base.@kwdef struct BulkSurfaceFlux <: SurfaceFluxValues end

function (::BulkSurfaceFlux)(uPos,vPos,wPos;CE=1.1e-3)
  @inline function SurfaceFluxValues(SD,z,U,p,nSS,LandClass)
    FT = eltype(U)
    Ua = UzCoefficientGPU(U[uPos],U[vPos],U[wPos],nSS)
    CM = Ua < FT(20) ? FT(7.0e-4) + FT(6.5e-5) * Ua : FT(2.0e-3)
    SD[UaPos] = Ua
    SD[uStarPos] = sqrt(CM) * Ua
    SD[CMPos] = CM
    SD[CTPos] = FT(CE)
    SD[CHPos] = FT(CE)
  end
  return SurfaceFluxValues
end

Base.@kwdef struct HeldSuarezDrySurface <: SurfaceValues end

function (::HeldSuarezDrySurface)(Phys,Param,uPos,vPos,wPos)
  @inline function SurfaceValues(x,U,p)
    FT = eltype(x)
    (Lon,Lat,R)= Grids.cart2sphere(x[1],x[2],x[3])
    TSurf = Param.DeltaTS * exp(-FT(0.5) * Lat^2 / Param.DeltaLat^2) + Param.TSMin
    return TSurf, FT(0)
  end
end

Base.@kwdef struct HeldSuarezDrySurfaceFlux <: SurfaceFluxValues end

function (::HeldSuarezDrySurfaceFlux)(Phys,Param,uPos,vPos,wPos)
  @inline function SurfaceFluxValues(z,U,p,nS,TS,z0M,z0H,LandClass)
    FT = eltype(U)
    uStar = UzCoefficientGPU(U[uPos],U[vPos],U[wPos],nS)
    CM = FT(Param.CM)
    CT = FT(Param.CE)
    CH = FT(0)
    RiBSurf = FT(0)
    return uStar, CM, CT, CH
  end
  return SurfaceFluxValues
end

Base.@kwdef struct FriersonSurface <: SurfaceValues end

function (::FriersonSurface)(Phys,Param,RhoPos,uPos,vPos,wPos,ThPos)
  @inline function SurfaceValues!(SD,xS,U,p)
    FT = eltype(SD)
    Lat = xS[2] 
    SD[TSurfPos] = Param.DeltaTS * exp(-FT(0.5) * Lat^2 / Param.DeltaLat^2) + Param.TSMin
    SD[RhoVSurfPos] = FT(0)
  end
end

Base.@kwdef struct FriersonSurfaceFlux <: SurfaceFluxValues end

function (::FriersonSurfaceFlux)(Phys,Param,RhoPos,uPos,vPos,wPos,ThPos)
  @inline function SurfaceFluxValues!(SD,z,U,p,nS,z0M,z0H,LandClass)
    FT = eltype(U)
    norm_uh = U[uPos]^2 + U[vPos]^2
    Th = U[ThPos] / U[RhoPos]
    SD[RiBSurfPos] = Phys.Grav * z * (Th - SD[TS]) / SD[TS] / norm_uh
    SD[uStarPos] = UzCoefficientGPU(U[uPos],U[vPos],U[wPos],nS)
    if RiBSurf < FT(0)
      SD[CMPos] = Phys.Karman^2 / log(z / Param.z_0)^2  
    elseif RiBSurf < Param.Ri_C
      SD[CMPos] = Phys.Karman^2 / log(z / Param.z_0)^2 * (FT(1) - SD[RiBSurf] / Param.Ri_C)
    else
      SD[CMPos] = FT(0)
    end  
    SD[CTPos] = SD[CMPos]
    SD[CHPos] = SD[CMPos]
  end
  return SurfaceFluxValues!
end


@inline function UzCoefficientGPU(v1,v2,w,nS)
# Computation norm_v_a
# |v_a| = |v - n(n*v)| = sqrt(v*v -(n*v)^2)
  FT = eltype(v1)
  wS = -(nS[1]* v1 + nS[2] * v2) / nS[3]
  wC = FT(0.5) * (wS + w)
  nU = nS[1] * v1 + nS[2] * v2 + nS[3] * wC
  uT = sqrt((v1 - nS[1] * nU) * (v1 - nS[1] * nU) +
    (v2 - nS[2] * nU) * (v2 - nS[2] * nU) +
    (wC - nS[3] * nU) * (wC - nS[3] * nU))
  uT = max(uT, FT(0.1))
  return uT
end

Base.@kwdef struct MOSurfaceFlux <: SurfaceFluxValues end

function (::MOSurfaceFlux)(uf,Phys,RhoPos,uPos,vPos,wPos,ThPos,z0MData,z0HData;Gustiness=0)
  @inline function SurfaceFluxValues(SD,z,U,p,nSS,LandClass)
    FT = eltype(U)
    # wind speed with a gustiness velocity (Beljaars 1995), used for all fluxes
    Uz = sqrt(UzCoefficientGPU(U[uPos],U[vPos],U[wPos],nSS)^2 + FT(Gustiness)^2)
    theta = U[ThPos] / U[RhoPos]
    # potential temperature of the surface, surface pressure hydrostatic from the first level
    pS = p + U[RhoPos] * Phys.Grav * z
    TS = SD[TSurfPos] * (Phys.p0 / pS)^(Phys.Rd / Phys.Cpd)
    z0M = z0MData[LandClass]
    z0H = z0HData[LandClass]
    zeta = SD[zetaPos]
    if LandClass == SeaClass
      uStar = SD[uStarPos]
      CM, CT, uStar, zeta = MOSTSeaIteration(uf,z0M,z0H,z,Uz,theta,TS,zeta,uStar,Phys)
    else    
      CM, CT, uStar, zeta = MOSTIteration(uf,z0M,z0H,z,Uz,theta,TS,zeta,Phys)
    end  
    SD[uStarPos] = uStar
    SD[UaPos] = Uz
    SD[CMPos] = CM
    SD[CTPos] = CT
    SD[CHPos] = CT
    SD[zetaPos] = zeta
#   @show "MOST",LandClass,SeaClass
#   @show "MOST",uStar,CM,CT,zeta
  end  
  return SurfaceFluxValues
end  

@kernel inbounds = true function SurfaceFluxDataKernel!(SurfaceFluxValues!,SurfaceData,@Const(U),@Const(p),@Const(dz),
  @Const(nSS),@Const(LandClass))

  IC, = @index(Global, NTuple)

  NumG = @uniform @ndrange()[1]

  if IC <= NumG
    SurfaceFluxValues!(view(SurfaceData,:,IC),eltype(dz)(0.5)*dz[1,IC],
      view(U,1,1,IC,:),p[1,1,IC], view(nSS,:,IC),
      LandClass[IC])
  end
end

function SurfaceFluxData!(U,p,T,PotT,dz,nSS,SurfaceData,LandUseData,Model,NumberThreadGPU)
  z0M = LandUseData.z0M
  z0H = LandUseData.z0H
  LandClass = LandUseData.LandClass
  backend = get_backend(U)
  NumG = size(U,3)
  groupS = (max(div(NumG,NumberThreadGPU),1))
  ndrangeS = (NumG)
  KSurfaceFluxDataKernel! = SurfaceFluxDataKernel!(backend,groupS)
  KSurfaceFluxDataKernel!(Model.SurfaceFluxValues,SurfaceData,U,p,dz,nSS,
    LandClass,ndrange=ndrangeS)
  KernelAbstractions.synchronize(backend)
end

@kernel inbounds = true function SurfaceDataKernel!(SurfaceValues!,SurfaceData,@Const(U),@Const(p),@Const(xS),@Const(Glob))

  IC, = @index(Global, NTuple)

  NumG = @uniform @ndrange()[1]

  if IC <= NumG
    SurfaceValues!(view(SurfaceData,:,IC),view(xS,:,IC),view(U,1,1,IC,:),p[1,1,IC])
  end
end

function SurfaceData!(U,p,xS,Glob,SurfaceData,Model,NumberThreadGPU)
  backend = get_backend(U)
  NumG = size(U,3)
  groupS = (max(div(NumG,NumberThreadGPU),1))
  ndrangeS = (NumG)
  KSurfaceDataKernel! = SurfaceDataKernel!(backend,groupS)
  KSurfaceDataKernel!(Model.SurfaceValues,SurfaceData,U,p,xS,Glob,ndrange=ndrangeS)
  KernelAbstractions.synchronize(backend)
end

function SurfaceFlux(Phys,Param,ThPos,RhoPos,RhoVPos)
  @inline function SurfaceFlux!(FU,U,p,dz,SD)
    FT = eltype(U)
    Rho = U[RhoPos]
    RhoTh = U[ThPos]
    RhoV = U[RhoVPos]
    RhoD = Rho - RhoV
    Rm = Phys.Rd * RhoD + Phys.Rv * RhoV
    Cpml = Phys.Cpd * RhoD + Phys.Cpv * RhoV
    T = p / Rm
    # T_skin - T with the state of the surface node (cell), no reduction to another height
    TS = SD[TSurfPos]
    LatFlux = -SD[CHPos] * SD[UaPos] * (RhoV - SD[RhoVSurfPos])
    SensFlux = -SD[CTPos] * SD[UaPos] * (T - TS)
    FRho = LatFlux
    FRhoV = LatFlux
    PrePi=(p / Phys.p0)^(Rm / Cpml)
    # the vapour enters with its enthalpy h_v(T), Cvml dT = Rv T dm; until 2026-11-29 a term
    # -rho theta / rho per evaporated mass took 12 % of L*E out of the lowest layer
    FRhoTh = RhoTh * (SensFlux / T + ((Phys.Rv / Rm) -
      log(PrePi)*(Phys.Rv / Rm - Phys.Cpv / Cpml)) *  LatFlux)
    FU[RhoPos] += FRho / dz
    FU[ThPos] += FRhoTh  / dz
    FU[RhoVPos] += FRhoV  / dz
  end  
  return SurfaceFlux!
end     
function SurfaceFlux(Phys,Param,ThPos,RhoPos)
  @inline function SurfaceFlux!(FU,U,p,dz,SD)
    FT = eltype(U)
    Rho = U[RhoPos]
    RhoTh = U[ThPos]
    RhoD = Rho
    Rm = Phys.Rd * RhoD 
    Cpml = Phys.Cpd * RhoD 
    T = p / Rm
    # T_skin - T with the state of the surface node (cell), no reduction to another height
    TS = SD[TSurfPos]
    SensFlux = -SD[CTPos] * SD[UaPos] * (T - TS)
    FRhoTh = RhoTh * SensFlux / T
    FU[ThPos] += FRhoTh  / dz
  end
  return SurfaceFlux!
end
# dry sensible heat flux and a passive tracer rho q at TrPos with the flux of the latent heat
# formula, -C_H |v_a| (rho q - rho_vS), without the mass and theta sources of the vapour (test of
# the surface flux and the vertical diffusion without feedback)
# only the flux -C_H |v_a| (rho q - rho_vS) of a passive tracer rho q at TrPos (--TracerOnly)
function SurfaceFluxTracer(TrPos)
  @inline function SurfaceFlux!(FU,U,p,dz,SD)
    FU[TrPos] += -SD[CHPos] * SD[UaPos] * (U[TrPos] - SD[RhoVSurfPos]) / dz
  end
  return SurfaceFlux!
end
function SurfaceFluxPassive(Phys,Param,ThPos,RhoPos,TrPos)
  SensFlux! = SurfaceFlux(Phys,Param,ThPos,RhoPos)
  @inline function SurfaceFlux!(FU,U,p,dz,SD)
    SensFlux!(FU,U,p,dz,SD)
    FU[TrPos] += -SD[CHPos] * SD[UaPos] * (U[TrPos] - SD[RhoVSurfPos]) / dz
  end
  return SurfaceFlux!
end
