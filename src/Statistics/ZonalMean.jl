# Zonal and time means on latitude bands (--ZonalMeanHours), sampled on the host from
# StartAverageDays on. Level fields are volume weighted with the assembled nodal mass including
# the quadrature weights (Metric.MMass, without them grid-scale noise biases precipitation), surface
# fields area weighted with the mass of the lowest layer divided by its thickness.
# Precipitation is the condensation rate of the large-scale condensation with immediate
# fall-out (Rain = 1): RelCloud * max(rho_v - rho_vs(T), 0), summed over the column, or with
# --TypeMicrophysics="Adjustment" the condensed mass of the last step (CGSEM.Condensation).
# DGSEM (ZonalMeanStructDG): the levels are the M nodes of each of the nz elements, weights
# J wZ wH, the Cartesian momentum is turned into (east, north, up) components, the surface
# fluxes are taken at the surface node (--SurfaceRobin, T_S without pressure reduction).
# Clock is the model time since the start; it goes on when the time stepper is called again
# with the time starting from zero (bench runs in chunks).
const ZonalLevelNames = ["u","v","w","T","theta","qv","p","uu","vv","uv","vT","rh","qc"]
const ZonalSurfNames = ["precip","evap","shf","ustar","TS","cwv"]

mutable struct ZonalMeanStruct
  nLat::Int
  Interval::Float64
  StartTime::Float64
  NextTime::Float64
  Clock::Float64
  LastTime::Float64
  M::Int
  Cart::Bool
  Bin::Vector{Int}
  Lon::Vector{Float64}
  Lat::Vector{Float64}
  W::Matrix{Float64}
  WZ::Matrix{Float64}
  WS::Vector{Float64}
  Sum::Array{Float64,3}
  SumW::Matrix{Float64}
  SumS::Matrix{Float64}
  SumWS::Vector{Float64}
  nSample::Int
  FileName::String
end

# Mask: 1 for the columns this rank owns, 0 for copies of a neighbour's columns (CG.MasterSlave),
# so that columns on rank boundaries are counted once
function ZonalMeanStruct(Metric,nz,Hours,StartDays,FileName;nLat=90,Mask=nothing)
  xS = Array(Metric.xS)
  MMassH = Array(Metric.MMass)
  dzH = Array(Metric.dz)
  NumG = size(xS,2)
  W = zeros(nz,NumG)
  WS = zeros(NumG)
  MaskH = Mask === nothing ? ones(Int,NumG) : Array(Mask)
  for ic = 1 : NumG
    for iz = 1 : nz
      W[iz,ic] = MMassH[iz,ic] * MaskH[ic]
    end
    WS[ic] = W[1,ic] / dzH[1,ic]
  end
  return ZonalMeanStruct(xS,1,false,W,dzH[1:nz,:],WS,nz,Hours,StartDays,FileName,nLat)
end

# DGSEM: columns of the horizontal nodes 1:NumI, M = OrdPolyZ + 1 nodes per element
function ZonalMeanStructDG(DG,Metric,nz,Hours,StartDays,FileName;nLat=90)
  NumI = DG.NumI
  M = DG.V.OrdPolyZ + 1
  xS = Array(Metric.xS)[:,1:NumI]
  JH = Array(Metric.J)
  dzH = Array(Metric.dz)
  wZ = Array(DG.V.wZ)
  wH = Array(DG.w)
  Glob = Array(DG.Glob)
  N = length(wH)
  WH = zeros(DG.NumG)
  for IF in axes(Glob,2), j = 1 : N, i = 1 : N
    WH[Glob[i + (j - 1) * N,IF]] = wH[i] * wH[j]
  end
  W = zeros(nz * M,NumI)
  WZ = zeros(nz * M,NumI)
  WS = zeros(NumI)
  for ic = 1 : NumI
    for iz = 1 : nz, K = 1 : M
      W[(iz - 1) * M + K,ic] = wZ[K] * JH[K,iz,ic] * WH[ic]
      WZ[(iz - 1) * M + K,ic] = 0.5 * wZ[K] * dzH[iz,ic]
    end
    # surface area 2 J / h at the lowest node times the horizontal weight
    WS[ic] = 2 * JH[1,1,ic] / dzH[1,ic] * WH[ic]
  end
  return ZonalMeanStruct(xS,M,true,W,WZ,WS,nz * M,Hours,StartDays,FileName,nLat)
end

function ZonalMeanStruct(xS,M,Cart,W,WZ,WS,nLev,Hours,StartDays,FileName,nLat)
  NumG = size(W,2)
  Bin = [clamp(floor(Int,(xS[2,ic] + pi / 2) / pi * nLat) + 1,1,nLat) for ic = 1 : NumG]
  StartTime = 86400.0 * max(StartDays,0)
  return ZonalMeanStruct(nLat,3600.0 * Hours,StartTime,StartTime,0.0,0.0,M,Cart,Bin,
    xS[1,1:NumG],xS[2,1:NumG],W,WZ,WS,zeros(nLev,nLat,length(ZonalLevelNames)),zeros(nLev,nLat),
    zeros(nLat,length(ZonalSurfNames)),zeros(nLat),0,FileName)
end

function ZonalMeanSample!(ZM::ZonalMeanStruct,time,U,p,SurfaceData,Metric,Phys,Model)
  ZM.Clock += time > ZM.LastTime ? time - ZM.LastTime : time
  ZM.LastTime = time
  if ZM.Clock + 1.0e-6 < ZM.NextTime
    return
  end
  ZM.NextTime += ZM.Interval
  UH = Array(U)
  pH = Array(p)
  dzH = Array(Metric.dz)
  SD = Array(SurfaceData)
  PrecipH = Model.Condensation !== nothing ? Array(Model.Condensation.Precip) : nothing
  RhoVPos = Model.RhoVPos
  RhoCPos = Model.RhoCPos
  RelCloud = Model.RelCloud
  M = ZM.M
  nz = size(ZM.W,1) ÷ M
  kappa = Phys.Rd / Phys.Cpd
  for ic in eachindex(ZM.Bin)
    ib = ZM.Bin[ic]
    slon, clon = sincos(ZM.Lon[ic])
    slat, clat = sincos(ZM.Lat[ic])
    Precip = 0.0
    CWV = 0.0
    for iz = 1 : nz, K = 1 : M
      iL = (iz - 1) * M + K
      Rho = UH[K,iz,ic,1]
      RhoV = RhoVPos > 0 ? UH[K,iz,ic,RhoVPos] : 0.0
      RhoC = RhoCPos > 0 ? UH[K,iz,ic,RhoCPos] : 0.0
      RhoD = Rho - RhoV - RhoC
      pL = pH[K,iz,ic]
      T = pL / (Phys.Rd * RhoD + Phys.Rv * RhoV)
      if ZM.Cart
        m1 = UH[K,iz,ic,2] / Rho
        m2 = UH[K,iz,ic,3] / Rho
        m3 = UH[K,iz,ic,4] / Rho
        u = -slon * m1 + clon * m2
        v = -slat * clon * m1 - slat * slon * m2 + clat * m3
        w = clat * clon * m1 + clat * slon * m2 + slat * m3
      else
        u = UH[K,iz,ic,2]
        v = UH[K,iz,ic,3]
        w = UH[K,iz,ic,4]
      end
      RH = RhoV * Phys.Rv * T / Thermodynamics.fpws(T,Phys)
      Val = (u,v,w,T,UH[K,iz,ic,5] / Rho,RhoV / Rho,pL,u * u,v * v,u * v,v * T,RH,RhoC / Rho)
      Wi = ZM.W[iL,ic]
      for iv in eachindex(Val)
        ZM.Sum[iL,ib,iv] += Wi * Val[iv]
      end
      ZM.SumW[iL,ib] += Wi
      if RhoVPos > 0
        if PrecipH === nothing
          RhoVS = Thermodynamics.fpws(T,Phys) / (Phys.Rv * T)
          Precip += RelCloud * max(RhoV - RhoVS,0.0) * ZM.WZ[iL,ic]
        end
        CWV += RhoV * ZM.WZ[iL,ic]
      end
    end
    if PrecipH !== nothing
      Precip = PrecipH[ic]
    end
    # surface fluxes as in Surfaces.SurfaceFlux, DG: surface node and T_S at the surface
    Rho1 = UH[1,1,ic,1]
    RhoV1 = RhoVPos > 0 ? UH[1,1,ic,RhoVPos] : 0.0
    T1 = pH[1,1,ic] / (Phys.Rd * (Rho1 - RhoV1) + Phys.Rv * RhoV1)
    pS = ZM.Cart ? pH[1,1,ic] : pH[1,1,ic] + Rho1 * Phys.Grav * 0.5 * dzH[1,ic]
    TS = SD[Surfaces.TSurfPos,ic]
    Ua = SD[Surfaces.UaPos,ic]
    Evap = RhoVPos > 0 ? SD[Surfaces.CHPos,ic] * Ua * (SD[Surfaces.RhoVSurfPos,ic] - RhoV1) : 0.0
    SHF = Phys.Cpd * Rho1 * SD[Surfaces.CTPos,ic] * Ua * (TS * (pH[1,1,ic] / pS)^kappa - T1)
    ValS = (Precip,Evap,SHF,SD[Surfaces.uStarPos,ic],TS,CWV)
    for iv in eachindex(ValS)
      ZM.SumS[ib,iv] += ZM.WS[ic] * ValS[iv]
    end
    ZM.SumWS[ib] += ZM.WS[ic]
  end
  ZM.nSample += 1
end

# binary Float64: level fields (nz,nLat,nVar), then surface fields (nLat,nSurf); header in .txt
# With MPI the sums of all processes are added on the first one, which writes; columns on the
# boundaries between processes are counted on each of them.
function ZonalMeanWrite(ZM::ZonalMeanStruct,time)
  if ZM.nSample == 0
    return
  end
  Sum, SumW, SumS, SumWS = ZM.Sum, ZM.SumW, ZM.SumS, ZM.SumWS
  if MPI.Initialized() && !MPI.Finalized() && MPI.Comm_size(MPI.COMM_WORLD) > 1
    comm = MPI.COMM_WORLD
    Sum = MPI.Reduce(Sum,+,comm;root=0)
    SumW = MPI.Reduce(SumW,+,comm;root=0)
    SumS = MPI.Reduce(SumS,+,comm;root=0)
    SumWS = MPI.Reduce(SumWS,+,comm;root=0)
    if MPI.Comm_rank(comm) > 0
      return
    end
  end
  nz, nLat, nVar = size(Sum)
  Mean = zeros(nz,nLat,nVar)
  for iv = 1 : nVar, ib = 1 : nLat, iz = 1 : nz
    Mean[iz,ib,iv] = Sum[iz,ib,iv] / max(SumW[iz,ib],eps())
  end
  MeanS = zeros(nLat,length(ZonalSurfNames))
  for iv in axes(MeanS,2), ib = 1 : nLat
    MeanS[ib,iv] = SumS[ib,iv] / max(SumWS[ib],eps())
  end
  open(ZM.FileName * ".bin","w") do io
    write(io,Mean)
    write(io,MeanS)
  end
  open(ZM.FileName * ".txt","w") do io
    println(io,"nz $nz nLat $nLat nVar $nVar nSurf $(length(ZonalSurfNames)) samples $(ZM.nSample) ",
      "start $(ZM.StartTime) end $(ZM.Clock)")
    println(io,"level ",join(ZonalLevelNames," "))
    println(io,"surface ",join(ZonalSurfNames," "))
    println(io,"lat bins: equal width from -90 to 90 degrees, level fields at model levels (not pressure)")
  end
end

# Global water budget from the start (--WaterBudgetHours): vapour, condensate and dry mass,
# precipitation and evaporation rates, and with --TypeMicrophysics="Adjustment" the
# precipitation accumulated since the start. d(vapour + condensate)/dt = E - P, the dry mass
# stays constant. The masses are sums with the quadrature weights (Metric.MMass), the norm in
# which the transport and the limiter conserve; the last column is the vapour summed with
# M = sum J without weights. One line per sample in <vtkFileName>_budget.txt; with MPI the
# columns on the boundaries between processes are counted on each of them.
# DGSEM (WaterBudgetStructDG): the M nodes of each element with the weights J wZ wH as
# ZonalMeanStructDG, the columns 1:NumI, the last column equals the vapour.
mutable struct WaterBudgetStruct
  Interval::Float64
  NextTime::Float64
  M::Int
  W::Matrix{Float64}
  WU::Matrix{Float64}
  WZ::Matrix{Float64}
  WS::Vector{Float64}
  FileName::String
end

function WaterBudgetStruct(Metric,nz,Hours,FileName;append=false,Mask=nothing)
  MH = Array(Metric.M)
  MMassH = Array(Metric.MMass)
  dzH = Array(Metric.dz)
  NumG = size(dzH,2)
  W = zeros(nz,NumG)
  WU = zeros(nz,NumG)
  WS = zeros(NumG)
  MaskH = Mask === nothing ? ones(Int,NumG) : Array(Mask)
  for ic = 1 : NumG
    for iz = 1 : nz
      W[iz,ic] = MMassH[iz,ic] * MaskH[ic]
      WU[iz,ic] = (MH[iz,ic,1] + MH[iz,ic,2]) * MaskH[ic]
    end
    WS[ic] = W[1,ic] / dzH[1,ic]
  end
  return WaterBudgetInit(1,W,WU,dzH[1:nz,:],WS,Hours,FileName,append)
end

function WaterBudgetStructDG(DG,Metric,nz,Hours,FileName;append=false)
  ZM = ZonalMeanStructDG(DG,Metric,nz,Hours,0,FileName)
  return WaterBudgetInit(ZM.M,ZM.W,ZM.W,ZM.WZ,ZM.WS,Hours,FileName,append)
end

function WaterBudgetInit(M,W,WU,WZ,WS,Hours,FileName,append)
  # after a restart the lines are appended to the file of the run before
  if !append && (!MPI.Initialized() || MPI.Comm_rank(MPI.COMM_WORLD) == 0)
    open(FileName,"w") do io
      println(io,"# time[d] vapour[kg] condensate[kg] drymass[kg] P[kg/s] E[kg/s] Pacc[kg] area[m^2] vapour_noweights[kg]")
    end
  end
  return WaterBudgetStruct(3600.0 * Hours,0.0,M,W,WU,WZ,WS,FileName)
end

function WaterBudgetSample!(WB::WaterBudgetStruct,time,U,p,SurfaceData,Metric,Phys,Model)
  if time + 1.0e-6 < WB.NextTime
    return
  end
  WB.NextTime += WB.Interval
  UH = Array(U)
  pH = Array(p)
  dzH = Array(Metric.dz)
  SD = Array(SurfaceData)
  C = Model.Condensation
  PrecipH = C !== nothing ? Array(C.Precip) : nothing
  PrecipAccH = C !== nothing ? Array(C.PrecipAcc) : nothing
  RhoVPos = Model.RhoVPos
  RhoCPos = Model.RhoCPos
  M = WB.M
  nz = size(UH,2)
  Sum = zeros(8)
  for ic in axes(WB.W,2)
    Precip = 0.0
    for iz = 1 : nz, K = 1 : M
      iL = (iz - 1) * M + K
      Rho = UH[K,iz,ic,1]
      RhoV = UH[K,iz,ic,RhoVPos]
      RhoC = RhoCPos > 0 ? UH[K,iz,ic,RhoCPos] : 0.0
      Sum[1] += WB.W[iL,ic] * RhoV
      Sum[8] += WB.WU[iL,ic] * RhoV
      Sum[2] += WB.W[iL,ic] * RhoC
      Sum[3] += WB.W[iL,ic] * (Rho - RhoV - RhoC)
      if PrecipH === nothing
        T = pH[K,iz,ic] / (Phys.Rd * (Rho - RhoV - RhoC) + Phys.Rv * RhoV)
        RhoVS = Thermodynamics.fpws(T,Phys) / (Phys.Rv * T)
        Precip += Model.RelCloud * Model.Rain * max(RhoV - RhoVS,0.0) * WB.WZ[iL,ic]
      end
    end
    if PrecipH !== nothing
      Precip = PrecipH[ic]
      Sum[6] += WB.WS[ic] * PrecipAccH[ic]
    end
    RhoV1 = UH[1,1,ic,RhoVPos]
    Evap = SD[Surfaces.CHPos,ic] * SD[Surfaces.UaPos,ic] * (SD[Surfaces.RhoVSurfPos,ic] - RhoV1)
    Sum[4] += WB.WS[ic] * Precip
    Sum[5] += WB.WS[ic] * Evap
    Sum[7] += WB.WS[ic]
  end
  if MPI.Initialized() && !MPI.Finalized() && MPI.Comm_size(MPI.COMM_WORLD) > 1
    Sum = MPI.Reduce(Sum,+,MPI.COMM_WORLD;root=0)
    if MPI.Comm_rank(MPI.COMM_WORLD) > 0
      return
    end
  end
  open(WB.FileName,"a") do io
    println(io,time / 86400," ",Sum[1]," ",Sum[2]," ",Sum[3]," ",Sum[4]," ",Sum[5]," ",Sum[6]," ",Sum[7]," ",Sum[8])
  end
end

# extrema of the state with position (lat, lon in degrees, level), printed with the outputs
function ExtremaPrint(time,U,p,Metric,Phys,Model)
  UH = Array(U)
  pH = Array(p)
  xS = Array(Metric.xS)
  RhoVPos = Model.RhoVPos
  nz = size(UH,2)
  Ext = Dict{String,Tuple{Float64,Int,Int}}()
  function upd!(name,val,iz,ic,larger)
    if !haskey(Ext,name) || (larger ? val > Ext[name][1] : val < Ext[name][1]) || isnan(val)
      Ext[name] = (val,iz,ic)
    end
  end
  for ic in axes(UH,3), iz = 1 : nz
    Rho = UH[1,iz,ic,1]
    RhoV = RhoVPos > 0 ? UH[1,iz,ic,RhoVPos] : 0.0
    T = pH[1,iz,ic] / (Phys.Rd * (Rho - RhoV) + Phys.Rv * RhoV)
    upd!("max|w|",abs(UH[1,iz,ic,4]),iz,ic,true)
    upd!("max|u|",hypot(UH[1,iz,ic,2],UH[1,iz,ic,3]),iz,ic,true)
    upd!("minT",T,iz,ic,false)
    upd!("maxT",T,iz,ic,true)
    if RhoVPos > 0
      upd!("maxqv",RhoV / Rho,iz,ic,true)
      upd!("minqv",RhoV / Rho,iz,ic,false)
      upd!("maxRH",RhoV * Phys.Rv * T / Thermodynamics.fpws(T,Phys),iz,ic,true)
    end
  end
  s = "Extrema t=$(round(time / 86400,digits=3)) d:"
  for name in sort(collect(keys(Ext)))
    val, iz, ic = Ext[name]
    s *= " $name $(round(val,sigdigits=4)) (lat $(round(rad2deg(xS[2,ic]),digits=1)) " *
      "lon $(round(rad2deg(xS[1,ic]),digits=1)) iz $iz)"
  end
  println(s)
  flush(stdout)
end
