import CGDycore:
  Parameters as P, Thermodynamics, Examples, Sources, Parallels, Models, Grids, Surfaces,  Outputs, Integration, FiniteElements, DGSEM, CGSEM, DyCore, Statistics
using MPI
using Base
using CUDA
#using AMDGPU
# Metal only on Apple machines
if get(ENV, "JuliaGPU", "CUDA") == "Metal"
  using Metal
end
using KernelAbstractions
#using StaticArrays
using ArgParse


# Model
parsed_args = P.parse_commandline()
Problem = parsed_args["Problem"]
Discretization = parsed_args["Discretization"]
Dimension = parsed_args["Dimension"]
VelocityForm = parsed_args["VelocityForm"]
FluxDG = parsed_args["FluxDG"]
CompensatedSum = parsed_args["CompensatedSum"]
DensityMeanDG = parsed_args["DensityMeanDG"]
InterfaceFluxDG = parsed_args["InterfaceFluxDG"]
ProfRho = parsed_args["ProfRho"]
ProfTheta = parsed_args["ProfTheta"]
PertTh = parsed_args["PertTh"]
ProfVel = parsed_args["ProfVel"]
ProfpBGrd = parsed_args["ProfpBGrd"]
ProfRhoBGrd = parsed_args["ProfRhoBGrd"]
RhoTPos = parsed_args["RhoTPos"]
RhoVPos = parsed_args["RhoVPos"]
RhoCPos = parsed_args["RhoCPos"]
RhoIPos = parsed_args["RhoIPos"]
RhoRPos = parsed_args["RhoRPos"]
TkePos = parsed_args["TkePos"]
pAuxPos = parsed_args["pAuxPos"]
GPAuxPos = parsed_args["GPAuxPos"]
NumV = parsed_args["NumV"]
NumAux = parsed_args["NumAux"]
NumTr = parsed_args["NumTr"]
HorLimit = parsed_args["HorLimit"]
Upwind = parsed_args["Upwind"]
Damping = parsed_args["Damping"]
DampEnergy = parsed_args["DampEnergy"]
Relax = parsed_args["Relax"]
RelaxH = parsed_args["RelaxH"]
StrideDamp = parsed_args["StrideDamp"]
Forcing = parsed_args["Forcing"]
BoundaryWE = parsed_args["BoundaryWE"]
BoundarySN = parsed_args["BoundarySN"]
BoundaryBT = parsed_args["BoundaryBT"]
Thermo = parsed_args["Thermo"]
State = parsed_args["State"]
RefProfile = parsed_args["RefProfile"]
Profile = parsed_args["Profile"]
Curl = parsed_args["Curl"]
ModelType = parsed_args["ModelType"]
Equation = parsed_args["Equation"]
Microphysics = parsed_args["Microphysics"]
Sedimentation = parsed_args["Sedimentation"]
TypeMicrophysics = parsed_args["TypeMicrophysics"]
RelCloud = parsed_args["RelCloud"]
Rain = parsed_args["Rain"]
#Orography
TopoS = parsed_args["TopoS"]
P1 = parsed_args["P1"]
P2 = parsed_args["P2"]
P3 = parsed_args["P3"]
P4 = parsed_args["P4"]

# Parallel
Decomp = parsed_args["Decomp"]
SimDays = parsed_args["SimDays"]
SimHours = parsed_args["SimHours"]
SimMinutes = parsed_args["SimMinutes"]
SimSeconds = parsed_args["SimSeconds"]
SimTime = parsed_args["SimTime"]
dtau = parsed_args["dtau"]
IntMethod = parsed_args["IntMethod"]
Table = parsed_args["Table"]
GridForm = parsed_args["GridForm"]
GridType = parsed_args["GridType"]
AdaptGridType = parsed_args["AdaptGridType"]
RadEarth = parsed_args["RadEarth"]
ScaleFactor = parsed_args["ScaleFactor"]
Coriolis = parsed_args["Coriolis"]
CoriolisType = parsed_args["CoriolisType"]
Buoyancy = parsed_args["Buoyancy"]
Turbulence = parsed_args["Turbulence"]
MixingLength = parsed_args["MixingLength"]
Source = parsed_args["Source"]
VerticalDiffusion = parsed_args["VerticalDiffusion"]
JacVerticalDiffusion = parsed_args["JacVerticalDiffusion"]
JacVerticalAdvection = parsed_args["JacVerticalAdvection"]
VerticalDiffusionMom = parsed_args["VerticalDiffusionMom"]
SurfaceFlux = parsed_args["SurfaceFlux"]
SurfaceFluxMom = parsed_args["SurfaceFluxMom"]
SurfaceScheme = parsed_args["SurfaceScheme"]
EddyScheme = parsed_args["EddyScheme"] == "" ? (SurfaceScheme == "Bulk" ? "Bulk" : "Simple") :
  parsed_args["EddyScheme"]
LandClass = parsed_args["LandClass"]
z0M = parsed_args["z0M"]
z0H = parsed_args["z0H"]
Gustiness = parsed_args["Gustiness"]
BulkCE = parsed_args["BulkCE"]
KConst = parsed_args["KConst"]
# Grid
nx = parsed_args["nx"]
ny = parsed_args["ny"]
nz = parsed_args["nz"]
nPanel = parsed_args["nPanel"]
ns = parsed_args["ns"]
RefineLevel = parsed_args["RefineLevel"]
nLon = parsed_args["nLon"]
nLat = parsed_args["nLat"]
LatB = parsed_args["LatB"]
H = parsed_args["H"]
Stretch = parsed_args["Stretch"]
StretchType = parsed_args["StretchType"]
dzBottom = parsed_args["dzBottom"]
dzTop = parsed_args["dzTop"]
Lx = parsed_args["Lx"]
Ly = parsed_args["Ly"]
x0 = parsed_args["x0"]
# FE Method
y0 = parsed_args["y0"]
OrdPoly = parsed_args["OrdPoly"]
OrdPolyZ = parsed_args["OrdPolyZ"]
MetricType = parsed_args["MetricType"]
HEVISolver = parsed_args["HEVISolver"]
JacTE = parsed_args["JacTE"]
ThetaMeanDG = parsed_args["ThetaMeanDG"]
SoundSpeedDG = parsed_args["SoundSpeedDG"]
# Viscosity
HyperVisc = parsed_args["HyperVisc"]
HyperDCurl = parsed_args["HyperDCurl"]
HyperDGrad = parsed_args["HyperDGrad"]
HyperDDiv = parsed_args["HyperDDiv"]
# Output
OrdPrint = parsed_args["OrdPrint"]
OrdPrintZ = parsed_args["OrdPrintZ"]
PrintDays = parsed_args["PrintDays"]
PrintHours = parsed_args["PrintHours"]
PrintMinutes = parsed_args["PrintMinutes"]
PrintSeconds = parsed_args["PrintSeconds"]
PrintTime = parsed_args["PrintTime"]
PrintStartTime = parsed_args["PrintStartTime"]
StartAverageDays = parsed_args["StartAverageDays"]
vtkFileName = parsed_args["vtkFileName"]
hdf5FileName = parsed_args["hdf5FileName"]
Flat = parsed_args["Flat"]
# Device
Device = parsed_args["Device"]
GPUType = parsed_args["GPUType"]
FloatTypeBackend = parsed_args["FloatTypeBackend"]
NumberThreadGPU = parsed_args["NumberThreadGPU"]
NumberThreadTriGPU = parsed_args["NumberThreadTriGPU"]
# Examples
aC = parsed_args["LengthOfAgnesiHill"]

MPI.Init()
comm = MPI.COMM_WORLD
Proc = MPI.Comm_rank(comm) + 1
ProcNumber = MPI.Comm_size(comm)
ParallelCom = DyCore.ParallelComStruct()
ParallelCom.Proc = Proc
ParallelCom.ProcNumber  = ProcNumber

JuliaDevice = get(ENV, "JuliaDevice", "CPU")
JuliaGPU = get(ENV, "JuliaGPU", "CUDA")
machine = get(ENV, "machine", "")

if JuliaDevice == "CPU"
  backend = CPU()
elseif JuliaDevice == "GPU"
  if JuliaGPU == "CUDA"
    backend = CUDABackend()
    CUDA.allowscalar(false)
    if machine == "levante" || machine == "derecho"
    else
      CUDA.device!(Proc-1)
    end
#  elseif JuliaGPU == "AMD"
#    backend = ROCBackend()
#    AMDGPUS.allowscalar(false)
  elseif JuliaGPU == "Metal"
    backend = MetalBackend()
    Metal.allowscalar(false)
    # Metal limits threads per group per kernel (e.g. 384 for the volume flux)
    NumberThreadGPU = min(NumberThreadGPU, 256)
  end
else
  backend = CPU()
end
if FloatTypeBackend == "Float64"
  FTB = Float64
elseif FloatTypeBackend == "Float32"
  FTB = Float32
else
  @show "False FloatTypeBackend"
  stop
end

Param = Examples.Parameters(FTB,Problem)
# DGSEM has the deep-atmosphere geometry (GeoPotentialDeep, CoriolisDeep), the balanced initial
# state of the moist Held-Suarez case (Ullrich et al. 2014) has to be the deep one as well
if Problem == "HeldSuarezMoistSphere" && !Param.Deep
  PT = typeof(Param)
  Param = PT(; merge(NamedTuple{fieldnames(PT)}(ntuple(i -> getfield(Param,i), fieldcount(PT))),
    (Deep = true,))...)
end
# override problem parameters, e.g. CGPARAM="T0E=299,T0P=270"
if haskey(ENV,"CGPARAM")
  Param = Examples.SetParameters(Param,ENV["CGPARAM"])
end

KernelAbstractions.synchronize(backend)

Parallel = true

# Physical parameters
Phys = DyCore.PhysParameters{FTB}()

#ModelParameters
Model = DyCore.ModelStruct{FTB}()

#Dimension
Model.Dimension = Dimension

# Initial conditions
Model.NumV = NumV
Model.NumAux = NumAux
Model.NumTr = NumTr
Model.NumThermo = 4
if State == "MoistInternalEnergy"
  Model.NumThermo +=2
elseif State == "IceInternalEnergy"
  Model.NumThermo +=3
end  
Model.Problem=Problem
if ProfRho == ""
  Model.ProfRho = Problem
else
  Model.ProfRho = ProfRho  
end  
if ProfTheta == ""
  Model.ProfTheta = Problem
else
  Model.ProfTheta = ProfTheta  
end  
if ProfVel == ""
  Model.ProfVel = Problem
else
  Model.ProfVel = ProfVel  
end  
Model.ProfpBGrd = ProfpBGrd
Model.ProfRhoBGrd = ProfRhoBGrd
Model.RefProfile = RefProfile
Model.Profile = Profile
Model.RhoPos=1
Model.uPos=2
Model.vPos=3
Model.wPos=4
Model.RhoThPos=5
Model.RhoTPos  = RhoTPos
Model.RhoVPos  = RhoVPos
Model.RhoCPos  = RhoCPos
Model.RhoIPos  = RhoIPos
Model.RhoRPos  = RhoRPos
Model.TkePos  = TkePos
Model.pAuxPos  = pAuxPos
Model.GPAuxPos  = GPAuxPos
Model.ModelType = ModelType
Model.HorLimit = HorLimit
Model.Upwind = Upwind
Model.Damping = Damping
Model.StrideDamp = StrideDamp
Model.Relax = Relax
Model.Forcing = Forcing
Model.Coriolis = Coriolis
Model.CoriolisType = CoriolisType
Model.Buoyancy = Buoyancy
Model.Turbulence = Turbulence
Model.VerticalDiffusion = VerticalDiffusion
Model.JacVerticalDiffusion = JacVerticalDiffusion
Model.JacVerticalAdvection = JacVerticalAdvection
Model.VerticalDiffusionMom = VerticalDiffusionMom
Model.Source = Source
Model.Microphysics = Microphysics
Model.Sedimentation = Sedimentation
Model.RelCloud = RelCloud
Model.Rain = Rain
Model.Source = Source
Model.SurfaceFlux = SurfaceFlux
# DGSEM: the surface fluxes are the flux at the bottom face of the vertical diffusion
(!SurfaceFlux || VerticalDiffusion) || error("SurfaceFlux needs VerticalDiffusion in DGSEM")
(!parsed_args["SurfaceFluxMom"] || parsed_args["VerticalDiffusionMom"]) ||
  error("SurfaceFluxMom needs VerticalDiffusionMom in DGSEM")
Model.SurfaceFluxMom = SurfaceFluxMom
Model.SurfaceRobin = parsed_args["SurfaceRobin"]
Model.DiffusionTensor = parsed_args["DiffusionTensor"]
Model.Smagorinsky = parsed_args["Smagorinsky"]
Model.SmagorinskyCs = parsed_args["SmagorinskyCs"]
Model.SmagorinskyS0 = parsed_args["SmagorinskyS0"]
if Model.Smagorinsky
  (ModelType == "Conservative" && VerticalDiffusion) ||
    error("Smagorinsky needs ModelType Conservative and VerticalDiffusion")
end
Model.HyperDDG = parsed_args["HyperDDG"]
Model.ImplicitVerticalAdvection = parsed_args["ImplicitVerticalAdvection"]
(Model.HyperDDG == 0 || ModelType == "Conservative") || error("HyperDDG needs ModelType Conservative")
Model.Radiation = parsed_args["Radiation"]
if Model.Radiation == "Gray"
  (Problem == "HeldSuarezMoistSphere" && State == "Moist" && SurfaceFlux) ||
    error("Radiation Gray needs HeldSuarezMoistSphere, State Moist and SurfaceFlux (sea surface temperature)")
  Model.RadiationParam = (TauE=Param.TauE, TauP=Param.TauP, FL=Param.FL)
end
Model.TracerOnly = parsed_args["TracerOnly"]
Model.Thermo = Thermo
Model.Curl = Curl
Model.Stretch = Stretch
Model.StretchType = StretchType
Model.dzBottom = dzBottom
Model.dzTop = dzTop
Model.State = State
Model.ModelType = ModelType
Model.MetricType = FiniteElements.MetricDifferentiation(MetricType,FiniteElements.DoubleDifferentiation())
Model.HEVISolver = HEVISolver
Model.JacTE = JacTE
Model.ThetaMeanDG = ThetaMeanDG
Model.SoundSpeedDG = SoundSpeedDG

# DG works with Cartesian velocity components only (fluxes, Coriolis, damping)
if VelocityForm != "Cartesian"
  @warn "VelocityForm = $VelocityForm is not supported for DG, Cartesian is used"
end
VelForm = Examples.VelocityC()

# Equation
if Equation == "CompressibleShallow"
  Model.Equation = Models.CompressibleShallow()
elseif Equation == "CompressibleDeep"
  Model.Equation = Models.CompressibleDeep()
else
  error("Equation = $Equation is not available, choose CompressibleShallow or CompressibleDeep")
end

# Grid
if GridForm == "Cartesian"
  Boundary = Grids.Boundary()
  Boundary.WE = BoundaryWE
  Boundary.SN = BoundarySN
  Boundary.BT = BoundaryBT
  Topography=(TopoS=TopoS,
              H=H,
              P1=P1,
              P2=P2,
              P3=P3,
              P4=P4,
              )
  Grid, CellToProc = Grids.InitGridCart(backend,FTB,OrdPoly,nx,ny,Lx,Ly,x0,y0,Boundary,nz,Model,ParallelCom;
    Discretization=Discretization,GridType=GridType,ChangeOrient=2)
  Trans = Grids.TransCartX!
else  
  if RadEarth == 0.0
    RadEarth = Phys.RadEarth
    if ScaleFactor != 0.0
      RadEarth = RadEarth / ScaleFactor
    end
  end
  Grid, CellToProc = Grids.InitGridSphere(backend,FTB,OrdPoly,nz,nPanel,RefineLevel,ns,nLon,nLat,LatB,
    GridType,Decomp,RadEarth,Model,ParallelCom;Discretization=Discretization,ChangeOrient=2)
  Topography = (TopoS=TopoS,H=H,Rad=RadEarth)
  Trans = Grids.TransSphereX!
end  


#zS = DGSEM.OrographyDG(backend,FTB,Grid,CellToProc,ParallelCom,OrdPoly)


#Topography
if TopoS == "AgnesiHill"
  TopoProfile = Examples.AgnesiHill{FTB}(;aC=aC)()
elseif TopoS == "AgnesiCartX"
  # ridge in x as in CGSEM: centre P1, half width P2, height P3
  TopoProfile = Examples.AgnesiHill{FTB}(;x0C=FTB(P1),aC=FTB(P2),hC=FTB(P3))()
elseif TopoS == "SchaerHill"
  TopoProfile = Examples.SchaerHill()()
elseif TopoS == "BaroWaveHill"
  TopoProfile = Examples.BaroWaveHill()()
elseif TopoS == "SchaerSphereCircle"
  TopoProfile = Examples.SchaerSphereCircle()(Param,Phys)
elseif TopoS == "GapHillSphere"
  TopoProfile = Examples.GapHillSphere()(Phys,ScaleFactor)
elseif TopoS == "VortexHillSphere"
  TopoProfile = Examples.VortexHillSphere()(Phys,ScaleFactor)  
else
  TopoProfile = Examples.Flat()()  
end  

Grid.AdaptGrid = Grids.AdaptGrid(FTB,AdaptGridType,FTB(H))
DGMethod = "Kubatko2LGL"

if GridForm == "Cartesian"
  (DG, Metric, Exchange, Global) = DyCore.InitCartDG(backend,FTB,OrdPoly,OrdPolyZ,DGMethod,
    OrdPrint,OrdPrintZ,H,Topography,Model,
    Phys,TopoProfile,CellToProc,Grid,ParallelCom)
else
  (DG, Metric, Exchange, Global) = DyCore.InitSphereDG(backend,FTB,OrdPoly,OrdPolyZ,DGMethod,
    OrdPrint,OrdPrintZ,H,Topography,Model,
    Phys,TopoProfile,CellToProc,Grid,ParallelCom)
end

# Initial values
Examples.InitialProfile!(backend,FTB,Model,Problem,Param,Phys,VelForm)
if Problem == "HeldSuarezMoistSphere"
  # DGSEM takes Cartesian velocity components from the profile
  Model.InitialProfile, = Examples.HeldSuarezMoistExample()(Param,Phys;Cartesian=true)
end
U = Examples.InitialConditions(backend,FTB,DG,Metric,Phys,Global,Model.InitialProfile,Param)
if State in ("DryInternalEnergy","DryTotalEnergy","DryTotalEnergyNoPhi")
  # the profiles give rho theta: rho e = cv / Rd p(rho theta), rho E below with phi
  @views @. U[:,:,:,5] = FTB(Phys.Cvd / Phys.Rd * Phys.p0) *
    (FTB(Phys.Rd / Phys.p0) * U[:,:,:,5])^FTB(1 / (1 - Phys.kappa))
end

(pAuxPos > 0 && GPAuxPos > 0) || error("DG needs the pressure and the geopotential in the auxiliary fields, set pAuxPos=1 and GPAuxPos=2")
DGSEM.SetFluxes!(Model,Discretization,FTB,FluxDG,DensityMeanDG,InterfaceFluxDG,Param,Phys,pAuxPos,GPAuxPos,P.cS)

if ModelType == "Boussinesq"
  Model.BuoyancyFun = CGSEM.BuoyancyBoussinesq()(Param,Model.wPos,Model.RhoThPos)
end  
    

# Pressure
if State == "Dry"
  Pressure, dPresdRhoTh, dPresdRho, ExnerPressure = Models.DryDG()(Phys)
  if occursin("Exner",ModelType)
    Model.Pressure = ExnerPressure
  else
    Model.Pressure = Pressure
  end  

  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State == "Moist"
  # moist pressure law of CGSEM, the temperature is kept in Aux at TAuxPos = 4; vector invariant
  # form: theta_rho for the pressure gradient at DGSEM.ThRhoAuxPos = 5, the momentum physics
  # (surface stress, momentum diffusion, TKE) is not available there
  (RhoVPos > 0 && ModelType in ("Conservative","VectorInvariant") && NumAux >= 4) ||
    error("State Moist needs RhoVPos > 0, ModelType Conservative or VectorInvariant and NumAux >= 4")
  Model.TAuxPos = 4
  ModelType == "VectorInvariant" && (SurfaceFluxMom || VerticalDiffusionMom || Turbulence) &&
    error("State Moist with ModelType VectorInvariant: SurfaceFluxMom, VerticalDiffusionMom and Turbulence are not available")
  Pressure, dPresdRhoTh, dPresdRho = Models.MoistDG()(Phys)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State in ("DryInternalEnergy","DryTotalEnergy","DryTotalEnergyNoPhi")
  # rho e = rho cv T at position 5 (internal energy fluxes EnergyEC and RiemannEnergyES) or
  # rho E = rho e + 1/2 rho |v|^2 + rho phi (TotalEnergyEC and RiemannLMARSTotalPM, the pressure
  # from rho E in DGSEM.PressureExner!)
  ModelType == "Conservative" || error("State $State needs ModelType Conservative")
  Pressure, dPresdRhoTh, dPresdRho = Models.DryInternalEnergyDG()(Phys)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State  == "ShallowWater"  
  Model.Pressure = Models.ShallowWaterStateDG()(Phys)
end

#Coriolis
if Coriolis
  # Cartesian grids: f-plane with f0 of the problem if it has one, else 2 Omega
  CorOmega = GridForm == "Cartesian" && hasproperty(Param,:f0) ? FTB(0.5 * Param.f0) : FTB(P.Omega * ScaleFactor)
  CoriolisFun = Sources.CoriolisDeep()(Val(Model.uPos),Val(Model.vPos),Val(Model.wPos),CorOmega,
    Examples.VelocityC())
  Model.CoriolisFun = CoriolisFun
else
  CoriolisFun = Sources.CoriolisNo()()
  Model.CoriolisFun = CoriolisFun
end
if Forcing
  if Problem == "HeldSuarezMoistCart" && State == "Moist"
    _, Model.Force = Examples.HeldSuarezMoistCartExample()(Param,Phys;Friction=!SurfaceFluxMom,
      TAuxPos=Model.TAuxPos)
  elseif Problem == "HeldSuarezMoistSphere" && State == "Moist"
    # moist Held-Suarez of Thatcher and Jablonowski (2016) with the temperature of the moist
    # pressure law, Rayleigh friction on the tangential Cartesian velocity
    # without the temperature relaxation for the gray radiation
    _, Model.Force = Examples.HeldSuarezMoistExample()(Param,Phys;Friction=!SurfaceFluxMom,
      TAuxPos=Model.TAuxPos,Cartesian=true,Relax=Model.Radiation == "none")
  else
    Model.Force = Sources.HeldSuarezDryForcing()(Param,Model.RhoPos,Model.uPos,Model.vPos,
      Model.wPos,Model.RhoThPos,Model.pAuxPos,Examples.VelocityC();
      Energy=State == "DryInternalEnergy" ? 1 : State in ("DryTotalEnergy","DryTotalEnergyNoPhi") ? 2 : 0,Cp=FTB(Phys.Cpd))
  end
end  

if Damping
  Damp = Sources.DampingW()(FTB(H),FTB(StrideDamp),FTB(Relax),
    Val(Model.uPos),Val(Model.vPos),Val(Model.wPos),Examples.VelocityC(),Grid.Form;RelaxH=FTB(RelaxH),
    EnergyPos=DampEnergy && State in ("DryTotalEnergy","DryTotalEnergyNoPhi") ? 5 : 0,RhoPos=Model.RhoPos)
  Model.Damp = Damp
end
Model.GeoPotential = Sources.GeoPotentialDeep()(GPAuxPos,FTB(RadEarth),Grid.Form)
if State in ("DryTotalEnergy","DryTotalEnergyNoPhi")
  # rho E = rho e + 1/2 |rho v|^2 / rho + rho phi (without rho phi for DryTotalEnergyNoPhi)
  AuxPhi = KernelAbstractions.zeros(backend,FTB,size(U,1),size(U,2),DG.NumG,NumAux)
  DGSEM.GeoPot(AuxPhi,DG,Metric,Exchange,Global)
  PhiFac = FTB(State == "DryTotalEnergy")
  @views @. U[:,:,:,5] += FTB(0.5) * (U[:,:,:,2]^2 + U[:,:,:,3]^2 + U[:,:,:,4]^2) / U[:,:,:,1] +
    PhiFac * U[:,:,:,1] * AuxPhi[:,:,1:DG.NumI,GPAuxPos]
end
    



Global.ParallelCom.NumberThreadGPU = NumberThreadGPU

if ModelType == "Conservative"
  Global.Output.cNames = [
    "Rho",
    "Rhou",
    "Rhov",
    "Rhow",
    State in ("DryInternalEnergy","DryTotalEnergy","DryTotalEnergyNoPhi") ? "RhoE" : "RhoTh",
    "Pres",
#   "w",
#   "Th",
#   "Vort",
    ]
elseif ModelType == "VectorInvariant"
  Global.Output.cNames = [
    "Rho",
    "u",
    "v",
    "wVel",
    "RhoTh",
    "Pres",
    ]
elseif ModelType == "Boussinesq"
  Global.Output.cNames = [
    "Rho",
    "u",
    "wDG",
    "BDG",
    ]
end

Global.Output.Flat = Flat
Global.Output.PrintDays = PrintDays
Global.Output.PrintHours = PrintHours
Global.Output.PrintMinutes = PrintMinutes
Global.Output.PrintSeconds = PrintSeconds
Global.Output.PrintTime = PrintTime
Global.Output.PrintStartTime = PrintStartTime
if OrdPrint <  0
  Global.Output.OrdPrint = DG.OrdPoly
  Global.Output.OrdPrintZ = DG.OrdPolyZ
else
  Global.Output.OrdPrint = OrdPrint
  Global.Output.OrdPrintZ = OrdPrintZ
end
Global.Output.nPanel = nPanel
Global.Output.dTol = pi/30
Global.Output.vtkFileName = vtkFileName
Global.Output.hdf5FileName = hdf5FileName
Global.Output.StartAverageDays = StartAverageDays
# restart (Documentation/RestartPlan.md)
Global.Output.RestartTime = 3600 * parsed_args["RestartHours"]
Global.Output.RestartDir = isempty(parsed_args["RestartDir"]) ? vtkFileName * "_restart" : parsed_args["RestartDir"]
Global.Output.RestartKeep = parsed_args["RestartKeep"]
Global.Output.RestartWallMargin = parsed_args["RestartWallMargin"]
Global.TimeStepper.EndTime = 86400 * parsed_args["EndDays"]
if parsed_args["ZonalMeanHours"] > 0
  Model.ZonalMean = Statistics.ZonalMeanStructDG(DG,Metric,nz,parsed_args["ZonalMeanHours"],
    StartAverageDays,vtkFileName * "_zonal")
end
if parsed_args["WaterBudgetHours"] > 0
  Model.WaterBudget = Statistics.WaterBudgetStructDG(DG,Metric,nz,parsed_args["WaterBudgetHours"],
    vtkFileName * "_budget.txt";append=!isempty(parsed_args["RestartRead"]))
end
Global.vtkCache = Outputs.vtkStruct{FTB}(backend,Global.Output.OrdPrint,Global.Output.OrdPrintZ,Trans,DG,Metric,Global)

# TimeStepper
time=[0.0]
Global.TimeStepper.IntMethod = IntMethod
Global.TimeStepper.Table = Table
Global.TimeStepper.dtau = dtau
Global.TimeStepper.SimDays = SimDays
Global.TimeStepper.SimHours = SimHours
Global.TimeStepper.SimMinutes = SimMinutes
Global.TimeStepper.SimSeconds = SimSeconds
Global.TimeStepper.SimTime = SimTime
Global.TimeStepper.CompensatedSum = CompensatedSum

# buffers for the state and for the LDG flux q (3 components of NumV+NumTr-1 variables) of
# --DiffusionTensor, --Smagorinsky and --HyperDDG
Parallels.InitExchangeData3D(backend,FTB,(OrdPolyZ+1),nz,max(NumV+NumTr,3*(NumV+NumTr-1)),Exchange)


# Simulation time
GridLengthMin,GridLengthMax = Grids.GridLength(Grid)
# horizontal node spacing of the Smagorinsky length
Model.SmagorinskyDh = 0.5 * (GridLengthMin + GridLengthMax) / (OrdPoly + 1)
if dtau == 0.0
  dtau = GridLengthMin / Param.cS / sqrt(2)  / (OrdPoly + 1)^1.5
end  
if nz > 1 && (IntMethod == "RungeKutta" || IntMethod == "RungeKuttaEx")
  dtau = min(Grid.H / nz / Param.cS / (OrdPolyZ + 1)^1.5, dtau)
end  
EndTime = SimTime + 3600*24*SimDays + 3600 * SimHours + 60 * SimMinutes + SimSeconds
IterTime::Int = round(EndTime / dtau)
dtau = EndTime / IterTime
PrintT = PrintTime + 3600*24*PrintDays + 3600 * PrintHours + 60 * PrintMinutes + PrintSeconds
nPrint::Int = ceil(PrintT/dtau)
EndTime = IterTime * dtau / 3600

if Proc == 1
@show GridLengthMin,GridLengthMax
@show dtau
@show EndTime
@show IterTime
@show nPrint
end
dtau = FTB(dtau)

# Surface fluxes and vertical diffusion with the surface functions of CGSEM, data per column of
# the horizontal nodes 1:NumI, see DGSEM.SurfaceDG!
if Model.SurfaceFlux || Model.SurfaceFluxMom || Model.VerticalDiffusion || Model.VerticalDiffusionMom
  Global.SurfaceData = Surfaces.SurfaceData{FTB}(backend,DG.NumI)
  Global.LandUseData = Surfaces.LandUseData{FTB}(backend,DG.NumI;z0M=z0M,z0H=z0H)
  @. Global.LandUseData.LandClass = LandClass
  if Problem == "RotorCart"
    # free slip upstream of DragX0, linear transition to no slip at DragX1, x of the lowest node
    XH = Array(Metric.X)
    GlobH = Array(DG.Glob)
    DragFacH = ones(FTB,DG.NumI)
    for IF in axes(GlobH,2), ID in axes(GlobH,1)
      ind = GlobH[ID,IF]
      if ind <= DG.NumI
        DragFacH[ind] = clamp((XH[ID,1,1,1,IF] - Param.DragX0) / (Param.DragX1 - Param.DragX0), 0, 1)
      end
    end
    copyto!(Global.LandUseData.DragFac, DragFacH)
  end
  if Problem == "HeldSuarezMoistCart"
    Model.SurfaceValues = Surfaces.HeldSuarezMoistCartSurface()(Phys,Param,Model.uPos,Model.vPos,Model.wPos)
  elseif Problem == "HeldSuarezMoistSphere" || Problem == "BaroWaveMoistSphere" || Problem == "FriersonSphere"
    Model.SurfaceValues = Surfaces.HeldSuarezMoistSurface()(Phys,Param,Model.uPos,Model.vPos,Model.wPos)
  else
    Model.SurfaceValues = Surfaces.DefaultSurface()(Phys,Param,Model.uPos,Model.vPos,Model.wPos)
  end
  if SurfaceScheme == "MOST"
    Model.SurfaceFluxValues = Surfaces.MOSurfaceFlux()(Surfaces.Businger{FTB}(),Phys,Model.RhoPos,Model.uPos,
      Model.vPos,Model.wPos,Model.RhoThPos,Global.LandUseData.z0M,Global.LandUseData.z0H;
      Gustiness=FTB(Gustiness))
  elseif SurfaceScheme == "Bulk"
    Model.SurfaceFluxValues = Surfaces.BulkSurfaceFlux()(Model.uPos,Model.vPos,Model.wPos;CE=FTB(BulkCE))
  else
    error("SurfaceFlux, VerticalDiffusion, SurfaceFluxMom or VerticalDiffusionMom need a SurfaceScheme, choose MOST or Bulk")
  end
  if Model.SurfaceFlux
    # dry state with RhoVPos: passive tracer at RhoVPos (no feedback on mass and theta)
    # --TracerOnly: only the tracer at RhoVPos (transport test)
    Model.SurfaceFluxRhs = RhoVPos > 0 && Model.TracerOnly ? Surfaces.SurfaceFluxTracer(Model.RhoVPos) :
      RhoVPos > 0 && State == "Moist" ?
      Surfaces.SurfaceFlux(Phys,Param,Model.RhoThPos,Model.RhoPos,Model.RhoVPos) :
      RhoVPos > 0 ? Surfaces.SurfaceFluxPassive(Phys,Param,Model.RhoThPos,Model.RhoPos,Model.RhoVPos) :
      Surfaces.SurfaceFlux(Phys,Param,Model.RhoThPos,Model.RhoPos)
  end
  if Turbulence
    # TKE closure of CGSEM, rho e at TkePos, see DGSEM.TkeDGKernel!
    (Model.NumV < TkePos <= Model.NumV + NumTr) || error("Turbulence needs the TKE as a tracer, NumV < TkePos <= NumV + NumTr")
    Model.TurbulenceSource = Models.TKEModel{FTB}(LMax=FTB(MixingLength))
  end
  if KConst > 0
    Model.Eddy = Surfaces.ConstKoefficient()(KConst)
  elseif EddyScheme == "Bulk"
    Model.Eddy = Surfaces.BulkKoefficient()(Param,Phys,parsed_args["EddyZa"])
  else
    Model.Eddy = Surfaces.SimpleKoefficient()(Param,Phys,parsed_args["EddyZa"])
  end
end

if Microphysics && TypeMicrophysics == "Adjustment"
  # saturation adjustment after every step, see DGSEM.CondensationAdjust!
  State == "Moist" || error("TypeMicrophysics Adjustment needs State Moist")
  Model.Microphysics = false
  Model.Condensation = CGSEM.Condensation(backend,FTB,DG.NumI,Phys,dtau)
elseif Microphysics && TypeMicrophysics == "SimpleMicrophysicsPot"
  # relaxation towards saturation as a tendency in every stage (--RelCloud, --Rain), see
  # DGSEM.MicrophysicsDG!
  State == "Moist" || error("TypeMicrophysics SimpleMicrophysicsPot needs State Moist")
  RhoCPos > 0 || error("TypeMicrophysics SimpleMicrophysicsPot needs RhoCPos > 0")
  Model.MicrophysicsSource = Models.SimpleMicrophysicsPot()(Phys,Model.RhoPos,Model.RhoThPos,
    Model.RhoVPos,Model.RhoCPos,FTB(RelCloud),FTB(Rain);TPos=Model.TAuxPos)
elseif Microphysics
  error("TypeMicrophysics = $TypeMicrophysics is not available for DGSEM, use Adjustment or SimpleMicrophysicsPot")
end

if IntMethod == "Rosenbrock" || IntMethod == "RosenbrockSSP" || IntMethod == "RosenbrockAMD"
  MethodInt = Integration.RosenbrockMethod{FTB}(Table)
# O,MethodInt = IMEXRosenbrock.FindRosenbrockMethod()
  Fcn = (DGSEM.FcnSplit!,)
  Jac = DGSEM.Jac!
  dt = (dtau,)
elseif IntMethod == "RungeKuttaEx" || IntMethod == "RungeKutta"
  MethodInt = Integration.RungeKuttaExMethod{FTB}(Table)
  Fcn = (DGSEM.FcnSplit!,)
  Jac = nothing
  dt = (dtau,)
else
  error("IntMethod = $IntMethod is not available for DGSEM")
end

if !isempty(parsed_args["RestartRead"])
  Outputs.RestartReadState!(parsed_args["RestartRead"],U,DG,Grid,Global)
end
Integration.TimeStepper(MethodInt,dt,U,Fcn,Jac,DG,Exchange,Metric,
  Trans,Phys,Param,Grid,Global,Grid.Type,VelForm)

MPI.Finalize()
