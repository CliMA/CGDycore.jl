import CGDycore:
  Parameters, Thermodynamics, Examples, Sources, Parallels, Models, Grids, Surfaces,  Outputs, Integration,  
    FiniteElements, CGSEM, DyCore, IMEXRosenbrock, Statistics
using MPI
using Base
using CUDA
#using AMDGPU
using Metal
#using oneAPI
using KernelAbstractions
using StaticArrays
using ArgParse
using MPI


# Model
parsed_args = Parameters.parse_commandline()
Problem = parsed_args["Problem"]
Discretization = parsed_args["Discretization"]
VelocityForm = parsed_args["VelocityForm"]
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
NumTr = parsed_args["NumTr"]
NumAux = parsed_args["NumAux"]
HorLimit = parsed_args["HorLimit"]
HorLimitType = parsed_args["HorLimitType"]
Upwind = parsed_args["Upwind"]
Damping = parsed_args["Damping"]
Relax = parsed_args["Relax"]
StrideDamp = parsed_args["StrideDamp"]
RelaxH = parsed_args["RelaxH"]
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
MixingLength = parsed_args["MixingLength"]
Gustiness = parsed_args["Gustiness"]
BulkCE = parsed_args["BulkCE"]
KConst = parsed_args["KConst"]
dzBottom = parsed_args["dzBottom"]
dzTop = parsed_args["dzTop"]
# Grid
nx = parsed_args["nx"]
ny = parsed_args["ny"]
nz = parsed_args["nz"]
nPanel = parsed_args["nPanel"]
RefineLevel = parsed_args["RefineLevel"]
nLon = parsed_args["nLon"]
nLat = parsed_args["nLat"]
LatB = parsed_args["LatB"]
H = parsed_args["H"]
Stretch = parsed_args["Stretch"]
StretchType = parsed_args["StretchType"]
Lx = parsed_args["Lx"]
Ly = parsed_args["Ly"]
x0 = parsed_args["x0"]
# FE Method
y0 = parsed_args["y0"]
OrdPoly = parsed_args["OrdPoly"]
MetricType = parsed_args["MetricType"]
PressureGradient = parsed_args["PressureGradient"]
VelocityFrame = parsed_args["VelocityFrame"]
OutputType = parsed_args["OutputType"]
OutputCompression = parsed_args["OutputCompression"]
# Viscosity
HyperVisc = parsed_args["HyperVisc"]
HyperDCurl = parsed_args["HyperDCurl"]
HyperDGrad = parsed_args["HyperDGrad"]
HyperDDiv = parsed_args["HyperDDiv"]
# Output
OrdPrint = parsed_args["OrdPrint"]
# 0: print with the polynomial order (the interpolation in FE and the vtk cells must agree)
if OrdPrint == 0
  OrdPrint = OrdPoly
end
OrdPrintZ = parsed_args["OrdPrintZ"]
PrintDays = parsed_args["PrintDays"]
PrintHours = parsed_args["PrintHours"]
PrintMinutes = parsed_args["PrintMinutes"]
PrintSeconds = parsed_args["PrintSeconds"]
PrintTime = parsed_args["PrintTime"]
PrintStartTime = parsed_args["PrintStartTime"]
vtkFileName = parsed_args["vtkFileName"]
Flat = parsed_args["Flat"]
# Device
Device = parsed_args["Device"]
GPUType = parsed_args["GPUType"]
FloatTypeBackend = parsed_args["FloatTypeBackend"]
NumberThreadGPU = parsed_args["NumberThreadGPU"]
NumberThreadTriGPU = parsed_args["NumberThreadTriGPU"]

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
#    AMDGPU.allowscalar(false)
  elseif JuliaGPU == "Metal"
    backend = MetalBackend()
    Metal.allowscalar(false)
#  elseif JuliaGPU == "oneAPI"
#    backend = oneAPIBackend()
#    oneAPI.allowscalar(false)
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
# override problem parameters, e.g. CGPARAM="uAmp=5,zc=1000"
if haskey(ENV,"CGPARAM")
  Param = Examples.SetParameters(Param,ENV["CGPARAM"])
end

KernelAbstractions.synchronize(backend)

OrdPolyZ=1
Parallel = true

# Physical parameters
Phys = DyCore.PhysParameters{FTB}(;ScaleFactor)

#ModelParameters
Model = DyCore.ModelStruct{FTB}()

# Initial conditions
Model.NumV=NumV
Model.NumTr=NumTr
Model.NumThermo = 4
Model.NumAux = NumAux
if State == "MoistInternalEnergy" || State == "MoistTotalEnergy"
  Model.NumThermo +=2
elseif State == "IceInternalEnergy"
  Model.NumThermo +=3
end  
Model.NumAux = Model.NumThermo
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
Model.HorLimitType = HorLimitType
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
Model.SurfaceFluxMom = SurfaceFluxMom
Model.SurfaceRobin = parsed_args["SurfaceRobin"]
Model.TracerOnly = parsed_args["TracerOnly"]
Model.Thermo = Thermo
Model.Curl = Curl
Model.Stretch = Stretch
Model.StretchType = StretchType
Model.dzBottom = dzBottom
Model.dzTop = dzTop
Model.State = State
Model.ModelType = ModelType
Model.MetricType = FiniteElements.MetricDifferentiation(MetricType,FiniteElements.SingleDifferentiation())
Model.PressureGradient = PressureGradient
if VelocityFrame == "Spherical"
  Model.VelocityFrame = Models.SphericalFrame()
elseif VelocityFrame == "Cartesian"
# third Cartesian component of the tangential velocity behind rho theta, the tracers follow NumV
  NumV >= 6 || throw(ArgumentError("VelocityFrame Cartesian needs NumV >= 6 (uz at position 6)"))
  Model.uzPos = 6
  Model.VelocityFrame = Models.CartesianFrame(Model.uzPos)
else
  throw(ArgumentError("unknown VelocityFrame $VelocityFrame, use Spherical or Cartesian"))
end
if HyperVisc == 0
  Model.HyperVisc = CGSEM.HyperViscosity(nPanel)  
end  
if HyperDCurl == 0
  Model.HyperDCurl = CGSEM.HyperViscosity(nPanel)
else
  Model.HyperDCurl = HyperDCurl  
end
if HyperDGrad == 0
  Model.HyperDGrad = CGSEM.HyperViscosity(nPanel)
else
  Model.HyperDGrad = HyperDGrad   
end
if HyperDDiv == 0
  Model.HyperDDiv = CGSEM.HyperViscosity(nPanel)
else
  Model.HyperDDiv = HyperDDiv  
end

if VelocityForm == "Spherical"
   VelForm = Examples.VelocityS()
elseif VelocityForm == "Cartesian"
   VelForm = Examples.VelocityC()
end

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
  if BoundaryWE == "Open"
    # one ghost element column east of the outflow x0 + Lx, see CGSEM.OpenBoundary
    xOut = x0 + Lx
    Lx = Lx * (nx + 1) / nx
    nx = nx + 1
  end
  Grid, CellToProc = Grids.InitGridCart(backend,FTB,OrdPoly,nx,ny,Lx,Ly,x0,y0,Boundary,nz,Model,ParallelCom)
else  
  ns=50
  if RadEarth == 0.0
    RadEarth = Phys.RadEarth
    if ScaleFactor != 0.0
      RadEarth = RadEarth / ScaleFactor
    end
  end
  Grid, CellToProc = Grids.InitGridSphere(backend,FTB,OrdPoly,nz,nPanel,RefineLevel,ns,nLon,nLat,LatB,
    GridType,Decomp,RadEarth,Model,ParallelCom;Discretization=Discretization)
  Topography = (TopoS=TopoS,H=H,Rad=RadEarth)
end  


#Topography
if TopoS == "AgnesiHill" || TopoS == "AgnesiCartX"
  # Witch of Agnesi in x: centre P1, half width P2, height P3
  TopoProfile = Examples.AgnesiHill{FTB}(x0C=FTB(P1),aC=FTB(P2),hC=FTB(P3))()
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
if GridForm == "Cartesian" && BoundaryWE == "Open"
  # topography mirrored at the outflow in the ghost elements, like the data
  TopoProfileIn = TopoProfile
  TopoProfile = X -> X[1] > xOut ? TopoProfileIn([2 * xOut - X[1],X[2],X[3]]) : TopoProfileIn(X)
end

Grid.AdaptGrid = Grids.AdaptGrid(FTB,AdaptGridType,FTB(H))

if GridForm == "Cartesian"
  if ParallelCom.Proc == 1  
    @show "InitCart"
  end  
  Trans = Grids.TransCartX!
  (CG, Metric, Exchange, Global) = DyCore.InitCart(backend,FTB,OrdPoly,OrdPolyZ,OrdPrint,H,
    Topography,Model,Phys,TopoProfile,CellToProc,Grid,ParallelCom)
else  
  if ParallelCom.Proc == 1  
    @show "InitSphere"
  end  
  Trans = Grids.TransSphereX!
  (CG, Metric, Exchange, Global) = DyCore.InitSphere(backend,FTB,OrdPoly,OrdPolyZ,OrdPrint,H,Topography,Model,
    Phys,TopoProfile,CellToProc,Grid,ParallelCom)
end  

# Initial values
Examples.InitialProfile!(backend,FTB,Model,Problem,Param,Phys,VelForm)
U = Examples.InitialConditions(backend,FTB,CG,Metric,Exchange,Phys,Global,Model.InitialProfile,Param)

if Forcing
  pAuxPos > 0 || error("Forcing needs the pressure in the auxiliary fields, set pAuxPos=1")
  # moist Held-Suarez: the forcing of Thatcher and Jablonowski (2016) from InitialProfile! with the
  # temperature of the moist pressure law (Aux[2]), as in DriverDG; the dry forcing would relax
  # the virtual temperature p / (rho Rd)
  if !((Problem == "HeldSuarezMoistSphere" || Problem == "HeldSuarezMoistSphereOro" ||
    Problem == "HeldSuarezMoistCart") && State == "Moist")
    Model.Force = Sources.HeldSuarezDryForcing()(Param,Model.RhoPos,Model.uPos,Model.vPos,
      Model.wPos,Model.RhoThPos,Model.pAuxPos,Examples.VelocityS())
  end
end

#Coriolis, in the Cartesian velocity frame as Cartesian vectors
CorFrame = Model.VelocityFrame isa Models.CartesianFrame ? (Model.VelocityFrame,) : ()
if Coriolis
  if CoriolisType == "Shallow"
    CoriolisFun = Sources.CoriolisShallow()(Phys,CorFrame...)
    Model.CoriolisFun = CoriolisFun
  elseif CoriolisType == "Deep" || CoriolisType == "NonTraditional"
    CoriolisFun = Sources.CoriolisNonTraditional()(Phys,CorFrame...)
    Model.CoriolisFun = CoriolisFun
  elseif CoriolisType == "FPlane"
    CoriolisFun = Sources.FPlane()(Param,Phys,CorFrame...)
    Model.CoriolisFun = CoriolisFun
  else
    CoriolisFun = Sources.CoriolisNo()(CorFrame...)
    Model.CoriolisFun = CoriolisFun
  end
else
  CoriolisFun = Sources.CoriolisNo()(CorFrame...)
  Model.CoriolisFun = CoriolisFun
end

#Buoyancy
if Buoyancy
  if Equation == "CompressibleShallow"
    GravitationFun = Sources.GravitationShallow()(Phys)
    Model.GravitationFun = GravitationFun
  elseif Equation == "CompressibleDeep"
    GravitationFun = Sources.GravitationDeep()(Phys)
    Model.GravitationFun = GravitationFun
  else
    GravitationFun = Sources.GravitationNo()()
    Model.GravitationFun = GravitationFun
  end
else
  GravitationFun = Sources.GravitationNo()()
  Model.GravitationFun = GravitationFun
end

# Pressure
if State == "Dry"
  Pressure, dPresdRhoTh, dPresdRho = Models.Dry()(Phys)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State == "DryInternalEnergy"
  Pressure, dPresdRhoTh, dPresdRho = Models.DryInternalEnergy()(Phys)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State == "DryTotalEnergy"
  Pressure, dPresdRhoTh, dPresdRho = Models.DryTotalEnergy()(Phys)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State == "Moist"
  Pressure, dPresdRhoTh, dPresdRho = Models.Moist()(Phys,Model.RhoPos,Model.RhoThPos,
    Model.RhoVPos,Model.RhoCPos)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State == "MoistInternalEnergy"
  if Model.RhoTPos > 0
    Pressure, dPresdRhoTh, dPresdRho = Models.MoistInternalEnergy()(Phys,Model.RhoPos,Model.RhoThPos,
      Model.RhoTPos)
  elseif Model.RhoVPos > 0  
    Pressure, dPresdRhoTh, dPresdRho = Models.MoistInternalEnergy()(Phys,Model.RhoPos,Model.RhoThPos,
      Model.RhoVPos,Model.RhoCPos)
  end  
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State == "MoistTotalEnergy"
  Pressure, dPresdRhoTh, dPresdRho = Models.MoistTotalEnergy()(Phys,Model.RhoPos,Model.RhoThPos,
    Model.RhoTPos)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
  Model.dPresdRho = dPresdRho
elseif State == "IceInternalEnergy"
  Pressure, dPresdRhoTh = Models.IceInternalEnergy()(Phys,Model.RhoPos,Model.RhoThPos,
    Model.RhoTPos)
  Model.Pressure = Pressure
  Model.dPresdRhoTh = dPresdRhoTh
elseif State == "ShallowWater"
  Pressure = Models.ShallowWaterState()(Phys)
  Model.Pressure = Pressure
else
  error("State = $State is not available, choose Dry, DryInternalEnergy, DryTotalEnergy, Moist, MoistInternalEnergy, MoistTotalEnergy, IceInternalEnergy or ShallowWater")
end

#Microphysics
if Microphysics && TypeMicrophysics == "Adjustment"
  # saturation adjustment after every step instead of a tendency, see CGSEM.Condensation
  Model.Microphysics = false
  Model.Condensation = CGSEM.Condensation(backend,FTB,CG.NumG,Phys,dtau)
elseif Microphysics
  if TypeMicrophysics == "SimpleMicrophysicsPot"
    MicrophysicsSource  = Models.SimpleMicrophysicsPot()(Phys,Model.RhoPos,Model.RhoThPos,
      Model.RhoVPos,Model.RhoCPos,Model.RelCloud,Model.Rain)
    Model.MicrophysicsSource = MicrophysicsSource
  elseif TypeMicrophysics == "SimpleMicrophysicsIE"
    MicrophysicsSource  = Models.SimpleMicrophysicsPot()(Phys,Model.RhoPos,Model.RhoThPos,
      Model.RhoVPos,Model.RhoCPos,Model.RelCloud,Model.Rain)
    Model.MicrophysicsSource = MicrophysicsSource
  elseif TypeMicrophysics == "OneMomentMicrophysicsMoistEquil"
    T_TPos = 2
    T_RhoVPos = 5
    T_RhoCPos = 6
    MicrophysicsSource, SedimentationSource = Models.OneMomentMicrophysicsMoistEquil()(Phys,
      Model.RhoPos,Model.RhoThPos,Model.RhoTPos,Model.RhoRPos,T_TPos,T_RhoVPos,T_RhoCPos,Grid.nz)
    Model.MicrophysicsSource = MicrophysicsSource
    Model.SedimentationSource = SedimentationSource
  else
    error("TypeMicrophysics = $TypeMicrophysics is not available, choose SimpleMicrophysicsPot, SimpleMicrophysicsIE, OneMomentMicrophysicsMoistEquil or Adjustment")
  end
end

if BoundaryWE == "Open"
  Model.LateralBC = CGSEM.OpenBoundary(backend,CG,Metric,U,xOut)
end

# Surface flux
if Model.SurfaceFlux || Model.SurfaceFluxMom || Model.VerticalDiffusion || Model.VerticalDiffusionMom
# SurfaceValues
  Global.SurfaceData = Surfaces.SurfaceData{FTB}(backend,CG.NumG)
  Global.LandUseData = Surfaces.LandUseData{FTB}(backend,CG.NumG;z0M=z0M,z0H=z0H)
  @. Global.LandUseData.LandClass = LandClass
  if Problem == "RotorCart"
    # free slip upstream of DragX0, linear transition to no slip at DragX1
    # x of the lowest node of every column (Metric.xS holds lon/lat)
    XH = Array(Metric.X)
    GlobH = Array(CG.Glob)
    DragFacH = ones(FTB,CG.NumG)
    for IF in axes(GlobH,2), ID in axes(GlobH,1)
      DragFacH[GlobH[ID,IF]] = clamp((XH[ID,1,1,1,IF] - Param.DragX0) / (Param.DragX1 - Param.DragX0), 0, 1)
    end
    copyto!(Global.LandUseData.DragFac, DragFacH)
  end
  if Problem == "HeldSuarezMoistSphere" || Problem == "BaroWaveMoistSphere" || Problem == "FriersonSphere"
    SurfaceValues = Surfaces.HeldSuarezMoistSurface()(Phys,Param,Model.uPos,Model.vPos,Model.wPos)  
    Model.SurfaceValues = SurfaceValues
  else
    SurfaceValues = Surfaces.DefaultSurface()(Phys,Param,Model.uPos,Model.vPos,Model.wPos)  
    Model.SurfaceValues = SurfaceValues
  end
end  
# SurfaceFlux
if Model.SurfaceFlux || Model.VerticalDiffusion || Model.SurfaceFluxMom || Model.VerticalDiffusionMom
  if SurfaceScheme == ""
    error("SurfaceFlux, VerticalDiffusion, SurfaceFluxMom or VerticalDiffusionMom need a SurfaceScheme, choose MOST or Bulk")
  elseif SurfaceScheme == "MOST"
    @show "SurfaceScheme MOST"
    SurfaceFluxValues = Surfaces.MOSurfaceFlux()(Surfaces.Businger{FTB}(),Phys,Model.RhoPos,Model.uPos,
      Model.vPos,Model.wPos,Model.RhoThPos,Global.LandUseData.z0M,Global.LandUseData.z0H;
      Gustiness=FTB(Gustiness))
    Model.SurfaceFluxValues = SurfaceFluxValues
  elseif SurfaceScheme == "Bulk"
    Model.SurfaceFluxValues = Surfaces.BulkSurfaceFlux()(Model.uPos,Model.vPos,Model.wPos;CE=BulkCE)
  end
end
if Model.SurfaceFlux
  if RhoVPos > 0 && Model.TracerOnly
    # only the tracer at RhoVPos gets the surface flux (transport test)
    Model.SurfaceFluxRhs = Surfaces.SurfaceFluxTracer(Model.RhoVPos)
  elseif RhoVPos > 0 && State == "Moist"
    Model.SurfaceFluxRhs = Surfaces.SurfaceFlux(Phys,Param,Model.RhoThPos,Model.RhoPos,Model.RhoVPos)
  elseif RhoVPos > 0
    # dry state with RhoVPos: passive tracer at RhoVPos (no feedback on mass and theta)
    Model.SurfaceFluxRhs = Surfaces.SurfaceFluxPassive(Phys,Param,Model.RhoThPos,Model.RhoPos,Model.RhoVPos)
  else
    Model.SurfaceFluxRhs = Surfaces.SurfaceFlux(Phys,Param,Model.RhoThPos,Model.RhoPos)
  end  
end

#Vertical Diffusion
if Model.VerticalDiffusion || Model.VerticalDiffusionMom
  if Model.Turbulence
    # the TKE kernel writes the eddy diffusivity itself
    Model.Eddy = Surfaces.TkeKoefficient()(Param,Phys,Model.TkePos,Model.RhoPos)
  elseif KConst > 0
    Model.Eddy = Surfaces.ConstKoefficient()(KConst)
  elseif EddyScheme == "Bulk"
    Model.Eddy = Surfaces.BulkKoefficient()(Param,Phys,parsed_args["EddyZa"])
  else
    Model.Eddy = Surfaces.SimpleKoefficient()(Param,Phys,parsed_args["EddyZa"])
  end
end

#Turbulence
if Model.Turbulence
  Model.TurbulenceSource = Models.TKEModel{FTB}(LMax=FTB(MixingLength))
end
# Damping
if Damping
  Damp = Sources.DampingW()(FTB(H),FTB(StrideDamp),FTB(Relax),
    Model.uPos,Model.vPos,Model.wPos,VelForm,Grid.Form;RelaxH=FTB(RelaxH))
  Model.Damp = Damp
  Model.DampIzStart = Sources.DampingIzStart(Metric.zP,H,StrideDamp)
end  

CGSEM.CheckVelocityFrame(Model,Model.VelocityFrame)

# Output
Global.Output.vtk=0
Global.Output.Flat = Flat
Global.Output.H = H
if ModelType == "VectorInvariant" || ModelType == "Advection"
  if State == "Dry" || State == "DryInternalEnergy" || State == "DryTotalEnergy"
    Global.Output.cNames = [
      "Rho",
      "u",
      "v",
      "wB",
      "Th",
      "Pres",
      ]
    if TkePos > 0
      push!(Global.Output.cNames,"Tke")
    end
    if VerticalDiffusion
      push!(Global.Output.cNames,"DiffKoeff")
    end
  elseif State == "ShallowWater" 
    Global.Output.cNames = [
      "Rho",
      "u",
      "v",
      ]
  elseif State == "Moist" || State == "MoistInternalEnergy" || State == "MoistTotalEnergy" || State == "IceInternalEnergy"
    Global.Output.cNames = [
      "Rho",
      "u",
      "v",
      "wB",
      "Th",
#     "ThE",
      "Pres",
      ]
    if TkePos > 0
      push!(Global.Output.cNames,"Tke")
    end
    if RhoVPos > 0
      push!(Global.Output.cNames,"qV")
    end
    if RhoTPos > 0
      push!(Global.Output.cNames,"qT")
    end
    if RhoCPos > 0
      push!(Global.Output.cNames,"qC")
    end
    if VerticalDiffusion
      push!(Global.Output.cNames,"DiffKoeff")
    end
  end    
elseif ModelType == "Conservative"
  Global.Output.cNames = [
    "Rho",
    "Rhou",
    "Rhov",
    "Rhow",
    "Th",
    ]
end

Global.Output.PrintDays = PrintDays
Global.Output.PrintHours = PrintHours
Global.Output.PrintMinutes = PrintMinutes
Global.Output.PrintSeconds = PrintSeconds
Global.Output.PrintTime = PrintTime
Global.Output.PrintStartTime = PrintStartTime
Global.Output.OrdPrintZ = OrdPrintZ
if OrdPrint == 0
  Global.Output.OrdPrint = CG.OrdPoly
else  
  Global.Output.OrdPrint = OrdPrint
end 
Global.Output.vtkFileName = vtkFileName
Global.Output.StartAverageDays = parsed_args["StartAverageDays"]
if parsed_args["ZonalMeanHours"] > 0
  Model.ZonalMean = Statistics.ZonalMeanStruct(Metric,nz,parsed_args["ZonalMeanHours"],
    parsed_args["StartAverageDays"],vtkFileName * "_zonal";Mask=CG.MasterSlave)
end
if parsed_args["WaterBudgetHours"] > 0
  Model.WaterBudget = Statistics.WaterBudgetStruct(Metric,nz,parsed_args["WaterBudgetHours"],
    vtkFileName * "_budget.txt";append=!isempty(parsed_args["RestartRead"]),Mask=CG.MasterSlave)
end
# restart (Documentation/RestartPlan.md)
Global.Output.RestartTime = 3600 * parsed_args["RestartHours"]
Global.Output.RestartDir = isempty(parsed_args["RestartDir"]) ? vtkFileName * "_restart" : parsed_args["RestartDir"]
Global.Output.RestartKeep = parsed_args["RestartKeep"]
Global.Output.RestartWallMargin = parsed_args["RestartWallMargin"]
Global.TimeStepper.EndTime = 86400 * parsed_args["EndDays"]
Global.Output.OutputType = OutputType
Global.Output.OutputCompression = OutputCompression
Global.vtkCache = Outputs.vtkStruct{FTB}(backend,Global.Output.OrdPrint,Global.Output.OrdPrintZ,Trans,CG,Metric,Global)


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
if ModelType == "VectorInvariant" || ModelType == "Advection"
  DiscType = Val(:VectorInvariant)
elseif ModelType == "Conservative"
  DiscType = Val(:Conservative)
end

Global.ParallelCom.NumberThreadGPU = NumberThreadGPU
Global.ParallelCom.NumberThreadTriGPU = NumberThreadTriGPU
if JuliaGPU == "Metal"
  Global.ParallelCom.NumberThreadGPU = NumberThreadGPU / 2
  Global.ParallelCom.NumberThreadTriGPU = NumberThreadTriGPU / 2
end  
nT = max(7 + NumTr, NumV + NumTr)
# hyperviscosity cache of the Cartesian velocity frame
if Model.VelocityFrame isa Models.CartesianFrame
  nT += 2
end
Parallels.InitExchangeData3D(backend,FTB,1,nz,nT,Exchange)

if IntMethod == "Rosenbrock" || IntMethod == "RosenbrockSSP" || IntMethod == "RosenbrockAMD"
  MethodInt = Integration.RosenbrockMethod{FTB}(Table)
# O,MethodInt = IMEXRosenbrock.FindRosenbrockMethod()
  Fcn = (CGSEM.Fcn!,)
  dt = (dtau,)
elseif IntMethod == "RungeKuttaEx" || IntMethod == "RungeKutta"
  MethodInt = Integration.RungeKuttaExMethod{FTB}(Table)
  Fcn = (CGSEM.Fcn!,)
  dt = dtau
end  
if !isempty(parsed_args["RestartRead"])
  Outputs.RestartReadState!(parsed_args["RestartRead"],U,CG,Grid,Global)
end
Integration.TimeStepper(MethodInt,dt,U,Fcn,CGSEM.JacGPU!,CG,Exchange,Metric,
    Trans,Phys,Param,Grid,Global,Grid.Type,Model.Equation)

#TimeStepper(IntMethod,dt,U,Fcn,Jac,FE,Exchange,Metric,Trans,Phys,Param,Grid,
#  Global,ElemType::Grids.ElementType,VelForm)

#Integration.TimeStepper(U,CGSEM.Fcn!,CGSEM.JacGPU!,
#  Trans,CG,Metric,Phys,Exchange,Global,Param,Model.Equation)


