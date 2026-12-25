mutable struct TimeStepperStruct{FT<:AbstractFloat}
  IntMethod::String
  Table::String
  dtau::Float64
  dtauStage::Float64
  SimDays::Int
  SimHours::Int
  SimMinutes::Int
  SimSeconds::Int
  SimTime::Float64
  # start time [s], the end time of the last call after TimeStepper (restart, chunks)
  StartTime::Float64
  # end time [s] of the whole run (--EndDays, 0: none), a chain of jobs continues until then
  EndTime::Float64
  # the last call stopped before the end of the Slurm job
  WallStop::Bool
  CompensatedSum::Bool
  ROS::Integration.RosenbrockMethod{FT}
  LinIMEX::Integration.LinIMEXMethod{FT}
  IMEX::Integration.IMEXDirkMethod{FT}
  MIS::Integration.MISMethod{FT}
  RK::Integration.RungeKuttaExMethod
  SSP::Integration.SSPRungeKuttaStruct
end
function TimeStepperStruct{FT}(backend) where FT<:AbstractFloat
  IntMethod = ""
  Table = ""
  dtau  = 0.0
  dtauStage  = 0.0
  SimDays = 0
  SimHours = 0
  SimMinutes = 0
  SimSeconds = 0
  SimTime = 0.0
  StartTime = 0.0
  EndTime = 0.0
  WallStop = false
  CompensatedSum = false
  ROS=Integration.RosenbrockMethod{FT}()
  LinIMEX=Integration.LinIMEXMethod{FT}()
  IMEX=Integration.IMEXDirkMethod{FT}()
  MIS = Integration.MISMethod{FT}()
  RK=Integration.RungeKuttaExMethod{FT}()
  SSP=Integration.SSPRungeKuttaMethod()
  return TimeStepperStruct(
    IntMethod,
    Table,
    dtau,
    dtauStage,
    SimDays,
    SimHours,
    SimMinutes,
    SimSeconds,
    SimTime,
    StartTime,
    EndTime,
    WallStop,
    CompensatedSum,
    ROS,
    LinIMEX,
    IMEX,
    MIS,
    RK,
    SSP,
  )  
end

mutable struct OutputStruct
  vtk::Int
  vtkFileName::String
  hdf5FileName::String
  Flat::Bool
  cNames::Array{String, 1}
  nPanel::Int
  nIter::Int
  PrintDays::Int
  PrintHours::Int
  PrintMinutes::Int
  PrintSeconds::Int
  PrintTime::Float64
  PrintStartTime::Float64
  StartAverageDays::Int
  PrintInt::Int
  PrintStartInt::Int
  RadPrint::Float64
  H::Float64
  OrdPrint::Int
  OrdPrintZ::Int
  dTol::Float64
  OutputType::String
  OutputCompression::String
  Writer::Any
  # restart (Outputs.RestartWriteState): interval [s] (0: none), directory, number of restarts
  # kept, restart and stop when less than RestartWallMargin [s] are left in the Slurm job
  RestartTime::Float64
  RestartDir::String
  RestartKeep::Int
  RestartWallMargin::Float64
  # restart the run was started from, its time average is read by the first TimeStepper call
  RestartFile::String
end
function OutputStruct()
  vtk=0
  vtkFileName=""
  hdf5FileName=""
  Flat=false
  cNames=[]
  nPanel=1
  nIter = 0
  PrintDays = 0
  PrintHours = 0
  PrintMinutes = 0
  PrintSeconds = 0
  PrintTime = 0
  PrintStartTime = 0
  StartAverageDays = -1
  PrintInt = 0
  PrintStartInt = 0
  RadPrint=1000.0
  H=1000.0
  OrdPrint=1
  OrdPrintZ=1
  dTol=1.e-8
  OutputType="VTK"
  OutputCompression="lz4"
  Writer=nothing
  RestartTime = 0.0
  RestartDir = ""
  RestartKeep = 2
  RestartWallMargin = 600.0
  RestartFile = ""
  return OutputStruct(
  vtk,
  vtkFileName,
  hdf5FileName,
  Flat,
  cNames,
  nPanel,
  nIter,
  PrintDays,
  PrintHours,
  PrintMinutes,
  PrintSeconds,
  PrintTime,
  PrintStartTime,
  StartAverageDays,
  PrintInt,
  PrintStartInt,
  RadPrint,
  H,
  OrdPrint,
  OrdPrintZ,
  dTol,
  OutputType,
  OutputCompression,
  Writer,
  RestartTime,
  RestartDir,
  RestartKeep,
  RestartWallMargin,
  RestartFile,
  )
end  

struct PhysParameters{FT<:AbstractFloat}
  RadEarth::FT 
  Grav::FT 
  Cpd::FT
  Cvd::FT
  Cpv::FT
  Cvv::FT
  Cpl::FT
  Cpi::FT
  Rd::FT
  Rv::FT
  L0V::FT
  L0S::FT
  L0F::FT
  p0::FT
  Rho0::FT
  Gamma::FT
  kappa::FT
  Omega::FT
  T0::FT
  T00::FT
  Cd::FT # Dissipation Koefficient
  PrTke::FT # Prandtl number for Tke
  Karm::FT
  cS::FT
  invcS::FT
end
function PhysParameters{FT}(;ScaleFactor=FT(1)) where FT<:AbstractFloat
  RadEarth::FT = 6.37122e+6
  Grav::FT =  9.80616
  Cpd::FT = 1004.0
  Cvd::FT = 717.0
  Cpv::FT = 1885.0
  Cvv::FT = 1424.0
  Cpl::FT = 4186.0
  Cpi::FT = 2110.0
  Rd::FT = Cpd - Cvd
  Rv::FT = Cpv - Cvv
# L00 = 2.5000e6 + (Cpl - Cpv) * 273.15
  L0V::FT =  2.5000e6 # 2500800 
  L0S::FT =  2.834e6
  L0F::FT =  L0S - L0V
  p0::FT = 1.0e5
  Rho0::FT = 1.41e0
  Gamma::FT = Cpd / Cvd
  kappa::FT = Rd / Cpd
  Omega::FT = 2 * pi / 24.0 / 3600.0 * ScaleFactor
  T0::FT = 273.15
  T00::FT = 273.15 -35.0
  Cd::FT = 0.125
  PrTke::FT = 1.0
  Karm::FT = 0.4
  cS::FT = 360
  invcS::FT = 1 / 360
 return PhysParameters{FT}(
  RadEarth,
  Grav,
  Cpd,
  Cvd,
  Cpv,
  Cvv,
  Cpl,
  Cpi,
  Rd,
  Rv,
  L0V,
  L0S,
  L0F,
  p0,
  Rho0,
  Gamma,
  kappa,
  Omega,
  T0,
  T00,
  Cd,
  PrTke,
  Karm,
  cS,
  invcS,
  )
end 

mutable struct ParallelComStruct
  Proc::Int
  ProcNumber::Int
  NumberThreadGPU::Int
  NumberThreadTriGPU::Int
end  
function ParallelComStruct()
  Proc = 1
  ProcNumber = 1
  NumberThreadGPU = 256
  NumberThreadTriGPU = 32
  return ParallelComStruct(
    Proc,
    ProcNumber,
    NumberThreadGPU,
    NumberThreadTriGPU,
  )
end  

Base.@kwdef mutable struct ModelStruct{FT}
  Problem::String
  Discretization::String
  Dimension::Int
  Profile::Bool
  ProfRho::String
  ProfTheta::String
  ProfTr::String
  ProfVel::String
  ProfVelGeo::String
  ProfVelW::String
  ProfpBGrd::String
  ProfRhoBGrd::String
  ProfTest::String
  RhoPos::Int
  uPos::Int
  vPos::Int
  wPos::Int
  uzPos::Int
  RhoThPos::Int
  RhoTPos::Int
  RhoVPos::Int
  RhoCPos::Int
  TAuxPos::Int
  RhoIPos::Int
  RhoRPos::Int
  TkePos::Int
  TrPos::Int
  EDMFPos::Int
  RhoEDMFPos::Int
  wEDMFPos::Int
  ThEDMFPos::Int
  pAuxPos::Int
  GPAuxPos::Int
  ThAuxPos::Int
  NumV::Int
  NumAux::Int
  NumTr::Int
  NumThermo::Int
  Equation::Models.EquationType
  Thermo::String
  ModelType::String
  Source::Bool
  Forcing::Bool
  Damping::Bool
  Geos::Bool
  Relax::FT
  StrideDamp::FT
  DampIzStart::Int
  Coriolis::Bool
  CoriolisType::String
  Buoyancy::Bool
  Turbulence::Bool
  EDMF::Bool
  NDEDMF::Int
  RefProfile::Bool
  HyperVisc::Bool
  HyperDCurl::FT
  HyperDGrad::FT
  HyperDRhoDiv::FT
  HyperDDiv::FT
  HyperDDivW::FT
  Upwind::Bool
  HorLimit::Bool
  HorLimitType::String
  Microphysics::Bool
  Sedimentation::Bool
  TypeMicrophysics::String
  RelCloud::FT
  Rain::FT
  JacVerticalDiffusion::Bool
  JacVerticalAdvection::Bool
  VerticalDiffusion::Bool
  VerticalDiffusionMom::Bool
  SurfaceFlux::Bool
  SurfaceFluxMom::Bool
  SurfaceRobin::Bool
  DiffusionTensor::String
  Smagorinsky::Bool
  SmagorinskyCs::FT
  SmagorinskyS0::FT
  SmagorinskyDh::FT
  HyperDDG::FT
  ImplicitVerticalAdvection::Bool
  Radiation::String
  RadiationParam::Any
  TracerOnly::Bool
  Deep::Bool
  Curl::Bool
  Stretch::Bool
  StretchType::String
  dzBottom::FT
  dzTop::FT
  LateralBC::Any
  ZonalMean::Any
  WaterBudget::Any
  Condensation::Any
  State::String
  InitialProfile::Any
  Eddy::Any
  Force::Any
  Damp::Any
  Pressure::Any
  GeoPotential::Any
  RiemannSolver::Any
  RiemannSolverLin::Any
  NonConservativeFlux::Any
  Flux::Any
  FluxAverageH::Any
  FluxAverageV::Any
  FluxLin::Any
  BuoyancyFun::Any
  dPresdRhoTh::Any
  dPresdRho::Any
  CoriolisFun::Any
  GravitationFun::Any
  MicrophysicsSource::Any
  SedimentationSource::Any
  TurbulenceSource::Any
  SurfaceFluxRhs::Any
  SurfaceValues::Any
  SurfaceFluxValues::Any
  MetricType::FiniteElements.MetricDifferentiation
  HEVISolver::String
  JacTE::String
  ThetaMeanDG::String
  PressureGradient::String
  VelocityFrame::Models.VelocityFrame
  SoundSpeedDG::String
end

function ModelStruct{FT}() where FT <:AbstractFloat
  Problem = ""
  Discretization = "CG"
  Dimension = 3
  Profile = false
  ProfRho = ""
  ProfTheta = ""
  ProfTr = ""
  ProfVel = ""
  ProfVelGeo = ""
  ProfVelW = ""
  ProfpBGrd = ""
  ProfRhoBGrd = ""
  ProfTest = ""
  RhoPos = 0
  uPos = 0
  vPos = 0
  wPos = 0
  uzPos = 0
  RhoThPos = 0
  RhoTPos = 0
  RhoVPos = 0
  RhoCPos = 0
  TAuxPos = 0
  RhoIPos = 0
  RhoRPos = 0
  TkePos = 0
  TrPos = 0
  EDMFPos = 0
  RhoEDMFPos = 0
  wEDMFPos = 0
  ThEDMFPos = 0
  pAuxPos = 0
  GPAuxPos = 0
  ThAuxPos = 0
  NumV = 0
  NumAux = 0
  NumTr = 0
  NumThermo = 0
  Equation = Models.CompressibleShallow()
  Thermo = ""
  ModelType = "VectorInvariant"
  Source = false
  Forcing = false
  Damping = false
  Geos = false
  Relax = 0.0
  StrideDamp = 0.0
  DampIzStart = 1
  Coriolis = false
  CoriolisType = ""
  Buoyancy = true
  Turbulence = false
  EDMF = false
  NDEDMF = 0
  RefProfile = false
  HyperVisc = false
  HyperDCurl = 0.0
  HyperDGrad = 0.0
  HyperDRhoDiv = 0.0
  HyperDDiv = 0.0
  HyperDDivW = 0.0
  Upwind = false
  HorLimit = false
  HorLimitType = "Secant"
  Microphysics = false
  Sedimentation = false
  TypeMicrophysics = ""
  RelCloud = 0.0
  Rain = 0.0
  JacVerticalDiffusion = false
  JacVerticalAdvection = false
  VerticalDiffusion = false
  VerticalDiffusionMom = false
  SurfaceFlux = false
  SurfaceFluxMom = false
  SurfaceRobin = false
  DiffusionTensor = "none"
  # DGSEM Smagorinsky-Lilly (--Smagorinsky), Dh the horizontal node spacing
  Smagorinsky = false
  SmagorinskyCs = FT(0.2)
  SmagorinskyS0 = FT(0)
  SmagorinskyDh = FT(0)
  # DGSEM horizontal hyperviscosity [m^4/s] (--HyperDDG)
  HyperDDG = FT(0)
  # DGSEM vertical advection in the AMF column factor (--ImplicitVerticalAdvection)
  ImplicitVerticalAdvection = false
  Radiation = "none"
  RadiationParam = nothing
  TracerOnly = false
  Deep = false
  Curl = true
  Stretch = false
  StretchType = ""
  dzBottom = 30.0
  dzTop = 1500.0
  LateralBC = nothing
  ZonalMean = nothing
  WaterBudget = nothing
  Condensation = nothing
  State = ""
  InitialProfile = ""
  Eddy = ""
  Force = ""
  Damp = ""
  Pressure = ""
  GeoPotential = ""
  RiemannSolver = ""
  RiemannSolverLin = ""
  NonConservativeFlux = ""
  Flux = ""
  FluxAverageH = ""
  FluxAverageV = ""
  FluxLin = ""
  BuoyancyFun = ""
  dPresdRhoTh = ""
  dPresdRho = ""
  CoriolisFun = ""
  GravitationFun = ""
  MicrophysicsSource = ""
  SedimentationSource = ""
  TurbulenceSource = ""
  SurfaceFluxRhs = ""
  SurfaceValues = ""
  SurfaceFluxValues = ""
  MetricType = FiniteElements.SingleDifferentiation()
  HEVISolver = "HDG"
  JacTE = "ExactH"
  ThetaMeanDG = "Log"
  PressureGradient = "Standard"
  VelocityFrame = Models.SphericalFrame()
  SoundSpeedDG = "Local"
  return ModelStruct{FT}(
   Problem,
   Discretization,
   Dimension,
   Profile,
   ProfRho,
   ProfTheta,
   ProfTr,
   ProfVel,
   ProfVelGeo,
   ProfVelW,
   ProfpBGrd,
   ProfRhoBGrd,
   ProfTest,
   RhoPos,
   uPos,
   vPos,
   wPos,
   uzPos,
   RhoThPos,
   RhoTPos,
   RhoVPos,
   RhoCPos,
   TAuxPos,
   RhoIPos,
   RhoRPos,
   TkePos,
   TrPos,
   EDMFPos,
   RhoEDMFPos,
   wEDMFPos,
   ThEDMFPos,
   pAuxPos,
   GPAuxPos,
   ThAuxPos,
   NumV,
   NumAux,
   NumTr,
   NumThermo,
   Equation,
   Thermo,
   ModelType,
   Source,
   Forcing,
   Damping,
   Geos,
   Relax,
   StrideDamp,
   DampIzStart,
   Coriolis,
   CoriolisType,
   Buoyancy,
   Turbulence,
   EDMF,
   NDEDMF,
   RefProfile,
   HyperVisc,
   HyperDCurl,
   HyperDGrad,
   HyperDRhoDiv,
   HyperDDiv,
   HyperDDivW,
   Upwind,
   HorLimit,
   HorLimitType,
   Microphysics,
   Sedimentation,
   TypeMicrophysics,
   RelCloud,
   Rain,
   JacVerticalDiffusion,
   JacVerticalAdvection,
   VerticalDiffusion,
   VerticalDiffusionMom,
   SurfaceFlux,
   SurfaceFluxMom,
   SurfaceRobin,
   DiffusionTensor,
   Smagorinsky,
   SmagorinskyCs,
   SmagorinskyS0,
   SmagorinskyDh,
   HyperDDG,
   ImplicitVerticalAdvection,
   Radiation,
   RadiationParam,
   TracerOnly,
   Deep,
   Curl,
   Stretch,
   StretchType,
   dzBottom,
   dzTop,
   LateralBC,
   ZonalMean,
   WaterBudget,
   Condensation,
   State,
   InitialProfile,
   Eddy,
   Force,
   Damp,
   Pressure,
   GeoPotential,
   RiemannSolver,
   RiemannSolverLin,
   NonConservativeFlux,
   FluxAverageH,
   FluxAverageV,
   FluxLin,
   BuoyancyFun,
   Flux,
   dPresdRhoTh,
   dPresdRho,
   CoriolisFun,
   GravitationFun,
   MicrophysicsSource,
   SedimentationSource,
   TurbulenceSource,
   SurfaceFluxRhs,
   SurfaceValues,
   SurfaceFluxValues,
   MetricType,
   HEVISolver,
   JacTE,
   ThetaMeanDG,
   PressureGradient,
   VelocityFrame,
   SoundSpeedDG,
   )
end  

mutable struct GlobalStruct{FT<:AbstractFloat,
                            AT2<:AbstractArray}
  Grid::Grids.GridStruct
  Model::ModelStruct{FT}
  ParallelCom::ParallelComStruct
  TimeStepper::TimeStepperStruct
  Output::OutputStruct
  vtkCache::Outputs.vtkStruct{FT}
  SurfaceData::Surfaces.SurfaceData{FT}
  LandUseData::Surfaces.LandUseData{FT}
  latN::Array{Float64, 1}
  ThetaBGrd::AT2
  TBGrd::Array{Float64, 2}
  pBGrd::Array{Float64, 2}
  RhoBGrd::Array{Float64, 2}
  UGeo::AT2
  VGeo::AT2
end
function GlobalStruct{FT}(backend,Grid::Grids.GridStruct,
                Model::ModelStruct,
                TimeStepper::TimeStepperStruct,
                ParallelCom::ParallelComStruct,
                Output::OutputStruct,
                DoF,nz,NumV,NumTr) where FT<:AbstractFloat
  vtkCache = Outputs.vtkStruct{FT}(backend)
  latN=zeros(0)
  ThetaBGrd = KernelAbstractions.zeros(backend,FT,0,0)
  TBGrd = zeros(0,0)
  pBGrd = zeros(0,0)
  RhoBGrd = zeros(0,0)
  UGeo = KernelAbstractions.zeros(backend,FT,0,0)
  VGeo = KernelAbstractions.zeros(backend,FT,0,0)
  SurfaceData = Surfaces.SurfaceData{FT}(backend,0)
  LandUseData = Surfaces.LandUseData{FT}(backend,0)
  return GlobalStruct{FT,
                      typeof(UGeo)}(
    Grid,
    Model,
    ParallelCom,
    TimeStepper,
    Output,
    vtkCache,
    SurfaceData,
    LandUseData,
    latN,
    ThetaBGrd,
    TBGrd,
    pBGrd,
    RhoBGrd,
    UGeo,
    VGeo,
    )
end  
