function parse_commandline()
  s = ArgParseSettings()
  @add_arg_table s begin

    "--Problem"
    help = "Problem name"
    arg_type = String
    default = "Problem"

    "--Discretization"
    help = "Discretization type"
    arg_type = String
    default = "CG"

    "--Dimension"
    help = "Dimension standard 3"
    arg_type = Int
    default = 3

    "--VelocityForm"
    help = "Spherical or Cartesian velocity components"
    arg_type = String
    default = "Spherical"

    "--FluxDG"
    help = "Average flux for DG, Default: KennedyGruberGrav (Conservative), VectorInvariant (VectorInvariant)"
    arg_type = String
    default = "Default"

    "--OutputType"
    help = "Output of the CGSEM sphere fields: VTK (pvtu per output) or ADIOS2 (one BP5 file, VTX)"
    arg_type = String
    default = "VTK"
    "--OutputCompression"
    help = "Lossless Blosc2 compression of the ADIOS2 output: lz4, lz4hc, zstd (not readable by ParaView 6.1) or none"
    arg_type = String
    default = "lz4"

    "--RestartHours"
    help = "Restart (ADIOS2, Documentation/RestartPlan.md) every RestartHours hours and at the end of the run, 0: none"
    arg_type = Float64
    default = 0.0

    "--RestartDir"
    help = "Directory of the restarts, default vtkFileName * \"_restart\""
    arg_type = String
    default = ""

    "--RestartKeep"
    help = "Number of restarts kept in RestartDir"
    arg_type = Int
    default = 2

    "--RestartWallMargin"
    help = "Write a restart and stop when less than RestartWallMargin seconds are left in the Slurm job"
    arg_type = Float64
    default = 600.0

    "--EndDays"
    help = "End of the whole run [d] (0: none): SimDays etc. are cut at it, at the end the file finished is written into RestartDir (Jobs/chain.sh)"
    arg_type = Float64
    default = 0.0

    "--RestartRead"
    help = "Start from this restart (a restart_*.bp file or a restart directory, then its newest restart); SimDays etc. count from its time"
    arg_type = String
    default = ""

    "--PressureGradient"
    help = "CGSEM horizontal pressure gradient: Standard (grad p / rho) or Split (matches the split theta transport, dry)"
    arg_type = String
    default = "Standard"

    "--VelocityFrame"
    help = "CGSEM velocity: Spherical (u,v,w in the local spherical frame) or Cartesian (tangential velocity in Cartesian components at uzPos = NumV, radial w)"
    arg_type = String
    default = "Spherical"

    "--ThetaMeanDG"
    help = "Numerical theta of the vector invariant fluxes: Log (1/{{1/theta}}_log) or Arith ({{theta}})"
    arg_type = String
    default = "Log"

    "--SoundSpeedDG"
    help = "Sound speed of the vector invariant interface flux: Local ({{c}}) or Fixed (cS)"
    arg_type = String
    default = "Local"

    "--CompensatedSum"
    help = "Kahan compensated summation of the state update (Rosenbrock, RungeKuttaEx), for Float32"
    arg_type = Bool
    default = false

    "--DensityMeanDG"
    help = "Density mean in density flux and gravity term for PotTempTEC/PotTempEC (Arith, Log, Gamma)"
    arg_type = String
    default = "Arith"

    "--FluxDGLin"
    help = "Linearized flux for DG"
    arg_type = String
    default = "LinearizedEuler"

    "--InterfaceFluxDG"
    help = "Interface flux for DG, Default: RiemannLMARS (Conservative), RiemannVectorInvariant (VectorInvariant)"
    arg_type = String
    default = "Default"

    "--Profile"
    help = "Profile for initial onditions"
    arg_type = Bool
    default = false

    "--NumV"
    help = "Number of variables"
    arg_type = Int
    default = 5

    "--NumTr"
    help = "Number of tracer variables"
    arg_type = Int
    default = 0

    "--NumAux"
    help = "Number of auxilary variables"
    arg_type = Int
    default = 1

    "--ProfRho"
    help = "Initial conditions for density"
    arg_type = String
    default = ""

    "--ProfTheta"
    help = "Initial conditions for potential temperature"
    arg_type = String
    default = ""

    "--PertTh"
    help = "Perturb initial conditions for potential temperature"
    arg_type = Bool
    default = false

    "--ProfVel"
    help = "Initial conditions for velocity"
    arg_type = String
    default = ""

    "--ProfVelGeo"
    help = "Initial conditions for geostrophic velocity"
    arg_type = String
    default = ""

    "--ProfVelW"
    help = "Initial conditions for vertical velocity"
    arg_type = String
    default = ""

    "--ProfTr"
    help = "Initial conditions for tracer"
    arg_type = String
    default = ""

    "--ProfpBGrd"
    help = "Initial conditions for background pressure"
    arg_type = String
    default = ""

    "--ProfRhoBGrd"
    help = "Initial conditions for background density"
    arg_type = String
    default = ""

    "--ProfTest"
    help = "Initial conditions for test operators"
    arg_type = String
    default = ""

    "--RhoTPos"
    help = "Position of total water in the tracer list"
    arg_type = Int
    default = 0

    "--RhoVPos"
    help = "Position of water vapor in the tracer list"
    arg_type = Int
    default = 0

    "--RhoCPos"
    help = "Position of cloud water in the tracer list"
    arg_type = Int
    default = 0

    "--RhoIPos"
    help = "Position of cloud ice in the tracer list"
    arg_type = Int
    default = 0

    "--RhoRPos"
    help = "Position of rain water in the tracer list"
    arg_type = Int
    default = 0

    "--TkePos"
    help = "Position of turbulent kinetic energy in the tracer list"
    arg_type = Int
    default = 0

    "--pAuxPos"
    help = "Position of pressure in the thermo list"
    arg_type = Int
    default = 0

    "--GPAuxPos"
    help = "Position of GeoPotential in the thermo list"
    arg_type = Int
    default = 0

    "--HorLimit"
    help = "Horizontal limiter"
    arg_type = Bool
    default = false

    "--HorLimitType"
    help = "Horizontal limiter: Secant (iterative mass fixer), CAAS (clip and assured sum, one kernel with rho and rhotheta), CAASSplit (CAAS, one kernel per tracer)"
    arg_type = String
    default = "Secant"

    "--Upwind"
    help = "Vertical differencing"
    arg_type = Bool
    default = true

    "--Damping"
    help = "Rayleigh damping"
    arg_type = Bool
    default = false
    "--DampEnergy"
    help = "Total energy: remove the kinetic energy of the Rayleigh damping from rho E (false: the damping heats)"
    arg_type = Bool
    default = true

    "--Geos"
    help = "Rayleigh damping with geostrphic wind"
    arg_type = Bool
    default = false

    "--Relax"
    help = "Relaxation parameter [1/s] for Rayleigh damping"
    arg_type = Float64
    default = 0.0

    "--StrideDamp"
    help = "Vertical extent [m]  for Rayleigh damping"
    arg_type = Float64
    default = 0.0

    "--RelaxH"
    help = "Relaxation parameter [1/s] for Rayleigh damping of the horizontal wind in the damping layer"
    arg_type = Float64
    default = 0.0

    "--Coriolis"
    help = "Coriolis"
    arg_type = Bool
    default = false

    "--CoriolisType"
    help = "Coriolis parameterization"
    arg_type = String
    default = "Shallow"

    "--Buoyancy"
    help = "Buoyancy "
    arg_type = Bool
    default = true

    "--Turbulence"
    help = "Turbulence "
    arg_type = Bool
    default = false

    "--RefProfile"
    help = "RefProfile"
    arg_type = Bool
    default = false

    "--Equation"
    help = "Equation Type, CompressibleShallow, CompressibleDeep"
    arg_type = String
    default = "CompressibleShallow"

    "--EDMF"
    help = "EDMF"
    arg_type = Bool
    default = false

    "--NDEDMF"
    help = "Number of Drafts in EDMF"
    arg_type = Int
    default = 0

    "--State"
    help = "Equation Type, ShallowWater, Dry, Moist"
    arg_type = String
    default = "Dry"

    "--Thermo"
    help = "Thermodynamic variable"
    arg_type = String
    default = "PotTemp"

    "--Microphysics"
    help = "Microphysics"
    arg_type = Bool
    default = false

    "--TypeMicrophysics"
    help = "TypeMicrophysics (SimpleMicrophysicsPot, SimpleMicrophysicsIE, OneMomentMicrophysicsMoistEquil, Adjustment: saturation adjustment with immediate fall-out after every step)"
    arg_type = String
    default = ""

    "--RelCloud"
    help = "Relaxation rate [1/s] of SimpleMicrophysicsPot towards saturation (Fischer-Burmeister)"
    arg_type = Float64
    default = 0.0

    "--Rain"
    help = "Remove cloud water"
    arg_type = Float64
    default = 0.0

    "--Sedimentation"
    help = "Sedimentation"
    arg_type = Bool
    default = false

    "--Source"
    help = "Source"
    arg_type = Bool
    default = false

    "--Forcing"
    help = "Forcing"
    arg_type = Bool
    default = false

    "--JacVerticalDiffusion"
    help = "Jacobian Vertical diffusion"
    arg_type = Bool
    default = false

    "--JacVerticalAdvection"
    help = "Jacobian Vertical advection"
    arg_type = Bool
    default = false

    "--VerticalDiffusion"
    help = "Vertical diffusion"
    arg_type = Bool
    default = false

    "--VerticalDiffusionMom"
    help = "Vertical diffusion for momentum"
    arg_type = Bool
    default = false

    "--SurfaceFlux"
    help = "Surface flux for scalars"
    arg_type = Bool
    default = false

    "--SurfaceFluxMom"
    help = "Surface flux for momentum"
    arg_type = Bool
    default = false

    "--TracerOnly"
    help = "Surface flux and vertical diffusion only for the tracers (no sensible heat flux, no diffusion of theta), test of the transport"
    arg_type = Bool
    default = false

    "--SurfaceRobin"
    help = "Scalar surface fluxes as Robin condition at z = 0, -K dphi/dz(0) = C|v_a| (phi_S - phi(0)): DG with the surface node, CG with the half-cell series resistance"
    arg_type = Bool
    default = false

    "--DiffusionTensor"
    help = "DGSEM diffusion of VerticalDiffusion(Mom): none (column operator along the vertical element coordinate), radial (3-D LDG with K k k^T) or isotropic (3-D LDG with K I); the AMF factor keeps the column matrix"
    arg_type = String
    default = "none"

    "--Smagorinsky"
    help = "DGSEM Smagorinsky-Lilly diffusion (Conservative, needs VerticalDiffusion): rho K_h = rho (Cs dh)^2 s, rho K_v = rho (Cs dz)^2 s, s = max(sqrt(max(|S|^2 - N^2/Pr, 0)), SmagorinskyS0), Pr = 1/3, of momentum, theta and the tracers with the 3-D LDG operator; K_v is added to the boundary layer K"
    arg_type = Bool
    default = false

    "--SmagorinskyCs"
    help = "Smagorinsky constant"
    arg_type = Float64
    default = 0.2

    "--SmagorinskyS0"
    help = "Smagorinsky background rate [1/s], the lower bound of s without shear or in very stable air"
    arg_type = Float64
    default = 1.0e-5

    "--HyperDDG"
    help = "DGSEM horizontal hyperviscosity nu [m^4/s] of momentum, theta and the tracers (Conservative), F -= div_h(rho nu grad_h div_h grad_h phi), phi = U/rho; 0: off"
    arg_type = Float64
    default = 0.0

    "--ImplicitVerticalAdvection"
    help = "DGSEM: vertical advection (upwind DG with the frozen vertical mass flux) in the second AMF factor of the Rosenbrock stages together with the vertical diffusion, the right hand side stays as it is"
    arg_type = Bool
    default = false

    "--Radiation"
    help = "Radiation: none, Gray (longwave gray radiation of Frierson et al. 2006 with the fixed sea surface temperature, replaces the temperature relaxation of HeldSuarezMoistSphere; DGSEM)"
    arg_type = String
    default = "none"

    "--SurfaceScheme"
    help = "Surface scheme (MOST, Bulk: Reed and Jablonowski 2012 coefficients and K profile)"
    arg_type = String
    default = "MOST"

    "--EddyZa"
    help = "z_a [m] of K = C|v_S| z_a (Bulk and Simple eddy scheme), the same in all models and orders; 0: from the discretization (CG dz_1/2, DG J_1 w_1/A of the surface node)"
    arg_type = Float64
    default = 50.0

    "--EddyScheme"
    help = "Eddy diffusivity without TKE and KConst: Bulk (Reed and Jablonowski 2012 K profile), Simple; default: Bulk with SurfaceScheme Bulk, else Simple"
    arg_type = String
    default = ""

    "--LandClass"
    help = "Land class of all columns: 1 land (roughness z0M, z0H), 2 sea (Charnock roughness)"
    arg_type = Int
    default = 2

    "--z0M"
    help = "Roughness length for momentum [m]"
    arg_type = Float64
    default = 0.01

    "--z0H"
    help = "Roughness length for heat [m]"
    arg_type = Float64
    default = 0.01

    "--MixingLength"
    help = "Asymptotic mixing length (Blackadar) of the TKE closure [m]"
    arg_type = Float64
    default = 100.0

    "--BulkCE"
    help = "Bulk transfer coefficient C_E = C_H of SurfaceScheme Bulk (RJ12 1.1e-3, TJ16 4.4e-3)"
    arg_type = Float64
    default = 1.1e-3

    "--Gustiness"
    help = "Gustiness velocity u_g in the MOST wind speed U_a = sqrt(|v|^2 + u_g^2) [m/s]"
    arg_type = Float64
    default = 0.0

    "--KConst"
    help = "Constant eddy diffusivity [m^2/s] instead of the simple boundary-layer scheme (0: off)"
    arg_type = Float64
    default = 0.0

    "--BoundaryWE"
    help = "Boundary type in west east direction (Period, Open: inflow west, outflow east, Cartesian CGSEM only)"
    arg_type = String
    default = ""

    "--BoundarySN"
    help = "Boundary type in south north direction"
    arg_type = String
    default = ""

    "--BoundaryBT"
    help = "Boundary type in vertical direction"
    arg_type = String
    default = ""

    "--Curl"
    help = "Form of momentum transport, vector invariant or advective"
    arg_type = Bool
    default = true

    "--ModelType"
    help = "Form of momentum transport, vector invariant or advective or conservative"
    arg_type = String
    default = "VectorInvariant"


#   Domain decomposition
    "--Decomp"
    help = "Domain decomposition method"
    arg_type = String
    default = "EqualArea"

#   Time integration            
    "--SimDays"
     help = "Number of simulation days"
     arg_type = Int
     default = 0

    "--SimHours"
     help = "Number of simulation hours"
     arg_type = Int
     default = 0

    "--SimMinutes"
     help = "Number of simulation minutes"
     arg_type = Int
     default = 0

    "--SimSeconds"
     help = "Number of simulation seconds"
     arg_type = Int
     default = 0

    "--SimTime"
     help = "Simulation time"
     arg_type = Float64
     default = 0.0

    "--IntMethod"
    help = "Integration  method"
    arg_type = String
    default = "Rosenbrock"

    "--IntMethodFast"
    help = "Integration  method for the fast scale"
    arg_type = String
    default = "Rosenbrock"

    "--Table"
    help = "Butcher tableaux"
    arg_type = String
    default = "SSP-Knoth"

    "--dtau"
    help = "Time step"
    arg_type = Float64
    default = 100.0

    "--dtauSmall"
    help = "Small time step"
    arg_type = Float64
    default = 100.0

#   Orography
    "--TopoS"
    help = "Orography type"
    arg_type = String
    default = ""

#   Grid
    "--GridForm"
    help = "Cartesian or Spherical"
    arg_type = String
    default = "Spherical"

    "--RadEarth"
    help = "Radius of sphere"
    arg_type = Float64
    default = 0.0 

    "--ScaleFactor"
    help = "ScaleFactor for EarthRadius"
    arg_type = Float64
    default = 1.0 

    "--GridType"
    help = "Grid"
    arg_type = String
    default = "CubedSphere"

    "--Stretch"
    help = "Grid stretching"
    arg_type = Bool
    default = false

    "--StretchType"
    help = "Type of grid stretching, ICON, Exp, Geom, ExpElem (DG: Exp faces of nz*OrdPolyZ layers, every OrdPolyZ-th kept)"
    arg_type = String
    default = ""

    "--dzBottom"
    help = "Lowest layer thickness [m] for StretchType Exp and Geom"
    arg_type = Float64
    default = 30.0

    "--dzTop"
    help = "Top (Exp) or maximum (Geom) layer thickness [m]"
    arg_type = Float64
    default = 1500.0

    "--AdaptGridType"
    help = "Type of boundary following coordinate"
    arg_type = String
    default = "Sleve"

    "--nx"
    help = "Number of horizontal grid cell in x-direction"
    arg_type = Int
    default = 1

    "--ny"
    help = "Number of horizontal grid cell in y-direction"
    arg_type = Int
    default = 1

    "--nz"
    help = "Number of vertical levels"
    arg_type = Int
    default = 1

    "--H"
    help = "Domain height in [m]"
    arg_type = Float64
    default = 1000.0

    "--nPanel"
    help = "Number of grid cells per panel for a cubed sphere grid"
    arg_type = Int
    default = 4

    "--ns"
    help = "Number of grid cells per healpix"
    arg_type = Int
    default = 60

    "--RefineLevel"
    help = "Number of refinement levels for a triangular grid"
    arg_type = Int
    default = 0

    "--nLon"
    help = "Number of grid cells in longitudidal direction"
    arg_type = Int
    default = 1

    "--nLat"
    help = "Number of grid cells in latitudidal direction"
    arg_type = Int
    default = 1

    "--LatB"
    help = "Pol cap"
    arg_type = Float64
    default = 8 / 9 * 0.5 * pi

    "--Lx"
    help = "Length in [m] in x-direction"
    arg_type = Float64
    default = 1000.0

    "--Ly"
    help = "Length in [m] in y-direction"
    arg_type = Float64
    default = 1000.0

    "--x0"
    help = "Initial point in [m] in x-direction"
    arg_type = Float64
    default = 1000.0

    "--y0"
    help = "Initial point in [m] in y-direction"
    arg_type = Float64
    default = 1000.0

    "--OrdPoly"
    help = "Order of the local polynoms"
    arg_type = Int
    default = 4

    "--OrdPolyZ"
    help = "Order of the local polynoms in vertical direction"
    arg_type = Int
    default = 0

    "--MetricType"
    help = "Metric terms: \"Single\" (cross products of the derivatives) or \"Double\" (curl form of Kopriva), default CG Single, DG Double"
    arg_type = String
    default = ""

    "--HEVISolver"
    help = "Vertically implicit solver of the HEVI scheme: HDG, TwoSidedSplit or OneSided"
    arg_type = String
    default = "HDG"

    "--JacTE"
    help = "HDG Jacobian of the total energy: Exact (energy row in X = rho E - phi rho), ExactH (Exact with the horizontal momentum increment in the pressure) or Theta (rho theta Jacobian with the change of variables rho E <-> rho theta of TrixiAtmo)"
    arg_type = String
    default = "ExactH"

    "--HyperVisc"
    help = "HyperViscosity"
    arg_type = Bool
    default = false

    "--HyperDCurl"
    help = "HyperDCurl"
    arg_type = Float64
    default = 0.0

    "--HyperDGrad"
    help = "HyperDGrad"
    arg_type = Float64
    default = 0.0

    "--HyperDRhoDiv"
    help = "HyperDRhoDiv"
    arg_type = Float64
    default = 0.0

    "--HyperDDiv"
    help = "HyperDDiv"
    arg_type = Float64
    default = 0.0

    "--HyperDDivW"
    help = "HyperDDivW"
    arg_type = Float64
    default = 0.0

    "--P1"
    help = "P1"
    arg_type = Float64
    default = 0.0

    "--P2"
    help = "P2"
    arg_type = Float64
    default = 0.0

    "--P3"
    help = "P3"
    arg_type = Float64
    default = 0.0

    "--P4"
    help = "P4"
    arg_type = Float64
    default = 0.0

#   Output    

    "--vtkFileName"
     help = "File mame of vtk output"
     arg_type = String
     default = "Output"

    "--hdf5FileName"
     help = "File name of hdf5 output"
     arg_type = String
     default = "OutputHDF5"

    "--OrdPrint"
     help = "Subcell printing"
     arg_type = Int
     default = 0

    "--OrdPrintZ"
     help = "Subcell printing in the vertical"
     arg_type = Int
     default = 0

    "--PrintDays"
     help = "Number of print days"
     arg_type = Int
     default = 0

    "--PrintHours"
     help = "Number of print hours"
     arg_type = Int
     default = 0

    "--PrintMinutes"
     help = "Number of print minutes"
     arg_type = Int
     default = 0

    "--PrintSeconds"
     help = "Number of print seconds"
     arg_type = Int
     default = 0

    "--PrintTime"
     help = "Print interval"
     arg_type = Float64
     default = 0.0

    "--PrintStartTime"
     help = "Print start"
     arg_type = Float64
     default = 0.0

    "--StartAverageDays"
     help = "Start statistics"
     arg_type = Int
     default = -1

    "--ZonalMeanHours"
     help = "Sampling interval [h] of the zonal means from StartAverageDays on (0: off)"
     arg_type = Float64
     default = 0.0

    "--WaterBudgetHours"
     help = "Sampling interval [h] of the global water budget from the start (0: off)"
     arg_type = Float64
     default = 0.0

    "--Flat"
     help = "Output as sphere or cube"
     arg_type = Bool
     default = false

     "--RefineOutput"
     help = "Refining Output Finite Elements"
     arg_type = Int
     default = 0

    "--Device"
     help = "CPU or GPU"
     arg_type = String
     default = "CPU"

    "--GPUType"
     help = "Type of GPU, CUDA, AMD, Metal"
     arg_type = String
     default = "CUDA"

    "--FloatTypeBackend"
     help = "Type of Float for Backend"
     arg_type = String
     default = "Float32"

    "--NumberThreadGPU"
     help = "Number of threads for GPU"
     arg_type = Int
     default = 256

    "--NumberThreadTriGPU"
     help = "Number of threads for linear vertical solver in GPU mode"
     arg_type = Int
     default = 32

  # Finite elements     

    "--OrderFEM"
     help = "Order of finite elements"
     arg_type = Int
     default = 0

  # Examples

    "--LengthOfAgnesiHill"
     help = "Length of the hill"
     arg_type = Float64
     default = 1000.0

   

  end
  return parse_args(s)
end
