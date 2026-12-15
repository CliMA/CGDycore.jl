Base.@kwdef struct ParamBickleyJet{FT}
  ϵ::FT = 0.1 # perturbation magnitude
  l::FT = 0.5 # gaussian width
  k::FT = 0.5 # sinusoidal wavenumber
  L::FT = 4.0*pi # domain size
  Ly::FT = 4.0*pi
  cS::FT = sqrt(9.81)
end

Base.@kwdef struct ParamLinearGravity{FT}
  A::FT = 5000
  H::FT = 10000
  b0::FT = 0.01
  xc::FT = -50000
  cS::FT = 350.0
  N::FT = 1.e-2
  U::FT = 0.0
end

Base.@kwdef struct ParamInertiaGravityShortCart{FT}
  xC::FT = 300000 / 3
  H::FT = 10000
  NBr::FT = 0.01
  cS::FT = 350.0
  N::FT = 1.e-2
  Th0::FT = 300.0
  DeltaTh::FT = 1.e-2
  a::FT = 5000
  uMax::FT = 0.0
end

Base.@kwdef struct ParamInertiaGravityLongCart{FT}
  xC::FT = 3000000 / 3
  H::FT = 10000
  NBr::FT = 0.01
  cS::FT = 350.0
  N::FT = 1.e-2
  Th0::FT = 300.0
  DeltaTh::FT = 1.e-2
  a::FT = 100000
  uMax::FT = 0.0
end

Base.@kwdef struct ParamGalewskySphere{FT}
  H0G::FT = 10000.0
  hH::FT = 120.0 
  alphaG::FT = 1.0/3.0
  betaG::FT = 1.0/15.0
  lat0G::FT = pi/7.0
  lat1G::FT = pi/2.0-lat0G
  eN::FT = exp(-4.0/(lat1G-lat0G)^2.0)
  uM::FT = 80.0
  cS::FT = sqrt(H0G * 9.81)
end

Base.@kwdef struct ParamHaurwitzSphere{FT}
  ω::FT = 7.848e-6 # Hz
  K::FT = 7.848e-6 # Hz
  h0::FT = 8000 # m
  R::FT = 4
  cS::FT = sqrt(8000 * 9.81)
end

Base.@kwdef struct ParamModonCollision{FT}
    u0::FT = 40.0         # Modon-Translation speed (m/s)
    r0::FT = 500000.0     # Modon-Radius (m)
    h0::FT = 10000.0      # Mean fluid depth (m)
    lonC1::FT = pi/2      # longitude Modon 1
    latC1::FT = 0.0       # latitude Modon 1
    lonC2::FT = 3pi/2     # longitude Modon 2
    latC2::FT = 0.0       # latitude Modon 2
    cS::FT = sqrt(h0*9.81)
end

Base.@kwdef struct ParamLinearBlob{FT}
# lat0 = 4.0*atan(1.0)
  lat0::FT = 0.0
  lon0::FT = 0.0
  Width::FT = 0.8
  H::FT = 1.0e1
  cS::FT = 100.0
end

Base.@kwdef struct ParamLinearBlobCart{FT}
  x0::FT = 0.0
  y0::FT = 0.0
  Width::FT = 600.0
  H::FT = 1.0e1
  cS::FT = 360.0
end

Base.@kwdef struct ParamBaroWaveDryCart{FT}
  lat0::FT = 0.5 * pi
  RadEarth::FT = 6.37122e+6
  Omega::FT = 2 * pi / 24.0 / 3600.0
  f0::FT = 2.0 * Omega * sin(lat0)
  beta0::FT = 0.0 #2.0 * Omega * cos(lat0) / RadEarth
  Lx::FT = 40000 * 1000
  Ly::FT = 6000 * 1000
  NBr::FT = 0.014 
  p0::FT = 1000 * 100
  pTop::FT = 20 * 100
  T0::FT = 288
  TS::FT = 260
  u0::FT = 35
  up::FT = 1
  Lp::FT = 600 * 1000
  xC::FT = 2000 * 1000
  yC::FT = 2500 * 1000
  y0::FT = 0.5 * Ly
  LapseRate::FT = 0.005
  b::FT = 2
end

Base.@kwdef struct ParamBaroWaveDrySphere{FT}
  T0E::FT = 310.0
  T0P::FT = 240.0
  B::FT = 2.0
  K::FT = 3.0
  LapseRate::FT = 0.005
  U0::FT = -0.5
  PertR::FT = 1.0/6.0
  Up::FT = 1.0
  PertExpR::FT = 0.1
  PertLon::FT = pi/9.0
  PertLat::FT = 2.0 * pi / 9.0
  PertZ::FT = 15000.0
  NBr::FT = 1.e-2
  DeltaT::FT = 1
  ExpDist::FT = 5
  T0::FT = 300
  TEq::FT = 300
  T_init::FT  = 315
  lapse_rate::FT  = -0.008
  Deep::Bool = true
  pert::FT = 0.1
  uMax::FT = 1.0
  vMax::FT = 0.0
  DeltaT_y::FT = 0
  DeltaTh_z::FT = -5
  T_equator::FT = 315
  T_min::FT = 200
  sigma_b::FT = 7/10
  z_D::FT = 20.0e3
  #      Moist
  lat_w::FT = 2.0 * pi / 9.0
  p_w::FT = 34.0e3
  q_0::FT = 0.018                # Maximum specific humidity (default: 0.018)
  q_t::FT = 1.0e-12
  # Surface flux, sea surface temperature as in the moist Held-Suarez case
  CMom::FT = 1.e-3
  CM::FT  = 0.0044
  CE::FT  = 0.0044
  CH::FT = 0.0044
  DeltaTS::FT = 29.0
  TSMin::FT = 271.0
  DeltaLat::FT = 26.0 * pi / 180.0
  cS::FT = 360
end

Base.@kwdef struct ParamBaroWaveHillDrySphere{FT}
  T0E::FT = 310.0
  T0P::FT = 240.0
  B::FT = 2.0
  K::FT = 3.0
  LapseRate::FT = 0.005
  U0::FT = -0.5
  PertR::FT = 1.0/6.0
  Up::FT = 0.0
  PertExpR::FT = 0.1
  PertLon::FT = pi/9.0
  PertLat::FT = 2.0 * pi / 9.0
  PertZ::FT = 15000.0
  NBr::FT = 1.e-2
  DeltaT::FT = 1
  ExpDist::FT = 5
  T0::FT = 300
  TEq::FT = 300
  T_init::FT  = 315
  lapse_rate::FT  = -0.008
  Deep::Bool = false
  pert::FT = 0.1
  uMax::FT = 1.0
  vMax::FT = 0.0
  DeltaT_y::FT = 0
  DeltaTh_z::FT = -5
  T_equator::FT = 315
  T_min::FT = 200
  sigma_b::FT = 7/10
  z_D::FT = 20.0e3
  #      Moist
  q_0::FT = 0.018                # Maximum specific humidity (default: 0.018)
  q_t::FT = 1.0e-12
  # Surface flux
  CMom::FT = 1.e-3
  cS::FT = 360
end


Base.@kwdef struct ParamHeldSuarezDrySphere{FT}
  z_0::FT = 3.21e-5
  Ri_C::FT = 1
  f_b::FT = 0.1
  day::FT = 3600.0 * 24.0
  k_a::FT= 1.0 / (40.0 * day)
  k_f::FT = 1.0 / day
  k_s::FT = 1.0 / (4.0 * day)
  DeltaT_y::FT = 60.0
  DeltaTh_z::FT = 10.0
  T_equator::FT = 315.0
  T_min::FT = 200.0
  sigma_b::FT = 7.0/10.0
  CM::FT  = 0.01 #0.0044
  CE::FT  = 0.0044
  CH::FT = 0.0044
  CTr::FT = 0.004
  p_pbl::FT = 85000.0
  p_strato::FT = 10000.0
  T_virt_surf::FT = 290.0
  T_min_ref::FT = 220.0
  H_t::FT = 8.e3
  q_0::FT = 0.018                # Maximum specific humidity (default: 0.018)
  q_t::FT = 1e-12
  T0E::FT = 315.0
  T0P::FT = 240.0
  B::FT = 2.0
  K::FT = 3.0
  LapseRate::FT = 0.005
  DeltaTS::FT = 29.0
  TSMin::FT = 271.0
  DeltaLat::FT = 26.0 * pi / 180.0
  uMax::FT = 0.0
  vMax::FT = 0.0
  CMom::FT = 1.e-3
  Deep::Bool = false
  T_Init::FT = 300.0
  cS::FT = 360
end
Base.@kwdef struct ParamHeldSuarezMoistSphere{FT}
  T0E::FT = 310.0
  T0P::FT = 240.0
  B::FT = 2.0
  K::FT = 3.0
  LapseRate::FT = 0.005
  U0::FT = -0.5
  PertR::FT = 1.0/6.0
  Up::FT = 1.0
  PertExpR::FT = 0.1
  PertLon::FT = pi/9.0
  PertLat::FT = 2.0 * pi / 9.0
  PertZ::FT = 15000.0
  NBr::FT = 1.e-2
  DeltaT::FT = 1
  ExpDist::FT = 5
  T0::FT = 300
  Th0::FT = 300
  TEq::FT = 300
  T_init::FT  = 315
  lapse_rate::FT  = -0.008
  Deep::Bool = false
  pert::FT = 0.1
  uMax::FT = 0.0
  vMax::FT = 0.0

  sigma_b::FT = 7/10
  z_D::FT = 20.0e3
  #      Moist
  q_0::FT = 0.018                # Maximum specific humidity (default: 0.018)
  q_t::FT = 1.0e-12
  # initial humidity of Thatcher and Jablonowski (2016), Eq. (A1)
  lat_w::FT = 2.0 * pi / 9.0     # horizontal half-width
  p_w::FT = 30000.0              # vertical half-width [Pa]
  p_t::FT = 10000.0              # dry above [Pa]

  day::FT = 3600.0 * 24.0
  k_a::FT= 1.0 / (40.0 * day)
  k_f::FT = 1.0 / day
  k_s::FT = 1.0 / (4.0 * day)
  DeltaT_y::FT = 65.0
  DeltaTh_z::FT = 10.0
  T_equator::FT = 294.0
  T_min::FT = 200.0
  CM::FT  = 0.01 #0.0044
  CE::FT  = 0.0044
  CH::FT = 0.0044
  CTr::FT = 0.004
  p_pbl::FT = 85000.0
  p_strato::FT = 10000.0
  T_virt_surf::FT = 290.0
  T_min_ref::FT = 220.0
  H_t::FT = 8.e3
  DeltaTS::FT = 29.0
  TSMin::FT = 271.0
  DeltaLat::FT = 26.0 * pi / 180.0
  CMom::FT = 1.e-3
  T_Init::FT = 300.0
  cS::FT = 360
  # gray radiation of Frierson et al. (2006): optical depth at the equator and the pole, linear part
  TauE::FT = 6.0
  TauP::FT = 1.5
  FL::FT = 0.1
end

# moist Held-Suarez (Thatcher and Jablonowski 2016) in a doubly periodic Cartesian box on an
# f-plane, the latitude of the forcing and the sea surface temperature is phi(y) =
# pi/2 - |pi y / Ly - pi/2| (mirrored hemisphere, smooth in sin^2 and cos^2)
Base.@kwdef struct ParamHeldSuarezMoistCart{FT}
  T0E::FT = 310.0
  T0P::FT = 240.0
  B::FT = 2.0
  K::FT = 3.0
  LapseRate::FT = 0.005
  U0::FT = -0.5
  PertR::FT = 1.0/6.0
  Up::FT = 1.0
  PertExpR::FT = 0.1
  PertLon::FT = pi/9.0
  PertLat::FT = 2.0 * pi / 9.0
  PertZ::FT = 15000.0
  NBr::FT = 1.e-2
  DeltaT::FT = 1
  ExpDist::FT = 5
  T0::FT = 300
  Th0::FT = 300
  TEq::FT = 300
  T_init::FT  = 315
  lapse_rate::FT  = -0.008
  Deep::Bool = false
  pert::FT = 0.1
  uMax::FT = 0.0
  vMax::FT = 0.0

  sigma_b::FT = 7/10
  z_D::FT = 20.0e3
  #      Moist
  q_0::FT = 0.018                # Maximum specific humidity (default: 0.018)
  q_t::FT = 1.0e-12
  # initial humidity of Thatcher and Jablonowski (2016), Eq. (A1)
  lat_w::FT = 2.0 * pi / 9.0     # horizontal half-width
  p_w::FT = 30000.0              # vertical half-width [Pa]
  p_t::FT = 10000.0              # dry above [Pa]

  day::FT = 3600.0 * 24.0
  k_a::FT= 1.0 / (40.0 * day)
  k_f::FT = 1.0 / day
  k_s::FT = 1.0 / (4.0 * day)
  DeltaT_y::FT = 65.0
  DeltaTh_z::FT = 10.0
  T_equator::FT = 294.0
  T_min::FT = 200.0
  CM::FT  = 0.01 #0.0044
  CE::FT  = 0.0044
  CH::FT = 0.0044
  CTr::FT = 0.004
  p_pbl::FT = 85000.0
  p_strato::FT = 10000.0
  T_virt_surf::FT = 290.0
  T_min_ref::FT = 220.0
  H_t::FT = 8.e3
  DeltaTS::FT = 29.0
  TSMin::FT = 271.0
  DeltaLat::FT = 26.0 * pi / 180.0
  CMom::FT = 1.e-3
  T_Init::FT = 300.0
  cS::FT = 360
  # doubly periodic box: equator at y = 0 and y = Ly, pole at y = Ly / 2, f-plane
  Ly::FT = 20.0e6
  Lx::FT = 20.0e6
  f0::FT = 1.03e-4
end

Base.@kwdef struct ParamHillSchaerCart
  Deep::Float64 = false
  NBr::Float64 = 1.e-2
  Th0::Float64 = 300.0
  uMax::Float64 = 10
  vMax::Float64 = 0
  TEq::Float64 = 300.0
  Stretch::Bool = false
end

Base.@kwdef struct ParamHillAgnesiXCart{FT}
  Deep::Bool = false
  NBr::FT = 1.e-2
  Th0::FT =300.0
  uMax::FT =10
  vMax::FT =0
  wMax::FT =0
  TEq::FT =300.0
  a::FT  = 1000.0
  h::FT  = 400.0
  xc::FT  = 0.0
  Stretch::Bool = false
  CMom::FT = 1.e-3
  TSurf::FT = 299
  RhoVSurf::FT = 0
  cS::FT = 360
end

Base.@kwdef struct ParamHillAgnesiYCart{FT}
  Deep::Bool = false
  NBr::FT = 1.e-2
  Th0::FT = 300.0
  uMax::FT = 0
  vMax::FT = 10
  wMax::FT = 0
  TEq::FT = 300.0
  a::FT = 1000.0
  h::FT = 400.0
  yc::FT = 0.0
  Stretch::Bool = false
end

Base.@kwdef struct ParamWarmBubble2DXCart{FT}
  Th0::FT = 300
  uMax::FT = 0
  vMax::FT = 0
  wMax::FT = 0
  DeltaTh::FT = 2
  xC0::FT = 10000
  zC0::FT = 2000
  rC0::FT = 2000
  cS::FT = 360
end

Base.@kwdef struct ParamNeutralCart{FT}
  Th0::FT = 300
  uMax::FT = 20
  vMax::FT = 0
  wMax::FT = 0
  TSurf::FT=301
  RhoVSurf::FT=1.e-2
  cS::FT = 360
end

# horizontally homogeneous column for boundary-layer tests: theta = Th0 exp(NBr^2 z / g),
# u = uMax + uAmp exp(-(z-zc)^2/(2 sigma^2))
Base.@kwdef struct ParamColumnCart{FT}
  Th0::FT = 300
  NBr::FT = 0
  uMax::FT = 10
  vMax::FT = 0
  wMax::FT = 0
  uAmp::FT = 0
  zc::FT = 1000
  sigma::FT = 100
  # theta perturbation ThAmp exp(-(z - zTh)^2 / (2 sigmaTh^2)) (ColumnThetaCart)
  ThAmp::FT = 0
  zTh::FT = 500
  sigmaTh::FT = 100
  TSurf::FT = 300
  RhoVSurf::FT = 0
  CM::FT = 1.e-3
  cS::FT = 360
end

# two-layer atmosphere of Doyle and Durran (2002, J. Atmos. Sci. 59, 186-201), Section 3:
# U = 25 m/s, N = NLow below Hi and NUp above. The surface momentum flux is switched off
# (free slip) for x < DragX0 and ramps linearly to no slip at DragX1.
Base.@kwdef struct ParamRotorCart{FT}
  Th0::FT = 280
  uMax::FT = 25
  vMax::FT = 0
  wMax::FT = 0
  NLow::FT = 0.025
  NUp::FT = 0.01
  Hi::FT = 3000
  DragX0::FT = -20000
  DragX1::FT = -10000
  TSurf::FT = 280
  RhoVSurf::FT = 0
  CM::FT = 1.e-3
  cS::FT = 360
end

Base.@kwdef struct ParamBryanFritschCart
  Th0::Float64 = 300.0
  uMax::Float64 = 0.0
  vMax::Float64 = 0
  wMax::Float64 = 0
  DeltaTh::Float64 = 2.0
  xC0::Float64 = 10000.0
  zC0::Float64 = 2000.0
  rC0::Float64 = 2000.0
end

Base.@kwdef struct ParamDensityCurrent2DXCart
  T0::Float64 = 300.0
  uMax::Float64 = 0.0
  vMax::Float64 = 0.0
  wMax::Float64 = 0.0
  DeltaT::Float64  = -15.0
  xC0::Float64  = 0.0
  zC0::Float64  = 2000.0
  xrC0::Float64  = 4000.0
  zrC0::Float64  = 2000.0
end  

Base.@kwdef struct ParamTestGradient
end

Base.@kwdef struct ParamHillGaussCart{FT}
  Deep::Bool = false
  NBr::FT = 1.e-2
  Th0::FT = 300.0
  uMax::FT = 0
  vMax::FT = 0
  TEq::FT = 300.0
  Stretch::Bool = false
end

H = 1.2e4
Cpd=1004.0e0
Cvd=717.0e0
Rd=Cpd-Cvd
T_0 = 300.0
Grav = 9.81e0
ScaleHeight = Float64(Rd * T_0 / Grav)
tau = 1036800.0
omega_0 = 23000 * pi / tau
RadEarth = 6.37122e+6
p0 = 1.e5
p_top = p0 * exp(-H / ScaleHeight)
Base.@kwdef struct ParamAdvectionSphereGaussian{FT}
  TimeDependent::Bool = true
  hMax::FT = 0.95
  b::FT = 5.0
  lon1::FT = 5.0e0 / 6.0e0 * pi
  lat1::FT = 0.0e0
  lon2::FT = 7.0e0 / 6.0e0 * pi
  lat2::FT = 0.0e0
  EndTime::FT = 12.0 * 24.0 * 3600.0
  FacVel::FT = 10.0
  StreamFun::Bool = true
end  
Base.@kwdef struct ParamAdvectionSphereSlottedCylinder{FT}
  uMax::FT = 1.0
  TimeDependent::Bool = true
  hMax::FT = 0.95
  b::FT = 5.0
  lon1::FT = 5.0e0 / 6.0e0 * pi
  lat1::FT = 0.0e0
  lon2::FT = 7.0e0 / 6.0e0 * pi
  lat2::FT = 0.0e0
  EndTime::FT = 5.0
  FacVel::FT = 10.0
  StreamFun::Bool = false
end  
Base.@kwdef struct ParamAdvectionSphereDCMIP{FT}
  xC::FT = 0.0
  H::FT = H
  R_t::FT = RadEarth / 2.0
  Z_t::FT = 1000.0
  z_c::FT = 5.0e3
  p_top::FT = p_top
  T_0::FT = T_0
  ScaleHeight::FT = ScaleHeight
  b::FT = 0.2
  Lon_c1::FT = 150.0/360.0 * 2 * pi
  Lon_c2::FT = 210.0/360.0 * 2 * pi
  Lat_c::FT = 0.0
  tau::FT = tau
  omega_0::FT = omega_0
  TimeDependent::Bool = true
  EndTime::Float64 = 5.0
end


Base.@kwdef struct ParamAdvectionSphereSpherical{FT}
  uMax::FT = 1.0
  lat0 = -4.0*atan(1.0)
  lon0 = 0.0 #-2.0*atan(1.0)
  Width = 0.8
  EndTime::Float64 = 5.0
end

Base.@kwdef struct ParamAdvectionCubeCart
  StreamFun::Bool = false
  uMax::Float64 = 1.0
  vMax::Float64 = 1.0
  x1::Float64 = 399.0
  x2::Float64 = 601.0
  y1::Float64 = 399.0
  y2::Float64 = 601.0
end  

Base.@kwdef struct LimAdvectionCart{FT}
  xmin::FT = -2π              # domain x lower bound
  xmax::FT = 2π               # domain x upper bound
  ymin::FT = -2π              # domain y lower bound
  ymax::FT = 2π               # domain y upper bound
  zmin::FT = 0                # domain z lower bound
  zmax::FT = 4π               # domain z upper bound
  ρ₀::FT = 1.0                # air density
  D₄::FT = 0.0                # hyperdiffusion coefficient
  u0::FT = π / 2              # angular velocity
  r0::FT = (xmax - xmin) / 6  # bells radius
  end_time::FT = 2π           # simulation period in seconds
  centers1xC::FT = xmin + (xmax - xmin) / 4
  centers1yC::FT = ymin + (ymax - ymin) / 2
  centers1zC::FT = zmin + (zmax - zmin) / 2
  centers2xC::FT = xmin + 3 * (xmax - xmin) / 4
  centers2yC::FT = ymin + (ymax - ymin) / 2
  centers2zC::FT = zmin + (zmax - zmin) / 2
end

Base.@kwdef struct ParamAdvectionCubeRotCart
  StreamFun::Bool = false
  uMax::Float64 = 1.0
  vMax::Float64 = 0.0
  xC::Float64 = 500.0
  zC::Float64 = 500.0
  x1::Float64 = 299.0
  x2::Float64 = 501.0
  z1::Float64 = 299.0
  z2::Float64 = 501.0
  EndTime::Float64 = 1000.0
  H::Float64 = 1000.0
end

Base.@kwdef struct ParamAdvectionCart
  xC = 0.0
  H = H
end  

Base.@kwdef struct ParamSchaerSphericalSphere{FT}
  TEq::FT  = 300.0
  X::FT = 166.7
  H::FT = 20000
  uEq::FT = 20
end  

Base.@kwdef struct ParamGapSphere{FT}
  TEq::FT  = 288.0
  X::FT = 20
  H::FT = 20000
  uEq::FT = 10
  N::FT = 0.0182 
  h0::FT = 1.5e3
  lonC::FT = 0.5 * pi
  latC::FT = 0.05 * pi
  e1::FT = 10.0
  e2::FT = 10.0
  e3::FT = 10.0
  xLon::FT = 800000.0
  xLat::FT = 6000000.0
  xGap::FT = 500000.0
end  

Base.@kwdef struct ParamVortexSphere{FT}
  TEq::FT  = 288.0
  X::FT = 20
  H::FT = 20000
  uEq::FT = 10
  h0::FT = 1.5e3
  lonC::FT = 0.5 * pi
  latC::FT = pi / 9
  Width::FT = 250000.0
  N::FT = 0.0182 
end  


function Parameters(FT,Problem::String)
  if Problem == "BaroWaveDrySphere" || Problem == "BaroWaveDrySphereOro" || Problem == "BaroWaveMoistSphere"
    @show Problem
    Param = ParamBaroWaveDrySphere{FT}()
  elseif Problem == "BaroWaveHillDrySphere" || Problem == "BaroWaveHillMoistSphere"
    @show Problem
    Param = ParamBaroWaveHillDrySphere{FT}()
  elseif Problem == "SchaerSphericalSphere"
    @show Problem
    Param = ParamSchaerSphericalSphere{FT}()
  elseif Problem == "GapSphere"
    @show Problem
    Param = ParamGapSphere{FT}()
  elseif Problem == "VortexSphere"
    @show Problem
    Param = ParamVortexSphere{FT}()
  elseif Problem == "BickleyJet"
    @show Problem
    Param = ParamBickleyJet{FT}()
  elseif Problem == "ModonCollision"
    @show Problem
    Param = ParamModonCollision{FT}()  
  elseif Problem == "GalewskySphere"
    @show Problem
    Param = ParamGalewskySphere{FT}()
  elseif Problem == "LinearGravity"
    @show Problem
    Param = ParamLinearGravity{FT}()
  elseif Problem == "InertiaGravityShortCart"
    @show Problem
    Param = ParamInertiaGravityShortCart{FT}()
  elseif Problem == "InertiaGravityLongCart"
    @show Problem
    Param = ParamInertiaGravityLongCart{FT}()
  elseif Problem == "HaurwitzSphere"
    @show Problem
    Param = ParamHaurwitzSphere{FT}()
  elseif Problem == "LinearBlob"
    @show Problem
    Param = ParamLinearBlob{FT}()
  elseif Problem == "LinearBlobCart"
    @show Problem
    Param = ParamLinearBlobCart{FT}()
  elseif Problem == "HeldSuarezDrySphere" || Problem == "HeldSuarezDrySphereOro" ||
    Problem == "FriersonSphere" 
    @show Problem
    Param = ParamHeldSuarezDrySphere{FT}()
  elseif Problem == "HeldSuarezMoistCart"
    Param = ParamHeldSuarezMoistCart{FT}()
  elseif Problem == "HeldSuarezMoistSphere" || Problem == "HeldSuarezMoistSphereOro"
    @show Problem
    Param = ParamHeldSuarezMoistSphere{FT}()
  elseif Problem == "BaroWaveDryCart"
    Param = ParamBaroWaveDryCart{FT}()
  elseif Problem == "HillSchaerCart"
    @show Problem
    Param = ParamHillSchaerCart()
  elseif Problem == "ColumnCart"
    Param = ParamColumnCart{FT}()
  elseif Problem == "ColumnThetaCart"
    # column with a theta perturbation of 1 K at 500 m, heated from below (TSurf > Th0)
    Param = ParamColumnCart{FT}(ThAmp=1, TSurf=305)
  elseif Problem == "RotorCart"
    Param = ParamRotorCart{FT}()
  elseif Problem == "HillAgnesiXCart"
    @show Problem
    Param = ParamHillAgnesiXCart{FT}()
  elseif Problem == "HillAgnesiYCart"
    @show Problem
    Param = ParamHillAgnesiYCart{FT}()
  elseif Problem == "HillGaussCart"
    @show Problem
    Param = ParamHillGaussCart{FT}()
  elseif Problem == "AdvectionSphereDCMIP"
    @show Problem
    Param = ParamAdvectionSphereDCMIP{FT}()
  elseif Problem == "AdvectionSphereSpherical"
    @show Problem
    Param = ParamAdvectionSphereSpherical{FT}()  
  elseif Problem == "AdvectionSphereGaussian"
    @show Problem
    Param = ParamAdvectionSphereGaussian{FT}()
  elseif Problem == "AdvectionSphereSlottedCylinder"
    @show Problem
    Param = ParamAdvectionSphereSlottedCylinder{FT}()
  elseif Problem == "AdvectionCart"
    @show Problem
    Param = ParamAdvectionCart()
  elseif Problem == "AdvectionCubeCart"
    @show Problem
    Param = ParamAdvectionCubeCart()
  elseif Problem == "AdvectionCubeRotCart"
    @show Problem
    Param = ParamAdvectionCubeRotCart()
  elseif Problem == "LimAdvectionCart"
    @show Problem
    Param = LimAdvectionCart{FT}()  
  elseif Problem == "WarmBubble2DXCart"
    @show Problem
    Param = ParamWarmBubble2DXCart{FT}()
  elseif Problem == "NeutralCart"
    @show Problem
    Param = ParamNeutralCart{FT}()
  elseif Problem == "HillSchaerCart"
    @show Problem
    Param = ParamHillSchaerCart()
  elseif Problem == "HillAgnesiXCart"
    @show Problem
    Param = ParamHillAgnesiXCart()
  elseif Problem == "HillAgnesiYCart"
    @show Problem
    Param = ParamHillAgnesiYCart{FT}()
  elseif Problem == "HillGaussCart"
    @show Problem
    Param = ParamHillGaussCart{FT}()
  elseif Problem == "AdvectionDCMIP"
    @show Problem
    Param = ParamAdvectionSphereDCMIP{FT}()
  elseif Problem == "AdvectionSphereGaussian"
    @show Problem
    Param = ParamAdvectionSphereGaussian{FT}()
  elseif Problem == "AdvectionSphereSlottedCylinder"
    @show Problem
    Param = ParamAdvectionSphereSlottedCylinder()
  elseif Problem == "AdvectionCart"
    @show Problem
    Param = ParamAdvectionCart()
  elseif Problem == "AdvectionCubeCart"
    @show Problem
    Param = ParamAdvectionCubeCart()
  elseif Problem == "AdvectionCubeRotCart"
    @show Problem
    Param = ParamAdvectionCubeRotCart()
  elseif Problem == "LimAdvectionCart"
    @show Problem
    Param = LimAdvectionCart{FT}()  
  elseif Problem == "WarmBubble2DXCart"
    @show Problem
    Param = ParamWarmBubble2DXCart()
  elseif Problem == "BryanFritschCart"
    @show Problem
    Param = ParamBryanFritschCart()
  elseif Problem == "DensityCurrent2DXCart"
    @show Problem
    Param = ParamDensityCurrent2DXCart()
  elseif Problem == "TestGradient"
    @show Problem
    Param = ParamTestGradient()
  else
    @show "False Problem",Problem  
  end
end


# copy of a parameter struct with fields replaced from "name=value,name=value"
function SetParameters(Param,Spec::AbstractString)
  T = typeof(Param)
  New = Dict{Symbol,Any}()
  for item in split(Spec, ",")
    isempty(strip(item)) && continue
    name, value = strip.(split(item, "="))
    f = Symbol(name)
    f in fieldnames(T) || error("SetParameters: $T has no field $f")
    New[f] = parse(fieldtype(T, f) <: Bool ? Bool : Float64, value)
  end
  return T(; (f => (haskey(New, f) ? convert(fieldtype(T, f), New[f]) : getfield(Param, f)) for f in fieldnames(T))...)
end
