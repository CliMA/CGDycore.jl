# CGSEM TJ16 aquaplanet in chunks of CHUNKDAYS days and CHUNKHOURS hours (driver options with
# --SimDays=CHUNKDAYS --SimHours=CHUNKHOURS), after every chunk the diagnostics of Jobs/NHSphere/TJ16/dgtj16.jl:
# precipitation, vapour, dry mass, winds (layers, w on the interfaces), theta_1 - theta_2, Courant
t0 = time_ns()
include(joinpath(pwd(), "Examples", "DriverCG.jl"))
nChunk = parse(Int, get(ENV, "NCHUNK", "10"))
chunk = parse(Int, get(ENV, "CHUNKDAYS", "10")) + parse(Int, get(ENV, "CHUNKHOURS", "0")) / 24
dzH = Array(Metric.dz); MM = Array(Metric.MMass); xS = Array(Metric.xS)
NumG = size(dzH,2)
# surface area per column (as Statistics.WaterBudgetStruct)
WS = MM[1,:] ./ dzH[1,:]
AreaS = sum(WS)
RV = Model.RhoVPos; RC = Model.RhoCPos
# moist: rho q_v and rho q_c are part of rho; dry state: rho q_v is a passive tracer
Moist = Model.State == "Moist"
dry(V) = Moist ? sum(MM .* (V[1,:,1:NumG,1] .- V[1,:,1:NumG,RV] .- (RC > 0 ? V[1,:,1:NumG,RC] : 0))) :
  sum(MM .* V[1,:,1:NumG,1])
PrecipAcc() = Model.Condensation === nothing ? zeros(NumG) : Array(Model.Condensation.PrecipAcc)[1:NumG]
# relaxation towards saturation (no adjustment): instantaneous P = Rain R_c int max(-a,0) dz [mm/day]
function Pinst(UH)
  RT = Model.RhoThPos
  S = 0.0
  for ic in 1:NumG, iz in axes(UH,2)
    a, = CGSEM.CondensationState(UH[1,iz,ic,1],UH[1,iz,ic,RT],UH[1,iz,ic,RV],RC > 0 ? UH[1,iz,ic,RC] : 0.0,Phys)
    S += MM[iz,ic] * max(-a, 0.0)
  end
  return Model.Rain * Model.RelCloud * S / AreaS * 86400
end
function diag(day, UH, Pacc0, Pacc1, W0, dry0)
  nz = size(UH,2)
  W = sum(MM .* UH[1,:,1:NumG,RV]) / AreaS
  P = Model.Condensation === nothing ? Pinst(UH) : sum(WS .* (Pacc1 .- Pacc0)) / AreaS / chunk
  wmax = 0.0; umax = 0.0; C1 = 0.0; locu = (0.0, 0); locw = (0.0, 0)
  for ic in 1:NumG, iz in 1:nz
    # VectorInvariant: u, v in the layers, w on the interface above layer iz
    uh = sqrt(UH[1,iz,ic,2]^2 + UH[1,iz,ic,3]^2)
    uh > umax && (locu = (round(rad2deg(xS[2,ic]), digits=1), iz))
    umax = max(umax, uh)
    if iz < nz
      w = abs(UH[1,iz,ic,4])
      w > wmax && (locw = (round(rad2deg(xS[2,ic]), digits=1), iz))
      wmax = max(wmax, w)
      C1 = max(C1, w * dtau / (0.5 * (dzH[iz,ic] + dzH[iz+1,ic])))
    end
  end
  # theta of the lowest layer minus theta of the second layer
  dth = [UH[1,1,i,5] / UH[1,1,i,1] - UH[1,2,i,5] / UH[1,2,i,1] for i in 1:NumG]
  dq = [UH[1,1,i,RV] / UH[1,1,i,1] - UH[1,2,i,RV] / UH[1,2,i,1] for i in 1:NumG]
  imx = argmax(dth); imn = argmin(dth)
  dth_max = (round(dth[imx], sigdigits=3), round(rad2deg(xS[2,imx]), digits=1))
  dth_min = (round(dth[imn], sigdigits=3), round(rad2deg(xS[2,imn]), digits=1))
  q = UH[1,:,1:NumG,RV] ./ UH[1,:,1:NumG,1]
  dq_ext = round.(1000 .* extrema(dq), sigdigits=3)
  # surface temperature minus air temperature of the lowest layer, moist as CGSEM.CondensationState:
  # p = p0 (Rd rho theta / p0)^(1/(1-kappa_m)), T = p / (rho Rm)
  SD = Array(Global.SurfaceData.Data)[:,1:NumG]
  function T1(i)
    r = UH[1,1,i,1]; qv = Moist ? UH[1,1,i,RV] / r : 0.0; qc = Moist && RC > 0 ? UH[1,1,i,RC] / r : 0.0
    Rm = Phys.Rd * (1 - qv - qc) + Phys.Rv * qv
    cpm = Phys.Cpd * (1 - qv - qc) + Phys.Cpv * qv + Phys.Cpl * qc
    p = Phys.p0 * (Phys.Rd * UH[1,1,i,5] / Phys.p0)^(1 / (1 - Rm / cpm))
    return p / (r * Rm)
  end
  dTs = [SD[Surfaces.TSurfPos,i] - T1(i) for i in 1:NumG]
  dTs_ext = (round(maximum(dTs), sigdigits=3), round(sum(WS .* dTs) / AreaS, sigdigits=3), round(minimum(dTs), sigdigits=3))
  @info "day $(round(day, digits=3))" P_mm_day=round(P, sigdigits=4) E_mm_day=round((W - W0) / chunk + P, sigdigits=4) W_mm=round(W, sigdigits=5) dry_mass=round((dry(UH) - dry0) / dry0, sigdigits=3) max_uh=round(umax, sigdigits=4) max_w=round(wmax, sigdigits=3) lat_lev_uh=locu lat_lev_w=locw dth12_max=dth_max dth12_min=dth_min dq12_gkg=dq_ext Ts_minus_T1_max_mean_min=dTs_ext qv=round.(extrema(q), sigdigits=4) vert_Courant=round(C1, sigdigits=3) wall_s=round((time_ns() - t0) / 1e9)
  flush(stderr); flush(stdout)
  return W
end
U0H = Array(Examples.InitialConditions(backend,FTB,CG,Metric,Exchange,Phys,Global,Model.InitialProfile,Param))
dry0 = dry(U0H)
W0 = sum(MM .* U0H[1,:,1:NumG,RV]) / AreaS
Pacc0 = zeros(NumG)
# model time at the start of this job [d]
tprev = (Global.TimeStepper.StartTime - (Global.TimeStepper.SimTime + 86400 * Global.TimeStepper.SimDays + 3600 * Global.TimeStepper.SimHours)) / 86400
for ic in 1:nChunk
  global W0, Pacc0
  ic > 1 && Integration.TimeStepper(MethodInt,dt,U,Fcn,CGSEM.JacGPU!,CG,Exchange,Metric,Trans,Phys,
    Param,Grid,Global,Grid.Type,Model.Equation)
  Pacc1 = PrecipAcc()
  # model time (continues after a restart); the last chunk can be shorter (EndDays, wall stop)
  TS = Global.TimeStepper
  global chunk = TS.StartTime / 86400 - tprev
  global tprev = TS.StartTime / 86400
  W0 = diag(tprev, Array(U), Pacc0, Pacc1, W0, dry0)
  Pacc0 = Pacc1
  (TS.WallStop || (TS.EndTime > 0 && TS.StartTime >= TS.EndTime)) && break
end
