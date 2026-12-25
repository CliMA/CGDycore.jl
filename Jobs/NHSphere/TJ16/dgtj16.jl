# DGSEM TJ16 aquaplanet in chunks of CHUNKDAYS days, CHUNKHOURS hours and CHUNKMINUTES minutes
# (driver options with --SimDays=CHUNKDAYS --SimHours=CHUNKHOURS --SimMinutes=CHUNKMINUTES),
# after every chunk one line of global diagnostics: precipitation, vapour, dry mass, winds, q_v, Courant
t0 = time_ns()
# the driver without its MPI.Finalize (the diagnostics reduce over the ranks), finalized at the end
DriverFile = joinpath(pwd(), "Examples", "DriverDG.jl")
include_string(Main, replace(read(DriverFile, String), "MPI.Finalize()" => ""), DriverFile)
nChunk = parse(Int, get(ENV, "NCHUNK", "10"))
chunk = parse(Int, get(ENV, "CHUNKDAYS", "10")) + parse(Int, get(ENV, "CHUNKHOURS", "0")) / 24 +
  parse(Int, get(ENV, "CHUNKMINUTES", "0")) / 1440
NI = DG.NumI
# MPI: sums and extrema over the ranks, the location of an extremum from the rank that holds it
comm = MPI.COMM_WORLD
gsum(x) = MPI.Allreduce(x, +, comm)
gmaxv(x) = MPI.Allreduce(x, max, comm)
gminv(x) = MPI.Allreduce(x, min, comm)
function gmax(v, loc)
  vs = MPI.Allgather(Float64(v), comm)
  r = argmax(vs)
  return vs[r], MPI.bcast(loc, r - 1, comm)
end
wH = Array(DG.w); wZ = Array(DG.V.wZ); Glob = Array(DG.Glob); N = length(wH)
WH = zeros(DG.NumG)
for IF in axes(Glob,2), j in 1:N, i in 1:N
  WH[Glob[i + (j - 1) * N, IF]] = wH[i] * wH[j]
end
JH = Array(Metric.J)[:,:,1:NI]
Jw = JH .* reshape(wZ,:,1,1) .* reshape(WH[1:NI],1,1,:)
dzH = Array(Metric.dz)[:,1:NI]
# surface area per column A = 2 J / h at the lowest node, times the horizontal weights
Area = 2 .* JH[1,1,:] ./ dzH[1,:] .* WH[1:NI]
AreaS = gsum(sum(Area))
xS = Array(Metric.xS)[:,1:NI]
nvec = [(cos(xS[2,i])*cos(xS[1,i]), cos(xS[2,i])*sin(xS[1,i]), sin(xS[2,i])) for i in 1:NI]
RV = Model.RhoVPos; RC = Model.RhoCPos
# moist: rho q_v and rho q_c are part of rho; dry state: rho q_v is a passive tracer
Moist = Model.State == "Moist"
# VectorInvariant: U[2:4] are the Cartesian velocities, not the momenta
VI = ModelType == "VectorInvariant"
dry(V) = gsum(Moist ? sum(Jw .* (V[:,:,1:NI,1] .- V[:,:,1:NI,RV] .- (RC > 0 ? V[:,:,1:NI,RC] : 0))) :
  sum(Jw .* V[:,:,1:NI,1]))
PrecipAcc() = Model.Condensation === nothing ? zeros(NI) : Array(Model.Condensation.PrecipAcc)[1:NI]
# relaxation towards saturation (no adjustment): instantaneous P = Rain R_c int max(-a,0) dz [mm/day]
function Pinst(UH)
  RT = Model.RhoThPos
  S = 0.0
  for i in 1:NI, iz in axes(UH,2), k in axes(UH,1)
    a, = CGSEM.CondensationState(UH[k,iz,i,1],UH[k,iz,i,RT],UH[k,iz,i,RV],RC > 0 ? UH[k,iz,i,RC] : 0.0,Phys)
    S += Jw[k,iz,i] * max(-a, 0.0)
  end
  return Model.Rain * Model.RelCloud * gsum(S) / AreaS * 86400
end
# env COLDUMP=1: after every chunk the columns with the largest |w| and the largest horizontal
# wind, printed by the rank that holds it: per node the height, w, u_h, theta, q_v, the
# supersaturation q_v - q_vs and q_c
ColDump = get(ENV, "COLDUMP", "0") == "1"
xwZ = DG.V.xwZCPU
function coldump(day, UH, i, wloc, name="max|w|")
  r = argmax(MPI.Allgather(Float64(wloc), comm)) - 1
  MPI.Comm_rank(comm) == r || return
  n = nvec[i]
  io = IOBuffer()
  println(io, "column day $(round(day, digits=4)) lat $(round(rad2deg(xS[2,i]), digits=2)) ",
    "lon $(round(rad2deg(xS[1,i]), digits=2)) $name $(round(wloc, sigdigits=3))")
  println(io, " iz K    z[m]  w[m/s] uh[m/s] theta[K] qv[g/kg] qv-qvs[g/kg] qc[g/kg]")
  z = 0.0
  for iz in axes(UH,2)
    for K in axes(UH,1)
      rho = UH[K,iz,i,1]
      w = (n[1]*UH[K,iz,i,2] + n[2]*UH[K,iz,i,3] + n[3]*UH[K,iz,i,4]) / rho
      uh = sqrt(max((UH[K,iz,i,2]^2 + UH[K,iz,i,3]^2 + UH[K,iz,i,4]^2) / rho^2 - w^2, 0.0))
      qc = RC > 0 ? UH[K,iz,i,RC] : 0.0
      a, = CGSEM.CondensationState(rho,UH[K,iz,i,5],UH[K,iz,i,RV],qc,Phys)
      println(io, lpad(iz,3), lpad(K,2), lpad(round(z + (1 + xwZ[K]) / 2 * dzH[iz,i], digits=0), 8),
        lpad(round(w, digits=3), 8), lpad(round(uh, digits=2), 8), lpad(round(UH[K,iz,i,5] / rho, digits=2), 9),
        lpad(round(1000 * UH[K,iz,i,RV] / rho, digits=3), 9), lpad(round(-1000 * a / rho, digits=4), 13),
        lpad(round(1000 * qc / rho, digits=4), 9))
    end
    z += dzH[iz,i]
  end
  print(String(take!(io))); flush(stdout)
end
function diag(day, UH, Pacc0, Pacc1, W0, dry0)
  W = gsum(sum(Jw .* UH[:,:,1:NI,RV])) / AreaS
  P = Model.Condensation === nothing ? Pinst(UH) : gsum(sum(Area .* (Pacc1 .- Pacc0))) / AreaS / chunk
  q = UH[:,:,1:NI,RV] ./ UH[:,:,1:NI,1]
  wmax = 0.0; umax = 0.0; C1 = 0.0; locu = (0.0, 0, 0); locw = (0.0, 0, 0); iw = 1; iu = 1
  for i in 1:NI, iz in axes(UH,2), k in axes(UH,1)
    n = nvec[i]; r = VI ? 1.0 : UH[k,iz,i,1]
    m = (UH[k,iz,i,2], UH[k,iz,i,3], UH[k,iz,i,4])
    w = (n[1]*m[1] + n[2]*m[2] + n[3]*m[3]) / r
    uh = sqrt(max(sum(abs2, m) / r^2 - w^2, 0.0))
    abs(w) > wmax && (locw = (round(rad2deg(xS[2,i]), digits=1), iz, k); iw = i)
    uh > umax && (locu = (round(rad2deg(xS[2,i]), digits=1), iz, k); iu = i)
    wmax = max(wmax, abs(w)); umax = max(umax, uh)
    C1 = max(C1, abs(w) * dtau / (wZ[k] * dzH[iz,i] / 2))
  end
  ColDump && coldump(day, UH, iw, wmax)
  ColDump && coldump(day, UH, iu, umax, "max|uh|")
  wmax, locw = gmax(wmax, locw)
  umax, locu = gmax(umax, locu)
  C1 = gmaxv(C1)
  # theta of the surface node minus theta of the second node of the lowest element
  dth = [UH[1,1,i,5] / UH[1,1,i,1] - UH[2,1,i,5] / UH[2,1,i,1] for i in 1:NI]
  dq = [UH[1,1,i,RV] / UH[1,1,i,1] - UH[2,1,i,RV] / UH[2,1,i,1] for i in 1:NI]
  imx = argmax(dth); imn = argmin(dth)
  vmx, lmx = gmax(dth[imx], rad2deg(xS[2,imx]))
  vmn, lmn = gmax(-dth[imn], rad2deg(xS[2,imn]))
  dth_max = (round(vmx, sigdigits=3), round(lmx, digits=1))
  dth_min = (round(-vmn, sigdigits=3), round(lmn, digits=1))
  dq_ext = round.(1000 .* (gminv(minimum(dq)), gmaxv(maximum(dq))), sigdigits=3)
  # surface temperature minus air temperature of the surface node, moist as Models.MoistDG:
  # Rd rho theta = Rm rho T (p0/p)^kappa_m, p = p0 (Rd rho theta / p0)^(1/(1-kappa_m)), T = p / (rho Rm)
  SD = Array(Global.SurfaceData.Data)[:,1:NI]
  function T1(i)
    r = UH[1,1,i,1]; qv = Moist ? UH[1,1,i,RV] / r : 0.0; qc = Moist && RC > 0 ? UH[1,1,i,RC] / r : 0.0
    Rm = Phys.Rd * (1 - qv - qc) + Phys.Rv * qv
    cpm = Phys.Cpd * (1 - qv - qc) + Phys.Cpv * qv + Phys.Cpl * qc
    p = Phys.p0 * (Phys.Rd * UH[1,1,i,5] / Phys.p0)^(1 / (1 - Rm / cpm))
    return p / (r * Rm)
  end
  dTs = [SD[Surfaces.TSurfPos,i] - T1(i) for i in 1:NI]
  dTs_ext = (round(gmaxv(maximum(dTs)), sigdigits=3), round(gsum(sum(Area .* dTs)) / AreaS, sigdigits=3), round(gminv(minimum(dTs)), sigdigits=3))
  # collective calls on all ranks, the print on rank 0
  dm = dry(UH)
  qext = (gminv(minimum(q)), gmaxv(maximum(q)))
  MPI.Comm_rank(comm) == 0 && @info "day $(round(day, digits=3))" P_mm_day=round(P, sigdigits=4) E_mm_day=round((W - W0) / chunk + P, sigdigits=4) W_mm=round(W, sigdigits=5) dry_mass=round((dm - dry0) / dry0, sigdigits=3) max_uh=round(umax, sigdigits=4) max_w=round(wmax, sigdigits=3) lat_lev_uh=locu lat_lev_w=locw dth12_max=dth_max dth12_min=dth_min dq12_gkg=dq_ext Ts_minus_T1_max_mean_min=dTs_ext qv=round.(qext, sigdigits=4) vert_Courant=round(C1, sigdigits=3) wall_s=round((time_ns() - t0) / 1e9)
  flush(stderr); flush(stdout)
  return W
end
# reference of the dry mass and the vapour from the initial state on one process; with several
# ranks a second call of InitialConditions after the run hangs, the reference is then the end of
# the first chunk (dry mass drift from there, no E on the first line)
if MPI.Comm_size(comm) == 1
  U0H = Array(Examples.InitialConditions(backend,FTB,DG,Metric,Phys,Global,Model.InitialProfile,Param))
  dry0 = dry(U0H)
  W0 = gsum(sum(Jw .* U0H[:,:,1:NI,RV])) / AreaS
else
  dry0 = dry(Array(U))
  W0 = NaN
end
Pacc0 = zeros(NI)
# model time at the start of this job [d]
tprev = (Global.TimeStepper.StartTime - (Global.TimeStepper.SimTime + 86400 * Global.TimeStepper.SimDays + 3600 * Global.TimeStepper.SimHours +
  60 * Global.TimeStepper.SimMinutes)) / 86400
for ic in 1:nChunk
  global W0, Pacc0
  ic > 1 && Integration.TimeStepper(MethodInt,dt,U,Fcn,Jac,DG,Exchange,Metric,Trans,Phys,Param,Grid,Global,Grid.Type,VelForm)
  Pacc1 = PrecipAcc()
  # model time (continues after a restart); the last chunk can be shorter (EndDays, wall stop)
  TS = Global.TimeStepper
  global chunk = TS.StartTime / 86400 - tprev
  global tprev = TS.StartTime / 86400
  W0 = diag(tprev, Array(U), Pacc0, Pacc1, W0, dry0)
  Pacc0 = Pacc1
  (TS.WallStop || (TS.EndTime > 0 && TS.StartTime >= TS.EndTime)) && break
end
MPI.Finalize()
