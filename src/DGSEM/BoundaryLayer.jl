# Surface fluxes and vertical diffusion for DGSEM with the functions of CGSEM (module Surfaces).
# The lowest element plays the role of the lowest CGSEM layer: its mass weighted mean state gives
# the surface data (Model.SurfaceValues, Model.SurfaceFluxValues at z = h/2) and the eddy
# diffusivity rho*K (Model.Eddy with z_a = J_1 w_1 / A of the surface node); the surface fluxes of
# Model.SurfaceFluxRhs and the surface stress are the flux at the bottom face (the surface node
# of the lowest element). Their linearization in the mean of the lowest element is part of the
# implicit diffusion solve.
#
# Vertical diffusion d(rho phi)/dt = 1/A d/dz (A rho K dphi/dz) of phi = U/rho, A = 2 J / h,
# LDG in each column with alternating fluxes (phi from the element below, the diffusive flux
# from the element above), no flux at the surface and the top. The sum of J wZ U over the
# column is conserved, the face area of a flux is that of the upper element on both sides.
# Momentum: phi are the Cartesian velocity components, scalars: theta and the tracers q.
#
# L is part of the right hand side and the stage matrix of the
# Rosenbrock method is factorized approximately (AMF), (I - fac J) ~ (I - fac J_A)(I - fac J_D),
# after the HDG solve k <- (I - fac J_D)^{-1} k (JacDiff). J_D is the Jacobian of L phi with
# phi = U / rho, including the dependence on rho: d(L phi) = L (dU - phi drho) / rho (rho, phi and
# rho K frozen at the first stage). The row of rho is zero, k_rho is that of the HDG solve, so
# (R - fac L) y = k - phi k_rho, k = R y + phi k_rho. Without the term phi k_rho the W-method is
# unstable for stiff diffusion (thin elements, the missing part of J_D is as stiff as L).
# The solve is a block tridiagonal Thomas algorithm per column.

@inline function SumLowestElement(U,J,wZ,IC,iv,::Val{M}) where {M}
  s = zero(eltype(U))
  @unroll for K = 1 : M
    s += wZ[K] * J[K,1,IC] * U[K,1,IC,iv]
  end
  return s
end

# mass weighted mean of the lowest element, the velocity in local (east, north, 0) components on
# the sphere, in Cartesian components on Cartesian grids (CART); VI: U[2:4] are the velocities of
# the vector invariant form (volume mean), not the momenta
@inline function MeanLowestElement(U,Aux,J,wZ,IC,lon,lat,::Val{NV},::Val{M},::Val{CART},
  ::Val{VI}=Val(false)) where {NV,M,CART,VI}
  FT = eltype(U)
  Vol = FT(0)
  pm = FT(0)
  @unroll for K = 1 : M
    Vol += wZ[K] * J[K,1,IC]
    pm += wZ[K] * J[K,1,IC] * Aux[K,1,IC,1]
  end
  invVol = FT(1) / Vol
  Um = ntuple(iv -> SumLowestElement(U,J,wZ,IC,iv,Val(M)) * invVol, Val(NV))
  invRho = VI ? FT(1) : FT(1) / Um[1]
  if CART
    UC = SVector{NV,FT}(ntuple(iv -> 2 <= iv <= 4 ? Um[iv] * invRho : Um[iv], Val(NV)))
    return UC, pm * invVol, Vol
  end
  slon, clon = sincos(lon)
  slat, clat = sincos(lat)
  ue = (-slon * Um[2] + clon * Um[3]) * invRho
  un = (-slat * clon * Um[2] - slat * slon * Um[3] + clat * Um[4]) * invRho
  Uloc = SVector{NV,FT}(ntuple(iv -> iv == 2 ? ue : iv == 3 ? un : iv == 4 ? FT(0) : Um[iv], Val(NV)))
  return Uloc, pm * invVol, Vol
end

# state of the surface node (trace of the polynomial at z = 0) for the Robin condition
# -K dphi/dz(0) = C |v_a| (phi_S - phi(0)), velocity as in MeanLowestElement
@inline function NodeLowest(U,Aux,IC,lon,lat,::Val{NV},::Val{CART},::Val{VI}=Val(false)) where {NV,CART,VI}
  FT = eltype(U)
  U1 = ntuple(iv -> U[1,1,IC,iv], Val(NV))
  p1 = Aux[1,1,IC,1]
  invRho = VI ? FT(1) : FT(1) / U1[1]
  if CART
    return SVector{NV,FT}(ntuple(iv -> 2 <= iv <= 4 ? U1[iv] * invRho : U1[iv], Val(NV))), p1
  end
  slon, clon = sincos(lon)
  slat, clat = sincos(lat)
  ue = (-slon * U1[2] + clon * U1[3]) * invRho
  un = (-slat * clon * U1[2] - slat * slon * U1[3] + clat * U1[4]) * invRho
  return SVector{NV,FT}(ntuple(iv -> iv == 2 ? ue : iv == 3 ? un : iv == 4 ? FT(0) : U1[iv], Val(NV))), p1
end

@kernel inbounds = true function SurfaceDGKernel!(SurfaceValues!,SurfaceFluxValues!,Eddy,SD,KV,
  @Const(U),@Const(Aux),@Const(J),@Const(dz),@Const(wZ),@Const(VolSurfV),@Const(xS),@Const(NVV),@Const(LandClass),
  ::Val{NV},::Val{M},::Val{EDDY},::Val{CART},::Val{ROBIN},::Val{VI}) where {NV,M,EDDY,CART,ROBIN,VI}
  IC, = @index(Global, NTuple)
  NumI = @uniform @ndrange()[1]

  if IC <= NumI
    FT = eltype(U)
    lon = xS[1,IC]
    lat = xS[2,IC]
    # exchange state: the surface node (Robin condition at z = 0) or the mean of the element
    if ROBIN
      Um, pm = NodeLowest(U,Aux,IC,lon,lat,Val(NV),Val(CART),Val(VI))
    else
      Um, pm, _ = MeanLowestElement(U,Aux,J,wZ,IC,lon,lat,Val(NV),Val(M),Val(CART),Val(VI))
    end
    SDC = view(SD,:,IC)
    SurfaceValues!(SDC,(lon,lat),Um,pm)
    # surface normal: local frame on the sphere, normal of the bottom face (terrain) on Cartesian grids
    nS = CART ? SVector{3,FT}(NVV[1,1,1,IC],NVV[2,1,1,IC],NVV[3,1,1,IC]) : SVector{3,FT}(0,0,1)
    SurfaceFluxValues!(SDC,FT(0.5) * dz[1,IC],Um,pm,nS,LandClass[IC])
    # eddy coefficient of Reed and Jablonowski (2012) at each node with the rho and p of the node:
    # constant below p_pbl, decaying above; z_a = M_1 / A = J_1 w_1 / A of the surface node, the
    # inverse of the factor VolSurfV / J of the surface flux
    if EDDY
      L = J[1,1,IC] / VolSurfV[1,IC]
      for Iz = 1 : size(KV,2)
        @unroll for K = 1 : M
          KV[K,Iz,IC] = Eddy(SVector(U[K,Iz,IC,1]),SDC,Aux[K,Iz,IC,1],L,FT(100))
        end
      end
    end
  end
end

# surface fluxes as the flux at the bottom face of the lowest element, treated like the vertical
# interface fluxes of the Riemann solver: the flux per area F_S (transfer velocity C |v_a| times the
# difference to the surface value, CGSEM functions) times the face area VolSurfV[1,IC] =
# |J grad xi_3| / wZ_1 at the surface node, divided by the mass matrix in ScaleMassMatrix! with
# the other fluxes; n_S the unit normal of the face (NVV). The bulk formulas take the mass weighted
# mean of the element at z = h/2 (exchange point off the wall)
@kernel inbounds = true function SurfaceSourceDGKernel!(SurfaceFluxRhs!,F,@Const(U),@Const(Aux),
  @Const(SD),@Const(J),@Const(dz),@Const(wZ),@Const(xS),@Const(VolSurfV),@Const(NVV),
  @Const(DragFac),::Val{NV},::Val{M},::Val{SCALAR},::Val{MOM},::Val{CART},::Val{ROBIN},::Val{VI}) where
  {NV,M,SCALAR,MOM,CART,ROBIN,VI}
  IC, = @index(Global, NTuple)
  NumI = @uniform @ndrange()[1]

  if IC <= NumI
    FT = eltype(F)
    lon = xS[1,IC]
    lat = xS[2,IC]
    h1 = dz[1,IC]
    Surf = VolSurfV[1,IC]
    Um, pm, Vol = MeanLowestElement(U,Aux,J,wZ,IC,lon,lat,Val(NV),Val(M),Val(CART),Val(VI))
    if SCALAR
      # SurfaceFluxRhs! adds F_S / dz; Robin: the surface node at z = 0, dzS -> 0 removes the
      # reduction of T_S to the pressure half a layer above the surface
      if ROBIN
        Ue, pe = NodeLowest(U,Aux,IC,lon,lat,Val(NV),Val(CART),Val(VI))
        dzS = FT(1.0e-3) * h1
      else
        Ue, pe = Um, pm
        dzS = h1
      end
      FU = zero(MVector{NV,FT})
      SurfaceFluxRhs!(FU,Ue,pe,dzS,view(SD,:,IC))
      @unroll for iv = 1 : NV
        if iv < 2 || iv > 4
          F[1,1,IC,iv] += dzS * FU[iv] * Surf
        end
      end
    end
    if MOM
      # surface stress rho CM |v_a| v_t of the mean momentum
      n1 = NVV[1,1,1,IC]
      n2 = NVV[2,1,1,IC]
      n3 = NVV[3,1,1,IC]
      invVol = FT(1) / Vol
      m1 = SumLowestElement(U,J,wZ,IC,2,Val(M)) * invVol
      m2 = SumLowestElement(U,J,wZ,IC,3,Val(M)) * invVol
      m3 = SumLowestElement(U,J,wZ,IC,4,Val(M)) * invVol
      nm = n1 * m1 + n2 * m2 + n3 * m3
      c = -DragFac[IC] * SD[Surfaces.CMPos,IC] * SD[Surfaces.UaPos,IC] * Surf
      F[1,1,IC,2] += c * (m1 - nm * n1)
      F[1,1,IC,3] += c * (m2 - nm * n2)
      F[1,1,IC,4] += c * (m3 - nm * n3)
    end
  end
end

# the operator L in flux form, F += J L phi = r (right hand side):
# volume term and face fluxes A rho K dphi/dz (area factor J 2/h) like the interface fluxes, the
# division by the mass matrix follows in ScaleMassMatrix!
@kernel inbounds = true function VerticalDiffusionDGKernel!(F,@Const(U),@Const(KV),@Const(J),
  @Const(dz),@Const(D),@Const(wZ),ivS,ivE,::Val{M}) where {M}
  IC, = @index(Global, NTuple)
  NumI = @uniform @ndrange()[1]

  if IC <= NumI
    FT = eltype(F)
    Nz = size(U,2)
    invw1 = FT(1) / wZ[1]
    invwM = FT(1) / wZ[M]
    for iv = ivS : ivE
      for Iz = 1 : Nz
        c = FT(2) / dz[Iz,IC]
        # A rho K dphi/dz at the nodes
        As = MVector{M,FT}(undef)
        @unroll for i = 1 : M
          g = FT(0)
          @unroll for j = 1 : M
            g += D[i,j] * U[j,Iz,IC,iv] / U[j,Iz,IC,1]
          end
          if i == 1 && Iz > 1
            g += invw1 * (U[1,Iz,IC,iv] / U[1,Iz,IC,1] - U[M,Iz-1,IC,iv] / U[M,Iz-1,IC,1])
          end
          As[i] = J[i,Iz,IC] * c * KV[i,Iz,IC] * c * g
        end
        # flux of the upper element at the top face
        sTop = FT(0)
        if Iz < Nz
          cP = FT(2) / dz[Iz+1,IC]
          g = FT(0)
          @unroll for j = 1 : M
            g += D[1,j] * U[j,Iz+1,IC,iv] / U[j,Iz+1,IC,1]
          end
          g += invw1 * (U[1,Iz+1,IC,iv] / U[1,Iz+1,IC,1] - U[M,Iz,IC,iv] / U[M,Iz,IC,1])
          sTop = J[1,Iz+1,IC] * cP * KV[1,Iz+1,IC] * cP * g
        end
        @unroll for i = 1 : M
          r = FT(0)
          @unroll for l = 1 : M
            r += D[i,l] * As[l]
          end
          if i == M
            r += invwM * (sTop - As[M])
          end
          if i == 1 && Iz == 1
            r += invw1 * As[1]
          end
          F[i,Iz,IC,iv] += r
        end
      end
    end
  end
end

# TKE closure of CGSEM (Models.TKEModel) at the nodes, rho e is the tracer at TkePos (transport
# by the DG tracer fluxes, diffusion by the LDG operator). Per node: e = max(rho e / rho, EMin),
# the element-local vertical derivatives of the tangential velocity and of theta_v,
#   S^2 = |d v_t / dz|^2,  N^2 = g d ln(theta_v) / dz,
# the height z above the surface, at least wZ_1 h_1 / 2 (the surface node), the mixing length
# l(z,e,N^2), K = Cm l sqrt(e). Writes rho K to KV and adds J times the production rho K (S^2 + max(-N^2,0))
# and the sinks -r rho e to F, r = (eps + K max(N^2,0)) / e with the clamped e: the sinks are linear
# in the actual rho e and vanish with it (rho e stays non-negative, with e_min alone the sinks of a
# stable layer drive rho e below zero). r goes to DTke for the implicit solve. With SURFPROD the
# shear production of the surface node is u*^3 / (kappa z) of the surface layer.
@kernel inbounds = true function TkeDGKernel!(Turb,F,KV,DTke,@Const(U),@Const(SD),@Const(J),@Const(dz),
  @Const(D),@Const(xw),@Const(wZ),@Const(NVV),Grav,Eps1,TkePos,RhoVPos,RhoCPos,::Val{M},
  ::Val{SURFPROD}) where {M,SURFPROD}
  IC, = @index(Global, NTuple)
  NumI = @uniform @ndrange()[1]

  if IC <= NumI
    FT = eltype(F)
    Nz = size(U,2)
    zMin = FT(0.5) * wZ[1] * dz[1,IC]
    zB = FT(0)
    for Iz = 1 : Nz
      h = dz[Iz,IC]
      c = FT(2) / h
      @unroll for i = 1 : M
        d1 = FT(0)
        d2 = FT(0)
        d3 = FT(0)
        dTh = FT(0)
        @unroll for j = 1 : M
          Rho = U[j,Iz,IC,1]
          d1 += D[i,j] * U[j,Iz,IC,2] / Rho
          d2 += D[i,j] * U[j,Iz,IC,3] / Rho
          d3 += D[i,j] * U[j,Iz,IC,4] / Rho
          dTh += D[i,j] * ThetaVDG(U,j,Iz,IC,RhoVPos,RhoCPos,Eps1)
        end
        n1 = NVV[1,i,Iz,IC]
        n2 = NVV[2,i,Iz,IC]
        n3 = NVV[3,i,Iz,IC]
        dn = n1 * d1 + n2 * d2 + n3 * d3
        S2 = c * c * ((d1 - dn * n1)^2 + (d2 - dn * n2)^2 + (d3 - dn * n3)^2)
        Rho = U[i,Iz,IC,1]
        N2 = Grav * c * dTh / ThetaVDG(U,i,Iz,IC,RhoVPos,RhoCPos,Eps1)
        RhoE = max(U[i,Iz,IC,TkePos], FT(0))
        e = max(RhoE / Rho, Turb.EMin)
        z = max(zB + FT(0.5) * (xw[i] + FT(1)) * h, zMin)
        l = Models.MixingLength(Turb,z,e,N2)
        K = Models.EddyDiffusivity(Turb,l,e)
        KV[i,Iz,IC] = Rho * K
        P = K * (S2 + max(-N2, FT(0)))
        if SURFPROD && Iz == 1 && i == 1
          uStar = SD[Surfaces.uStarPos,IC]
          P = uStar * uStar * uStar / (Turb.Karman * z) + K * max(-N2, FT(0))
        end
        r = (Models.Dissipation(Turb,l,e) + K * max(N2, FT(0))) / e
        # times J: added before the division by the mass matrix
        F[i,Iz,IC,TkePos] += J[i,Iz,IC] * (Rho * P - r * RhoE)
        DTke[i,Iz,IC] = r
      end
      zB += h
    end
  end
end

# virtual potential temperature (unsaturated) of the TKE closure
@inline function ThetaVDG(U,K,Iz,IC,RhoVPos,RhoCPos,Eps1)
  FT = eltype(U)
  Rho = U[K,Iz,IC,1]
  qv = RhoVPos > 0 ? U[K,Iz,IC,RhoVPos] / Rho : FT(0)
  qc = RhoCPos > 0 ? U[K,Iz,IC,RhoCPos] / Rho : FT(0)
  return U[K,Iz,IC,5] / Rho * (FT(1) + Eps1 * qv - qc)
end

# boundary layer in flux form, called with the interface fluxes before ScaleMassMatrix!: surface
# data and eddy coefficients, the surface fluxes at the bottom face, J times the TKE sources and
# the vertical diffusion
function SurfaceFluxDG!(F,U,Aux,KV,DTke,DG,Metric,Phys,Global)
  Model = Global.Model
  (Model.SurfaceFlux || Model.SurfaceFluxMom || Model.VerticalDiffusion || Model.VerticalDiffusionMom) ||
    return nothing
  FT = eltype(F)
  backend = get_backend(F)
  NumI = DG.NumI
  M = DG.V.OrdPolyZ + 1
  NV = Model.NumV + Model.NumTr
  group = (min(Global.ParallelCom.NumberThreadGPU,NumI),)
  ndrange = (NumI,)
  SD = Global.SurfaceData.Data
  Diff = Model.VerticalDiffusion || Model.VerticalDiffusionMom
  Cart = Global.Grid.Form isa Grids.CartesianGrid
  VI = Model.ModelType == "VectorInvariant"
  KSurfaceDGKernel! = SurfaceDGKernel!(backend,group)
  KSurfaceDGKernel!(Model.SurfaceValues,Model.SurfaceFluxValues,Model.Eddy,SD,KV,U,Aux,Metric.J,
    Metric.dz,DG.V.wZ,Metric.VolSurfV,Metric.xS,Metric.NVV,Global.LandUseData.LandClass,Val(NV),Val(M),
    Val(Diff && !Model.Turbulence),Val(Cart),Val(Model.SurfaceRobin),Val(VI),ndrange=ndrange)
  if Model.SurfaceFlux || Model.SurfaceFluxMom
    KSurfaceSourceDGKernel! = SurfaceSourceDGKernel!(backend,group)
    # without scalar fluxes SurfaceFluxRhs is not set (a String), it must not reach the kernel
    KSurfaceSourceDGKernel!(Model.SurfaceFlux ? Model.SurfaceFluxRhs : nothing,F,U,Aux,SD,Metric.J,
      Metric.dz,DG.V.wZ,Metric.xS,Metric.VolSurfV,Metric.NVV,Global.LandUseData.DragFac,Val(NV),
      Val(M),Val(Model.SurfaceFlux),Val(Model.SurfaceFluxMom),Val(Cart),Val(Model.SurfaceRobin),
      Val(VI),ndrange=ndrange)
  end
  if Model.Turbulence
    KTkeDGKernel! = TkeDGKernel!(backend,group)
    KTkeDGKernel!(Model.TurbulenceSource,F,KV,DTke,U,SD,Metric.J,Metric.dz,DG.V.DSZ,DG.V.xwZ,DG.V.wZ,
      Metric.NVV,FT(Phys.Grav),FT(Phys.Rv / Phys.Rd - 1),Model.TkePos,Model.RhoVPos,Model.RhoCPos,
      Val(M),Val(Model.SurfaceFluxMom),ndrange=ndrange)
  end
  # with --DiffusionTensor the 3-D operator Diffusion3DDG! follows in FcnSplit!
  if Diff && Model.DiffusionTensor == "none" && !Model.Smagorinsky
    ivS, ivE = DiffusionRange(Model)
    KVerticalDiffusionDGKernel! = VerticalDiffusionDGKernel!(backend,group)
    KVerticalDiffusionDGKernel!(F,U,KV,Metric.J,Metric.dz,DG.V.DSZ,DG.V.wZ,ivS,ivE,Val(M),
      ndrange=ndrange)
  end
end

# momentum 2:4 with VerticalDiffusionMom or Smagorinsky, theta and the tracers 5:NV with VerticalDiffusion
function DiffusionRange(Model)
  NV = Model.NumV + Model.NumTr
  ivS = Model.VerticalDiffusionMom || Model.Smagorinsky ? 2 : Model.TracerOnly ? Model.NumV + 1 : 5
  ivE = Model.VerticalDiffusion ? NV : 4
  return ivS, ivE
end

# variables of the column solve of JacDiff: with --ImplicitVerticalAdvection also the momentum
# (Conservative) and theta, whatever is diffused
function JacRange(Model)
  if Model.ImplicitVerticalAdvection
    NV = Model.NumV + Model.NumTr
    return Model.ModelType == "VectorInvariant" ? 5 : 2, NV
  end
  return DiffusionRange(Model)
end

# implicit vertical diffusion in the Rosenbrock stages, wrapper of the Jacobian of the dynamics
struct JacDiff{JT,AT2<:AbstractArray,AT3<:AbstractArray,AT4<:AbstractArray}
  Jac::JT
  UJ::AT4
  Rho::AT3
  K::AT3
  KM::AT3
  bM::AT3
  Crow::AT3
  DTke::AT3
  Cs::AT2
end

Base.getproperty(J::JacDiff, s::Symbol) =
  s in (:Jac, :UJ, :Rho, :K, :KM, :bM, :Crow, :DTke, :Cs) ? getfield(J, s) : getproperty(getfield(J, :Jac), s)
Base.setproperty!(J::JacDiff, s::Symbol, x) = setproperty!(getfield(J, :Jac), s, x)

function JacDiff(backend,FT,M,nz,DG,Jac,NV)
  Z() = KernelAbstractions.zeros(backend,FT,M,nz,DG.NumI)
  return JacDiff(Jac,KernelAbstractions.zeros(backend,FT,M,nz,DG.NumI,NV),Z(),Z(),Z(),Z(),Z(),Z(),
    KernelAbstractions.zeros(backend,FT,NV,DG.NumI))
end

function Jac!(U,fac,DG,Metric,Phys,Cache,JCache::JacDiff,Global)
  Jac!(U,fac,DG,Metric,Phys,Cache,JCache.Jac,Global)
  @views copyto!(JCache.Rho,U[:,:,1:DG.NumI,1])
  @views copyto!(JCache.UJ,U[:,:,1:DG.NumI,1:size(JCache.UJ,4)])
  copyto!(JCache.K,Cache.KV)
  if Model_KMZero(Global.Model)
    fill!(JCache.KM,zero(eltype(JCache.KM)))
  else
    copyto!(JCache.KM,Cache.KM)
  end
  copyto!(JCache.DTke,Cache.DTke)
  # transfer velocities Cs of the surface fluxes, F_S = -Cs rho_a (phi_a - phi_S)
  Model = Global.Model
  SD = Global.SurfaceData.Data
  Cs = JCache.Cs
  Cs .= 0
  @views Ua = SD[Surfaces.UaPos,:]
  if Model.SurfaceFluxMom
    @views Cs[2:4,:] .= reshape(Global.LandUseData.DragFac .* SD[Surfaces.CMPos,:] .* Ua,1,:)
  end
  if Model.SurfaceFlux
    @views @. Cs[Model.RhoThPos,:] = SD[Surfaces.CTPos,:] * Ua
    if Model.RhoVPos > 0
      @views @. Cs[Model.RhoVPos,:] = SD[Surfaces.CHPos,:] * Ua
    end
  end
end

# momentum rows without the boundary layer K (implicit advection only)
Model_KMZero(Model) = Model.ImplicitVerticalAdvection && !Model.Smagorinsky && !Model.VerticalDiffusionMom

function Solve!(k,v,Jac::JacDiff,fac,DG::FiniteElements.DGElement,Metric,Global)
  Solve!(k,v,Jac.Jac,fac,DG,Metric,Global)
  backend = get_backend(k)
  NumI = DG.NumI
  M = DG.V.OrdPolyZ + 1
  ivS, ivE = JacRange(Global.Model)
  group = (min(Global.ParallelCom.NumberThreadGPU,NumI),)
  KSolveDiffusionDGKernel! = SolveDiffusionDGKernel!(backend,group)
  Model = Global.Model
  Cart = Global.Grid.Form isa Grids.CartesianGrid
  VI = Model.ModelType == "VectorInvariant"
  Surf = Model.SurfaceFlux || Model.SurfaceFluxMom
  # the evaporation adds mass (Surfaces.SurfaceFlux with State Moist)
  MassPos = Model.SurfaceFlux && Model.State == "Moist" && !Model.TracerOnly ? Model.RhoVPos : 0
  @views KSolveDiffusionDGKernel!(k[:,:,1:NumI,:],Jac.bM,Jac.Crow,Jac.Rho,Jac.K,Jac.KM,Metric.J,Metric.dz,
    DG.V.DSZ,DG.V.wZ,Jac.Cs,Metric.VolSurfV,Jac.DTke,Jac.UJ,Metric.xS,eltype(k)(fac),ivS,ivE,
    Model.TkePos,MassPos,Val(M),Val(Surf),Val(Model.Turbulence),Val(Model.SurfaceRobin),
    Val(Model.ImplicitVerticalAdvection),Val(Cart),Val(VI),ndrange=(NumI,))
end

# LU without pivoting (R - fac L is a diagonal scaling of a symmetric positive definite matrix)
@inline function LUDiff!(A::MMatrix{M,M}) where {M}
  @unroll for k = 1 : M - 1
    @unroll for i = k + 1 : M
      if i > k
        A[i,k] /= A[k,k]
        @unroll for j = k + 1 : M
          if j > k
            A[i,j] -= A[i,k] * A[k,j]
          end
        end
      end
    end
  end
end

@inline function SolveLUDiff!(x::MVector{M},A::MMatrix{M,M}) where {M}
  @unroll for i = 2 : M
    @unroll for j = 1 : M
      if j < i
        x[i] -= A[i,j] * x[j]
      end
    end
  end
  @unroll for ii = 1 : M
    i = M + 1 - ii
    @unroll for j = 1 : M
      if j > i
        x[i] -= A[i,j] * x[j]
      end
    end
    x[i] /= A[i,i]
  end
end

# LU with partial pivoting (implicit vertical advection, R - fac (L + A) is not symmetric)
@inline function LUPivDiff!(A::MMatrix{M,M},p::MVector{M}) where {M}
  @unroll for i = 1 : M
    p[i] = i
  end
  @unroll for k = 1 : M - 1
    m = k
    @unroll for i = k + 1 : M
      if i > k && abs(A[i,k]) > abs(A[m,k])
        m = i
      end
    end
    if m != k
      @unroll for j = 1 : M
        t = A[k,j]
        A[k,j] = A[m,j]
        A[m,j] = t
      end
      pk = p[k]
      p[k] = p[m]
      p[m] = pk
    end
    @unroll for i = k + 1 : M
      if i > k
        A[i,k] /= A[k,k]
        @unroll for j = k + 1 : M
          if j > k
            A[i,j] -= A[i,k] * A[k,j]
          end
        end
      end
    end
  end
end

@inline function SolveLUPivDiff!(x::MVector{M},A::MMatrix{M,M},p::MVector{M},y::MVector{M}) where {M}
  @unroll for i = 1 : M
    y[i] = x[p[i]]
  end
  @unroll for i = 1 : M
    x[i] = y[i]
  end
  SolveLUDiff!(x,A)
end

# rows of the column operator L of VerticalDiffusionDGKernel! (phi -> r) in the element Iz:
# r_i = sum_j LS[i,j] phi_{Iz,j} + Ll[i] phi_{Iz-1,M} + (i == M) sum_j Lu[j] phi_{Iz+1,j}
# --ImplicitVerticalAdvection: A is the strong DG form of -d(rho w phi) with the frozen vertical
# mass flux G of the nodes and upwind face values (G* the mean of both sides, zero at the ground and
# the top), (rho phi)_i' = -1/J_i [sum_l D_il G_l phi_l + d_iM/w_M (G*_t phi*_t - G_M phi_M)
# - d_i1/w_1 (G*_b phi*_b - G_1 phi_1)]; w^T D = e_M - e_1 gives sum_i w_i J_i (rho phi)_i' =
# -(G*_t phi*_t - G*_b phi*_b), so the column sum is conserved. The upwind value from below
# couples row 1 to node M of the lower element (Al), from above row M to node 1 of the upper
# element (Crow), as the diffusion.
# MassPos > 0: the surface flux of rho q_v at MassPos also enters rho (evaporation). L and A keep
# the column sum, so the solve changes the column mass of rho q_v only by the implicit part of the
# surface flux; the same change goes to rho at the surface node, where the surface flux enters F,
# else the dry mass rho - rho q_v - rho q_c drifts (1e-10 per day in TJ16).
@kernel inbounds = true function SolveDiffusionDGKernel!(k,bM,Crow,@Const(Rho),@Const(KVS),@Const(KM),@Const(J),
  @Const(dz),@Const(D),@Const(wZ),@Const(Cs),@Const(VolSurfV),@Const(DTke),@Const(UJ),@Const(xS),
  fac,ivS,ivE,TkePos,MassPos,::Val{M},::Val{SURF},::Val{TKE},::Val{ROBIN},::Val{ADV},::Val{CART},
  ::Val{VI}) where {M,SURF,TKE,ROBIN,ADV,CART,VI}
  IC, = @index(Global, NTuple)
  NumI = @uniform @ndrange()[1]

  if IC <= NumI
    FT = eltype(k)
    Nz = size(k,2)
    invw1 = FT(1) / wZ[1]
    invwM = FT(1) / wZ[M]
    B = MMatrix{M,M,FT}(undef)
    Al = MVector{M,FT}(undef)
    x = MVector{M,FT}(undef)
    GF = MVector{M,FT}(undef)
    y = MVector{M,FT}(undef)
    piv = MVector{M,Int}(undef)
    k1, k2, k3 = RadialUnit(xS,IC,Val(CART))
    dMass = FT(0)
    # the surface flux couples the first row with the mean of the lowest element, the matrices
    # differ between the variables
    for iv = ivS : ivE
      if iv == MassPos
        for Iz = 1 : Nz
          @unroll for i = 1 : M
            dMass -= wZ[i] * J[i,Iz,IC] * k[i,Iz,IC,iv]
          end
        end
      end
      # momentum: K of KM (Smagorinsky without the boundary layer K unless VerticalDiffusionMom)
      KV = iv <= 4 ? KM : KVS
      bMPrevM = FT(0)
      for Iz = 1 : Nz
        c = FT(2) / dz[Iz,IC]
        Gb = FT(0)
        Gt = FT(0)
        if ADV
          # vertical mass flux G = J (2/dz) rho k.v of the frozen state (U[2:4] = rho v, or v for
          # the vector invariant form)
          for l = 1 : M
            r = VI ? UJ[l,Iz,IC,1] : FT(1)
            GF[l] = J[l,Iz,IC] * c * r * (k1 * UJ[l,Iz,IC,2] + k2 * UJ[l,Iz,IC,3] + k3 * UJ[l,Iz,IC,4])
          end
          if Iz > 1
            r = VI ? UJ[M,Iz-1,IC,1] : FT(1)
            GL = J[M,Iz-1,IC] * FT(2) / dz[Iz-1,IC] * r * (k1 * UJ[M,Iz-1,IC,2] +
              k2 * UJ[M,Iz-1,IC,3] + k3 * UJ[M,Iz-1,IC,4])
            Gb = FT(0.5) * (GL + GF[1])
          end
          if Iz < Nz
            r = VI ? UJ[1,Iz+1,IC,1] : FT(1)
            GU = J[1,Iz+1,IC] * FT(2) / dz[Iz+1,IC] * r * (k1 * UJ[1,Iz+1,IC,2] +
              k2 * UJ[1,Iz+1,IC,3] + k3 * UJ[1,Iz+1,IC,4])
            Gt = FT(0.5) * (GF[M] + GU)
          end
        end
        # B = R - fac LS - Al (bM_{Iz-1}[M] Crow_{Iz-1})
        @unroll for i = 1 : M
          @unroll for j = 1 : M
            s = FT(0)
            @unroll for l = 1 : M
              E = D[i,l]
              if i == M && l == M
                E -= invwM
              end
              if i == 1 && l == 1 && Iz == 1
                E += invw1
              end
              G = c * D[l,j]
              if l == 1 && j == 1 && Iz > 1
                G += c * invw1
              end
              s += E * J[l,Iz,IC] * c * KV[l,Iz,IC] * G
            end
            if i == M && j == M && Iz < Nz
              cP = FT(2) / dz[Iz+1,IC]
              s -= invwM * J[1,Iz+1,IC] * cP * KV[1,Iz+1,IC] * cP * invw1
            end
            B[i,j] = -fac * s / J[i,Iz,IC]
            if ADV
              a = D[i,j] * GF[j]
              if i == M && j == M
                a += invwM * (max(Gt,FT(0)) - GF[M])
              end
              if i == 1 && j == 1
                a -= invw1 * (min(Gb,FT(0)) - GF[1])
              end
              B[i,j] += fac * a / J[i,Iz,IC]
            end
          end
          B[i,i] += Rho[i,Iz,IC]
          # TKE: derivative of the sinks (dissipation, buoyancy destruction) on the diagonal
          if TKE && iv == TkePos
            B[i,i] += fac * Rho[i,Iz,IC] * DTke[i,Iz,IC]
          end
          Al[i] = Iz > 1 ? fac * D[i,1] * J[1,Iz,IC] * c * KV[1,Iz,IC] * c * invw1 / J[i,Iz,IC] : FT(0)
        end
        if ADV
          Al[1] -= fac * invw1 * max(Gb,FT(0)) / J[1,Iz,IC]
        end
        # surface flux -Cs rho_a (phi_a - phi_S) at the bottom face, phi_a the surface node
        # (Robin) or the mass weighted mean of the lowest element:
        # rho_a d phi_a / d phi_j = wZ_j J_j rho_j / Vol
        if SURF && Iz == 1 && ROBIN
          B[1,1] += fac * VolSurfV[1,IC] / J[1,1,IC] * Cs[iv,IC] * Rho[1,1,IC]
        elseif SURF && Iz == 1
          Vol = FT(0)
          @unroll for j = 1 : M
            Vol += wZ[j] * J[j,1,IC]
          end
          a = fac * VolSurfV[1,IC] / J[1,1,IC] * Cs[iv,IC] / Vol
          @unroll for j = 1 : M
            B[1,j] += a * wZ[j] * J[j,1,IC] * Rho[j,1,IC]
          end
        end
        if Iz > 1
          @unroll for i = 1 : M
            @unroll for j = 1 : M
              B[i,j] -= Al[i] * bMPrevM * Crow[j,Iz-1,IC]
            end
          end
        end
        if ADV
          LUPivDiff!(B,piv)
        else
          LUDiff!(B)
        end
        if Iz < Nz
          cP = FT(2) / dz[Iz+1,IC]
          @unroll for j = 1 : M
            Crow[j,Iz,IC] = -fac * invwM * J[1,Iz+1,IC] * cP * KV[1,Iz+1,IC] * cP *
              (D[1,j] + (j == 1 ? invw1 : FT(0))) / J[M,Iz,IC]
          end
          if ADV
            Crow[1,Iz,IC] += fac * invwM * min(Gt,FT(0)) / J[M,Iz,IC]
          end
          @unroll for i = 1 : M
            x[i] = i == M ? FT(1) : FT(0)
          end
          ADV ? SolveLUPivDiff!(x,B,piv,y) : SolveLUDiff!(x,B)
          @unroll for i = 1 : M
            bM[i,Iz,IC] = x[i]
          end
          bMPrevM = x[M]
        end
        # the right hand side k - phi k_rho, phi = U / rho at the first stage (for Iz-1 the
        # entry M has been replaced by the solution y already)
        @unroll for i = 1 : M
          x[i] = k[i,Iz,IC,iv] - UJ[i,Iz,IC,iv] / UJ[i,Iz,IC,1] * k[i,Iz,IC,1]
          if Iz > 1
            x[i] -= Al[i] * k[M,Iz-1,IC,iv]
          end
        end
        ADV ? SolveLUPivDiff!(x,B,piv,y) : SolveLUDiff!(x,B)
        @unroll for i = 1 : M
          k[i,Iz,IC,iv] = x[i]
        end
      end
      for Iz = Nz - 1 : -1 : 1
        s = FT(0)
        @unroll for j = 1 : M
          s += Crow[j,Iz,IC] * k[j,Iz+1,IC,iv]
        end
        @unroll for i = 1 : M
          k[i,Iz,IC,iv] -= bM[i,Iz,IC] * s
        end
      end
      for Iz = 1 : Nz
        @unroll for i = 1 : M
          k[i,Iz,IC,iv] = Rho[i,Iz,IC] * k[i,Iz,IC,iv] + UJ[i,Iz,IC,iv] / UJ[i,Iz,IC,1] * k[i,Iz,IC,1]
          if iv == MassPos
            dMass += wZ[i] * J[i,Iz,IC] * k[i,Iz,IC,iv]
          end
        end
      end
    end
    # after all variables, which use k_rho in their right hand side
    k[1,1,IC,1] += dMass / (wZ[1] * J[1,1,IC])
  end
end

# Zhang-Shu scaling of the tracers rho q to the element mean (weights J wZ w_i w_j) where a node
# is negative; an element with a negative mean is set to its mean (conservative)
@kernel inbounds = true function ZhangShuKernel!(U,@Const(J),@Const(wZ),@Const(wH),@Const(Glob),
  ivS,ivE,::Val{M},::Val{N}) where {M,N}
  Iz,IF = @index(Global, NTuple)
  Nz = @uniform @ndrange()[1]
  NF = @uniform @ndrange()[2]

  if Iz <= Nz && IF <= NF
    FT = eltype(U)
    for iv = ivS : ivE
      s = FT(0)
      vol = FT(0)
      umin = floatmax(FT)
      for jj = 1 : N
        for ii = 1 : N
          ind = Glob[ii + (jj - 1) * N,IF]
          @unroll for K = 1 : M
            w = wZ[K] * wH[ii] * wH[jj] * J[K,Iz,ind]
            u = U[K,Iz,ind,iv]
            s += w * u
            vol += w
            umin = min(umin,u)
          end
        end
      end
      if umin < FT(0)
        mean = s / vol
        theta = mean > FT(0) ? mean / (mean - umin) : FT(0)
        for jj = 1 : N
          for ii = 1 : N
            ind = Glob[ii + (jj - 1) * N,IF]
            @unroll for K = 1 : M
              U[K,Iz,ind,iv] = mean + theta * (U[K,Iz,ind,iv] - mean)
            end
          end
        end
      end
    end
  end
end

function PositivityLimiter!(U,Metric,DG::FiniteElements.DGQuad,Global)
  Model = Global.Model
  Model.NumTr > 0 || return nothing
  backend = get_backend(U)
  M = DG.V.OrdPolyZ + 1
  N = DG.OrdPoly + 1
  Nz = size(U,2)
  NF = Global.Grid.NumFaces
  NzG = min(Nz,Global.ParallelCom.NumberThreadGPU)
  group = (NzG,max(div(Global.ParallelCom.NumberThreadGPU,NzG),1))
  KZhangShuKernel! = ZhangShuKernel!(backend,group)
  KZhangShuKernel!(U,Metric.J,DG.V.wZ,DG.w,DG.Glob,Model.NumV + 1,Model.NumV + Model.NumTr,
    Val(M),Val(N),ndrange=(Nz,NF))
end
