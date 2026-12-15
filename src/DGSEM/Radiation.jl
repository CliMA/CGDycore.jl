# Gray radiation of Frierson, Held and Zurita-Gotor (2006) for DGSEM (--Radiation="Gray").
# Longwave only: the shortwave is absorbed at the surface, which has the fixed sea surface
# temperature T_S of the problem (Surfaces.TSurfPos). Optical depth of the column with
# sigma = p / p_S (p_S at the surface node)
#   tau = tau_0(phi) (f_l sigma + (1 - f_l) sigma^4),  tau_0 = tau_0e + (tau_0p - tau_0e) sin^2 phi
# and the two-stream equations dU/dtau = U - B, dD/dtau = B - D with B = sigma_SB T^4,
# U(0) = sigma_SB T_S^4 at the surface and D = 0 at the top. Between two nodes of an element
# the exact transmission exp(-dtau) with the mean B of the two nodes; across an element face the
# flux is passed on unchanged, the net flux F = U - D is single valued at the face. The heating
# H = -dF/dz is the derivative of the element polynomial (2 / dz DS), its column integral with
# the weights wZ dz / 2 is F_S - F_top exactly (GL quadrature of the derivative of a polynomial).
# Explicit, F[ThPos] += rho theta / T H / (rho c_pm) at constant pressure (as the relaxation of
# Held-Suarez).

struct GrayRadiationCache{FT,AT3}
  FR::AT3
  TauE::FT
  TauP::FT
  FL::FT
  SigmaSB::FT
end

function GrayRadiationCache(backend,FT,M,nz,NumI,Param)
  FR = KernelAbstractions.zeros(backend,FT,M,nz,NumI)
  return GrayRadiationCache{FT,typeof(FR)}(FR,FT(Param.TauE),FT(Param.TauP),FT(Param.FL),
    FT(5.670374419e-8))
end

@inline function OpticalDepth(p,pS,Tau0,FL)
  Sigma = p / pS
  Sigma2 = Sigma * Sigma
  return Tau0 * (FL * Sigma + (one(FL) - FL) * Sigma2 * Sigma2)
end

# net upward longwave flux F = U - D at all nodes of the column IC
@kernel inbounds = true function GrayFluxDGKernel!(FR,@Const(Aux),@Const(SD),@Const(xS),
  TauE,TauP,FL,SigmaSB,TAuxPos,::Val{M}) where {M}
  IC, = @index(Global, NTuple)
  NumI = @uniform @ndrange()[1]

  if IC <= NumI
    FT = eltype(FR)
    Nz = size(FR,2)
    sLat = sin(xS[2,IC])
    Tau0 = TauE + (TauP - TauE) * sLat * sLat
    pS = Aux[1,1,IC,1]
    # upward flux from the surface, stored in FR
    TS = SD[Surfaces.TSurfPos,IC]
    TS2 = TS * TS
    Up = SigmaSB * TS2 * TS2
    for Iz = 1 : Nz
      T = Aux[1,Iz,IC,TAuxPos]
      T2 = T * T
      BL = SigmaSB * T2 * T2
      TauL = OpticalDepth(Aux[1,Iz,IC,1],pS,Tau0,FL)
      FR[1,Iz,IC] = Up
      @unroll for K = 2 : M
        T = Aux[K,Iz,IC,TAuxPos]
        T2 = T * T
        BU = SigmaSB * T2 * T2
        TauU = OpticalDepth(Aux[K,Iz,IC,1],pS,Tau0,FL)
        Tr = exp(-max(TauL - TauU,FT(0)))
        Up = Up * Tr + FT(0.5) * (BL + BU) * (FT(1) - Tr)
        FR[K,Iz,IC] = Up
        BL = BU
        TauL = TauU
      end
    end
    # downward flux from the top, F = U - D
    Dn = FT(0)
    for Iz = Nz : -1 : 1
      T = Aux[M,Iz,IC,TAuxPos]
      T2 = T * T
      BU = SigmaSB * T2 * T2
      TauU = OpticalDepth(Aux[M,Iz,IC,1],pS,Tau0,FL)
      FR[M,Iz,IC] -= Dn
      @unroll for K = M - 1 : -1 : 1
        T = Aux[K,Iz,IC,TAuxPos]
        T2 = T * T
        BL = SigmaSB * T2 * T2
        TauL = OpticalDepth(Aux[K,Iz,IC,1],pS,Tau0,FL)
        Tr = exp(-max(TauL - TauU,FT(0)))
        Dn = Dn * Tr + FT(0.5) * (BL + BU) * (FT(1) - Tr)
        FR[K,Iz,IC] -= Dn
        BU = BL
        TauU = TauL
      end
    end
  end
end

# heating H = -dF/dz at the nodes, tendency of rho theta at constant pressure
@kernel inbounds = true function GrayHeatingDGKernel!(F,@Const(FR),@Const(U),@Const(Aux),@Const(dz),
  DS,Cpd,Cpv,Cpl,ThPos,RhoVPos,RhoCPos,TAuxPos,::Val{M}) where {M}
  K,Iz,IC = @index(Global, NTuple)
  NumI = @uniform @ndrange()[3]

  if IC <= NumI
    FT = eltype(F)
    dF = FT(0)
    @unroll for L = 1 : M
      dF += DS[K,L] * FR[L,Iz,IC]
    end
    H = -FT(2) / dz[Iz,IC] * dF
    Rho = U[K,Iz,IC,1]
    RhoV = RhoVPos > 0 ? U[K,Iz,IC,RhoVPos] : FT(0)
    RhoC = RhoCPos > 0 ? U[K,Iz,IC,RhoCPos] : FT(0)
    RhoCp = (Rho - RhoV - RhoC) * Cpd + RhoV * Cpv + RhoC * Cpl
    F[K,Iz,IC,ThPos] += U[K,Iz,IC,ThPos] / Aux[K,Iz,IC,TAuxPos] * H / RhoCp
  end
end

function RadiationDG!(F,U,Aux,R::GrayRadiationCache,DG,Metric,Phys,Global)
  backend = get_backend(F)
  Model = Global.Model
  NumI = DG.NumI
  M = DG.V.OrdPolyZ + 1
  Nz = size(R.FR,2)
  NumberThreadGPU = Global.ParallelCom.NumberThreadGPU
  FT = eltype(F)
  @views UI = U[:,:,1:NumI,:]
  @views AuxI = Aux[:,:,1:NumI,:]
  KGrayFluxDGKernel! = GrayFluxDGKernel!(backend,(min(NumberThreadGPU,NumI),))
  KGrayFluxDGKernel!(R.FR,AuxI,Global.SurfaceData.Data,Metric.xS,R.TauE,R.TauP,R.FL,R.SigmaSB,
    Model.TAuxPos,Val(M),ndrange=(NumI,))
  NumGG = max(min(div(NumberThreadGPU,Nz*M),NumI),1)
  KGrayHeatingDGKernel! = GrayHeatingDGKernel!(backend,(M,Nz,NumGG))
  KGrayHeatingDGKernel!(F,R.FR,UI,AuxI,Metric.dz,DG.V.DSZ,FT(Phys.Cpd),FT(Phys.Cpv),FT(Phys.Cpl),
    Model.RhoThPos,Model.RhoVPos,Model.RhoCPos,Model.TAuxPos,Val(M),ndrange=(M,Nz,NumI))
end
RadiationDG!(F,U,Aux,R::Nothing,DG,Metric,Phys,Global) = nothing
