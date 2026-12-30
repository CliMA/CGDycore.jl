abstract type NonConservativeFlux end

Base.@kwdef struct BuoyancyFlux <: NonConservativeFlux end

function (::BuoyancyFlux)(RhoPos,GPPos)
  @inline function Flux(VL,VR,AuxL,AuxR)
    GPL = AuxL[GPPos]
    GPR = AuxR[GPPos]
    RhoL = VL[RhoPos]
    RhoR = VR[RhoPos]
    BF = eltype(VL)(0.5) * (RhoL + RhoR) * (GPR - GPL)
  end
  return Flux
end

abstract type Flux end

Base.@kwdef struct EulerFlux <: Flux end

function (::EulerFlux)(RhoPos,uPos,vPos,wPos,ThPos,pPos)
  @inline function Flux(flux,V,Aux)
    p = Aux[pPos]
    u = V[uPos] / V[RhoPos]
    v = V[vPos] / V[RhoPos]
    w = V[wPos] / V[RhoPos]
    Th = V[ThPos] / V[RhoPos]

    flux[1,RhoPos] = V[uPos]
    flux[1,uPos] = V[uPos] * u + p
    flux[1,vPos] = V[uPos] * v
    flux[1,wPos] = V[uPos] * w
    flux[1,ThPos] = V[uPos] * Th

    flux[2,RhoPos] = V[vPos]
    flux[2,uPos] = V[vPos] * u
    flux[2,vPos] = V[vPos] * v + p
    flux[2,wPos] = V[vPos] * w
    flux[2,ThPos] = V[vPos] * Th


    flux[3,RhoPos] = V[wPos]
    flux[3,uPos] = V[wPos] * u
    flux[3,vPos] = V[wPos] * v
    flux[3,wPos] = V[wPos] * w + p
    flux[3,ThPos] = V[wPos] * Th
  end
  return Flux
end

Base.@kwdef struct LinearizedEulerFlux <: Flux end

function (::LinearizedEulerFlux)(RhoPos,uPos,vPos,wPos,RhoThPos,dpdRhoThPos,ThPos)
  @inline function Flux(flux,V,Aux)
    p = Aux[dpdRhoThPos]*V[RhoThPos]
    Th = Aux[ThPos]

    flux[1,RhoPos] = V[uPos]
    flux[1,uPos] = p
    flux[1,vPos] = eltype(flux)(0)
    flux[1,wPos] = eltype(flux)(0)
    flux[1,RhoThPos] = V[uPos] * Th

    flux[2,RhoPos] = V[vPos]
    flux[2,uPos] = eltype(flux)(0)
    flux[2,vPos] = p
    flux[2,wPos] = eltype(flux)(0)
    flux[2,RhoThPos] = V[vPos] * Th


    flux[3,RhoPos] = V[wPos]
    flux[3,uPos] = eltype(flux)(0)
    flux[3,vPos] = eltype(flux)(0)
    flux[3,wPos] = p
    flux[3,RhoThPos] = V[wPos] * Th
  end
  return Flux
end

Base.@kwdef struct LinearBoussinesqFlux <: Flux end

function (::LinearBoussinesqFlux)(Param,pPos,uPos,vPos,wPos,bPos)
  @inline function Flux(flux,V,Aux)

    p = V[pPos]
    u = V[uPos]
    v = V[vPos]
    w = V[wPos]
    b = V[bPos]

    flux[1,pPos] = -Param.U * p - Param.cS^2 * u
    flux[1,uPos] = -Param.U * u - p
    flux[1,vPos] = eltype(flux)(0)
    flux[1,wPos] = -Param.U * w 
    flux[1,bPos] = eltype(flux)(0)

    flux[2,pPos] = -Param.cS^2 * v
    flux[2,uPos] = eltype(flux)(0)
    flux[2,vPos] = -p
    flux[2,wPos] = eltype(flux)(0)
    flux[2,bPos] = eltype(flux)(0)

    flux[3,pPos] = -Param.cS^2 * w
    flux[3,uPos] = -p
    flux[3,vPos] = eltype(flux)(0)
    flux[3,wPos] = eltype(flux)(0)
    flux[3,bPos] = eltype(flux)(0)

  end
  return Flux
end

Base.@kwdef struct ArtianoGrav <: AverageFlux end

function (::ArtianoGrav)(RhoPos,uPos,vPos,wPos,ThPos,pPos,GPPos,Phys)
  @inline function FluxNonLinAver!(flux,VL,VR,AuxL,AuxR,m_L,m_R)
    FT = eltype(flux)

    RhoAv = FT(0.5) * (VL[RhoPos] + VR[RhoPos])
    pAv = FT(0.5) * ((AuxL[pPos] + AuxR[pPos]) + 
      RhoAv * (AuxR[GPPos] - AuxL[GPPos]))
    uAv = FT(0.5) * (VL[uPos] + VR[uPos])
    vAv = FT(0.5) * (VL[vPos] + VR[vPos])
    wAv = FT(0.5) * (VL[wPos] + VR[wPos])
    RhoThAv = stolarsky_mean(VL[ThPos], VR[ThPos], Phys.Gamma)
    RhoAv = FT(0.5) * (VL[RhoPos] + VR[RhoPos])
    ThAv = FT(0.5) * (VL[ThPos] + VR[ThPos])
    mAv1 = FT(0.5) * (m_L[1] + m_R[1])
    mAv2 = FT(0.5) * (m_L[2] + m_R[2])
    mAv3 = FT(0.5) * (m_L[3] + m_R[3])
    qHat = mAv1 * uAv + mAv2 * vAv + mAv3 * wAv
    flux[1] = RhoAv * qHat
    flux[2] = flux[1] * uAv + mAv1 * pAv
    flux[3] = flux[1] * vAv + mAv2 * pAv
    flux[4] = flux[1] * wAv + mAv3 * pAv
    flux[5] = RhoThAv * qHat

  end
  return FluxNonLinAver!
end

Base.@kwdef struct ArtianoExGrav <: AverageFlux end

function (::ArtianoExGrav)(RhoPos,uPos,vPos,wPos,ThPos,pPos,GPPos,Phys)
  @inline function FluxNonLinAver!(flux,VL,VR,AuxL,AuxR,m_L,m_R)
    FT = eltype(flux)

    RhoAv = FT(0.5) * (VL[RhoPos] + VR[RhoPos])
    ThAv = FT(0.5) * (VL[ThPos] + VR[ThPos])
    RhoThAv = FT(0.5) * (VL[RhoPos] * VL[ThPos] + VR[RhoPos] * VR[ThPos])
    pAv = FT(0.5) * (Phys.Cpd * RhoThAv * (AuxR[3] - AuxL[3]) +
      RhoAv * (AuxR[GPPos] - AuxL[GPPos]))
    uAv = FT(0.5) * (VL[uPos] + VR[uPos])
    vAv = FT(0.5) * (VL[vPos] + VR[vPos])
    wAv = FT(0.5) * (VL[wPos] + VR[wPos])
    mAv1 = FT(0.5) * (m_L[1] + m_R[1])
    mAv2 = FT(0.5) * (m_L[2] + m_R[2])
    mAv3 = FT(0.5) * (m_L[3] + m_R[3])
    qHat = mAv1 * uAv + mAv2 * vAv + mAv3 * wAv
    flux[1] = RhoAv * qHat
    flux[2] = flux[1] * uAv + mAv1 * pAv
    flux[3] = flux[1] * vAv + mAv2 * pAv
    flux[4] = flux[1] * wAv + mAv3 * pAv
    flux[5] = flux[1] * ThAv

  end
  return FluxNonLinAver!
end

Base.@kwdef struct KennedyGruberExPGrav <: AverageFlux end

function (::KennedyGruberExPGrav)(RhoPos,uPos,vPos,wPos,ThPos,pPos,GPPos,Phys)
  @inline function FluxNonLinAver!(flux,VL,VR,AuxL,AuxR,m_L,m_R)
    FT = eltype(flux)

    RhoAv = FT(0.5) * (VL[RhoPos] + VR[RhoPos])
    ThAv = FT(0.5) * (VL[ThPos] + VR[ThPos])
    pAv = FT(0.5) * (Phys.Cpd * VL[RhoPos] * VL[ThPos] * (AuxL[3] + AuxR[3]) +
      RhoAv * (AuxR[GPPos] - AuxL[GPPos]))
    uAv = FT(0.5) * (VL[uPos] + VR[uPos])
    vAv = FT(0.5) * (VL[vPos] + VR[vPos])
    wAv = FT(0.5) * (VL[wPos] + VR[wPos])
    mAv1 = FT(0.5) * (m_L[1] + m_R[1])
    mAv2 = FT(0.5) * (m_L[2] + m_R[2])
    mAv3 = FT(0.5) * (m_L[3] + m_R[3])
    qHat = mAv1 * uAv + mAv2 * vAv + mAv3 * wAv
    flux[1] = RhoAv * qHat
    flux[2] = flux[1] * uAv + mAv1 * pAv
    flux[3] = flux[1] * vAv + mAv2 * pAv
    flux[4] = flux[1] * wAv + mAv3 * pAv
    flux[5] = flux[1] * ThAv

  end
  return FluxNonLinAver!
end


Base.@kwdef struct ArtianoExner <: AverageFlux end

function (::ArtianoExner)(RhoPos,uPos,vPos,wPos,ThPos,pPos,GPPos,Phys)
  @inline function FluxNonLinAver!(flux,VL,VR,AuxL,AuxR,m_L,m_R)
    FT = eltype(flux)
    ExpL = AuxL[3]
    ExpR = AuxR[3]
    RhoThetaL = VL[ThPos]*VL[RhoPos]
    RhoThetaR = VR[ThPos]*VR[RhoPos]
    uAv = FT(0.5) * (VL[uPos] + VR[uPos])
    vAv = FT(0.5) * (VL[vPos] + VR[vPos])
    wAv = FT(0.5) * (VL[wPos] + VR[wPos])
    RhoAv = FT(0.5) * (VL[RhoPos] + VR[RhoPos])
    ThAv = FT(0.5) * (VL[ThPos] + VR[ThPos])
    pAv = FT(0.5) * (Phys.Cpd*RhoAv*ThAv*(ExpR - ExpL) + FT(0.5) * (VL[RhoPos] + VR[RhoPos])* (AuxR[GPPos] - AuxL[GPPos]))
    #pAv = FT(0.5) * ((AuxL[pPos] + AuxR[pPos]) + FT(0.5) * (VL[RhoPos] + VR[RhoPos]) * (AuxR[GPPos] - AuxL[GPPos]))
    mAv1 = FT(0.5) * (m_L[1] + m_R[1])
    mAv2 = FT(0.5) * (m_L[2] + m_R[2])
    mAv3 = FT(0.5) * (m_L[3] + m_R[3])
    qHat = mAv1 * uAv + mAv2 * vAv + mAv3 * wAv
    flux[1] = RhoAv * qHat
    flux[2] = flux[1] * uAv + mAv1 * pAv
    flux[3] = flux[1] * vAv + mAv2 * pAv
    flux[4] = flux[1] * wAv + mAv3 * pAv
    flux[5] = flux[1] * ThAv	
  end
  return FluxNonLinAver!
end

# Average fluxes are built for the memory layout of the calling kernel: tensor layout
# (quadrilateral horizontal and all vertical kernels) or the nodal triangle layout
Base.@kwdef struct KennedyGruberIEGrav <: AverageFlux end

function (::KennedyGruberIEGrav)(RhoPos,uPos,vPos,wPos,IEPos,pPos,GPPos)
  @inline function FluxNonLinAver!(flux,VL,VR,AuxL,AuxR,m_L,m_R)
    FT = eltype(flux)
    pAv = FT(0.5) * ((AuxL[pPos] + AuxR[pPos]) +
			FT(0.5) * (VL[RhoPos] + VR[RhoPos]) * (AuxR[GPPos] - AuxL[GPPos]))
    uAv = FT(0.5) * (VL[uPos] + VR[uPos])
    vAv = FT(0.5) * (VL[vPos] + VR[vPos])
    wAv = FT(0.5) * (VL[wPos] + VR[wPos])
    RhoAv = FT(0.5) * (VL[RhoPos] + VR[RhoPos])
    IEAv = FT(0.5) * (VL[IEPos] + VR[IEPos])
    mAv1 = FT(0.5) * (m_L[1] + m_R[1])
    mAv2 = FT(0.5) * (m_L[2] + m_R[2])
    mAv3 = FT(0.5) * (m_L[3] + m_R[3])
    qRHat = VR[uPos] * mAv1 + VR[vPos] * mAv2 + VR[wPos] * mAv3
    qLHat = VL[uPos] * mAv1 + VL[vPos] * mAv2 + VL[wPos] * mAv3
    qHat = FT(0.5) * (qLHat + qRHat)
    flux[1] = RhoAv * qHat
    flux[2] = flux[1] * uAv + mAv1 * pAv
    flux[3] = flux[1] * vAv + mAv2 * pAv
    flux[4] = flux[1] * wAv + mAv3 * pAv
    flux[5] = flux[1] * IEAv + 
      FT(0.25) * (AuxL[pPos] - AuxR[pPos]) * (qLHat-qRHat) + AuxL[pPos] * qHat

  end
  return FluxNonLinAver!
end

Base.@kwdef struct RiemannLMARS <: RiemannSolver end
Base.@kwdef struct RiemannExnerLMARS <: RiemannSolver end
Base.@kwdef struct ArtianoEnergyStable <: RiemannSolver end
Base.@kwdef struct RiemannExLMARS <: RiemannSolver end
Base.@kwdef struct RiemannExPLMARS <: RiemannSolver end

function (::RiemannLMARS)(Param,Phys,hPos,uPos,vPos,wPos,pPos)
  @inline function RiemannByLMARSNonLin!(F,VLL,VRR,AuxL,AuxR)

    FT = eltype(F)
    cS = Param.cS
    pLL = AuxL[pPos]
    pRR = AuxR[pPos]
    hM = FT(0.5) * (VLL[hPos] + VRR[hPos])
    vLL = VLL[uPos] / VLL[hPos]
    vRR = VRR[uPos] / VRR[hPos]
    pM = FT(0.5) * (pLL + pRR) - FT(0.5) * cS * hM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) / hM
    if vM > FT(0)
      F[hPos] = vM * VLL[hPos]
      F[uPos] = vM * VLL[uPos] + pM
      F[vPos] = vM * VLL[vPos]
      F[wPos] = vM * VLL[wPos]
    else
      F[hPos] = vM * VRR[hPos]
      F[uPos] = vM * VRR[uPos] + pM
      F[vPos] = vM * VRR[vPos]
      F[wPos] = vM * VRR[wPos]
    end
  end
  return RiemannByLMARSNonLin!
end

function (::RiemannLMARS)(::Val{RhoPos},::Val{uPos},::Val{vPos},::Val{wPos},
  ::Val{ThPos},::Val{pPos},cS) where{RhoPos,uPos,vPos,wPos,ThPos,pPos}
  @inline function RiemannByLMARSNonLin!(F,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(F)

    pLL = AuxL[pPos]
    pRR = AuxR[pPos]
    RhoM = FT(0.5) * (VLL[RhoPos] + VRR[RhoPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
    pM = FT(0.5) * (pLL + pRR) - FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) / RhoM
    if vM > FT(0)
      F[RhoPos] = vM * VLL[RhoPos]
      F[uPos] = vM * VLL[uPos] + n1 * pM
      F[vPos] = vM * VLL[vPos] + n2 * pM
      F[wPos] = vM * VLL[wPos] + n3 * pM
      F[ThPos] = vM * VLL[ThPos]
    else
      F[RhoPos] = vM * VRR[RhoPos]
      F[uPos] = vM * VRR[uPos] + n1 * pM
      F[vPos] = vM * VRR[vPos] + n2 * pM
      F[wPos] = vM * VRR[wPos] + n3 * pM
      F[ThPos] = vM * VRR[ThPos]
    end

#=    
    RhoMcS = FT(0.5) * cS * (VLL[RhoPos] + VRR[RhoPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
    pM = FT(0.5) * ((AuxR[pPos] + AuxL[pPos]) - RhoMcS * (vRR - vLL))
    vM = FT(0.5) * ((vRR + vLL) - (AuxR[pPos] - AuxL[pPos]) / RhoMcS)
    if vM > FT(0)
      F[1] = vM * VLL[RhoPos]
      F[2] = vM * VLL[uPos] + n1 * pM
      F[3] = vM * VLL[vPos] + n2 * pM
      F[4] = vM * VLL[wPos] + n3 * pM
      F[5] = vM * VLL[ThPos]
    else
      F[1] = vM * VRR[RhoPos]
      F[2] = vM * VRR[uPos] + n1 * pM
      F[3] = vM * VRR[vPos] + n2 * pM
      F[4] = vM * VRR[wPos] + n3 * pM
      F[5] = vM * VRR[ThPos]
    end
=#    
  end
  return RiemannByLMARSNonLin!
end

# LMARS for KennedyGruberGravDiff: each side gets the interface pressure minus its own
# pressure, pM - pLL = (pRR - pLL)/2 - cS RhoM (vRR - vLL)/2 for the lower/left side and
# pM - pRR for the upper/right side, formed without the absolute pressure.
Base.@kwdef struct RiemannLMARSDiff <: RiemannSolver end

function (::RiemannLMARSDiff)(::Val{RhoPos},::Val{uPos},::Val{vPos},::Val{wPos},
  ::Val{ThPos},::Val{pPos},cS) where{RhoPos,uPos,vPos,wPos,ThPos,pPos}
  @inline function RiemannByLMARSDiff!(FL,FR,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(FL)
    dp = AuxR[pPos] - AuxL[pPos]
    RhoM = FT(0.5) * (VLL[RhoPos] + VRR[RhoPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
    pDiss = FT(0.5) * cS * RhoM * (vRR - vLL)
    pML = FT(0.5) * dp - pDiss
    pMR = -FT(0.5) * dp - pDiss
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * dp / RhoM
    up = vM > FT(0)
    fRho = vM * ifelse(up, VLL[RhoPos], VRR[RhoPos])
    fu = vM * ifelse(up, VLL[uPos], VRR[uPos])
    fv = vM * ifelse(up, VLL[vPos], VRR[vPos])
    fw = vM * ifelse(up, VLL[wPos], VRR[wPos])
    fTh = vM * ifelse(up, VLL[ThPos], VRR[ThPos])
    FL[RhoPos] = fRho
    FL[uPos] = fu + n1 * pML
    FL[vPos] = fv + n2 * pML
    FL[wPos] = fw + n3 * pML
    FL[ThPos] = fTh
    FR[RhoPos] = fRho
    FR[uPos] = fu + n1 * pMR
    FR[vPos] = fv + n2 * pMR
    FR[wPos] = fw + n3 * pMR
    FR[ThPos] = fTh
  end
  return RiemannByLMARSDiff!
end

# Entropy stable interface flux for the entropy conservative volume fluxes: the interface
# velocity vM and pressure pM of LMARS (the vertical HDG Jacobian stays valid), the central
# part with the means (rhoHat, thetaHat) of the volume flux, Means(rhoL,rhoR,thL,thR), and
# upwinding of theta and v with the mass flux:
#   f_rho = rhoHat vM, f_rhotheta = f_rho (thetaHat - 1/2 sign(f_rho) [[theta]]),
#   f_rhov = f_rho ({{v}} - 1/2 sign(f_rho) [[v]]) + pM n,
# the tracers are upwinded with f_rho (RiemannTracer!). For eta = rho (phi(theta) + sum q^2/2)
# and f_rhotheta = f_rho thetaHat entropy conservative (thetaHat = {{theta}} for phi = theta^2/2,
# 1 / {{1/theta}}_log for phi = -log theta) the interface entropy production is
#   -1/2 |f_rho| ([[theta]] [[phi']] + sum [[q]]^2) <= 0,
# the pressure terms do not enter (the entropy variable of the momentum is zero).
Base.@kwdef struct RiemannES <: RiemannSolver end

function (::RiemannES)(::Val{RhoPos},::Val{uPos},::Val{vPos},::Val{wPos},
  ::Val{ThPos},::Val{pPos},cS,Means) where{RhoPos,uPos,vPos,wPos,ThPos,pPos}
  @inline function RiemannByES!(F,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(F)
    RhoL = VLL[RhoPos]
    RhoR = VRR[RhoPos]
    uL = VLL[uPos] / RhoL
    vL = VLL[vPos] / RhoL
    wL = VLL[wPos] / RhoL
    uR = VRR[uPos] / RhoR
    vR = VRR[vPos] / RhoR
    wR = VRR[wPos] / RhoR
    ThL = VLL[ThPos] / RhoL
    ThR = VRR[ThPos] / RhoR
    pLL = AuxL[pPos]
    pRR = AuxR[pPos]
    RhoM = FT(0.5) * (RhoL + RhoR)
    vLL = uL * n1 + vL * n2 + wL * n3
    vRR = uR * n1 + vR * n2 + wR * n3
    pM = FT(0.5) * (pLL + pRR) - FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) / RhoM
    RhoHat, ThHat = Means(RhoL, RhoR, ThL, ThR)
    fRho = RhoHat * vM
    hs = ifelse(fRho > FT(0), FT(0.5), FT(-0.5))
    F[RhoPos] = fRho
    F[uPos] = fRho * (FT(0.5) * (uL + uR) - hs * (uR - uL)) + n1 * pM
    F[vPos] = fRho * (FT(0.5) * (vL + vR) - hs * (vR - vL)) + n2 * pM
    F[wPos] = fRho * (FT(0.5) * (wL + wR) - hs * (wR - wL)) + n3 * pM
    F[ThPos] = fRho * (ThHat - hs * (ThR - ThL))
  end
  return RiemannByES!
end

# LMARS for the total energy rho E (TotalEnergyEC, TrixiAtmo lmars_flux): the upwind state
# transported with vM, the energy flux with the upwind pressure, f_rhoE = vM (rho E + p)_up
# PMWORK (InterfaceFluxDG = RiemannLMARSTotalPM): the pressure work with the interface pressure
# of the momentum flux, f_rhoE = vM (rho E)_up + pM vM
Base.@kwdef struct RiemannLMARSTotal <: RiemannSolver end

function (::RiemannLMARSTotal)(::Val{RhoPos},::Val{uPos},::Val{vPos},::Val{wPos},
  ::Val{EPos},::Val{pPos},cS,::Val{PMWORK}=Val(false)) where{RhoPos,uPos,vPos,wPos,EPos,pPos,PMWORK}
  @inline function RiemannByLMARSTotal!(F,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(F)
    pLL = AuxL[pPos]
    pRR = AuxR[pPos]
    RhoM = FT(0.5) * (VLL[RhoPos] + VRR[RhoPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
    pM = FT(0.5) * (pLL + pRR) - FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) / RhoM
    up = vM > FT(0)
    F[RhoPos] = vM * ifelse(up, VLL[RhoPos], VRR[RhoPos])
    F[uPos] = vM * ifelse(up, VLL[uPos], VRR[uPos]) + n1 * pM
    F[vPos] = vM * ifelse(up, VLL[vPos], VRR[vPos]) + n2 * pM
    F[wPos] = vM * ifelse(up, VLL[wPos], VRR[wPos]) + n3 * pM
    if PMWORK
      F[EPos] = vM * (ifelse(up, VLL[EPos], VRR[EPos]) + pM)
    else
      F[EPos] = vM * ifelse(up, VLL[EPos] + pLL, VRR[EPos] + pRR)
    end
  end
  return RiemannByLMARSTotal!
end

# Entropy stable interface flux for the total energy rho E (TotalEnergyEC), RiemannEnergyES in
# total energy form: f_rho = {{rho}}_log vM, v and e upwinded with f_rho, the internal energy
# flux of RiemannEnergyES plus the kinetic energy implied by the momentum and mass fluxes of
# both sides gives the single flux
#   f_rhoE = f_rho (e^ - 1/2 sign(f_rho) [[e]] + 1/2 |v_up|^2 - 1/4 |[[v]]|^2 + {{phi}}) + pM vM,
# e^ = cv / {{1/T}}_log, e = cv p / (Rd rho), without {{phi}} for NOPHI (DryTotalEnergyNoPhi);
# the frictional heating dK of RiemannEnergyES is the term -1/4 |[[v]]|^2
Base.@kwdef struct RiemannTotalEnergyES <: RiemannSolver end

function (::RiemannTotalEnergyES)(::Val{RhoPos},::Val{uPos},::Val{vPos},::Val{wPos},
  ::Val{EPos},::Val{pPos},::Val{GPPos},cS,Cv,Rd,::Val{NOPHI}) where{RhoPos,uPos,vPos,wPos,EPos,pPos,GPPos,NOPHI}
  @inline function RiemannByTotalEnergyES!(F,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(F)
    RhoL = VLL[RhoPos]
    RhoR = VRR[RhoPos]
    pL = AuxL[pPos]
    pR = AuxR[pPos]
    uL = VLL[uPos] / RhoL
    vL = VLL[vPos] / RhoL
    wL = VLL[wPos] / RhoL
    uR = VRR[uPos] / RhoR
    vR = VRR[vPos] / RhoR
    wR = VRR[wPos] / RhoR
    eL = Cv / Rd * pL / RhoL
    eR = Cv / Rd * pR / RhoR
    RhoM = FT(0.5) * (RhoL + RhoR)
    vLL = uL * n1 + vL * n2 + wL * n3
    vRR = uR * n1 + vR * n2 + wR * n3
    pM = FT(0.5) * (pL + pR) - FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pR - pL) / RhoM
    fRho = ln_mean(RhoL, RhoR) * vM
    up = fRho > FT(0)
    hs = ifelse(up, FT(0.5), FT(-0.5))
    du = uR - uL
    dv = vR - vL
    dw = wR - wL
    uUp = ifelse(up, uL, uR)
    vUp = ifelse(up, vL, vR)
    wUp = ifelse(up, wL, wR)
    eHat = Cv / ln_mean(Cv / eL, Cv / eR) - hs * (eR - eL)
    KHat = FT(0.5) * (uUp * uUp + vUp * vUp + wUp * wUp) - FT(0.25) * (du * du + dv * dv + dw * dw)
    PhiHat = NOPHI ? zero(FT) : FT(0.5) * (AuxL[GPPos] + AuxR[GPPos])
    F[RhoPos] = fRho
    F[uPos] = fRho * uUp + n1 * pM
    F[vPos] = fRho * vUp + n2 * pM
    F[wPos] = fRho * wUp + n3 * pM
    F[EPos] = fRho * (eHat + KHat + PhiHat) + pM * vM
  end
  return RiemannByTotalEnergyES!
end

# Interface flux for the internal energy rho e = rho cv T (EnergyEC), two-sided: vM and pM of
# LMARS, f_rho = {{rho}}_log vM, v and e
# upwinded with f_rho. The pressure work with the interface velocity vM and the kinetic
# energy taken out by the upwinding go into the internal energy of both sides,
#   FL_e = Fc + pM (vM - v_nL) + p_L v_nL - dK/2, FR_e = Fc + pM (vM - v_nR) + p_R v_nR + dK/2,
#   Fc = f_rho (e^ - 1/2 sign(f_rho) [[e]]), dK = 1/2 |f_rho| |[[v]]|^2, e^ = cv / {{1/T}}_log.
# The own flux of the volume flux EnergyEC is the enthalpy flux (rho e + p) v_n, hence the
# p_own v_own (FL_e = FR_e = (rho e + p) v_n for equal states). Relative to the own fluxes
# FR_e - FL_e = -pM [[v_n]] + dK, the total energy flux is the same on both sides
# (conservative); the pressure work with vM matches the enthalpy flux h^ rhow* of the
# linearization in JacHDG.
Base.@kwdef struct RiemannEnergyES <: RiemannSolver end

function (::RiemannEnergyES)(::Val{RhoPos},::Val{uPos},::Val{vPos},::Val{wPos},
  ::Val{EPos},::Val{pPos},cS,Cv,Rd) where{RhoPos,uPos,vPos,wPos,EPos,pPos}
  @inline function RiemannByEnergyES!(FL,FR,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(FL)
    RhoL = VLL[RhoPos]
    RhoR = VRR[RhoPos]
    uL = VLL[uPos] / RhoL
    vL = VLL[vPos] / RhoL
    wL = VLL[wPos] / RhoL
    uR = VRR[uPos] / RhoR
    vR = VRR[vPos] / RhoR
    wR = VRR[wPos] / RhoR
    eL = VLL[EPos] / RhoL
    eR = VRR[EPos] / RhoR
    invTL = Cv / eL
    invTR = Cv / eR
    RhoM = FT(0.5) * (RhoL + RhoR)
    vLL = uL * n1 + vL * n2 + wL * n3
    vRR = uR * n1 + vR * n2 + wR * n3
    pM = FT(0.5) * (AuxL[pPos] + AuxR[pPos]) - FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (AuxR[pPos] - AuxL[pPos]) / RhoM
    fRho = ln_mean(RhoL, RhoR) * vM
    hs = ifelse(fRho > FT(0), FT(0.5), FT(-0.5))
    du = uR - uL
    dv = vR - vL
    dw = wR - wL
    fu = fRho * (FT(0.5) * (uL + uR) - hs * du) + n1 * pM
    fv = fRho * (FT(0.5) * (vL + vR) - hs * dv) + n2 * pM
    fw = fRho * (FT(0.5) * (wL + wR) - hs * dw) + n3 * pM
    Fc = fRho * (Cv / ln_mean(invTL, invTR) - hs * (eR - eL))
    dK = FT(0.5) * hs * fRho * (du * du + dv * dv + dw * dw)
    FL[RhoPos] = fRho
    FL[uPos] = fu
    FL[vPos] = fv
    FL[wPos] = fw
    FL[EPos] = Fc + pM * (vM - vLL) + AuxL[pPos] * vLL - dK
    FR[RhoPos] = fRho
    FR[uPos] = fu
    FR[vPos] = fv
    FR[wPos] = fw
    FR[EPos] = Fc + pM * (vM - vRR) + AuxR[pPos] * vRR + dK
  end
  return RiemannByEnergyES!
end

function (::ArtianoEnergyStable)(Param,Phys,RhoPos,uPos,vPos,wPos,ThPos,pPos)
  @inline function RiemannByLMARSNonLin!(FL,FR,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(FL)
    cS = Param.cS
    pLL = AuxL[pPos]
    pRR = AuxR[pPos]

    uAv = (VLL[uPos]/VLL[RhoPos] + VRR[uPos]/VRR[RhoPos] ) * FT(0.5)		
    vAv = (VLL[vPos]/VLL[RhoPos] + VRR[vPos]/VRR[RhoPos] ) * FT(0.5)		
    wAv = (VLL[wPos]/VLL[RhoPos] + VRR[wPos]/VRR[RhoPos] ) * FT(0.5)		

    RhoM = FT(0.5) * (VLL[RhoPos] + VRR[RhoPos])
    ThM = FT(0.5) * (VLL[ThPos]/VLL[RhoPos] + VRR[ThPos]/VRR[RhoPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
    norm_ = sqrt(n1^2 + n2^2 + n3^2) 
    vM = FT(0.5) * (vRR + vLL)
    pM = -FT(0.5) * Phys.Cpd * RhoM * ThM * (AuxR[3] - AuxL[3])
    diss = FT(0.5) * cS * RhoM * (vRR - vLL)/norm_ 
    if vM > FT(0)
      ThUpwind = VLL[ThPos]/VLL[RhoPos]
    else 
      ThUpwind = VRR[ThPos]/VRR[RhoPos]			
    end
    Cad = FT(0.5) * abs((vRR + vLL))	

    FL[RhoPos] = RhoM * vM 
    FL[uPos] = FL[RhoPos] * uAv - diss * n1 - FT(0.5) * RhoM * Cad * (VRR[uPos]/VRR[RhoPos] - VLL[uPos]/VLL[RhoPos])
    FL[vPos] = FL[RhoPos] * vAv - diss * n2 - FT(0.5) * RhoM * Cad * (VRR[vPos]/VRR[RhoPos] - VLL[vPos]/VLL[RhoPos])
    FL[wPos] = FL[RhoPos] * wAv - diss * n3 - FT(0.5) * RhoM * Cad * (VRR[wPos]/VRR[RhoPos] - VLL[wPos]/VLL[RhoPos])
    FL[ThPos] = FL[RhoPos] * ThUpwind
       
    FR[RhoPos] = FL[RhoPos]
    FR[uPos] = FL[uPos] - pM * n1
    FR[vPos] = FL[vPos] - pM * n2
    FR[wPos] = FL[wPos] - pM * n3
    FR[ThPos] = FL[ThPos]
    FL[RhoPos] = FL[RhoPos]
    FL[uPos] = FL[uPos] + pM * n1
    FL[vPos] = FL[vPos] + pM * n2
    FL[wPos] = FL[wPos] + pM * n3
    FL[ThPos] = FL[ThPos]

  end
  return RiemannByLMARSNonLin!
end


function (::RiemannExnerLMARS)(Param,Phys,RhoPos,uPos,vPos,wPos,ThPos,pPos)
  @inline function RiemannByLMARSNonLin!(FL,FR,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    FT = eltype(FL)
    cS = Param.cS
    pLL = AuxL[pPos]
    pRR = AuxR[pPos]
    RhoM = FT(0.5) * (VLL[RhoPos] + VRR[RhoPos])
    ThM = FT(0.5) * (VLL[ThPos]/VLL[RhoPos] + VRR[ThPos]/VRR[RhoPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
    dp = -FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) / RhoM
    pM = -FT(0.5) * Phys.Cpd * RhoM * ThM * (AuxR[3] - AuxL[3])
    if vM > FT(0)
      FL[RhoPos] = vM * VLL[RhoPos]
      FL[uPos] = vM * VLL[uPos] + n1 * dp
      FL[vPos] = vM * VLL[vPos] + n2 * dp
      FL[wPos] = vM * VLL[wPos] + n3 * dp
      FL[ThPos] = vM * VLL[ThPos]
    else
      FL[RhoPos] = vM * VRR[RhoPos]
      FL[uPos] = vM * VRR[uPos] + n1 * dp
      FL[vPos] = vM * VRR[vPos] + n2 * dp
      FL[wPos] = vM * VRR[wPos] + n3 * dp
      FL[ThPos] = vM * VRR[ThPos]
    end

    FR[RhoPos] = FL[RhoPos]
    FR[uPos] = FL[uPos] - pM * n1
    FR[vPos] = FL[vPos] - pM * n2
    FR[wPos] = FL[wPos] - pM * n3
    FR[ThPos] = FL[ThPos]

    #FL[RhoPos] = FL[RhoPos]
    FL[uPos] = FL[uPos] + pM * n1
    FL[vPos] = FL[vPos] + pM * n2
    FL[wPos] = FL[wPos] + pM * n3
    #FL[ThPos] = FL[ThPos]

  end
  return RiemannByLMARSNonLin!
end

function (::RiemannExLMARS)(Param,Phys,RhoPos,uPos,vPos,wPos,ThPos,pPos)
  @inline function RiemannByLMARSNonLin!(F,VLL,VRR,AuxL,AuxR,n1,n2,n3)

    FT = eltype(F)
    cS = Param.cS
    pLL = AuxL[pPos]
    pRR = AuxR[pPos]
    ExpLL = AuxL[3]
    ExpRR = AuxR[3]
    RhoM = FT(0.5) * (VLL[RhoPos] + VRR[RhoPos])
    RhoThM = FT(0.5) * (VLL[ThPos] + VRR[ThPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
#   pM = FT(0.5) * (pLL + pRR) - FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) / RhoM
    pM = -FT(0.5) * cS * RhoM * (vRR - vLL)
    pM += 0.5 * Phys.Cpd * RhoThM * (ExpRR - ExpLL)  
    if vM > FT(0)
      F[RhoPos] = vM * VLL[RhoPos]
      F[uPos] = vM * VLL[uPos] + n1 * pM
      F[vPos] = vM * VLL[vPos] + n2 * pM
      F[wPos] = vM * VLL[wPos] + n3 * pM
      F[ThPos] = vM * VLL[ThPos]
    else
      F[RhoPos] = vM * VRR[RhoPos]
      F[uPos] = vM * VRR[uPos] + n1 * pM
      F[vPos] = vM * VRR[vPos] + n2 * pM
      F[wPos] = vM * VRR[wPos] + n3 * pM
      F[ThPos] = vM * VRR[ThPos]
    end
  end
  return RiemannByLMARSNonLin!
end

function (::RiemannExPLMARS)(Param,Phys,RhoPos,uPos,vPos,wPos,ThPos,pPos)
  @inline function RiemannByLMARSNonLin!(F,VLL,VRR,AuxL,AuxR,n1,n2,n3)

    FT = eltype(F)
    cS = Param.cS
    pLL = AuxL[pPos]
    pRR = AuxR[pPos]
    ExpLL = AuxL[3]
    ExpRR = AuxR[3]
    RhoM = FT(0.5) * (VLL[RhoPos] + VRR[RhoPos])
    RhoThM = FT(0.5) * (VLL[ThPos] + VRR[ThPos])
    vLL = (VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3) / VLL[RhoPos]
    vRR = (VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3) / VRR[RhoPos]
    pM = FT(0.5) * Phys.Cpd * (VLL[ThPos] * ExpLL + VRR[ThPos]* ExpRR) - FT(0.5) * cS * RhoM * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) / RhoM
    if vM > FT(0)
      F[RhoPos] = vM * VLL[RhoPos]
      F[uPos] = vM * VLL[uPos] + n1 * pM
      F[vPos] = vM * VLL[vPos] + n2 * pM
      F[wPos] = vM * VLL[wPos] + n3 * pM
      F[ThPos] = vM * VLL[ThPos]
    else
      F[RhoPos] = vM * VRR[RhoPos]
      F[uPos] = vM * VRR[uPos] + n1 * pM
      F[vPos] = vM * VRR[vPos] + n2 * pM
      F[wPos] = vM * VRR[wPos] + n3 * pM
      F[ThPos] = vM * VRR[ThPos]
    end
  end
  return RiemannByLMARSNonLin!
end


Base.@kwdef struct RiemannBoussinesqLMARS <: RiemannSolver end

function (::RiemannBoussinesqLMARS)(Param,pPos,uPos,vPos,wPos,bPos)
  @inline function RiemannByLMARS(F,VLL,VRR,AuxL,AuxR,n1,n2,n3)

    FT = eltype(F)
    cS = Param.cS
    pLL = VLL[pPos]
    pRR = VRR[pPos]
    U = n1 * Param.U
    vLL = VLL[uPos] * n1 + VLL[vPos] * n2 + VLL[wPos] * n3 
    vRR = VRR[uPos] * n1 + VRR[vPos] * n2 + VRR[wPos] * n3
    pM = FT(0.5) * (pLL + pRR) - FT(0.5) * cS * (vRR - vLL)
    vM = FT(0.5) * (vRR + vLL) - FT(1.0) /(FT(2.0) * cS) * (pRR - pLL) 
    if Param.U > 0
      F[pPos] = U * VLL[pPos] + Param.cS^2*vM 
      F[uPos] = U * VLL[uPos] + n1 * pM
      F[vPos] = U * VLL[vPos] + n2 * pM
      F[wPos] = U * VLL[wPos] + n3 * pM
      F[bPos] = U * VLL[bPos]
    else
      F[pPos] = U * VRR[pPos] + Param.cS^2*vM 
      F[uPos] = U * VRR[uPos] + n1 * pM 
      F[vPos] = U * VRR[vPos] + n2 * pM
      F[wPos] = U * VRR[wPos] + n3 * pM
      F[bPos] = U * VRR[bPos]
    end
  end
  return RiemannByLMARS
end
