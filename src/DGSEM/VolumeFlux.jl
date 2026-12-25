################################################################################
# Two-point volume fluxes for the split-form DGSEM.
#
# A flux is a function
#   (VL, VR, AuxL, AuxR, mL, mR) -> SVector{5}
# with the primitive states VL, VR = (rho, u, v, w, theta), the auxiliary
# states AuxL, AuxR (pressure at pPos, geopotential at GPPos) and the metric
# rows mL, mR = J a^dir at both nodes. It returns the contravariant flux in
# the order (rho, rho u, rho v, rho w, rho theta). The volume kernels are
# independent of the flux formula.
#
# With the additional argument SymAnti() a flux returns the pair (S, A) of its
# symmetric and antisymmetric part, f(L,R) = S + A and f(R,L) = S - A (S, A
# with the averaged metric). The volume kernels with half sweep evaluate a
# pair of nodes once and give the second node S - A.
#
# Gravity is discretized as the nonconservative product rhoM * [[phi]] and
# added to the pressure average, {{p}} + 1/2 rhoM [[phi]].
#
# Potential temperature fluxes after Artiano, Knoth, Spichtinger, Ranocha,
# arXiv:2509.10311: TEC (total energy conservative), EC (entropy
# conservative) and ETEC (entropy and total energy conservative). The density
# mean rhoM (ArithMean, LogMean, GammaMean) is used in the density flux and in
# the gravity term, as required for total energy conservation; LogMean is
# well-balanced for T = const, GammaMean for theta = const.
################################################################################

abstract type AverageFlux end
struct SymAnti end
abstract type RiemannSolver end

# Formulation of the prognostic variables, decides which components are
# divided by rho when the volume kernels load the primitive state
abstract type Formulation end
struct ConservativeForm <: Formulation end      # (rho, rho v, rho theta)
struct VectorInvariantForm <: Formulation end   # (rho, v, rho theta)

Formulation(ModelType::String) =
  ModelType == "VectorInvariant" ? VectorInvariantForm() : ConservativeForm()

@inline PrimScale(::ConservativeForm, iv, invRho) = invRho
@inline PrimScale(::VectorInvariantForm, iv, invRho) = iv >= 5 ? invRho : one(invRho)

# Tracers rho q_i at the positions 6:NV of the state: the two-point flux of rho q_i is the
# density flux times the arithmetic mean of q_i, as rho theta in KennedyGruberGrav. A flux
# with q_i = 1 is the density flux (free-stream preservation), with q_i = theta the flux of
# rho theta of KennedyGruberGrav. The flux functions return the five dynamic components,
# TracerFlux appends the tracers (the antisymmetric part of the density flux is zero).
@inline function TracerFlux(F::SVector{5}, VL, VR, ::Val{NV}) where {NV}
  NV == 5 && return F
  FT = eltype(F)
  return SVector{NV}(ntuple(iv -> iv <= 5 ? F[iv] : F[1] * FT(0.5) * (VL[iv] + VR[iv]), Val(NV)))
end

@inline TracerFlux(SA::Tuple, VL, VR, ::Val{NV}) where {NV} =
  (TracerFlux(SA[1], VL, VR, Val(NV)), TracerFlux(SA[2], VL, VR, Val(NV)))

@inline function contravariant_velocity(VL, VR, mL, mR)
  FT = eltype(VL)
  m1 = FT(0.5) * (mL[1] + mR[1])
  m2 = FT(0.5) * (mL[2] + mR[2])
  m3 = FT(0.5) * (mL[3] + mR[3])
  uAv = FT(0.5) * (VL[2] + VR[2])
  vAv = FT(0.5) * (VL[3] + VR[3])
  wAv = FT(0.5) * (VL[4] + VR[4])
  qHat = m1 * uAv + m2 * vAv + m3 * wAv
  return qHat, uAv, vAv, wAv, m1, m2, m3
end

# Momentum flux f_rho {{v}} + m pM (kinetic energy preserving)
@inline function flux_vector(fRho, fRhoTh, pM, uAv, vAv, wAv, m1, m2, m3)
  return SVector(fRho,
    fRho * uAv + m1 * pM,
    fRho * vAv + m2 * pM,
    fRho * wAv + m3 * pM,
    fRhoTh)
end

# Symmetric and antisymmetric part of flux_vector, pM = pS + pA with the
# symmetric pressure part pS and the antisymmetric part pA (jumps)
@inline function flux_vector_sym_anti(fRho, fRhoTh, pS, pA, uAv, vAv, wAv, m1, m2, m3)
  FT = typeof(fRho)
  return flux_vector(fRho, fRhoTh, pS, uAv, vAv, wAv, m1, m2, m3),
    SVector(FT(0), m1 * pA, m2 * pA, m3 * pA, FT(0))
end

Base.@kwdef struct KennedyGruberGrav <: AverageFlux end

function (::KennedyGruberGrav)(::Val{pPos}, ::Val{GPPos}) where {pPos, GPPos}
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoAv = FT(0.5) * (VL[1] + VR[1])
    pM = FT(0.5) * ((AuxL[pPos] + AuxR[pPos]) + RhoAv * (AuxR[GPPos] - AuxL[GPPos]))
    fRho = RhoAv * qHat
    fRhoTh = fRho * FT(0.5) * (VL[5] + VR[5])
    return flux_vector(fRho, fRhoTh, pM, uAv, vAv, wAv, m1, m2, m3)
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR, ::SymAnti)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoAv = FT(0.5) * (VL[1] + VR[1])
    pS = FT(0.5) * (AuxL[pPos] + AuxR[pPos])
    pA = FT(0.5) * RhoAv * (AuxR[GPPos] - AuxL[GPPos])
    fRho = RhoAv * qHat
    fRhoTh = fRho * FT(0.5) * (VL[5] + VR[5])
    return flux_vector_sym_anti(fRho, fRhoTh, pS, pA, uAv, vAv, wAv, m1, m2, m3)
  end
  return FluxNonLinAver
end

# KennedyGruberGrav with the pressure difference instead of the mean: in the volume sum
# Sum_l DV[i,l] {{p}}_il m_il the own value p_i drops out by the discrete metric identities
# (curl form), the remaining boundary terms -+ p_i m_i / w are removed by RiemannLMARSDiff,
# which subtracts p_i from the interface pressure. The hydrostatic balance is then the
# balance of the small differences p_l - p_i and rho (Phi_l - Phi_i), without the
# p ~ 1e5 Pa in the sums (Float32). The two-point flux is not symmetric.
Base.@kwdef struct KennedyGruberGravDiff <: AverageFlux end

function (::KennedyGruberGravDiff)(::Val{pPos}, ::Val{GPPos}) where {pPos, GPPos}
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoAv = FT(0.5) * (VL[1] + VR[1])
    pM = FT(0.5) * ((AuxR[pPos] - AuxL[pPos]) + RhoAv * (AuxR[GPPos] - AuxL[GPPos]))
    fRho = RhoAv * qHat
    fRhoTh = fRho * FT(0.5) * (VL[5] + VR[5])
    return flux_vector(fRho, fRhoTh, pM, uAv, vAv, wAv, m1, m2, m3)
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR, ::SymAnti)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoAv = FT(0.5) * (VL[1] + VR[1])
    pA = FT(0.5) * ((AuxR[pPos] - AuxL[pPos]) + RhoAv * (AuxR[GPPos] - AuxL[GPPos]))
    fRho = RhoAv * qHat
    fRhoTh = fRho * FT(0.5) * (VL[5] + VR[5])
    return flux_vector_sym_anti(fRho, fRhoTh, FT(0), pA, uAv, vAv, wAv, m1, m2, m3)
  end
  return FluxNonLinAver
end

# TEC: f_rho = rhoM {{v}}, f_rhotheta = {{rho theta}}_gamma {{v}}
Base.@kwdef struct PotTempTEC <: AverageFlux end

function (::PotTempTEC)(::Val{pPos}, ::Val{GPPos}, Mean::DensityMean, Gamma) where {pPos, GPPos}
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoM = density_mean(Mean, VL[1], VR[1], FT(Gamma))
    pM = FT(0.5) * ((AuxL[pPos] + AuxR[pPos]) + RhoM * (AuxR[GPPos] - AuxL[GPPos]))
    fRho = RhoM * qHat
    fRhoTh = stolarsky_mean(VL[1] * VL[5], VR[1] * VR[5], FT(Gamma)) * qHat
    return flux_vector(fRho, fRhoTh, pM, uAv, vAv, wAv, m1, m2, m3)
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR, ::SymAnti)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoM = density_mean(Mean, VL[1], VR[1], FT(Gamma))
    pS = FT(0.5) * (AuxL[pPos] + AuxR[pPos])
    pA = FT(0.5) * RhoM * (AuxR[GPPos] - AuxL[GPPos])
    fRho = RhoM * qHat
    fRhoTh = stolarsky_mean(VL[1] * VL[5], VR[1] * VR[5], FT(Gamma)) * qHat
    return flux_vector_sym_anti(fRho, fRhoTh, pS, pA, uAv, vAv, wAv, m1, m2, m3)
  end
  return FluxNonLinAver
end

# EC: f_rho = rhoM {{v}}, f_rhotheta = f_rho / {{1/theta}}_log
Base.@kwdef struct PotTempEC <: AverageFlux end

function (::PotTempEC)(::Val{pPos}, ::Val{GPPos}, Mean::DensityMean, Gamma) where {pPos, GPPos}
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoM = density_mean(Mean, VL[1], VR[1], FT(Gamma))
    pM = FT(0.5) * ((AuxL[pPos] + AuxR[pPos]) + RhoM * (AuxR[GPPos] - AuxL[GPPos]))
    fRho = RhoM * qHat
    fRhoTh = fRho / ln_mean(FT(1) / VL[5], FT(1) / VR[5])
    return flux_vector(fRho, fRhoTh, pM, uAv, vAv, wAv, m1, m2, m3)
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR, ::SymAnti)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoM = density_mean(Mean, VL[1], VR[1], FT(Gamma))
    pS = FT(0.5) * (AuxL[pPos] + AuxR[pPos])
    pA = FT(0.5) * RhoM * (AuxR[GPPos] - AuxL[GPPos])
    fRho = RhoM * qHat
    fRhoTh = fRho / ln_mean(FT(1) / VL[5], FT(1) / VR[5])
    return flux_vector_sym_anti(fRho, fRhoTh, pS, pA, uAv, vAv, wAv, m1, m2, m3)
  end
  return FluxNonLinAver
end

# ETEC: f_rhotheta = {{rho theta}}_gamma {{v}}, f_rho = f_rhotheta {{1/theta}}_log,
# the density mean of the gravity term is fixed to rhoM = f_rho / {{v}}
Base.@kwdef struct PotTempETEC <: AverageFlux end

function (::PotTempETEC)(::Val{pPos}, ::Val{GPPos}, Gamma) where {pPos, GPPos}
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoM = stolarsky_mean(VL[1] * VL[5], VR[1] * VR[5], FT(Gamma)) *
      ln_mean(FT(1) / VL[5], FT(1) / VR[5])
    pM = FT(0.5) * ((AuxL[pPos] + AuxR[pPos]) + RhoM * (AuxR[GPPos] - AuxL[GPPos]))
    fRho = RhoM * qHat
    fRhoTh = stolarsky_mean(VL[1] * VL[5], VR[1] * VR[5], FT(Gamma)) * qHat
    return flux_vector(fRho, fRhoTh, pM, uAv, vAv, wAv, m1, m2, m3)
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR, ::SymAnti)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoM = stolarsky_mean(VL[1] * VL[5], VR[1] * VR[5], FT(Gamma)) *
      ln_mean(FT(1) / VL[5], FT(1) / VR[5])
    pS = FT(0.5) * (AuxL[pPos] + AuxR[pPos])
    pA = FT(0.5) * RhoM * (AuxR[GPPos] - AuxL[GPPos])
    fRho = RhoM * qHat
    fRhoTh = stolarsky_mean(VL[1] * VL[5], VR[1] * VR[5], FT(Gamma)) * qHat
    return flux_vector_sym_anti(fRho, fRhoTh, pS, pA, uAv, vAv, wAv, m1, m2, m3)
  end
  return FluxNonLinAver
end

# Internal energy rho e = rho cv T (State DryInternalEnergy, VL[5] = e) in the form
# d(rho e)/dt + div((rho e + p) v) - v . grad p = 0 of Artiano and Ranocha (2026),
# arXiv:2603.18978 (TrixiAtmo flux_conservative_etec, flux_nonconservative_etec): the
# conservative part and half of the nonconservative part -{{v}} [[p]] per two-point flux,
#   f_rho = {{rho}}_log {{v}}, f_rhov = f_rho {{v}} + {{p}} m + 1/2 {{rho}}_log [[phi]] m,
#   f_rhoe = f_rho cv / {{1/T}}_log + {{p}} {{v}} . m - 1/2 {{v}} . m [[p]],
# the antisymmetric part -1/2 {{v}} . m [[p]] gives p_i (D v)_i. Entropy and total energy
# conservative, kinetic energy preserving.
Base.@kwdef struct EnergyEC <: AverageFlux end

function (::EnergyEC)(::Val{pPos}, ::Val{GPPos}, Cv, Rd) where {pPos, GPPos}
  @inline function EnergyECParts(VL, VR, AuxL, AuxR, mL, mR)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoLn = ln_mean(VL[1], VR[1])
    pAv = FT(0.5) * (AuxL[pPos] + AuxR[pPos])
    pA = FT(0.5) * RhoLn * (AuxR[GPPos] - AuxL[GPPos])
    fRho = RhoLn * qHat
    fRhoE = fRho * Cv / ln_mean(Cv / VL[5], Cv / VR[5]) + pAv * qHat
    eA = -FT(0.5) * qHat * (AuxR[pPos] - AuxL[pPos])
    return fRho, fRhoE, pAv, pA, eA, uAv, vAv, wAv, m1, m2, m3
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR)
    fRho, fRhoE, pAv, pA, eA, uAv, vAv, wAv, m1, m2, m3 = EnergyECParts(VL, VR, AuxL, AuxR, mL, mR)
    return flux_vector(fRho, fRhoE + eA, pAv + pA, uAv, vAv, wAv, m1, m2, m3)
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR, ::SymAnti)
    FT = eltype(VL)
    fRho, fRhoE, pAv, pA, eA, uAv, vAv, wAv, m1, m2, m3 = EnergyECParts(VL, VR, AuxL, AuxR, mL, mR)
    return flux_vector(fRho, fRhoE, pAv, uAv, vAv, wAv, m1, m2, m3),
      SVector(FT(0), m1 * pA, m2 * pA, m3 * pA, eA)
  end
  return FluxNonLinAver
end

# Total energy rho E = rho e + 1/2 rho |v|^2 + rho phi (State DryTotalEnergy, VL[5] = E), gravity
# only in the momentum: entropy conservative and kinetic energy preserving flux of Ranocha (2018)
# with the potential energy transported with the mass flux, and the gravity term
# 1/2 {{rho}}_log [[phi]] (TrixiAtmo flux_ranocha, flux_nonconservative_isothermal),
#   f_rho = {{rho}}_log {{v}}, f_rhov = f_rho {{v}} + {{p}} m + 1/2 {{rho}}_log [[phi]] m,
#   f_rhoE = f_rho (1/2 v_L . v_R + cv / {{1/T}}_log + {{phi}}) + 1/2 (p_L v_R + p_R v_L) . m.
Base.@kwdef struct TotalEnergyEC <: AverageFlux end

# NOPHI: rho E without rho phi, the flux without f_rho {{phi}} and the gravity source
# -rho v . grad phi in the split form 1/2 {{rho v_n}} [[phi]] (antisymmetric part)
function (::TotalEnergyEC)(::Val{pPos}, ::Val{GPPos}, Cv, Rd, ::Val{NOPHI}=Val(false)) where {pPos, GPPos, NOPHI}
  @inline function TotalEnergyECParts(VL, VR, AuxL, AuxR, mL, mR)
    FT = eltype(VL)
    qHat, uAv, vAv, wAv, m1, m2, m3 = contravariant_velocity(VL, VR, mL, mR)
    RhoLn = ln_mean(VL[1], VR[1])
    pL = AuxL[pPos]
    pR = AuxR[pPos]
    pA = FT(0.5) * RhoLn * (AuxR[GPPos] - AuxL[GPPos])
    fRho = RhoLn * qHat
    vnL = m1 * VL[2] + m2 * VL[3] + m3 * VL[4]
    vnR = m1 * VR[2] + m2 * VR[3] + m3 * VR[4]
    vv = FT(0.5) * (VL[2] * VR[2] + VL[3] * VR[3] + VL[4] * VR[4])
    eHat = Cv / ln_mean(Rd * VL[1] / pL, Rd * VR[1] / pR)
    if NOPHI
      fRhoE = fRho * (vv + eHat) + FT(0.5) * (pL * vnR + pR * vnL)
      eA = FT(0.25) * (VL[1] * vnL + VR[1] * vnR) * (AuxR[GPPos] - AuxL[GPPos])
    else
      fRhoE = fRho * (vv + eHat + FT(0.5) * (AuxL[GPPos] + AuxR[GPPos])) + FT(0.5) * (pL * vnR + pR * vnL)
      eA = zero(FT)
    end
    return fRho, fRhoE, FT(0.5) * (pL + pR), pA, eA, uAv, vAv, wAv, m1, m2, m3
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR)
    fRho, fRhoE, pAv, pA, eA, uAv, vAv, wAv, m1, m2, m3 = TotalEnergyECParts(VL, VR, AuxL, AuxR, mL, mR)
    return flux_vector(fRho, fRhoE + eA, pAv + pA, uAv, vAv, wAv, m1, m2, m3)
  end
  @inline function FluxNonLinAver(VL, VR, AuxL, AuxR, mL, mR, ::SymAnti)
    fRho, fRhoE, pAv, pA, eA, uAv, vAv, wAv, m1, m2, m3 = TotalEnergyECParts(VL, VR, AuxL, AuxR, mL, mR)
    return flux_vector(fRho, fRhoE, pAv, uAv, vAv, wAv, m1, m2, m3),
      SVector(zero(fRho), m1 * pA, m2 * pA, m3 * pA, eA)
  end
  return FluxNonLinAver
end
