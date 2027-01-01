################################################################################
# Selection of the volume (two-point) fluxes and the interface flux for the
# split-form DGSEM (FcnSplit!). Sets Model.FluxAverageH, Model.FluxAverageV,
# Model.RiemannSolver and Model.NonConservativeFlux.
################################################################################

function SetDensityMean(DensityMeanDG)
  if DensityMeanDG == "Arith"
    return ArithMean()
  elseif DensityMeanDG == "Log"
    return LogMean()
  elseif DensityMeanDG == "Gamma"
    return GammaMean()
  else
    error("DensityMeanDG = $DensityMeanDG, choose Arith, Log or Gamma")
  end
end

# Conservative interface fluxes are the same for both sides
function TwoSided(RiemannSolver!)
  @inline function RiemannTwoSided!(FL,FR,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    RiemannSolver!(FL,VLL,VRR,AuxL,AuxR,n1,n2,n3)
    @unroll for iv = 1 : length(FL)
      FR[iv] = FL[iv]
    end
  end
  return RiemannTwoSided!
end

# Selection in three steps: discretization (DG, CG), formulation (ModelType
# Conservative, VectorInvariant), then volume and interface flux. FluxDG or
# InterfaceFluxDG = "Default" selects the default flux of the formulation.
const DefaultFluxes = Dict(
  "Conservative" => ("KennedyGruberGrav", "RiemannLMARS"),
  "VectorInvariant" => ("VectorInvariant", "RiemannVectorInvariant"))

function SetFluxes!(Model,Discretization,FT,FluxDG,DensityMeanDG,InterfaceFluxDG,Param,Phys,pAuxPos,GPAuxPos,cS)
  # CG has no two-point volume and interface fluxes
  Discretization == "DG" || return

  ModelType = Model.ModelType
  if !haskey(DefaultFluxes, ModelType)
    error("ModelType = $ModelType is not available for DG, choose $(join(keys(DefaultFluxes), " or "))")
  end
  FluxDGDef, InterfaceFluxDGDef = DefaultFluxes[ModelType]
  if InternalEnergyDG(Model)
    ModelType == "Conservative" || error("State $(Model.State) needs ModelType Conservative")
    FluxDGDef, InterfaceFluxDGDef = "EnergyEC", "RiemannEnergyES"
  elseif TotalEnergyDG(Model)
    ModelType == "Conservative" || error("State $(Model.State) needs ModelType Conservative")
    FluxDGDef, InterfaceFluxDGDef = "TotalEnergyEC", "RiemannLMARSTotalPM"
  end
  FluxDG = FluxDG == "Default" ? FluxDGDef : FluxDG
  InterfaceFluxDG = InterfaceFluxDG == "Default" ? InterfaceFluxDGDef : InterfaceFluxDG
  @info "DG fluxes" ModelType FluxDG InterfaceFluxDG

  if ModelType == "Conservative"
    SetFluxesConservative!(Model,FT,FluxDG,DensityMeanDG,InterfaceFluxDG,Param,Phys,pAuxPos,GPAuxPos,cS)
  elseif ModelType == "VectorInvariant"
    SetFluxesVectorInvariant!(Model,FT,FluxDG,InterfaceFluxDG,Phys,pAuxPos,GPAuxPos,cS)
  end
end

# State with the internal energy rho e or the total energy rho E (with the potential energy)
# at position 5 instead of rho theta
InternalEnergyDG(Model) = Model.State == "DryInternalEnergy"
TotalEnergyDG(Model) = Model.State == "DryTotalEnergy" || Model.State == "DryTotalEnergyNoPhi"
# total energy without the potential energy, rho E = rho e + 1/2 rho |v|^2, gravity as source
NoPhiDG(Model) = Model.State == "DryTotalEnergyNoPhi"

# Conservative split form (rho, rho v, rho theta)
function SetFluxesConservative!(Model,FT,FluxDG,DensityMeanDG,InterfaceFluxDG,Param,Phys,pAuxPos,GPAuxPos,cS)
  RhoPos = Model.RhoPos
  uPos = Model.uPos
  vPos = Model.vPos
  wPos = Model.wPos
  RhoThPos = Model.RhoThPos

  # The volume fluxes return (rho, rho u, rho v, rho w, rho theta) in this order
  if (RhoPos,uPos,vPos,wPos,RhoThPos) != (1,2,3,4,5) || Model.NumV != 5
    error("split-form volume fluxes need the variables (Rho,Rhou,Rhov,Rhow,RhoTh) at positions 1:5")
  end

  # internal or total energy at position 5: only their own fluxes
  Energy = InternalEnergyDG(Model)
  (Energy == (FluxDG == "EnergyEC") && Energy == (InterfaceFluxDG == "RiemannEnergyES")) ||
    error("State $(Model.State): FluxDG = EnergyEC and InterfaceFluxDG = RiemannEnergyES go only with State DryInternalEnergy")
  Total = TotalEnergyDG(Model)
  (Total == (FluxDG == "TotalEnergyEC") && Total == (InterfaceFluxDG in ("RiemannLMARSTotal","RiemannLMARSTotalPM","RiemannTotalEnergyES"))) ||
    error("State $(Model.State): FluxDG = TotalEnergyEC and InterfaceFluxDG = RiemannLMARSTotal(PM) or RiemannTotalEnergyES go only with State DryTotalEnergy")

  if FluxDG == "EnergyEC"
    FluxAverage = EnergyEC()(Val(pAuxPos),Val(GPAuxPos),FT(Phys.Cvd),FT(Phys.Rd))
  elseif FluxDG == "TotalEnergyEC"
    FluxAverage = TotalEnergyEC()(Val(pAuxPos),Val(GPAuxPos),FT(Phys.Cvd),FT(Phys.Rd),Val(NoPhiDG(Model)))
  elseif FluxDG == "KennedyGruberGrav"
    FluxAverage = KennedyGruberGrav()(Val(pAuxPos),Val(GPAuxPos))
  elseif FluxDG == "KennedyGruberGravDiff"
    InterfaceFluxDG == "RiemannLMARSDiff" ||
      error("FluxDG = KennedyGruberGravDiff needs InterfaceFluxDG = RiemannLMARSDiff")
    Model.MetricType isa FiniteElements.DoubleDifferentiation ||
      error("FluxDG = KennedyGruberGravDiff needs MetricType = Double (discrete metric identities)")
    FluxAverage = KennedyGruberGravDiff()(Val(pAuxPos),Val(GPAuxPos))
  elseif FluxDG == "PotTempTEC"
    FluxAverage = PotTempTEC()(Val(pAuxPos),Val(GPAuxPos),SetDensityMean(DensityMeanDG),FT(Phys.Gamma))
  elseif FluxDG == "PotTempEC"
    FluxAverage = PotTempEC()(Val(pAuxPos),Val(GPAuxPos),SetDensityMean(DensityMeanDG),FT(Phys.Gamma))
  elseif FluxDG == "PotTempETEC"
    FluxAverage = PotTempETEC()(Val(pAuxPos),Val(GPAuxPos),FT(Phys.Gamma))
  else
    error("FluxDG = $FluxDG is not available for ModelType Conservative, choose KennedyGruberGrav, KennedyGruberGravDiff, PotTempTEC, PotTempEC or PotTempETEC")
  end
  Model.FluxAverageH = FluxAverage
  Model.FluxAverageV = FluxAverage

  if InterfaceFluxDG == "RiemannLMARS"
    Model.RiemannSolver = TwoSided(RiemannLMARS()(Val(RhoPos),Val(uPos),Val(vPos),Val(wPos),
      Val(RhoThPos),Val(1),FT(cS)))
  elseif InterfaceFluxDG == "RiemannLMARSDiff"
    FluxDG == "KennedyGruberGravDiff" ||
      error("InterfaceFluxDG = RiemannLMARSDiff needs FluxDG = KennedyGruberGravDiff")
    Model.RiemannSolver = RiemannLMARSDiff()(Val(RhoPos),Val(uPos),Val(vPos),Val(wPos),
      Val(RhoThPos),Val(1),FT(cS))
  elseif InterfaceFluxDG == "RiemannLMARSTotal"
    Model.RiemannSolver = TwoSided(RiemannLMARSTotal()(Val(RhoPos),Val(uPos),Val(vPos),Val(wPos),
      Val(RhoThPos),Val(1),FT(cS)))
  elseif InterfaceFluxDG == "RiemannLMARSTotalPM"
    Model.RiemannSolver = TwoSided(RiemannLMARSTotal()(Val(RhoPos),Val(uPos),Val(vPos),Val(wPos),
      Val(RhoThPos),Val(1),FT(cS),Val(true)))
  elseif InterfaceFluxDG == "RiemannTotalEnergyES"
    Model.RiemannSolver = TwoSided(RiemannTotalEnergyES()(Val(RhoPos),Val(uPos),Val(vPos),Val(wPos),
      Val(RhoThPos),Val(1),Val(GPAuxPos),FT(cS),FT(Phys.Cvd),FT(Phys.Rd),Val(NoPhiDG(Model))))
  elseif InterfaceFluxDG == "RiemannEnergyES"
    Model.RiemannSolver = RiemannEnergyES()(Val(RhoPos),Val(uPos),Val(vPos),Val(wPos),
      Val(RhoThPos),Val(1),FT(cS),FT(Phys.Cvd),FT(Phys.Rd))
  elseif InterfaceFluxDG == "RiemannES"
    Model.RiemannSolver = TwoSided(RiemannES()(Val(RhoPos),Val(uPos),Val(vPos),Val(wPos),
      Val(RhoThPos),Val(1),FT(cS),ESMeans(FluxDG,DensityMeanDG,FT(Phys.Gamma))))
  elseif InterfaceFluxDG == "RiemannExLMARS"
    Model.RiemannSolver = TwoSided(RiemannExLMARS()(Param,Phys,RhoPos,uPos,vPos,wPos,RhoThPos,1))
  elseif InterfaceFluxDG == "RiemannExnerLMARS"
    Model.RiemannSolver = TwoSided(RiemannExnerLMARS()(Param,Phys,RhoPos,uPos,vPos,wPos,RhoThPos,1))
  elseif InterfaceFluxDG == "RiemannExPLMARS"
    Model.RiemannSolver = TwoSided(RiemannExPLMARS()(Param,Phys,RhoPos,uPos,vPos,wPos,RhoThPos,1))
  else
    error("InterfaceFluxDG = $InterfaceFluxDG is not available for ModelType Conservative, choose RiemannLMARS, RiemannLMARSDiff, RiemannES, RiemannExLMARS, RiemannExnerLMARS or RiemannExPLMARS")
  end

  Model.NonConservativeFlux = BuoyancyFlux()(RhoPos,GPAuxPos)
end

# Means (rhoHat, thetaHat) of the entropy conservative volume fluxes for RiemannES:
# f_rho = rhoHat {{v}}, f_rhotheta = f_rho thetaHat
function ESMeans(FluxDG,DensityMeanDG,Gamma)
  if FluxDG == "KennedyGruberGrav"
    @inline MeansKG(RhoL,RhoR,ThL,ThR) =
      (typeof(RhoL)(0.5) * (RhoL + RhoR), typeof(RhoL)(0.5) * (ThL + ThR))
    return MeansKG
  elseif FluxDG == "PotTempEC"
    Mean = SetDensityMean(DensityMeanDG)
    @inline function MeansEC(RhoL,RhoR,ThL,ThR)
      FT = typeof(RhoL)
      return density_mean(Mean, RhoL, RhoR, Gamma), FT(1) / ln_mean(FT(1) / ThL, FT(1) / ThR)
    end
    return MeansEC
  elseif FluxDG == "PotTempETEC"
    @inline function MeansETEC(RhoL,RhoR,ThL,ThR)
      FT = typeof(RhoL)
      InvTh = ln_mean(FT(1) / ThL, FT(1) / ThR)
      return stolarsky_mean(RhoL * ThL, RhoR * ThR, Gamma) * InvTh, FT(1) / InvTh
    end
    return MeansETEC
  else
    error("InterfaceFluxDG = RiemannES needs FluxDG = KennedyGruberGrav, PotTempEC or PotTempETEC")
  end
end

# Vector invariant form (rho, v, rho theta), arXiv:2610.05820. The Exner
# pressure is kept in Aux at ExnerAuxPos. State Moist: rho theta is the moist
# theta_m = T_v (p0/p)^kappa_m (as Conservative), Pi = (p/p0)^kappa_d is the dry
# Exner pressure of the moist pressure and the pressure gradient takes the density
# potential temperature theta_rho = p / (Rd rho Pi) at ThRhoAuxPos,
# (1/rho) grad p = cpd theta_rho grad Pi.
const ExnerAuxPos = 3
const ThRhoAuxPos = 5

function SetFluxesVectorInvariant!(Model,FT,FluxDG,InterfaceFluxDG,Phys,pAuxPos,GPAuxPos,cS)
  if (Model.RhoPos,Model.uPos,Model.vPos,Model.wPos,Model.RhoThPos) != (1,2,3,4,5) || Model.NumV != 5
    error("VectorInvariant needs the variables (Rho,u,v,w,RhoTh) at positions 1:5")
  end
  if Model.NumAux < ExnerAuxPos || ExnerAuxPos in (pAuxPos,GPAuxPos)
    error("VectorInvariant keeps the Exner pressure at Aux position $ExnerAuxPos, use NumAux >= $ExnerAuxPos")
  end
  if Model.State == "Moist"
    Model.NumAux < ThRhoAuxPos &&
      error("VectorInvariant with State Moist keeps theta_rho at Aux position $ThRhoAuxPos, use NumAux >= $ThRhoAuxPos")
    ThRhoPos = ThRhoAuxPos
  else
    ThRhoPos = 0
  end

  if Model.ThetaMeanDG == "Log"
    ThMean = LogMean()
  elseif Model.ThetaMeanDG == "Arith"
    ThMean = ArithMean()
  else
    error("ThetaMeanDG = $(Model.ThetaMeanDG), choose Log or Arith")
  end
  if Model.SoundSpeedDG == "Local"
    cFix = zero(FT)
  elseif Model.SoundSpeedDG == "Fixed"
    cFix = FT(cS)
  else
    error("SoundSpeedDG = $(Model.SoundSpeedDG), choose Local or Fixed")
  end

  if FluxDG == "VectorInvariant"
    FluxAverage = VectorInvariantFlux()(Val(ExnerAuxPos),Val(GPAuxPos),Val(ThRhoPos),FT(Phys.Cpd),ThMean)
  else
    error("FluxDG = $FluxDG is not available for ModelType VectorInvariant, use VectorInvariant")
  end
  Model.FluxAverageH = FluxAverage
  Model.FluxAverageV = FluxAverage

  if InterfaceFluxDG == "RiemannVectorInvariant"
    Model.RiemannSolver = RiemannVectorInvariant()(Val(pAuxPos),Val(ExnerAuxPos),Val(GPAuxPos),Val(ThRhoPos),
      FT(Phys.Cpd),FT(Phys.Gamma),ThMean,cFix)
  else
    error("InterfaceFluxDG = $InterfaceFluxDG is not available for ModelType VectorInvariant, use RiemannVectorInvariant")
  end
end
