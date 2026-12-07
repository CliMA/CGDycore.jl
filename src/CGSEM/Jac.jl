function JacGPU!(U,fac,CG,Metric,Phys,Cache,JCache,Global,Equation::Models.EquationType)

  backend = get_backend(U)
  FT = eltype(U)

  Nz = size(U,2)
  NumG = size(U,3)

  NG = max(1, div(256,Nz))
  group = (Nz, NG)
  ndrange = (Nz, NumG)
  dPresdRhoTh = Global.Model.dPresdRhoTh
  dPresdRho = Global.Model.dPresdRho
  if Global.Model.State == "Dry" || Global.Model.State == "Moist" || Global.Model.State == "ShallowWater"
    @views p = Cache.Aux[:,:,:,4]
  elseif  Global.Model.State == "DryInternalEnergy" || Global.Model.State == "MoistInternalEnergy"  
#   flux of the enthalpy rho*e + p
    @views p = Cache.Aux[:,:,:,1]
  elseif Global.Model.State == "DryTotalEnergy" || Global.Model.State == "MoistTotalEnergy"  
    @views p = Cache.Aux[:,:,:,1]
  end  

  KJacAcousticKernel! = JacAcousticKernel!(backend,group)
  KJacAcousticKernel!(dPresdRhoTh,dPresdRho,JCache.JRhoW,JCache.JWRho,JCache.JWRhoTh,JCache.JRhoThW,
    JCache.JTrW,U,p,Metric.dz,Phys,Global.Model.NumV,Global.Model.NumTr,ndrange=ndrange)

  if Global.Model.VerticalDiffusion || Global.Model.VerticalDiffusionMom
    KJacTransportKernel! = JacTransportKernel!(backend,group)
    @views KJacTransportKernel!(JCache.JDiff,JCache.JDiffMom,U[:,:,:,1],Cache.KV,Metric.dz,Metric.AreaV,
      Metric.M,ndrange=ndrange)
  end  
  if Global.Model.SurfaceFluxMom
    groupS = min(NumG, 256)
    KJacDragKernel! = JacDragKernel!(backend,groupS)
    KJacDragKernel!(JCache.JDrag,Global.SurfaceData.Data,Global.LandUseData.DragFac,Metric.AreaV,Metric.M,
      ndrange=NumG)
  end
  if Global.Model.Turbulence
    copyto!(JCache.JDiss,Cache.DTke)
  end

end


@kernel inbounds = true function JacAcousticKernel!(dPresdRhoTh,dPresdRho,JRhoW,JWRho,JWRhoTh,JRhoThW,JTrW,
  @Const(U),@Const(p),@Const(dz),Phys,NumV,NumTr)
  iz, iC   = @index(Local, NTuple)
  Iz,IC = @index(Global, NTuple)

  NG = @uniform @groupsize()[2]
  Nz = @uniform @ndrange()[1]
  NumG = @uniform @ndrange()[2]    

  if Iz < Nz && IC <= NumG
    RhoPos = 1
    ThPos = 5
    RhoL = U[1,Iz,IC,RhoPos]
    RhoR = U[1,Iz+1,IC,RhoPos]
    RhoThL = U[1,Iz,IC,ThPos] + p[1,Iz,IC]
    RhoThR = U[1,Iz+1,IC,ThPos] + p[1,Iz+1,IC]
    dzL = dz[Iz,IC]
    dzR = dz[Iz+1,IC]

    RhoF = (RhoL * dzL + RhoR * dzR) / (dzL + dzR)
    # JRhoW low bidiagonal matrix
    # First row diagonal
    # Second row lower diagonal
    JRhoW[1,Iz,IC] = -RhoF / dzL
    JRhoW[2,Iz,IC] = RhoF / dzR

    dPdThL = dPresdRhoTh(RhoThL)
    dPdThR = dPresdRhoTh(RhoThR)
    dPdRhoL = dPresdRho()
    dPdRhoR = dPresdRho()
    # JWRhoTh upper bidiagonal matrix
    # First row upper diagonal
    # Second row diagonal
    JWRhoTh[1,Iz,IC] = -dPdThR / RhoF / ( eltype(dz)(0.5) * (dzL + dzR))
    JWRhoTh[2,Iz,IC] = dPdThL / RhoF / ( eltype(dz)(0.5) * (dzL + dzR))

    # JWRho upper bidiagonal matrix
    # First row upper diagonal
    # Second row diagonal
    JWRho[1,Iz,IC] = -Phys.Grav * dzR / RhoF / (dzL + dzR)
    JWRho[2,Iz,IC] = -Phys.Grav * dzL / RhoF / (dzL + dzR)
    JWRho[1,Iz,IC] += -dPdRhoR / RhoF / ( eltype(dz)(0.5) * (dzL + dzR))
    JWRho[2,Iz,IC] += dPdRhoL / RhoF / ( eltype(dz)(0.5) * (dzL + dzR))

    RhoThF = (RhoThL * dzL + RhoThR * dzR) / (dzL + dzR)
    # JRhoThW low bidiagonal matrix
    # First row diagonal
    # Second row lower diagonal
    JRhoThW[1,Iz,IC] = -RhoThF / dzL
    JRhoThW[2,Iz,IC] = RhoThF / dzR

    # JTrW low bidiagonal matrix: the tracers take part in the vertical mass flux of the
    # implicit solve as rho theta, otherwise q = rho q / rho changes with the implicit rho
    for iT = 1 : NumTr
      RhoTrF = (U[1,Iz,IC,NumV+iT] * dzL + U[1,Iz+1,IC,NumV+iT] * dzR) / (dzL + dzR)
      JTrW[1,Iz,IC,iT] = -RhoTrF / dzL
      JTrW[2,Iz,IC,iT] = RhoTrF / dzR
    end
  end
end

# Minus the Jacobian of the vertical diffusion, row by row (no atomics). rho*K at the interface
# Iz+1/2 is KV[1,Iz,IC]. JDiff: scalars rho*q with the flux rho*K dq/dz; JDiffMom: velocities
# with the tendency (1/rho) d/dz(rho*K du/dz). Storage: [2,i] diagonal of row i, [1,i+1] upper
# entry of row i, [3,i-1] lower entry of row i.
# the operator of VerticalDiffusionScalarKernel! (flux form, interface areas AreaV, assembled
# layer masses M)
@kernel inbounds = true function JacTransportKernel!(JDiff,JDiffMom,@Const(Rho),@Const(KV),@Const(dz),
  @Const(AreaV),@Const(M))
  Iz,IC = @index(Global, NTuple)

  Nz = @uniform @ndrange()[1]
  NumG = @uniform @ndrange()[2]

  if IC <= NumG
    FT = eltype(JDiff)
    RhoI = Rho[1,Iz,IC]
    dzI = dz[Iz,IC]
    invM = FT(1) / (M[Iz,IC,1] + M[Iz,IC,2])
    KFm = Iz > 1 ? FT(2) * KV[1,Iz-1,IC] / (dz[Iz-1,IC] + dzI) * AreaV[Iz,IC] * invM : FT(0)
    KFp = Iz < Nz ? FT(2) * KV[1,Iz,IC] / (dzI + dz[Iz+1,IC]) * AreaV[Iz+1,IC] * invM : FT(0)
    Diag = (KFm + KFp) / RhoI
    JDiff[2,Iz,IC] = Diag
    JDiffMom[2,Iz,IC] = Diag
    if Iz < Nz
      JDiff[1,Iz+1,IC] = -KFp / Rho[1,Iz+1,IC]
      JDiffMom[1,Iz+1,IC] = -KFp / RhoI
    end
    if Iz > 1
      JDiff[3,Iz-1,IC] = -KFm / Rho[1,Iz-1,IC]
      JDiffMom[3,Iz-1,IC] = -KFm / RhoI
    end
  end
end

@kernel inbounds = true function JacDragKernel!(JDrag,@Const(SurfaceData),@Const(DragFac),@Const(AreaV),
  @Const(M))
  IC, = @index(Global, NTuple)
  NumG = @uniform @ndrange()[1]
  if IC <= NumG
    JDrag[IC] = DragFac[IC] * SurfaceData[Surfaces.CMPos,IC] * SurfaceData[Surfaces.UaPos,IC] *
      AreaV[1,IC] / (M[1,IC,1] + M[1,IC,2])
  end
end


function JacSchur!(J,U,CG,Phys,Global,::Val{:Conservative})
  (  RhoPos,
      uPos,
      vPos,
      wPos,
      ThPos,
      NumV,
      NumTr) = Global.Model
  nz=Global.Grid.nz
  NF=Global.Grid.NumFaces
  nCol=size(U,2)
  nJ=nCol*nz

  D = J.CacheCol2
  Dp = J.CacheCol2
  Dm = J.CacheCol3
  dPdTh = J.CacheCol1
  K = J.CacheCol1

  for iC=1:nCol
    @views Pres = Global.Cache.Aux[:,iC,1]
    @views Rho = U[:,iC,RhoPos]
    @views Th = U[:,iC,ThPos]
    @views Tr = U[:,iC,NumV+1:end]
    @views dz = Global.Metric.dz[:,iC]

    @views @. J.JRhoW[1,:,iC] = -1.0 / dz
    @views @. J.JRhoW[2,1:nz-1,iC] = 1.0 / dz[2:nz]

    dPresdTh!(dPdTh, Th, Rho, Tr, Phys, Global)
    @views @. Dp[1:nz-1] = dPdTh[2:nz] /  (1/2 * (dz[1:nz-1] + dz[2:nz]))
    @views @. Dm[1:nz-1] = dPdTh[1:nz-1] / (1/2 * (dz[1:nz-1] + dz[2:nz]))
    @views @. J.JWTh[1,2:nz,iC] = -Dp[1:nz-1]
    @views @. J.JWTh[2,:,iC] = Dm

    if Global.Model.Equation == "CompressibleMoist"
      dPresdRhoV!(dPdTh, Th, Rho, Tr, Pres, Phys, Global)
      @views @. Dp[1:nz-1] = dPdTh[2:nz] /  (1/2 * (dz[1:nz-1] + dz[2:nz]))
      @views @. Dm[1:nz-1] = dPdTh[1:nz-1] / (1/2 *(dz[1:nz-1] + dz[2:nz]))
      @views @. J.JWRhoV[1,2:nz,iC] = -Dp[1:nz-1]
      @views @. J.JWRhoV[2,:,iC] = Dm
    end  

    @views @. D[1:nz-1] = 1/2 * Phys.Grav 
    @views @. J.JWRho[1,2:nz,iC] = -D[1:nz-1] 
    @views @. J.JWRho[2,1:nz,iC] = -D 

    @views @. D[1:nz-1] = -(Th[1:nz-1] / Rho[1:nz-1] * dz[1:nz-1] + Th[2:nz] / Rho[2:nz] * dz[2:nz]) /
      (dz[1:nz-1] + dz[2:nz])
    @views @. J.JThW[1,:,iC] = D / dz
    @views @. J.JThW[2,1:nz-1,iC] = -D[1:nz-1] / dz[2:nz]
    if Global.Model.Aux == "TotalEnergy" 
      @views @. D[1:nz-1] -= 1/2*(Pres[1:nz-1] + Pres[2:nz]) 
    elseif Global.Model.Aux == "InternalEnergy"
      @views @. D = Pres / dz
      @views @. J.JThW[1,:,iC] = J.JThW[1,:,iC] - D
      @views @. J.JThW[2,1:nz-1,iC] = J.JThW[2,1:nz-1,iC] + D[2:nz]
    end  

    for iT = 1 : NumTr
      @views @. D[1:nz-1] = -(Tr[1:nz-1,iT] / Rho[1:nz-1] * dz[1:nz-1] + Tr[2:nz,iT] / Rho[2:nz] * dz[2:nz]) /
        (dz[1:nz-1] + dz[2:nz])
      @views @. J.JTrW[1,:,iC,iT] = D / dz
      @views @. J.JTrW[2,1:nz-1,iC,iT] = -D[1:nz-1] / dz[2:nz]
    end    

    if Global.Model.Damping
      @views DampingKoeff!(J.JWW[1,:,iC],CG,Global)
    end
    if Global.Model.VerticalDiffusion
      @views JDiff = J.JDiff[:,:,iC]
      @views KV = Global.Cache.Aux[:,iC,2]
      # The Rho factor is already included in KV
      @views @. DF = - (KV[1:nz-1] + KV[2:nz]) / (dz[1:nz-1] + dz[2:nz])
      # J tridiagonal matrix
      # First row upper diagonal
      # Second row diagonal
      # Third row lower diagonal
      @views @. JDiff[1,1:nz-1] = DF / Rho[2:nz] / dz[1:nz-1]
      @views @. JDiff[3,2:nz] = DF / Rho[1:nz-1] / dz[2:nz]
      @views @. JDiff[2,:] = JDiff[1,:] + JDiff[3,:]
    end    
  end
end
