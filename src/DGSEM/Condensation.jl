# Saturation adjustment after every step for DGSEM (--TypeMicrophysics="Adjustment"), the same
# condensation at constant volume as CGSEM.Condensation at every node of the column (Newton steps
# with CGSEM.CondensationState). The condensate falls out at once; the column precipitation adds
# the condensed mass of the nodes with the vertical quadrature weights, h = wZ_k dz / 2.
@kernel inbounds = true function CondensationDGKernel!(U,Precip,PrecipAcc,@Const(dz),@Const(wZ),Phys,
  ThPos,RhoVPos,RhoCPos,dtau)
  IC, = @index(Global, NTuple)
  NumI = @uniform @ndrange()[1]

  if IC <= NumI
    FT = eltype(U)
    M = size(U,1)
    Nz = size(U,2)
    P = FT(0)
    for Iz = 1 : Nz
      for K = 1 : M
        Rho = U[K,Iz,IC,1]
        RhoTh = U[K,Iz,IC,ThPos]
        RhoV = U[K,Iz,IC,RhoVPos]
        RhoC = RhoCPos > 0 ? U[K,Iz,IC,RhoCPos] : FT(0)
        Cond = FT(0)
        a, dadd, dRhoTh = CGSEM.CondensationState(Rho,RhoTh,RhoV,RhoC,Phys)
        if a < FT(0)
          for Iter = 1 : 5
            d = max(-a / dadd,-Cond)
            Rho -= d
            RhoV -= d
            RhoTh += dRhoTh * d
            Cond += d
            a, dadd, dRhoTh = CGSEM.CondensationState(Rho,RhoTh,RhoV,RhoC,Phys)
            if abs(a) <= FT(1.0e-4) * RhoV
              break
            end
          end
        end
        if Cond > FT(0)
          U[K,Iz,IC,1] = Rho
          U[K,Iz,IC,ThPos] = RhoTh
          U[K,Iz,IC,RhoVPos] = RhoV
          P += Cond * FT(0.5) * wZ[K] * dz[Iz,IC]
        end
      end
    end
    Precip[IC] = P / dtau
    PrecipAcc[IC] += P
  end
end

function CondensationAdjust!(U,Metric,DG,Global,C::CGSEM.Condensation)
  backend = get_backend(U)
  NumI = DG.NumI
  group = (min(Global.ParallelCom.NumberThreadGPU,NumI),)
  KCondensationDGKernel! = CondensationDGKernel!(backend,group)
  KCondensationDGKernel!(U,C.Precip,C.PrecipAcc,Metric.dz,DG.V.wZ,C.Phys,Global.Model.RhoThPos,
    Global.Model.RhoVPos,Global.Model.RhoCPos,C.dtau,ndrange=(NumI,))
end
CondensationAdjust!(U,Metric,DG,Global,C::Nothing) = nothing

# relaxation towards saturation as a tendency (--TypeMicrophysics="SimpleMicrophysicsPot"), the
# source of Models.SimpleMicrophysicsPot at every node, after the division by the mass matrix
@kernel inbounds = true function MicrophysicsDGKernel!(Source,F,@Const(U),@Const(Aux))
  K,Iz,IC = @index(Global, NTuple)
  NumI = @uniform @ndrange()[3]

  if IC <= NumI
    Source(view(F,K,Iz,IC,:),view(U,K,Iz,IC,:),view(Aux,K,Iz,IC,:))
  end
end

function MicrophysicsDG!(Source,F,U,Aux,DG,NumberThreadGPU)
  backend = get_backend(F)
  M = size(F,1)
  Nz = size(F,2)
  NumI = DG.NumI
  NumGG = max(min(div(NumberThreadGPU,Nz*M),NumI),1)
  KMicrophysicsDGKernel! = MicrophysicsDGKernel!(backend,(M,Nz,NumGG))
  KMicrophysicsDGKernel!(Source,F,U,Aux,ndrange=(M,Nz,NumI))
end
