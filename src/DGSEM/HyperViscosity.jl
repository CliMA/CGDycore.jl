# Horizontal hyperviscosity (--HyperDDG = nu [m^4/s], Conservative) of momentum, theta and the
# tracers phi = U/rho with two passes of the 3-D LDG operator of Diffusion3D.jl and the
# horizontal tensor I - k k^T:
#   psi = div_h grad_h phi             (K = 1, nodal values R / J after the mass matrix)
#   F  -= div_h (rho nu grad_h psi)
# Both passes are in flux form with single valued face fluxes, so sum J w U is conserved.
# Explicit; the damping rate of the shortest wave nu (pi/dh)^4 is far below the explicit limit.
# MPI as in Diffusion3DDG!: q of both passes and P of the second pass are exchanged, each while
# the volume and vertical face parts run.

mutable struct HyperViscCache{AT3,AT4,AT5}
  JS::AT5
  FCG::AT5
  FCD::AT5
  R::AT4
  P::AT4
  One::AT3
  Zero::AT3
  KH::AT3
end

function HyperViscCache(backend,FT,M,nz,NumG,NumI,NSlot,NV)
  ND = NV - 1
  Z3() = KernelAbstractions.zeros(backend,FT,M,nz,NumI)
  One = Z3()
  One .= 1
  return HyperViscCache(KernelAbstractions.zeros(backend,FT,M,nz,NumG,3,ND),
    KernelAbstractions.zeros(backend,FT,M,nz,NSlot,3,ND),
    KernelAbstractions.zeros(backend,FT,M,nz,NSlot,1,ND),
    KernelAbstractions.zeros(backend,FT,M,nz,NumG,NV),
    KernelAbstractions.zeros(backend,FT,M,nz,NumG,NV),One,Z3(),Z3())
end

# P = (rho, rho psi) with psi = R / J of the first pass, the second pass takes P like U
@kernel inbounds = true function HyperPsiKernel!(P,@Const(R),@Const(U),@Const(invJ),::Val{NV}) where {NV}
  K, Iz, ind = @index(Global, NTuple)
  NumI = @uniform @ndrange()[3]

  if ind <= NumI
    Rho = U[K,Iz,ind,1]
    P[K,Iz,ind,1] = Rho
    c = Rho * invJ[K,Iz,ind]
    @unroll for iv = 2 : NV
      P[K,Iz,ind,iv] = c * R[K,Iz,ind,iv]
    end
  end
end

# one LDG pass F[...,2:NV] += div(K_h (I - k k^T) grad(V[...,2:NV] / V[...,1])),
# ExV: exchange the halo of V (U is exchanged in FcnSplit!)
function HyperPassDG!(F,V,KH,C,CacheAux,DG,Metric,Grid,Exchange,Global,ExV,::Val{NV}) where {NV}
  backend = get_backend(F)
  ND = NV - 1
  ivS = 2
  JS = C.JS
  N = DG.OrdPoly + 1
  M = DG.V.OrdPolyZ + 1
  Nz = Grid.nz
  NF = Grid.NumFaces
  NE = Grid.NumEdges
  DoFE = DG.DoFE
  NumI = DG.NumI
  Cart = Grid.Form isa Grids.CartesianGrid
  NT = Global.ParallelCom.NumberThreadGPU
  NzG = min(max(div(NT,N * N),1),M * Nz)
  NumIG = min(max(div(NT,Nz + 1),1),NumI)
  DoFEG = min(max(div(2 * NT,M * Nz),1),DoFE)
  NS = length(CacheAux.IndS)
  NSG = min(max(div(NT,M * Nz),1),max(NS,1))
  ExV && Parallels.ExchangeData3DSendGPU(V,Exchange)
  KGradVol! = GradVolDGKernel!(backend,(N,N,NzG,1))
  KGradVol!(JS,V,Metric.dXdxI,DG.DW,DG.V.DWZ,DG.Glob,ivS,Val(ND),Val(N),Val(M);ndrange=(N,N,M*Nz,NF))
  KGradFaceV! = GradFaceVDGKernel!(backend,(Nz+1,NumIG))
  KGradFaceV!(JS,V,Metric.NV,Metric.VolSurfV,ivS,Val(ND),Val(M);ndrange=(Nz+1,NumI))
  ExV && Parallels.ExchangeData3DRecvSetGPU!(V,Exchange)
  KGradFaceH! = GradFaceHDGKernel!(backend,(M,Nz,DoFEG,1))
  KGradFaceH!(JS,C.FCG,V,DG.GlobE,CacheAux.SlotE,Grid.EF,Metric.NH,Metric.VolSurfH,DG.wF,NF,ivS,
    Val(ND);ndrange=(M,Nz,DoFE,NE))
  if NS > 0
    KGradGather! = GradGatherKernel!(backend,(M,Nz,NSG))
    KGradGather!(JS,C.FCG,CacheAux.IndS,CacheAux.PtrS,Val(ND);ndrange=(M,Nz,NS))
  end
  KFlux! = FluxDGKernel!(backend,(M,Nz,min(max(div(NT,M * Nz),1),NumI)))
  KFlux!(JS,Metric.invJ,C.Zero,C.Zero,KH,Metric.xS,ivS,Val(ND),Val(DiffSmagorinsky),Val(Cart);
    ndrange=(M,Nz,NumI))
  ExchangeFluxSend(JS,Exchange)
  KDivVol! = DivVolDGKernel!(backend,(N,N,NzG,1))
  KDivVol!(F,JS,Metric.dXdxI,DG.DW,DG.V.DWZ,DG.Glob,ivS,Val(ND),Val(N),Val(M);ndrange=(N,N,M*Nz,NF))
  KDivFaceV! = DivFaceVDGKernel!(backend,(Nz+1,NumIG))
  KDivFaceV!(F,JS,Metric.NV,Metric.VolSurfV,ivS,Val(ND),Val(M);ndrange=(Nz+1,NumI))
  ExchangeFluxRecv!(JS,Exchange)
  KDivFaceH! = DivFaceHDGKernel!(backend,(M,Nz,DoFEG,1))
  KDivFaceH!(F,C.FCD,JS,DG.GlobE,CacheAux.SlotE,Grid.EF,Metric.NH,Metric.VolSurfH,DG.wF,NF,ivS,
    Val(ND);ndrange=(M,Nz,DoFE,NE))
  if NS > 0
    KDivGather! = DivGatherKernel!(backend,(M,Nz,NSG))
    KDivGather!(F,C.FCD,CacheAux.IndS,CacheAux.PtrS,ivS,Val(ND);ndrange=(M,Nz,NS))
  end
end

function HyperViscDG!(F,U,CacheAux,DG::FiniteElements.DGQuad,Metric,Grid,Exchange,Global)
  C = CacheAux.Hyper
  C === nothing && return nothing
  Model = Global.Model
  backend = get_backend(F)
  FT = eltype(F)
  NV = Model.NumV + Model.NumTr
  M = DG.V.OrdPolyZ + 1
  Nz = Grid.nz
  NumI = DG.NumI
  NT = Global.ParallelCom.NumberThreadGPU
  group = (M,Nz,min(max(div(NT,M * Nz),1),NumI))
  # first pass: R = J div_h grad_h phi
  fill!(C.R,FT(0))
  HyperPassDG!(C.R,U,C.One,C,CacheAux,DG,Metric,Grid,Exchange,Global,false,Val(NV))
  KPsi! = HyperPsiKernel!(backend,group)
  KPsi!(C.P,C.R,U,Metric.invJ,Val(NV);ndrange=(M,Nz,NumI))
  # second pass: F -= div_h (rho nu grad_h psi)
  @views @. C.KH = -FT(Model.HyperDDG) * U[:,:,1:NumI,1]
  HyperPassDG!(F,C.P,C.KH,C,CacheAux,DG,Metric,Grid,Exchange,Global,true,Val(NV))
end
