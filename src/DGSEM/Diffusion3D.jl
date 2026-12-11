# Three-dimensional diffusion d(rho phi)/dt = div(rho K_T grad phi) of phi = U/rho with local DG
# (--DiffusionTensor), replaces the column operator of VerticalDiffusionDGKernel! in the
# right hand side; the AMF factor of the Rosenbrock stages keeps the column matrix (JacDiff).
#   isotropic: K_T = K I
#   radial:    K_T = K k k^T, k the radial unit vector (sphere) or e_z (Cartesian grids)
# rho K = KV at the nodes (bulk or TKE closure), phi as in DiffusionRange.
#
# Two passes in the weak form of the dynamics (DW = -W^-1 D^T W, face terms with the lifting
# factor VolSurf / w of the Riemann fluxes), both on the element nodes:
#   gradient   J sigma_j = sum_d DW_d (J a^d_j phi) + sum_faces (+-) phi* n_j Surf, sigma = JS / J
#   divergence F += sum_d DW_d (J a^d . q) + sum_faces (+-) q*.n Surf, q = rho K_T sigma
# Alternating fluxes: phi* from the left (horizontal) or lower (vertical) side, q* from the other
# side. At the boundaries phi* is the inner value and q*.n = 0 (the surface fluxes are the bottom
# face flux of SurfaceSourceDGKernel!). The face fluxes are single valued, so sum J w U is
# conserved; for a positive semi-definite K_T the operator dissipates. With radial K_T and
# columns along k (sphere without terrain) the operator equals the column operator.
# Element nodes on several edges (corners) are written through the slots of CacheAux (SlotE).
# One process only (the gradient and K of the halo nodes are not exchanged).

const DiffIsotropic = 1
const DiffRadial = 2

function DiffusionTensorType(Tensor)
  Tensor == "isotropic" && return DiffIsotropic
  Tensor == "radial" && return DiffRadial
  error("DiffusionTensor $Tensor, use none, isotropic or radial")
end

mutable struct Diffusion3DCache{AT5}
  JS::AT5
  FCG::AT5
  FCD::AT5
end

function Diffusion3DCache(backend,FT,M,nz,NumG,NSlot,ND)
  return Diffusion3DCache(KernelAbstractions.zeros(backend,FT,M,nz,NumG,3,ND),
    KernelAbstractions.zeros(backend,FT,M,nz,NSlot,3,ND),
    KernelAbstractions.zeros(backend,FT,M,nz,NSlot,1,ND))
end

# flux q = rho K_T sigma, stored in JS after FluxDGKernel!
@inline DiffFlux3(Q,K,Iz,ind,id) = (Q[K,Iz,ind,1,id], Q[K,Iz,ind,2,id], Q[K,Iz,ind,3,id])

# gradient, volume part; the metric of a neighbour node is loaded once for all ND variables
@kernel inbounds = true function GradVolDGKernel!(JS,@Const(U),@Const(dXdxI),@Const(DW),@Const(DWZ),
  @Const(Glob),ivS,::Val{ND},::Val{N},::Val{M}) where {ND,N,M}
  I, J, IZ, IF = @index(Global, NTuple)
  NZ = @uniform @ndrange()[3]

  if IZ <= NZ
    FT = eltype(JS)
    K = mod(IZ-1,M) + 1
    Iz = div(IZ-1,M) + 1
    ID = I + (J - 1) * N
    ind = Glob[ID,IF]
    S = zero(MMatrix{3,ND,FT})
    @unroll for k = 1 : N
      IDk = k + (J - 1) * N
      indk = Glob[IDk,IF]
      c = DW[I,k] / U[K,Iz,indk,1]
      a1 = c * dXdxI[1,1,K,IDk,Iz,IF]
      a2 = c * dXdxI[1,2,K,IDk,Iz,IF]
      a3 = c * dXdxI[1,3,K,IDk,Iz,IF]
      @unroll for id = 1 : ND
        u = U[K,Iz,indk,ivS+id-1]
        S[1,id] += a1 * u
        S[2,id] += a2 * u
        S[3,id] += a3 * u
      end
      IDk = I + (k - 1) * N
      indk = Glob[IDk,IF]
      c = DW[J,k] / U[K,Iz,indk,1]
      a1 = c * dXdxI[2,1,K,IDk,Iz,IF]
      a2 = c * dXdxI[2,2,K,IDk,Iz,IF]
      a3 = c * dXdxI[2,3,K,IDk,Iz,IF]
      @unroll for id = 1 : ND
        u = U[K,Iz,indk,ivS+id-1]
        S[1,id] += a1 * u
        S[2,id] += a2 * u
        S[3,id] += a3 * u
      end
    end
    @unroll for k = 1 : M
      c = DWZ[K,k] / U[k,Iz,ind,1]
      a1 = c * dXdxI[3,1,k,ID,Iz,IF]
      a2 = c * dXdxI[3,2,k,ID,Iz,IF]
      a3 = c * dXdxI[3,3,k,ID,Iz,IF]
      @unroll for id = 1 : ND
        u = U[k,Iz,ind,ivS+id-1]
        S[1,id] += a1 * u
        S[2,id] += a2 * u
        S[3,id] += a3 * u
      end
    end
    @unroll for id = 1 : ND
      JS[K,Iz,ind,1,id] = S[1,id]
      JS[K,Iz,ind,2,id] = S[2,id]
      JS[K,Iz,ind,3,id] = S[3,id]
    end
  end
end

# gradient, vertical faces Iz = 1 : nz+1 (NV upward), phi* from below, inner value at the boundaries
@kernel inbounds = true function GradFaceVDGKernel!(JS,@Const(U),@Const(NV),@Const(VolSurfV),ivS,
  ::Val{ND},::Val{M}) where {ND,M}
  Iz, ind = @index(Global, NTuple)
  NzF = @uniform @ndrange()[1]
  NumI = @uniform @ndrange()[2]

  if ind <= NumI
    n1 = NV[1,Iz,ind]
    n2 = NV[2,Iz,ind]
    n3 = NV[3,Iz,ind]
    Surf = VolSurfV[Iz,ind]
    @unroll for id = 1 : ND
      iv = ivS + id - 1
      if Iz == 1
        c = U[1,1,ind,iv] / U[1,1,ind,1] * Surf
        JS[1,1,ind,1,id] -= c * n1
        JS[1,1,ind,2,id] -= c * n2
        JS[1,1,ind,3,id] -= c * n3
      else
        c = U[M,Iz-1,ind,iv] / U[M,Iz-1,ind,1] * Surf
        JS[M,Iz-1,ind,1,id] += c * n1
        JS[M,Iz-1,ind,2,id] += c * n2
        JS[M,Iz-1,ind,3,id] += c * n3
        if Iz < NzF
          JS[1,Iz,ind,1,id] -= c * n1
          JS[1,Iz,ind,2,id] -= c * n2
          JS[1,Iz,ind,3,id] -= c * n3
        end
      end
    end
  end
end

# gradient, horizontal faces, phi* from the left side, inner value at the boundaries
@kernel inbounds = true function GradFaceHDGKernel!(JS,FCG,@Const(U),@Const(GlobE),@Const(SlotE),
  @Const(EF),@Const(NH),@Const(VolSurfH),@Const(w),NF,ivS,::Val{ND}) where {ND}
  K, Iz, I, IE = @index(Global, NTuple)
  DoFE = @uniform @ndrange()[3]

  if I <= DoFE
    iFL = EF[1,IE]
    iFR = EF[2,IE]
    indL = GlobE[1,I,IE]
    indR = GlobE[2,I,IE]
    indS = iFL > 0 ? indL : indR
    n1 = NH[K,Iz,I,IE,1]
    n2 = NH[K,Iz,I,IE,2]
    n3 = NH[K,Iz,I,IE,3]
    Surf = VolSurfH[K,Iz,I,IE] / w[I]
    @unroll for id = 1 : ND
      iv = ivS + id - 1
      c = U[K,Iz,indS,iv] / U[K,Iz,indS,1] * Surf
      if 0 < iFL <= NF
        slot = SlotE[1,I,IE]
        if slot == 0
          JS[K,Iz,indL,1,id] += c * n1
          JS[K,Iz,indL,2,id] += c * n2
          JS[K,Iz,indL,3,id] += c * n3
        else
          FCG[K,Iz,slot,1,id] = c * n1
          FCG[K,Iz,slot,2,id] = c * n2
          FCG[K,Iz,slot,3,id] = c * n3
        end
      end
      if 0 < iFR <= NF
        slot = SlotE[2,I,IE]
        if slot == 0
          JS[K,Iz,indR,1,id] -= c * n1
          JS[K,Iz,indR,2,id] -= c * n2
          JS[K,Iz,indR,3,id] -= c * n3
        else
          FCG[K,Iz,slot,1,id] = -c * n1
          FCG[K,Iz,slot,2,id] = -c * n2
          FCG[K,Iz,slot,3,id] = -c * n3
        end
      end
    end
  end
end

# sum of the slots of the shared element nodes into the gradient
@kernel inbounds = true function GradGatherKernel!(JS,@Const(FC),@Const(IndS),@Const(PtrS),
  ::Val{ND}) where {ND}
  K, Iz, i = @index(Global, NTuple)
  NS = @uniform @ndrange()[3]

  if i <= NS
    ind = IndS[i]
    @unroll for id = 1 : ND
      @unroll for c = 1 : 3
        s = eltype(FC)(0)
        for l = PtrS[i] : PtrS[i+1] - 1
          s += FC[K,Iz,l,c,id]
        end
        JS[K,Iz,ind,c,id] += s
      end
    end
  end
end

# sum of the slots of the shared element nodes into F[...,ivS:ivS+ND-1]
@kernel inbounds = true function DivGatherKernel!(F,@Const(FC),@Const(IndS),@Const(PtrS),ivS,
  ::Val{ND}) where {ND}
  K, Iz, i = @index(Global, NTuple)
  NS = @uniform @ndrange()[3]

  if i <= NS
    ind = IndS[i]
    @unroll for id = 1 : ND
      s = eltype(FC)(0)
      for l = PtrS[i] : PtrS[i+1] - 1
        s += FC[K,Iz,l,1,id]
      end
      F[K,Iz,ind,ivS+id-1] += s
    end
  end
end

# sigma = JS / J and the flux q = rho K_T sigma in place of JS
@kernel inbounds = true function FluxDGKernel!(JS,@Const(invJ),@Const(KV),@Const(xS),::Val{ND},
  ::Val{TENSOR},::Val{CART}) where {ND,TENSOR,CART}
  K, Iz, ind = @index(Global, NTuple)
  NumI = @uniform @ndrange()[3]

  if ind <= NumI
    FT = eltype(JS)
    rK = KV[K,Iz,ind] * invJ[K,Iz,ind]
    if TENSOR == DiffRadial
      if CART
        k1 = FT(0)
        k2 = FT(0)
        k3 = FT(1)
      else
        slon, clon = sincos(xS[1,ind])
        slat, clat = sincos(xS[2,ind])
        k1 = clat * clon
        k2 = clat * slon
        k3 = slat
      end
    end
    @unroll for id = 1 : ND
      s1 = JS[K,Iz,ind,1,id]
      s2 = JS[K,Iz,ind,2,id]
      s3 = JS[K,Iz,ind,3,id]
      if TENSOR == DiffRadial
        ks = rK * (k1 * s1 + k2 * s2 + k3 * s3)
        JS[K,Iz,ind,1,id] = ks * k1
        JS[K,Iz,ind,2,id] = ks * k2
        JS[K,Iz,ind,3,id] = ks * k3
      else
        JS[K,Iz,ind,1,id] = rK * s1
        JS[K,Iz,ind,2,id] = rK * s2
        JS[K,Iz,ind,3,id] = rK * s3
      end
    end
  end
end

# divergence, volume part, F += sum_d DW_d (J a^d . q), metric loaded once per neighbour node
@kernel inbounds = true function DivVolDGKernel!(F,@Const(JS),@Const(dXdxI),@Const(DW),@Const(DWZ),
  @Const(Glob),ivS,::Val{ND},::Val{N},::Val{M}) where {ND,N,M}
  I, J, IZ, IF = @index(Global, NTuple)
  NZ = @uniform @ndrange()[3]

  if IZ <= NZ
    FT = eltype(F)
    K = mod(IZ-1,M) + 1
    Iz = div(IZ-1,M) + 1
    ID = I + (J - 1) * N
    ind = Glob[ID,IF]
    R = zero(MVector{ND,FT})
    @unroll for k = 1 : N
      IDk = k + (J - 1) * N
      indk = Glob[IDk,IF]
      c = DW[I,k]
      a1 = c * dXdxI[1,1,K,IDk,Iz,IF]
      a2 = c * dXdxI[1,2,K,IDk,Iz,IF]
      a3 = c * dXdxI[1,3,K,IDk,Iz,IF]
      @unroll for id = 1 : ND
        R[id] += a1 * JS[K,Iz,indk,1,id] + a2 * JS[K,Iz,indk,2,id] + a3 * JS[K,Iz,indk,3,id]
      end
      IDk = I + (k - 1) * N
      indk = Glob[IDk,IF]
      c = DW[J,k]
      a1 = c * dXdxI[2,1,K,IDk,Iz,IF]
      a2 = c * dXdxI[2,2,K,IDk,Iz,IF]
      a3 = c * dXdxI[2,3,K,IDk,Iz,IF]
      @unroll for id = 1 : ND
        R[id] += a1 * JS[K,Iz,indk,1,id] + a2 * JS[K,Iz,indk,2,id] + a3 * JS[K,Iz,indk,3,id]
      end
    end
    @unroll for k = 1 : M
      c = DWZ[K,k]
      a1 = c * dXdxI[3,1,k,ID,Iz,IF]
      a2 = c * dXdxI[3,2,k,ID,Iz,IF]
      a3 = c * dXdxI[3,3,k,ID,Iz,IF]
      @unroll for id = 1 : ND
        R[id] += a1 * JS[k,Iz,ind,1,id] + a2 * JS[k,Iz,ind,2,id] + a3 * JS[k,Iz,ind,3,id]
      end
    end
    @unroll for id = 1 : ND
      F[K,Iz,ind,ivS+id-1] += R[id]
    end
  end
end

# divergence, inner vertical faces, q* from above, no flux at the surface and the top
@kernel inbounds = true function DivFaceVDGKernel!(F,@Const(JS),@Const(NV),@Const(VolSurfV),ivS,
  ::Val{ND},::Val{M}) where {ND,M}
  Iz, ind = @index(Global, NTuple)
  NzF = @uniform @ndrange()[1]
  NumI = @uniform @ndrange()[2]

  if ind <= NumI && 1 < Iz < NzF
    Surf = VolSurfV[Iz,ind]
    @unroll for id = 1 : ND
      q1, q2, q3 = DiffFlux3(JS,1,Iz,ind,id)
      c = (NV[1,Iz,ind] * q1 + NV[2,Iz,ind] * q2 + NV[3,Iz,ind] * q3) * Surf
      F[M,Iz-1,ind,ivS+id-1] += c
      F[1,Iz,ind,ivS+id-1] -= c
    end
  end
end

# divergence, horizontal faces, q* from the right side, no flux at the boundaries
@kernel inbounds = true function DivFaceHDGKernel!(F,FCD,@Const(JS),@Const(GlobE),@Const(SlotE),
  @Const(EF),@Const(NH),@Const(VolSurfH),@Const(w),NF,ivS,::Val{ND}) where {ND}
  K, Iz, I, IE = @index(Global, NTuple)
  DoFE = @uniform @ndrange()[3]

  if I <= DoFE
    iFL = EF[1,IE]
    iFR = EF[2,IE]
    if iFL > 0 && iFR > 0
      indL = GlobE[1,I,IE]
      indR = GlobE[2,I,IE]
      Surf = VolSurfH[K,Iz,I,IE] / w[I]
      @unroll for id = 1 : ND
        q1, q2, q3 = DiffFlux3(JS,K,Iz,indR,id)
        c = (NH[K,Iz,I,IE,1] * q1 + NH[K,Iz,I,IE,2] * q2 + NH[K,Iz,I,IE,3] * q3) * Surf
        if iFL <= NF
          slot = SlotE[1,I,IE]
          if slot == 0
            F[K,Iz,indL,ivS+id-1] += c
          else
            FCD[K,Iz,slot,1,id] = c
          end
        end
        if iFR <= NF
          slot = SlotE[2,I,IE]
          if slot == 0
            F[K,Iz,indR,ivS+id-1] -= c
          else
            FCD[K,Iz,slot,1,id] = -c
          end
        end
      end
    end
  end
end

function Diffusion3DDG!(F,U,CacheAux,DG::FiniteElements.DGQuad,Metric,Grid,Global)
  Model = Global.Model
  backend = get_backend(F)
  Global.ParallelCom.ProcNumber == 1 || error("DiffusionTensor $(Model.DiffusionTensor) runs on one process only")
  Tensor = DiffusionTensorType(Model.DiffusionTensor)
  Cart = Grid.Form isa Grids.CartesianGrid
  ivS, ivE = DiffusionRange(Model)
  ND = ivE - ivS + 1
  C = CacheAux.Diff3D
  JS = C.JS
  KV = CacheAux.KV
  N = DG.OrdPoly + 1
  M = DG.V.OrdPolyZ + 1
  Nz = Grid.nz
  NF = Grid.NumFaces
  NE = Grid.NumEdges
  DoFE = DG.DoFE
  NumI = DG.NumI
  NT = Global.ParallelCom.NumberThreadGPU
  NzG = min(max(div(NT,N * N),1),M * Nz)
  NumIG = min(max(div(NT,Nz + 1),1),NumI)
  DoFEG = min(max(div(2 * NT,M * Nz),1),DoFE)
  NS = length(CacheAux.IndS)
  NSG = min(max(div(NT,M * Nz),1),max(NS,1))
  # gradient
  KGradVol! = GradVolDGKernel!(backend,(N,N,NzG,1))
  KGradVol!(JS,U,Metric.dXdxI,DG.DW,DG.V.DWZ,DG.Glob,ivS,Val(ND),Val(N),Val(M);ndrange=(N,N,M*Nz,NF))
  KGradFaceV! = GradFaceVDGKernel!(backend,(Nz+1,NumIG))
  KGradFaceV!(JS,U,Metric.NV,Metric.VolSurfV,ivS,Val(ND),Val(M);ndrange=(Nz+1,NumI))
  KGradFaceH! = GradFaceHDGKernel!(backend,(M,Nz,DoFEG,1))
  KGradFaceH!(JS,C.FCG,U,DG.GlobE,CacheAux.SlotE,Grid.EF,Metric.NH,Metric.VolSurfH,DG.wF,NF,ivS,
    Val(ND);ndrange=(M,Nz,DoFE,NE))
  if NS > 0
    KGradGather! = GradGatherKernel!(backend,(M,Nz,NSG))
    KGradGather!(JS,C.FCG,CacheAux.IndS,CacheAux.PtrS,Val(ND);ndrange=(M,Nz,NS))
  end
  KFlux! = FluxDGKernel!(backend,(M,Nz,min(max(div(NT,M * Nz),1),NumI)))
  KFlux!(JS,Metric.invJ,KV,Metric.xS,Val(ND),Val(Tensor),Val(Cart);ndrange=(M,Nz,NumI))
  # divergence of q
  KDivVol! = DivVolDGKernel!(backend,(N,N,NzG,1))
  KDivVol!(F,JS,Metric.dXdxI,DG.DW,DG.V.DWZ,DG.Glob,ivS,Val(ND),Val(N),Val(M);ndrange=(N,N,M*Nz,NF))
  KDivFaceV! = DivFaceVDGKernel!(backend,(Nz+1,NumIG))
  KDivFaceV!(F,JS,Metric.NV,Metric.VolSurfV,ivS,Val(ND),Val(M);ndrange=(Nz+1,NumI))
  KDivFaceH! = DivFaceHDGKernel!(backend,(M,Nz,DoFEG,1))
  KDivFaceH!(F,C.FCD,JS,DG.GlobE,CacheAux.SlotE,Grid.EF,Metric.NH,Metric.VolSurfH,DG.wF,NF,ivS,
    Val(ND);ndrange=(M,Nz,DoFE,NE))
  if NS > 0
    KDivGather! = DivGatherKernel!(backend,(M,Nz,NSG))
    KDivGather!(F,C.FCD,CacheAux.IndS,CacheAux.PtrS,ivS,Val(ND);ndrange=(M,Nz,NS))
  end
end
