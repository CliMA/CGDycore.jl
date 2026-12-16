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
# MPI: phi* of a rank boundary edge comes from the halo of U (exchanged in FcnSplit!), q* from the
# halo of q, sent after FluxDGKernel! and received after the volume and vertical face parts of the
# divergence (ExchangeFluxSend / ExchangeFluxRecv!).
#
# Smagorinsky-Lilly (--Smagorinsky, Conservative): from the gradient of v and theta of the first
# pass at every node
#   |S|^2 = 2 S:S, S = (grad v + grad v^T) / 2,  N^2 = g / theta k . grad theta,
#   |S_h|^2 = 2 S_h:S_h, S_h = P S P, P = I - k k^T (horizontal deformation),
#   s_h = max(|S_h|, S0),  s_v = max(sqrt(max(|S|^2 - N^2 / Pr, 0)), S0),  Pr = 1/3,
#   rho K_h = rho (Cs dh)^2 s_h,  rho K_v = rho (Cs dz)^2 s_v
# (the buoyancy term only in the vertical: with dh the unstable surface layer would give an
# explicit K_h far beyond the stability limit),
# dh the horizontal node spacing (mean element length / (OrdPoly + 1)), dz = element height / M,
# S0 the background rate without shear or in very stable air. The tensor is
#   K_T = K_h (I - k k^T) + (K_B + K_v) k k^T
# with the boundary layer K_B for theta and the tracers and for the momentum only with
# VerticalDiffusionMom. KV = rho (K_B + K_v) and KM (momentum) enter the column matrix of the
# AMF factor, the horizontal part is explicit.

const DiffIsotropic = 1
const DiffRadial = 2
const DiffSmagorinsky = 3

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

# halo exchange of q, JS (M,nz,NumG,3,ND) as (M,nz,NumG,3 ND)
FluxView4(JS) = reshape(JS,size(JS,1),size(JS,2),size(JS,3),size(JS,4)*size(JS,5))
ExchangeFluxSend(JS,Exchange) = Parallels.ExchangeData3DSendGPU(FluxView4(JS),Exchange)
ExchangeFluxRecv!(JS,Exchange) = Parallels.ExchangeData3DRecvSetGPU!(FluxView4(JS),Exchange)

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

# radial unit vector k of the column (sphere) or e_z (Cartesian grids)
@inline function RadialUnit(xS,ind,::Val{CART}) where {CART}
  FT = eltype(xS)
  CART && return FT(0), FT(0), FT(1)
  slon, clon = sincos(xS[1,ind])
  slat, clat = sincos(xS[2,ind])
  return clat * clon, clat * slon, slat
end

# Smagorinsky-Lilly coefficients from the gradient J sigma of (v, theta) in JS[...,1:4]:
# KH = rho K_h, KM = rho (K_B (MOM) + K_v), KV += rho K_v
@kernel inbounds = true function SmagorinskyDGKernel!(KV,KM,KH,@Const(JS),@Const(invJ),@Const(U),
  @Const(dz),@Const(xS),Cs2,S0,Dh2,Grav,invPr,::Val{M},::Val{MOM},::Val{CART}) where {M,MOM,CART}
  K, Iz, ind = @index(Global, NTuple)
  NumI = @uniform @ndrange()[3]

  if ind <= NumI
    FT = eltype(KV)
    iJ = invJ[K,Iz,ind]
    k1, k2, k3 = RadialUnit(xS,ind,Val(CART))
    kv = SVector(k1, k2, k3)
    # S = (G + G^T) / 2 with G[i,j] = d_j v_i, the horizontal part P S P
    S = MMatrix{3,3,FT}(undef)
    @unroll for i = 1 : 3
      @unroll for j = 1 : 3
        S[i,j] = FT(0.5) * (JS[K,Iz,ind,j,i] + JS[K,Iz,ind,i,j]) * iJ
      end
    end
    Sk = S * kv
    kSk = kv[1] * Sk[1] + kv[2] * Sk[2] + kv[3] * Sk[3]
    S2 = FT(0)
    S2h = FT(0)
    @unroll for i = 1 : 3
      @unroll for j = 1 : 3
        Sh = S[i,j] - kv[i] * Sk[j] - Sk[i] * kv[j] + kv[i] * kv[j] * kSk
        S2 += FT(2) * S[i,j] * S[i,j]
        S2h += FT(2) * Sh * Sh
      end
    end
    Rho = U[K,Iz,ind,1]
    dTh = (k1 * JS[K,Iz,ind,1,4] + k2 * JS[K,Iz,ind,2,4] + k3 * JS[K,Iz,ind,3,4]) * iJ
    N2 = Grav * Rho / U[K,Iz,ind,5] * dTh
    s = max(sqrt(max(S2 - N2 * invPr, FT(0))), S0)
    sh = max(sqrt(S2h), S0)
    dzN = dz[Iz,ind] / M
    KS = Rho * Cs2 * dzN * dzN * s
    KH[K,Iz,ind] = Rho * Cs2 * Dh2 * sh
    KM[K,Iz,ind] = (MOM ? KV[K,Iz,ind] : FT(0)) + KS
    KV[K,Iz,ind] += KS
  end
end

# sigma = JS / J and the flux q = rho K_T sigma in place of JS
@kernel inbounds = true function FluxDGKernel!(JS,@Const(invJ),@Const(KV),@Const(KM),@Const(KH),
  @Const(xS),ivS,::Val{ND},::Val{TENSOR},::Val{CART}) where {ND,TENSOR,CART}
  K, Iz, ind = @index(Global, NTuple)
  NumI = @uniform @ndrange()[3]

  if ind <= NumI
    FT = eltype(JS)
    rK = KV[K,Iz,ind] * invJ[K,Iz,ind]
    if TENSOR == DiffSmagorinsky
      k1, k2, k3 = RadialUnit(xS,ind,Val(CART))
      rKH = KH[K,Iz,ind] * invJ[K,Iz,ind]
      rKM = KM[K,Iz,ind] * invJ[K,Iz,ind]
      @unroll for id = 1 : ND
        s1 = JS[K,Iz,ind,1,id]
        s2 = JS[K,Iz,ind,2,id]
        s3 = JS[K,Iz,ind,3,id]
        ks = k1 * s1 + k2 * s2 + k3 * s3
        kv = (ivS + id - 1 <= 4 ? rKM : rK) * ks
        JS[K,Iz,ind,1,id] = rKH * (s1 - ks * k1) + kv * k1
        JS[K,Iz,ind,2,id] = rKH * (s2 - ks * k2) + kv * k2
        JS[K,Iz,ind,3,id] = rKH * (s3 - ks * k3) + kv * k3
      end
    else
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

function Diffusion3DDG!(F,U,CacheAux,DG::FiniteElements.DGQuad,Metric,Grid,Phys,Exchange,Global)
  Model = Global.Model
  backend = get_backend(F)
  Tensor = Model.Smagorinsky ? DiffSmagorinsky : DiffusionTensorType(Model.DiffusionTensor)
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
  if Model.Smagorinsky
    FT = eltype(F)
    KSmag! = SmagorinskyDGKernel!(backend,(M,Nz,min(max(div(NT,M * Nz),1),NumI)))
    KSmag!(KV,CacheAux.KM,CacheAux.KH,JS,Metric.invJ,U,Metric.dz,Metric.xS,FT(Model.SmagorinskyCs)^2,
      FT(Model.SmagorinskyS0),FT(Model.SmagorinskyDh)^2,FT(Phys.Grav),FT(3),Val(M),
      Val(Model.VerticalDiffusionMom),Val(Cart);ndrange=(M,Nz,NumI))
  end
  KFlux! = FluxDGKernel!(backend,(M,Nz,min(max(div(NT,M * Nz),1),NumI)))
  KFlux!(JS,Metric.invJ,KV,CacheAux.KM,CacheAux.KH,Metric.xS,ivS,Val(ND),Val(Tensor),Val(Cart);
    ndrange=(M,Nz,NumI))
  # divergence of q, the halo of q in flight during the volume and vertical face parts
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
