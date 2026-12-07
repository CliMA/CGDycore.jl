# Computation of the contravariant metric J grad xi^a: single differentiation
# (cross products of the derivatives of X) or double differentiation (curl form of Kopriva)
abstract type MetricDifferentiation end
struct SingleDifferentiation <: MetricDifferentiation end
struct DoubleDifferentiation <: MetricDifferentiation end

function MetricDifferentiation(MetricType::AbstractString,Default::MetricDifferentiation)
  if MetricType == ""
    return Default
  elseif MetricType == "Single"
    return SingleDifferentiation()
  elseif MetricType == "Double"
    return DoubleDifferentiation()
  else
    throw(ArgumentError("unknown MetricType \"$MetricType\", use \"Single\" or \"Double\""))
  end
end

mutable struct MetricDGStruct{FT<:AbstractFloat,
                            AT2<:AbstractArray,
                            AT3<:AbstractArray,
                            AT4<:AbstractArray,
                            AT5<:AbstractArray,
                            AT6<:AbstractArray}
  J::AT3
  invJ::AT3
  X::AT5
  dXdxI::AT6
  Rotate::AT3
  dz::AT2
  zP::AT2
  xS::AT2
  VolSurfH::AT4
  NH::AT5
  VolSurfV::AT2
  VolSurfVV::AT3
  NV::AT3
  NVV::AT4
end

function MetricCreate(backend,FT,nQuad,OPZ,NF,nz,NumG,::DGElement)
    J      = KernelAbstractions.zeros(backend,FT,OPZ,nz,NumG)
    invJ   = KernelAbstractions.zeros(backend,FT,OPZ,nz,NumG)
    X      = KernelAbstractions.zeros(backend,FT,nQuad,OPZ,3,nz,NF)
    dXdxI  = KernelAbstractions.zeros(backend,FT,3,3,OPZ,nQuad,nz,NF)
    Rotate  = KernelAbstractions.zeros(backend,FT,3,3,NumG)
    dz = KernelAbstractions.zeros(backend,FT,0,0)
    zP = KernelAbstractions.zeros(backend,FT,0,0)
    xS    = KernelAbstractions.zeros(backend,FT,2,NumG)
    VolSurfH = KernelAbstractions.zeros(backend,FT,0,0,0,0)
    NH = KernelAbstractions.zeros(backend,FT,0,0,0,0,0)
    VolSurfV = KernelAbstractions.zeros(backend,FT,0,0)
    VolSurfVV = KernelAbstractions.zeros(backend,FT,0,0,0)
    NV = KernelAbstractions.zeros(backend,FT,0,0,0)
    NVV = KernelAbstractions.zeros(backend,FT,0,0,0,0)
    return MetricDGStruct{FT,
                        typeof(zP),
                        typeof(NV),
                        typeof(VolSurfH),
                        typeof(X),
                        typeof(dXdxI)}(
        J,
        invJ,
        X,
        dXdxI,
        Rotate,
        dz,
        zP,
        xS,
        VolSurfH,
        NH,
        VolSurfV,
        VolSurfVV,
        NV,
        NVV,
    )
end

mutable struct MetricCGStruct{FT<:AbstractFloat,
                            AT2<:AbstractArray,
                            AT3<:AbstractArray,
                            AT4<:AbstractArray,
                            AT5<:AbstractArray,
                            AT6<:AbstractArray}
  J::AT4
  X::AT5
  dXdxI::AT6
  dXdx::AT6
  nSS::AT2
  nS::AT3
  FS::AT2
  dz::AT2
  zP::AT2
  JC::AT3
  JCW::AT3
  xS::AT2
  M::AT3
  MMass::AT2
  nR::AT2
  # assembled area of the layer interfaces, AreaV[Iz,ind] the face below layer Iz, Nz+1 the top
  AreaV::AT2
end

# NumColumn = 4 for the Cartesian velocity frame: dXdxI[a,4] = J grad xi^a . n
function MetricCreate(backend,FT,nQuad,OPZ,NF,nz,NumG,::CGElement;NumColumn=3)
    J      = KernelAbstractions.zeros(backend,FT,nQuad,OPZ,nz,NF)
    X      = KernelAbstractions.zeros(backend,FT,nQuad,OPZ,3,nz,NF)
    dXdxI  = KernelAbstractions.zeros(backend,FT,3,NumColumn,OPZ,nQuad,nz,NF)
    dXdx   = KernelAbstractions.zeros(backend,FT,3,3,OPZ,nQuad,nz,NF)
    nSS  = KernelAbstractions.zeros(backend,FT,3,NumG)
    nS = KernelAbstractions.zeros(backend,FT,nQuad,3,NF)
    FS = KernelAbstractions.zeros(backend,FT,nQuad,NF)
    dz = KernelAbstractions.zeros(backend,FT,0,0)
    zP = KernelAbstractions.zeros(backend,FT,0,0)
    JC     = KernelAbstractions.zeros(backend,FT,0,0,0)
    JCW    = KernelAbstractions.zeros(backend,FT,0,0,0)
    xS    = KernelAbstractions.zeros(backend,FT,2,NumG)
    M = KernelAbstractions.zeros(backend,FT,0,0,0)
    MMass = KernelAbstractions.zeros(backend,FT,0,0)
    nR = KernelAbstractions.zeros(backend,FT,0,0)
    AreaV = KernelAbstractions.zeros(backend,FT,0,0)
    return MetricCGStruct{FT,
                        typeof(zP),
                        typeof(nS),
                        typeof(J),
                        typeof(X),
                        typeof(dXdxI)}(
        J,
        X,
        dXdxI,
        dXdx,
        nSS,
        nS, 
        FS, 
        dz,
        zP,
        JC,
        JCW,
        xS,
        M,
        MMass,
        nR,
        AreaV,
    )
end

function MetricCompute(backend,FT,FE::DGElement,Model,Exchange,Grid,NumberThreadGPU,zS)
  DoF = FE.DoF
  DoFE = FE.DoFE
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  NE = Grid.NumEdges
  Nz = Grid.nz

  EdgeFace!(backend,Grid)
  Metric = MetricCreate(backend,FT,DoF,M,NF,Nz,FE.NumG,FE)
  Metric.zP = KernelAbstractions.zeros(backend,FT,Nz,FE.NumG)
  Metric.dz = KernelAbstractions.zeros(backend,FT,Nz,FE.NumG)
  F = PointsFromGrid(backend,FT,Grid)
  XL, X64 = FillX!(backend,Metric,FE,F,Grid,zS)
  FillRotate!(backend,Metric,FE,Grid)
  FillContravariant!(backend,Metric,XL,FE,Grid,Model.MetricType)
  FillDet!(backend,Metric,FE,Grid)
  @. Metric.invJ = FT(1) / Metric.J
  OnGridSizeBackend!(Metric,FE,X64) do MetricG,FEG
    GridSizeDGKernel!(FEG,MetricG,Grid.Rad,NumberThreadGPU,Grid.Form)
  end
  MetricLowerBoundary!(backend,Metric,FE,Grid,NumberThreadGPU,Grid.Form)
  NormalH!(backend,Metric,FE,Grid,NumberThreadGPU)
  NormalV!(backend,Metric,FE,Grid,NumberThreadGPU)  

  return Metric
end

function MetricCompute(backend,FT,FE::CGElement,Model,Exchange,Grid,NumberThreadGPU,zS)
  DoF = FE.DoF
  DoFE = FE.DoFE
  M = FE.OrdPolyZ + 1
  NumG = FE.NumG
  NF = Grid.NumFaces
  NE = Grid.NumEdges
  Nz = Grid.nz

  EdgeFace!(backend,Grid)
  NumColumn = Model.VelocityFrame isa Models.CartesianFrame ? 4 : 3
  Metric = MetricCreate(backend,FT,DoF,M,NF,Nz,FE.NumG,FE;NumColumn)
  Metric.zP = KernelAbstractions.zeros(backend,FT,Nz,FE.NumG)
  Metric.dz = KernelAbstractions.zeros(backend,FT,Nz,FE.NumG)
  F = PointsFromGrid(backend,FT,Grid)

  XL, X64 = FillX!(backend,Metric,FE,F,Grid,zS)
  dXdxIT = OnFrameBackend!(backend,Metric,X64) do backendM,MetricM
    FillContravariant!(backendM,MetricM,XL,FE,Grid,Grid.Type,Model.MetricType,Model.VelocityFrame)
    FillDet!(backendM,MetricM,FE,Grid)
    ShallowMetric!(backendM,MetricM,FE,Grid,Grid.Form,Model.Equation,Model.VelocityFrame)
    TangentialRowsCopy(backendM,MetricM,FE,Grid,Model.VelocityFrame)
  end

  MassMatrix!(backend,FT,Metric,FE,Exchange,NumberThreadGPU)
  NodeNormal!(backend,Metric,FE,Grid,Model.VelocityFrame)

  NzG = min(div(NumberThreadGPU,DoF),Nz)
  group = (DoF,NzG,1)
  ndrange = (DoF,Nz,NF)
  OnGridSizeBackend!(Metric,FE,X64) do MetricG,FEG
    backendG = get_backend(MetricG.dz)
    if Grid.Form == Grids.SphericalGrid()
      KGridSizeSphereKernel! = GridSizeSphereKernel!(backendG,group)
      Rad = Grid.Rad
      KGridSizeSphereKernel!(MetricG.zP,MetricG.dz,MetricG.X,FEG.Glob,
        Rad,ndrange=ndrange)
    else
      KGridSizeCartKernel! = GridSizeCartKernel!(backendG,group)
      KGridSizeCartKernel!(MetricG.zP,MetricG.dz,MetricG.X,FEG.Glob,ndrange=ndrange)
    end
  end
  NFG = min(div(NumberThreadGPU,DoF),NF)
  group = (DoF, NFG)
  ndrange = (DoF, NF)
  KSurfaceNormalKernel! = SurfaceNormalKernel!(backend,group)
  KSurfaceNormalKernel!(Metric.FS,Metric.nS,Metric.dXdxI,ndrange=ndrange)
  KMetricLowerBoundaryKernel! = MetricLowerBoundaryKernel!(backend,group)
  KMetricLowerBoundaryKernel!(Metric.nSS,Metric.xS,Metric.dXdxI,Metric.X,Metric.M,FE.Glob,ndrange=ndrange)
  Parallels.ExchangeData!(Metric.nSS,Exchange)
  groupS = (NumberThreadGPU)
  ndrangeS = (NumG)
  KMetricLowerBoundaryScaleKernel! = MetricLowerBoundaryScaleKernel!(backend,groupS)
  KMetricLowerBoundaryScaleKernel!(Metric.nSS,ndrange=ndrangeS)
  isnothing(dXdxIT) || copyto!(Metric.dXdxI,dXdxIT)

  HorLimit = false
  if HorLimit
    Metric.JC = KernelAbstractions.zeros(backend,FT,size(Metric.J,1),size(Metric.J,3),size(Metric.J,4))
    Metric.JCW = KernelAbstractions.zeros(backend,FT,size(Metric.J,1),size(Metric.J,3),size(Metric.J,4))
#   NFG = min(div(NumberThreadGPU,),NF)
    group = (Nz, 1)
    ndrange = (Nz, NF)
    KCenterJacobiansKernel! = CenterJacobiansKernel!(backend,group)
    KCenterJacobiansKernel!(FE.OrdPoly+1,Metric.JC,Metric.JCW,Metric.J,FE.w,ndrange=ndrange)
  end

  return Metric
end

function FillContravariant!(backend,Metric,XL,FE::DGQuad,Grid,MetricType)
  FT = eltype(Metric.X)
  DoF = FE.DoF
  DoFE = FE.DoFE
  N = FE.OrdPoly + 1
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  group = (N,N,M,1,1)
  ndrange = (N,N,M,Nz,NF)
  _,DS,_,_,_ = DG.DerivativeMatrixSingle(FE.OrdPoly)
  _,DSZ,_,_,_ = DG.DerivativeMatrixSingle(FE.OrdPolyZ)
  ContravariantQuad!(backend,Metric,XL,DS,DSZ,N,M,Nz,NF,MetricType)
end

function FillContravariant!(backend,Metric,XL,FE::CGElement,Grid,::Grids.Quad,MetricType,Frame)
  FT = eltype(Metric.X)
  DoF = FE.DoF
  DoFE = FE.DoFE
  N = FE.OrdPoly + 1
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  group = (N,N,M,1,1)
  ndrange = (N,N,M,Nz,NF)
  _,DS,_,_,_ = DG.DerivativeMatrixSingle(FE.OrdPoly)
  _,DSZ,_,_,_ = DG.DerivativeMatrixSingle(FE.OrdPolyZ)
  ContravariantQuad!(backend,Metric,XL,DS,DSZ,N,M,Nz,NF,MetricType)
  group = (DoF,M,1,1)
  ndrange = (DoF,M,Nz,NF)
  ApplyFrame!(backend,Metric,Grid,group,ndrange,Frame)
end

# Spherical frame: rotate the Cartesian metric into (e_lam, e_phi, e_r)
function ApplyFrame!(backend,Metric,Grid,group,ndrange,::Models.SphericalFrame)
  KApplyRotateKernel! = ApplyRotateKernel!(backend,group)
  KApplyRotateKernel!(Metric.dXdxI,Metric.X,Grid.Form;ndrange=ndrange)
end

# Cartesian frame: keep the Cartesian metric, add the normal component J grad xi^a . n
function ApplyFrame!(backend,Metric,Grid,group,ndrange,::Models.CartesianFrame)
  KNormalColumnKernel! = NormalColumnKernel!(backend,group)
  KNormalColumnKernel!(Metric.dXdxI,Metric.X,Grid.Form;ndrange=ndrange)
end

function FillContravariant!(backend,Metric,XL,FE::DGTri,Grid,::DoubleDifferentiation)
  DoF = FE.DoF
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  _,DSZ,_,_,_ = DG.DerivativeMatrixSingle(FE.OrdPolyZ)
  if FE.DoFE == FE.k + 2
    Dx1H, Dx2H, PN = TriMetricOperators(FE)
  else
    Dx1H, Dx2H, PN = FE.Dx1, FE.Dx2, nothing
  end
  OnMetricBackend!(backend,Metric.dXdxI,Metric.J,XL,(Dx1H,Dx2H,DSZ)) do backendM,dXdxI,J,XL,(Dx1,Dx2,DSZ)
    group = (DoF,M,1,1)
    ndrange = (DoF,M,Nz,NF)
    KFillContraKernel1! = MetricTriKernel1!(backendM,group)
    KFillContraKernel1!(dXdxI,J,XL,Dx2,DSZ,Val(DoF),Val(M);ndrange=ndrange)
    KFillContraKernel2! = MetricTriKernel2!(backendM,group)
    KFillContraKernel2!(dXdxI,J,XL,Dx1,DSZ,Val(DoF),Val(M);ndrange=ndrange)
    KFillContraKernel3! = MetricTriKernel3!(backendM,group)
    KFillContraKernel3!(dXdxI,J,XL,Dx1,Dx2,Val(DoF),Val(M);ndrange=ndrange)
    if !isnothing(PN)
      KProjectKernel! = MetricTriProjectKernel!(backendM,group)
      KProjectKernel!(dXdxI,ToBackend(backendM,PN),Val(DoF),Val(M);ndrange=ndrange)
    end
  end
end

# Metric operators of the triangles. The flux differencing uses the SBP operators DSx1, DSx2,
# exact on P_k only. Free stream needs sum_i DS_i (J grad xi^i) = 0 and face normals that agree in
# both neighbours. Both hold if the products of the curl form are mapped to P_k by an operator whose
# trace on an edge depends only on the nodes of this edge: vertex values, edge moments against
# P_{k-2}, interior moments against P_{k-3}. The horizontal derivatives are exact derivatives of
# this P_k map, rows 1 and 2 (which also hold vertical derivatives) are mapped to P_k at the end.
# Needs vertex nodes on the edges (LGL edges, DoFE = k + 2).
function TriMetricOperators(FE)
  k = FE.k
  DoF = FE.DoF
  ksi = FE.ksiCPU
  w = Float64.(Array(FE.w))
  Pos = FE.PosDoFECPU
  DoFE = size(Pos,1)
  sE, wE = gausslobatto(DoFE)
  pw = [(i - j, j) for i = 0 : k for j = 0 : i]
  V = [ksi[1,n]^a * ksi[2,n]^b for n = 1 : DoF, (a,b) in pw]
  V1 = [a == 0 ? 0.0 : a * ksi[1,n]^(a-1) * ksi[2,n]^b for n = 1 : DoF, (a,b) in pw]
  V2 = [b == 0 ? 0.0 : b * ksi[1,n]^a * ksi[2,n]^(b-1) for n = 1 : DoF, (a,b) in pw]
  L = zeros(length(pw),DoF)
  iL = 0
  for s = 1 : 3
    iL += 1
    L[iL,Pos[1,s]] = 1
  end
  for s = 1 : 3, j = 0 : k - 2
    iL += 1
    for e = 1 : DoFE
      L[iL,Pos[e,s]] += wE[e] * sE[e]^j
    end
  end
  for i = 0 : k - 3, j = 0 : i
    iL += 1
    @. L[iL,:] = w * ksi[1,:]^(i-j) * ksi[2,:]^j
  end
  P = (L * V) \ L
  return V1 * P, V2 * P, V * P
end

@kernel inbounds = true function MetricTriProjectKernel!(dXdxI,@Const(PN),::Val{DoF},::Val{M}) where {DoF,M}

  ID, K,   = @index(Local, NTuple)
  _,_,IZ,IF = @index(Global, NTuple)

  ALoc = @localmem eltype(dXdxI) (2,3,DoF,M)
  NZ = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if IZ <= NZ && IF <= NF
    @unroll for m = 1 : 3
      @unroll for i = 1 : 2
        ALoc[i,m,ID,K] = dXdxI[i,m,K,ID,IZ,IF]
      end
    end
  end
  @synchronize

  if IZ <= NZ && IF <= NF
    @unroll for m = 1 : 3
      @unroll for i = 1 : 2
        s = PN[ID,1] * ALoc[i,m,1,K]
        @unroll for l = 2 : DoF
          s += PN[ID,l] * ALoc[i,m,l,K]
        end
        dXdxI[i,m,K,ID,IZ,IF] = s
      end
    end
  end
end

# The contravariant metric is computed in Float64. Below Float64 the kernels run on the CPU
# (also for backends without Float64 such as Metal) and the result is rounded to the working
# precision. In the curl form the products X_l dX_m (~ element size^2) are differentiated to
# J grad xi^1,2 (~ element size * layer depth), in Float32 this loses three digits.
function OnMetricBackend!(f,backend,dXdxI,J,XL,D)
  if eltype(dXdxI) == Float64
    f(backend,dXdxI,J,XL,map(A -> ToBackend(backend,A),D))
  else
    backendH = KernelAbstractions.CPU()
    dXdxIH = zeros(Float64,size(dXdxI))
    JH = Float64.(Array(J))
    f(backendH,dXdxIH,JH,Float64.(Array(XL)),map(A -> Float64.(Array(A)),D))
    KernelAbstractions.synchronize(backendH)
    copyto!(dXdxI,eltype(dXdxI).(dXdxIH))
    copyto!(J,eltype(J).(JH))
  end
end

function ToBackend(backend,A)
  AB = KernelAbstractions.zeros(backend,Float64,size(A))
  copyto!(AB,Float64.(Array(A)))
  return AB
end

function FillContravariant!(backend,Metric,XL,FE::DGTri,Grid,::SingleDifferentiation)
  throw(ArgumentError("MetricType Single is not available for DG triangles, use Double"))
end

# Single differentiation: adjugate from the cross products of the derivatives of X
function ContravariantQuad!(backend,Metric,XL,DS,DSZ,N,M,Nz,NF,::SingleDifferentiation)
  OnMetricBackend!(backend,Metric.dXdxI,Metric.J,XL,(DS,DSZ)) do backendM,dXdxI,J,XL,(DS,DSZ)
    group = (N,N,M,1,1)
    ndrange = (N,N,M,Nz,NF)
    KFillContraKernel! = MetricQuadKernel!(backendM,group)
    KFillContraKernel!(dXdxI,XL,DS,DSZ,Val(N),Val(M);ndrange=ndrange)
  end
end

# Double differentiation: curl form of Kopriva, fulfils the discrete metric identities
function ContravariantQuad!(backend,Metric,XL,DS,DSZ,N,M,Nz,NF,::DoubleDifferentiation)
  OnMetricBackend!(backend,Metric.dXdxI,Metric.J,XL,(DS,DSZ)) do backendM,dXdxI,J,XL,(DS,DSZ)
    group = (N,N,M,1,1)
    ndrange = (N,N,M,Nz,NF)
    KFillContraKernel1! = FillContraCurlQuadKernel1!(backendM,group)
    KFillContraKernel1!(dXdxI,XL,DS,DSZ,Val(N),Val(M);ndrange=ndrange)
    KFillContraKernel2! = FillContraCurlQuadKernel2!(backendM,group)
    KFillContraKernel2!(dXdxI,XL,DS,DSZ,Val(N),Val(M);ndrange=ndrange)
    KFillContraKernel3! = FillContraCurlQuadKernel3!(backendM,group)
    KFillContraKernel3!(dXdxI,XL,DS,Val(N),Val(M);ndrange=ndrange)
  end
end

@kernel inbounds = true function FillContraCurlQuadKernel3!(dXdxI,@Const(X),@Const(DH), ::Val{N}, ::Val{M}) where {N,M}

  I, J, K,   = @index(Local, NTuple)
  _,_,_,IZ,IF = @index(Global, NTuple)

  XLoc = @localmem eltype(dXdxI) (N,N,M,3)
  DXdx = @localmem eltype(dXdxI) (N,N,M)
  DXdy = @localmem eltype(dXdxI) (N,N,M)
  DYdx = @localmem eltype(dXdxI) (N,N,M)
  DYdy = @localmem eltype(dXdxI) (N,N,M)
  DZdx = @localmem eltype(dXdxI) (N,N,M)
  DZdy = @localmem eltype(dXdxI) (N,N,M)
  NZ = @uniform @ndrange()[4]
  NF = @uniform @ndrange()[5]


  if IZ <= NZ && IF <= NF
    ID = I + (J - 1) * N
    XLoc[I,J,K,1] = X[ID,K,1,IZ,IF] - X[1,1,1,IZ,IF]
    XLoc[I,J,K,2] = X[ID,K,2,IZ,IF] - X[1,1,2,IZ,IF]
    XLoc[I,J,K,3] = X[ID,K,3,IZ,IF] - X[1,1,3,IZ,IF]
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    DXdx[I,J,K] = DH[I,1] * XLoc[1,J,K,1]
    DYdx[I,J,K] = DH[I,1] * XLoc[1,J,K,2]
    DZdx[I,J,K] = DH[I,1] * XLoc[1,J,K,3]
    DXdy[I,J,K] = DH[J,1] * XLoc[I,1,K,1]
    DYdy[I,J,K] = DH[J,1] * XLoc[I,1,K,2]
    DZdy[I,J,K] = DH[J,1] * XLoc[I,1,K,3]
    @unroll for l = 2 : N
      DXdx[I,J,K] += DH[I,l] * XLoc[l,J,K,1]
      DYdx[I,J,K] += DH[I,l] * XLoc[l,J,K,2]
      DZdx[I,J,K] += DH[I,l] * XLoc[l,J,K,3]
      DXdy[I,J,K] += DH[J,l] * XLoc[I,l,K,1]
      DYdy[I,J,K] += DH[J,l] * XLoc[I,l,K,2]
      DZdy[I,J,K] += DH[J,l] * XLoc[I,l,K,3]
    end
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    ID = I + (J - 1) * N
    t1 = DH[I,1] * (XLoc[1,J,K,2] * DZdy[1,J,K] - XLoc[1,J,K,3] * DYdy[1,J,K]) -
      DH[J,1] * (XLoc[I,1,K,2] * DZdx[I,1,K] - XLoc[I,1,K,3] * DYdx[I,1,K])

    t2 = DH[I,1] * (XLoc[1,J,K,3] * DXdy[1,J,K] - XLoc[1,J,K,1] * DZdy[1,J,K]) -
      DH[J,1] * (XLoc[I,1,K,3] * DXdx[I,1,K] - XLoc[I,1,K,1] * DZdx[I,1,K])

    t3 = DH[I,1] * (XLoc[1,J,K,1] * DYdy[1,J,K] - XLoc[1,J,K,2] * DXdy[1,J,K]) -
      DH[J,1] * (XLoc[I,1,K,1] * DYdx[I,1,K] - XLoc[I,1,K,2] * DXdx[I,1,K])
    @unroll for l = 2 : N
      t1 += DH[I,l] * (XLoc[l,J,K,2] * DZdy[l,J,K] - XLoc[l,J,K,3] * DYdy[l,J,K]) -
        DH[J,l] * (XLoc[I,l,K,2] * DZdx[I,l,K] - XLoc[I,l,K,3] * DYdx[I,l,K])

      t2 += DH[I,l] * (XLoc[l,J,K,3] * DXdy[l,J,K] - XLoc[l,J,K,1] * DZdy[l,J,K]) -
        DH[J,l] * (XLoc[I,l,K,3] * DXdx[I,l,K] - XLoc[I,l,K,1] * DZdx[I,l,K])
        
      t3 += DH[I,l] * (XLoc[l,J,K,1] * DYdy[l,J,K] - XLoc[l,J,K,2] * DXdy[l,J,K]) -
        DH[J,l] * (XLoc[I,l,K,1] * DYdx[I,l,K] - XLoc[I,l,K,2] * DXdx[I,l,K])
    end  
    dXdxI[3,1,K,ID,IZ,IF] = 0.5 * t1
    dXdxI[3,2,K,ID,IZ,IF] = 0.5 * t2
    dXdxI[3,3,K,ID,IZ,IF] = 0.5 * t3
  end
end

@kernel inbounds = true function MetricQuadKernel!(dXdxI,@Const(X),@Const(DH),@Const(DV), ::Val{N}, ::Val{M}) where {N,M}

  I, J, K,   = @index(Local, NTuple)
  _,_,_,IZ,IF = @index(Global, NTuple)

  XLoc = @localmem eltype(dXdxI) (N,N,M,3)
  NZ = @uniform @ndrange()[4]
  NF = @uniform @ndrange()[5]


  if IZ <= NZ && IF <= NF
    ID = I + (J - 1) * N
    XLoc[I,J,K,1] = X[ID,K,1,IZ,IF] - X[1,1,1,IZ,IF]
    XLoc[I,J,K,2] = X[ID,K,2,IZ,IF] - X[1,1,2,IZ,IF]
    XLoc[I,J,K,3] = X[ID,K,3,IZ,IF] - X[1,1,3,IZ,IF]
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    DXdx = DH[I,1] * XLoc[1,J,K,1]
    DYdx = DH[I,1] * XLoc[1,J,K,2]
    DZdx = DH[I,1] * XLoc[1,J,K,3]
    DXdy = DH[J,1] * XLoc[I,1,K,1]
    DYdy = DH[J,1] * XLoc[I,1,K,2]
    DZdy = DH[J,1] * XLoc[I,1,K,3]
    @unroll for l = 2 : N
      DXdx += DH[I,l] * XLoc[l,J,K,1]
      DYdx += DH[I,l] * XLoc[l,J,K,2]
      DZdx += DH[I,l] * XLoc[l,J,K,3]
      DXdy += DH[J,l] * XLoc[I,l,K,1]
      DYdy += DH[J,l] * XLoc[I,l,K,2]
      DZdy += DH[J,l] * XLoc[I,l,K,3]
    end
    DXdz = DV[K,1] * XLoc[I,J,1,1]
    DYdz = DV[K,1] * XLoc[I,J,1,2]
    DZdz = DV[K,1] * XLoc[I,J,1,3]
    @unroll for l = 2 : M
      DXdz += DV[K,l] * XLoc[I,J,l,1]
      DYdz += DV[K,l] * XLoc[I,J,l,2]
      DZdz += DV[K,l] * XLoc[I,J,l,3]
    end

    ID = I + (J - 1) * N

    dXdxI[1,1,K,ID,IZ,IF] = DYdy * DZdz - DZdy * DYdz
    dXdxI[1,2,K,ID,IZ,IF] = DZdy * DXdz - DXdy * DZdz
    dXdxI[1,3,K,ID,IZ,IF] = DXdy * DYdz - DYdy * DXdz 

    dXdxI[2,1,K,ID,IZ,IF] = DYdz * DZdx - DZdz * DYdx
    dXdxI[2,2,K,ID,IZ,IF] = DZdz * DXdx - DXdz * DZdx
    dXdxI[2,3,K,ID,IZ,IF] = DXdz * DYdx - DYdz * DXdx 

    dXdxI[3,1,K,ID,IZ,IF] = DYdx * DZdy - DZdx * DYdy
    dXdxI[3,2,K,ID,IZ,IF] = DZdx * DXdy - DXdx * DZdy
    dXdxI[3,3,K,ID,IZ,IF] = DXdx * DYdy - DYdx * DXdy
  end
  
end

@kernel inbounds = true function MetricTriKernel3!(dXdxI,J,@Const(X),@Const(Dx1),
  @Const(Dx2), ::Val{DoF}, ::Val{M}) where {DoF,M}

  ID, K,   = @index(Local, NTuple)
  _,_,IZ,IF = @index(Global, NTuple)

  XLoc = @localmem eltype(dXdxI) (DoF,M,3)
  DXdx = @localmem eltype(dXdxI) (DoF,M)
  DXdy = @localmem eltype(dXdxI) (DoF,M)
  DYdx = @localmem eltype(dXdxI) (DoF,M)
  DYdy = @localmem eltype(dXdxI) (DoF,M)
  DZdx = @localmem eltype(dXdxI) (DoF,M)
  DZdy = @localmem eltype(dXdxI) (DoF,M)
  NZ = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]


  if IZ <= NZ && IF <= NF
    XLoc[ID,K,1] = X[ID,K,1,IZ,IF] - X[1,1,1,IZ,IF]
    XLoc[ID,K,2] = X[ID,K,2,IZ,IF] - X[1,1,2,IZ,IF]
    XLoc[ID,K,3] = X[ID,K,3,IZ,IF] - X[1,1,3,IZ,IF]
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    DXdx[ID,K] = Dx1[ID,1] * XLoc[1,K,1]
    DXdy[ID,K] = Dx2[ID,1] * XLoc[1,K,1]
    DYdx[ID,K] = Dx1[ID,1] * XLoc[1,K,2]
    DYdy[ID,K] = Dx2[ID,1] * XLoc[1,K,2]
    DZdx[ID,K] = Dx1[ID,1] * XLoc[1,K,3]
    DZdy[ID,K] = Dx2[ID,1] * XLoc[1,K,3]
    @unroll for l = 2 : DoF
      DXdx[ID,K] += Dx1[ID,l] * XLoc[l,K,1]
      DXdy[ID,K] += Dx2[ID,l] * XLoc[l,K,1]
      DYdx[ID,K] += Dx1[ID,l] * XLoc[l,K,2]
      DYdy[ID,K] += Dx2[ID,l] * XLoc[l,K,2]
      DZdx[ID,K] += Dx1[ID,l] * XLoc[l,K,3]
      DZdy[ID,K] += Dx2[ID,l] * XLoc[l,K,3]
    end
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    t1 = Dx1[ID,1] * (XLoc[1,K,2] * DZdy[1,K] - XLoc[1,K,3] * DYdy[1,K]) -
      Dx2[ID,1] * (XLoc[1,K,2] * DZdx[1,K] - XLoc[1,K,3] * DYdx[1,K])
    t2 = Dx1[ID,1] * (XLoc[1,K,3] * DXdy[1,K] - XLoc[1,K,1] * DZdy[1,K]) -
      Dx2[ID,1] * (XLoc[1,K,3] * DXdx[1,K] - XLoc[1,K,1] * DZdx[1,K])
    t3 = Dx1[ID,1] * (XLoc[1,K,1] * DYdy[1,K] - XLoc[1,K,2] * DXdy[1,K]) -
      Dx2[ID,1] * (XLoc[1,K,1] * DYdx[1,K] - XLoc[1,K,2] * DXdx[1,K])
    @unroll for l = 2 : DoF
      t1 += Dx1[ID,l] * (XLoc[l,K,2] * DZdy[l,K] - XLoc[l,K,3] * DYdy[l,K]) -
        Dx2[ID,l] * (XLoc[l,K,2] * DZdx[l,K] - XLoc[l,K,3] * DYdx[l,K])
      t2 += Dx1[ID,l] * (XLoc[l,K,3] * DXdy[l,K] - XLoc[l,K,1] * DZdy[l,K]) -
        Dx2[ID,l] * (XLoc[l,K,3] * DXdx[l,K] - XLoc[l,K,1] * DZdx[l,K])
      t3 += Dx1[ID,l] * (XLoc[l,K,1] * DYdy[l,K] - XLoc[l,K,2] * DXdy[l,K]) -
        Dx2[ID,l] * (XLoc[l,K,1] * DYdx[l,K] - XLoc[l,K,2] * DXdx[l,K])
    end  
    dXdxI[3,1,K,ID,IZ,IF] = 0.5 * t1
    dXdxI[3,2,K,ID,IZ,IF] = 0.5 * t2
    dXdxI[3,3,K,ID,IZ,IF] = 0.5 * t3
  end
end

@kernel inbounds = true function FillContraCurlQuadKernel2!(dXdxI,@Const(X),@Const(DH),@Const(DV), ::Val{N}, ::Val{M}) where {N,M}

  I, J, K,   = @index(Local, NTuple)
  _,_,_,IZ,IF = @index(Global, NTuple)

  XLoc = @localmem eltype(dXdxI) (N,N,M,3)
  DXdx = @localmem eltype(dXdxI) (N,N,M)
  DXdz = @localmem eltype(dXdxI) (N,N,M)
  DYdx = @localmem eltype(dXdxI) (N,N,M)
  DYdz = @localmem eltype(dXdxI) (N,N,M)
  DZdx = @localmem eltype(dXdxI) (N,N,M)
  DZdz = @localmem eltype(dXdxI) (N,N,M)
  NZ = @uniform @ndrange()[4]
  NF = @uniform @ndrange()[5]


  if IZ <= NZ && IF <= NF
    ID = I + (J - 1) * N
    XLoc[I,J,K,1] = X[ID,K,1,IZ,IF] - X[1,1,1,IZ,IF]
    XLoc[I,J,K,2] = X[ID,K,2,IZ,IF] - X[1,1,2,IZ,IF]
    XLoc[I,J,K,3] = X[ID,K,3,IZ,IF] - X[1,1,3,IZ,IF]
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    DXdx[I,J,K] = DH[I,1] * XLoc[1,J,K,1]
    DYdx[I,J,K] = DH[I,1] * XLoc[1,J,K,2]
    DZdx[I,J,K] = DH[I,1] * XLoc[1,J,K,3]
    @unroll for l = 2 : N
      DXdx[I,J,K] += DH[I,l] * XLoc[l,J,K,1]
      DYdx[I,J,K] += DH[I,l] * XLoc[l,J,K,2]
      DZdx[I,J,K] += DH[I,l] * XLoc[l,J,K,3]
    end
    DXdz[I,J,K] = DV[K,1] * XLoc[I,J,1,1]
    DYdz[I,J,K] = DV[K,1] * XLoc[I,J,1,2]
    DZdz[I,J,K] = DV[K,1] * XLoc[I,J,1,3]
    @unroll for l = 2 : M
      DXdz[I,J,K] += DV[K,l] * XLoc[I,J,l,1]
      DYdz[I,J,K] += DV[K,l] * XLoc[I,J,l,2]
      DZdz[I,J,K] += DV[K,l] * XLoc[I,J,l,3]
    end  
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    ID = I + (J - 1) * N
    t11 = DV[K,1] * (XLoc[I,J,1,2] * DZdx[I,J,1] - XLoc[I,J,1,3] * DYdx[I,J,1]) 
    t21 = DV[K,1] * (XLoc[I,J,1,3] * DXdx[I,J,1] - XLoc[I,J,1,1] * DZdx[I,J,1]) 
    t31 = DV[K,1] * (XLoc[I,J,1,1] * DYdx[I,J,1] - XLoc[I,J,1,2] * DXdx[I,J,1]) 
    @unroll for l = 2 : M
      t11 += DV[K,l] * (XLoc[I,J,l,2] * DZdx[I,J,l] - XLoc[I,J,l,3] * DYdx[I,J,l]) 
      t21 += DV[K,l] * (XLoc[I,J,l,3] * DXdx[I,J,l] - XLoc[I,J,l,1] * DZdx[I,J,l]) 
      t31 += DV[K,l] * (XLoc[I,J,l,1] * DYdx[I,J,l] - XLoc[I,J,l,2] * DXdx[I,J,l]) 
    end  

    t12 = DH[I,1] * (XLoc[1,J,K,2] * DZdz[1,J,K] - XLoc[1,J,K,3] * DYdz[1,J,K])
    t22 = DH[I,1] * (XLoc[1,J,K,3] * DXdz[1,J,K] - XLoc[1,J,K,1] * DZdz[1,J,K])
    t32 = DH[I,1] * (XLoc[1,J,K,1] * DYdz[1,J,K] - XLoc[1,J,K,2] * DXdz[1,J,K])
    @unroll for l = 2 : N
      t12 += DH[I,l] * (XLoc[l,J,K,2] * DZdz[l,J,K] - XLoc[l,J,K,3] * DYdz[l,J,K])
      t22 += DH[I,l] * (XLoc[l,J,K,3] * DXdz[l,J,K] - XLoc[l,J,K,1] * DZdz[l,J,K])
      t32 += DH[I,l] * (XLoc[l,J,K,1] * DYdz[l,J,K] - XLoc[l,J,K,2] * DXdz[l,J,K])
    end  

    dXdxI[2,1,K,ID,IZ,IF] = 0.5 * (t11 - t12)
    dXdxI[2,2,K,ID,IZ,IF] = 0.5 * (t21 - t22)
    dXdxI[2,3,K,ID,IZ,IF] = 0.5 * (t31 - t32)
  end
end

@kernel inbounds = true function MetricTriKernel2!(dXdxI,J,@Const(X),@Const(Dx1),
  @Const(DV), ::Val{DoF}, ::Val{M}) where {DoF,M}

  ID, K,   = @index(Local, NTuple)
  _,_,IZ,IF = @index(Global, NTuple)

  XLoc = @localmem eltype(dXdxI) (DoF,M,3)
  DXdx = @localmem eltype(dXdxI) (DoF,M)
  DXdz = @localmem eltype(dXdxI) (DoF,M)
  DYdx = @localmem eltype(dXdxI) (DoF,M)
  DYdz = @localmem eltype(dXdxI) (DoF,M)
  DZdx = @localmem eltype(dXdxI) (DoF,M)
  DZdz = @localmem eltype(dXdxI) (DoF,M)
  NZ = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]


  if IZ <= NZ && IF <= NF
    XLoc[ID,K,1] = X[ID,K,1,IZ,IF] - X[1,1,1,IZ,IF]
    XLoc[ID,K,2] = X[ID,K,2,IZ,IF] - X[1,1,2,IZ,IF]
    XLoc[ID,K,3] = X[ID,K,3,IZ,IF] - X[1,1,3,IZ,IF]
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    DXdx[ID,K] = Dx1[ID,1] * XLoc[1,K,1]
    DYdx[ID,K] = Dx1[ID,1] * XLoc[1,K,2]
    DZdx[ID,K] = Dx1[ID,1] * XLoc[1,K,3]
    @unroll for l = 2 : DoF 
      DXdx[ID,K] += Dx1[ID,l] * XLoc[l,K,1]
      DYdx[ID,K] += Dx1[ID,l] * XLoc[l,K,2]
      DZdx[ID,K] += Dx1[ID,l] * XLoc[l,K,3]
    end 
    DXdz[ID,K] = DV[K,1] * XLoc[ID,1,1]
    DYdz[ID,K] = DV[K,1] * XLoc[ID,1,2]
    DZdz[ID,K] = DV[K,1] * XLoc[ID,1,3]
    @unroll for l = 2 : M
      DXdz[ID,K] += DV[K,l] * XLoc[ID,l,1]
      DYdz[ID,K] += DV[K,l] * XLoc[ID,l,2]
      DZdz[ID,K] += DV[K,l] * XLoc[ID,l,3]
    end  
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    t11 = DV[K,1] * (XLoc[ID,1,2] * DZdx[ID,1] - XLoc[ID,1,3] * DYdx[ID,1]) 
    t21 = DV[K,1] * (XLoc[ID,1,3] * DXdx[ID,1] - XLoc[ID,1,1] * DZdx[ID,1]) 
    t31 = DV[K,1] * (XLoc[ID,1,1] * DYdx[ID,1] - XLoc[ID,1,2] * DXdx[ID,1]) 

    @unroll for l = 2 : M
      t11 += DV[K,l] * (XLoc[ID,l,2] * DZdx[ID,l] - XLoc[ID,l,3] * DYdx[ID,l]) 
      t21 += DV[K,l] * (XLoc[ID,l,3] * DXdx[ID,l] - XLoc[ID,l,1] * DZdx[ID,l]) 
      t31 += DV[K,l] * (XLoc[ID,l,1] * DYdx[ID,l] - XLoc[ID,l,2] * DXdx[ID,l]) 
    end  

    t12 = Dx1[ID,1] * (XLoc[1,K,2] * DZdz[1,K] - XLoc[1,K,3] * DYdz[1,K])
    t22 = Dx1[ID,1] * (XLoc[1,K,3] * DXdz[1,K] - XLoc[1,K,1] * DZdz[1,K])
    t32 = Dx1[ID,1] * (XLoc[1,K,1] * DYdz[1,K] - XLoc[1,K,2] * DXdz[1,K])

    @unroll for l = 2 : DoF
      t12 += Dx1[ID,l] * (XLoc[l,K,2] * DZdz[l,K] - XLoc[l,K,3] * DYdz[l,K])
      t22 += Dx1[ID,l] * (XLoc[l,K,3] * DXdz[l,K] - XLoc[l,K,1] * DZdz[l,K])
      t32 += Dx1[ID,l] * (XLoc[l,K,1] * DYdz[l,K] - XLoc[l,K,2] * DXdz[l,K])
    end  

    dXdxI[2,1,K,ID,IZ,IF] = 0.5 * (t11 - t12)
    dXdxI[2,2,K,ID,IZ,IF] = 0.5 * (t21 - t22)
    dXdxI[2,3,K,ID,IZ,IF] = 0.5 * (t31 - t32)
  end
end

@kernel inbounds = true function FillContraCurlQuadKernel1!(dXdxI,@Const(X),@Const(DH),@Const(DV), ::Val{N}, ::Val{M}) where {N,M}

  I, J, K,   = @index(Local, NTuple)
  _,_,_,IZ,IF = @index(Global, NTuple)

  XLoc = @localmem eltype(dXdxI) (N,N,M,3)
  DXdy = @localmem eltype(dXdxI) (N,N,M)
  DXdz = @localmem eltype(dXdxI) (N,N,M)
  DYdy = @localmem eltype(dXdxI) (N,N,M)
  DYdz = @localmem eltype(dXdxI) (N,N,M)
  DZdy = @localmem eltype(dXdxI) (N,N,M)
  DZdz = @localmem eltype(dXdxI) (N,N,M)
  NZ = @uniform @ndrange()[4]
  NF = @uniform @ndrange()[5]


  if IZ <= NZ && IF <= NF
    ID = I + (J - 1) * N
    XLoc[I,J,K,1] = X[ID,K,1,IZ,IF] - X[1,1,1,IZ,IF]
    XLoc[I,J,K,2] = X[ID,K,2,IZ,IF] - X[1,1,2,IZ,IF]
    XLoc[I,J,K,3] = X[ID,K,3,IZ,IF] - X[1,1,3,IZ,IF]
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    DXdy[I,J,K] = DH[J,1] * XLoc[I,1,K,1]
    DYdy[I,J,K] = DH[J,1] * XLoc[I,1,K,2]
    DZdy[I,J,K] = DH[J,1] * XLoc[I,1,K,3]
    @unroll for l = 2 : N
      DXdy[I,J,K] += DH[J,l] * XLoc[I,l,K,1]
      DYdy[I,J,K] += DH[J,l] * XLoc[I,l,K,2]
      DZdy[I,J,K] += DH[J,l] * XLoc[I,l,K,3]
    end
    DXdz[I,J,K] = DV[K,1] * XLoc[I,J,1,1]
    DYdz[I,J,K] = DV[K,1] * XLoc[I,J,1,2]
    DZdz[I,J,K] = DV[K,1] * XLoc[I,J,1,3]
    @unroll for l = 2 : M
      DXdz[I,J,K] += DV[K,l] * XLoc[I,J,l,1]
      DYdz[I,J,K] += DV[K,l] * XLoc[I,J,l,2]
      DZdz[I,J,K] += DV[K,l] * XLoc[I,J,l,3]
    end  
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    ID = I + (J - 1) * N
    t11 = DH[J,1] * (XLoc[I,1,K,2] * DZdz[I,1,K] - XLoc[I,1,K,3] * DYdz[I,1,K])
    t21 = DH[J,1] * (XLoc[I,1,K,3] * DXdz[I,1,K] - XLoc[I,1,K,1] * DZdz[I,1,K])
    t31 = DH[J,1] * (XLoc[I,1,K,1] * DYdz[I,1,K] - XLoc[I,1,K,2] * DXdz[I,1,K])
    t12 = DV[K,1] * (XLoc[I,J,1,2] * DZdy[I,J,1] - XLoc[I,J,1,3] * DYdy[I,J,1]) 
    t22 = DV[K,1] * (XLoc[I,J,1,3] * DXdy[I,J,1] - XLoc[I,J,1,1] * DZdy[I,J,1]) 
    t32 = DV[K,1] * (XLoc[I,J,1,1] * DYdy[I,J,1] - XLoc[I,J,1,2] * DXdy[I,J,1]) 

    @unroll for l = 2 : M
      t12 += DV[K,l] * (XLoc[I,J,l,2] * DZdy[I,J,l] - XLoc[I,J,l,3] * DYdy[I,J,l]) 
      t22 += DV[K,l] * (XLoc[I,J,l,3] * DXdy[I,J,l] - XLoc[I,J,l,1] * DZdy[I,J,l]) 
      t32 += DV[K,l] * (XLoc[I,J,l,1] * DYdy[I,J,l] - XLoc[I,J,l,2] * DXdy[I,J,l]) 
    end  
    @unroll for l = 2 : N
      t11 += DH[J,l] * (XLoc[I,l,K,2] * DZdz[I,l,K] - XLoc[I,l,K,3] * DYdz[I,l,K])
      t21 += DH[J,l] * (XLoc[I,l,K,3] * DXdz[I,l,K] - XLoc[I,l,K,1] * DZdz[I,l,K])
      t31 += DH[J,l] * (XLoc[I,l,K,1] * DYdz[I,l,K] - XLoc[I,l,K,2] * DXdz[I,l,K])
    end  

    dXdxI[1,1,K,ID,IZ,IF] = 0.5 * (t11 - t12)
    dXdxI[1,2,K,ID,IZ,IF] = 0.5 * (t21 - t22)
    dXdxI[1,3,K,ID,IZ,IF] = 0.5 * (t31 - t32)
  end
end

@kernel inbounds = true function MetricTriKernel1!(dXdxI,J,@Const(X),@Const(Dx2),
  @Const(DV), ::Val{DoF}, ::Val{M}) where {DoF,M}

  ID, K,   = @index(Local, NTuple)
  _,_,IZ,IF = @index(Global, NTuple)

  XLoc = @localmem eltype(dXdxI) (DoF,M,3)
  DXdy = @localmem eltype(dXdxI) (DoF,M)
  DXdz = @localmem eltype(dXdxI) (DoF,M)
  DYdy = @localmem eltype(dXdxI) (DoF,M)
  DYdz = @localmem eltype(dXdxI) (DoF,M)
  DZdy = @localmem eltype(dXdxI) (DoF,M)
  DZdz = @localmem eltype(dXdxI) (DoF,M)
  NZ = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]


  if IZ <= NZ && IF <= NF
    XLoc[ID,K,1] = X[ID,K,1,IZ,IF] - X[1,1,1,IZ,IF]
    XLoc[ID,K,2] = X[ID,K,2,IZ,IF] - X[1,1,2,IZ,IF]
    XLoc[ID,K,3] = X[ID,K,3,IZ,IF] - X[1,1,3,IZ,IF]
  end  
  @synchronize

  if IZ <= NZ && IF <= NF
    DXdy[ID,K] = Dx2[ID,1] * XLoc[1,K,1]
    DYdy[ID,K] = Dx2[ID,1] * XLoc[1,K,2]
    DZdy[ID,K] = Dx2[ID,1] * XLoc[1,K,3]
    @unroll for l = 2 : DoF
      DXdy[ID,K] += Dx2[ID,l] * XLoc[l,K,1]
      DYdy[ID,K] += Dx2[ID,l] * XLoc[l,K,2]
      DZdy[ID,K] += Dx2[ID,l] * XLoc[l,K,3]
    end
    DXdz[ID,K] = DV[K,1] * XLoc[ID,1,1]
    DYdz[ID,K] = DV[K,1] * XLoc[ID,1,2]
    DZdz[ID,K] = DV[K,1] * XLoc[ID,1,3]
    @unroll for l = 2 : M
      DXdz[ID,K] += DV[K,l] * XLoc[ID,l,1]
      DYdz[ID,K] += DV[K,l] * XLoc[ID,l,2]
      DZdz[ID,K] += DV[K,l] * XLoc[ID,l,3]
    end  
  end  

  @synchronize

  if IZ <= NZ && IF <= NF
    t11 = Dx2[ID,1] * (XLoc[1,K,2] * DZdz[1,K] - XLoc[1,K,3] * DYdz[1,K])
    t21 = Dx2[ID,1] * (XLoc[1,K,3] * DXdz[1,K] - XLoc[1,K,1] * DZdz[1,K])
    t31 = Dx2[ID,1] * (XLoc[1,K,1] * DYdz[1,K] - XLoc[1,K,2] * DXdz[1,K])
    @unroll for l = 2 : DoF
      t11 += Dx2[ID,l] * (XLoc[l,K,2] * DZdz[l,K] - XLoc[l,K,3] * DYdz[l,K])
      t21 += Dx2[ID,l] * (XLoc[l,K,3] * DXdz[l,K] - XLoc[l,K,1] * DZdz[l,K])
      t31 += Dx2[ID,l] * (XLoc[l,K,1] * DYdz[l,K] - XLoc[l,K,2] * DXdz[l,K])
    end  

    t12 = DV[K,1] * (XLoc[ID,1,2] * DZdy[ID,1] - XLoc[ID,1,3] * DYdy[ID,1]) 
    t22 = DV[K,1] * (XLoc[ID,1,3] * DXdy[ID,1] - XLoc[ID,1,1] * DZdy[ID,1]) 
    t32 = DV[K,1] * (XLoc[ID,1,1] * DYdy[ID,1] - XLoc[ID,1,2] * DXdy[ID,1]) 
    @unroll for l = 2 : M
      t12 += DV[K,l] * (XLoc[ID,l,2] * DZdy[ID,l] - XLoc[ID,l,3] * DYdy[ID,l]) 
      t22 += DV[K,l] * (XLoc[ID,l,3] * DXdy[ID,l] - XLoc[ID,l,1] * DZdy[ID,l]) 
      t32 += DV[K,l] * (XLoc[ID,l,1] * DYdy[ID,l] - XLoc[ID,l,2] * DXdy[ID,l]) 
    end  

    dXdxI[1,1,K,ID,IZ,IF] = 0.5 * (t11 - t12)
    dXdxI[1,2,K,ID,IZ,IF] = 0.5 * (t21 - t22)
    dXdxI[1,3,K,ID,IZ,IF] = 0.5 * (t31 - t32)
  end
end

@kernel inbounds = true function ApplyRotateKernel!(dXdxI,@Const(X),::Grids.CartesianGrid)
end

@kernel inbounds = true function ApplyRotateKernel!(dXdxI,@Const(X),::Grids.SphericalGrid)

  ID, K, iz   = @index(Local, NTuple)
  _,_,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if Iz <= Nz && IF <= NF
    lon,lat,_ = Grids.cart2sphere(X[ID,K,1,Iz,IF],X[ID,K,2,Iz,IF],X[ID,K,3,Iz,IF])
    MR = Grids.MCart2Sphere(lon,lat)
    dXdxILoc11 = dXdxI[1,1,K,ID,Iz,IF]
    dXdxILoc21 = dXdxI[2,1,K,ID,Iz,IF]
    dXdxILoc31 = dXdxI[3,1,K,ID,Iz,IF]
    dXdxILoc12 = dXdxI[1,2,K,ID,Iz,IF]
    dXdxILoc22 = dXdxI[2,2,K,ID,Iz,IF]
    dXdxILoc32 = dXdxI[3,2,K,ID,Iz,IF]
    dXdxILoc13 = dXdxI[1,3,K,ID,Iz,IF]
    dXdxILoc23 = dXdxI[2,3,K,ID,Iz,IF]
    dXdxILoc33 = dXdxI[3,3,K,ID,Iz,IF]
    dXdxI[1,1,K,ID,Iz,IF] = dXdxILoc11 * MR[1,1] + dXdxILoc12 * MR[1,2] + dXdxILoc13 * MR[1,3]
    dXdxI[1,2,K,ID,Iz,IF] = dXdxILoc11 * MR[2,1] + dXdxILoc12 * MR[2,2] + dXdxILoc13 * MR[2,3]
    dXdxI[1,3,K,ID,Iz,IF] = dXdxILoc11 * MR[3,1] + dXdxILoc12 * MR[3,2] + dXdxILoc13 * MR[3,3]
    dXdxI[2,1,K,ID,Iz,IF] = dXdxILoc21 * MR[1,1] + dXdxILoc22 * MR[1,2] + dXdxILoc23 * MR[1,3]
    dXdxI[2,2,K,ID,Iz,IF] = dXdxILoc21 * MR[2,1] + dXdxILoc22 * MR[2,2] + dXdxILoc23 * MR[2,3]
    dXdxI[2,3,K,ID,Iz,IF] = dXdxILoc21 * MR[3,1] + dXdxILoc22 * MR[3,2] + dXdxILoc23 * MR[3,3]
    dXdxI[3,1,K,ID,Iz,IF] = dXdxILoc31 * MR[1,1] + dXdxILoc32 * MR[1,2] + dXdxILoc33 * MR[1,3]
    dXdxI[3,2,K,ID,Iz,IF] = dXdxILoc31 * MR[2,1] + dXdxILoc32 * MR[2,2] + dXdxILoc33 * MR[2,3]
    dXdxI[3,3,K,ID,Iz,IF] = dXdxILoc31 * MR[3,1] + dXdxILoc32 * MR[3,2] + dXdxILoc33 * MR[3,3]
  end
end  

# Radial unit normal at every global node for the projection of the tangential
# velocity tendency in the Cartesian frame
# Cartesian frame: after J, the shallow scaling and the surface normals, which need the full
# rows, keep only the tangential part J grad xi^a - (J grad xi^a . n) n in dXdxI[a,1:3];
# the normal part is in dXdxI[a,4]. Then the large normal part of J grad zeta never
# enters the tangential tendency, which avoids a cancellation in Float32.
function TangentialRows!(backend,Metric,FE,Grid,::Models.SphericalFrame)
end

TangentialRowsCopy(backend,Metric,FE,Grid,::Models.SphericalFrame) = nothing

function TangentialRowsCopy(backend,Metric,FE,Grid,Frame::Models.CartesianFrame)
  MetricT = (dXdxI = copy(Metric.dXdxI), X = Metric.X)
  TangentialRows!(backend,MetricT,FE,Grid,Frame)
  KernelAbstractions.synchronize(backend)
  return MetricT.dXdxI
end

function TangentialRows!(backend,Metric,FE,Grid,::Models.CartesianFrame)
  DoF = FE.DoF
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  KTangentialRowsKernel! = TangentialRowsKernel!(backend,(DoF,M,1,1))
  KTangentialRowsKernel!(Metric.dXdxI,Metric.X,Grid.Form;ndrange=(DoF,M,Nz,NF))
end

@kernel inbounds = true function TangentialRowsKernel!(dXdxI,@Const(X),GridForm)

  ID, K, Iz, IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if Iz <= Nz && IF <= NF
    n1, n2, n3 = FrameNormal(X[ID,K,1,Iz,IF],X[ID,K,2,Iz,IF],X[ID,K,3,Iz,IF],GridForm)
    @unroll for a = 1 : 3
      c = dXdxI[a,4,K,ID,Iz,IF]
      dXdxI[a,1,K,ID,Iz,IF] -= c * n1
      dXdxI[a,2,K,ID,Iz,IF] -= c * n2
      dXdxI[a,3,K,ID,Iz,IF] -= c * n3
    end
  end
end

function NodeNormal!(backend,Metric,FE,Grid,::Models.SphericalFrame)
end

function NodeNormal!(backend,Metric,FE,Grid,::Models.CartesianFrame)
  FT = eltype(Metric.X)
  DoF = FE.DoF
  NF = Grid.NumFaces
  Metric.nR = KernelAbstractions.zeros(backend,FT,3,FE.NumG)
  KNodeNormalKernel! = NodeNormalKernel!(backend,(DoF,1))
  KNodeNormalKernel!(Metric.nR,Metric.X,FE.Glob,Grid.Form;ndrange=(DoF,NF))
end

@kernel inbounds = true function NodeNormalKernel!(nR,@Const(X),@Const(Glob),GridForm)

  ID,IF = @index(Global, NTuple)

  NF = @uniform @ndrange()[2]

  if IF <= NF
    ind = Glob[ID,IF]
    n1, n2, n3 = FrameNormal(X[ID,1,1,1,IF],X[ID,1,2,1,IF],X[ID,1,3,1,IF],GridForm)
    nR[1,ind] = n1
    nR[2,ind] = n2
    nR[3,ind] = n3
  end
end

# Unit normal (radial direction) of a node, no trigonometric functions
@inline function FrameNormal(x,y,z,::Grids.SphericalGrid)
  r = sqrt(x^2 + y^2 + z^2)
  return x / r, y / r, z / r
end

@inline FrameNormal(x,y,z,::Grids.CartesianGrid) = (zero(x), zero(x), one(x))

@kernel inbounds = true function NormalColumnKernel!(dXdxI,@Const(X),GridForm)

  ID, K, iz   = @index(Local, NTuple)
  _,_,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if Iz <= Nz && IF <= NF
    n1, n2, n3 = FrameNormal(X[ID,K,1,Iz,IF],X[ID,K,2,Iz,IF],X[ID,K,3,Iz,IF],GridForm)
    @unroll for a = 1 : 3
      dXdxI[a,4,K,ID,Iz,IF] = dXdxI[a,1,K,ID,Iz,IF] * n1 + dXdxI[a,2,K,ID,Iz,IF] * n2 +
        dXdxI[a,3,K,ID,Iz,IF] * n3
    end
  end
end

function FillRotate!(backend,Metric,FE,Grid)
  DoF = FE.DoF
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  group = (DoF,1)
  ndrange = (DoF,NF)
  KRotateKernel! = RotateKernel!(backend,group)
  KRotateKernel!(Metric.Rotate,Metric.X,FE.Glob,Grid.Form;ndrange=ndrange)
end  


@kernel inbounds = true function RotateKernel!(Rotate,@Const(X),@Const(Glob),::Grids.SphericalGrid)

  ID,IF = @index(Global, NTuple)

  NF = @uniform @ndrange()[2]

  if IF <= NF
    lon,lat,_ = Grids.cart2sphere(X[ID,1,1,1,IF],X[ID,1,2,1,IF],X[ID,1,3,1,IF])
    MR = Grids.MCart2Sphere(lon,lat)
    ind = Glob[ID,IF]
    @. Rotate[:,:,ind] =  MR
  end
end  

@kernel inbounds = true function RotateKernel!(Rotate,@Const(X),@Const(Glob),::Grids.CartesianGrid)

  ID,IF = @index(Global, NTuple)

  NF = @uniform @ndrange()[2]

  if IF <= NF
    ind = Glob[ID,IF]  
    Rotate[1,1,ind] =  eltype(X)(1)
    Rotate[2,2,ind] =  eltype(X)(1)
    Rotate[3,3,ind] =  eltype(X)(1)
  end
end  

# Node positions X and the element-local positions XL = X - X(first node of the element),
# which the metric kernels differentiate. XL is formed without the absolute positions,
#   XL = (h - h1) e + (Rad + h1) (e - e1),   e unit radial direction, h height,
# so that its vertical differences are exact height differences also in Float32
# (|X| ~ 6.4e6 m is rounded to about 0.5 m in Float32, the lowest layers are a few 10 m).
function FillX!(backend,Metric,FE,F,Grid,zS)
  DoF = FE.DoF
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  group = (DoF,M,1,1)
  ndrange = (DoF,M,Nz,NF)
  if eltype(Metric.X) == Float64
    XL = similar(Metric.X)
    KFillXKernel! = FillXKernel!(backend,group)
    KFillXKernel!(Metric.X,XL,Grid.Rad,Grid.AdaptGrid,FE.ksi,FE.xwZ,F,Grid.z,zS,Grid.Type,Grid.Form;
      ndrange=ndrange)
    XH = Metric.X
  else
#   below Float64 on the CPU in Float64 (XL is a host array then), X is rounded afterwards
    backendH = KernelAbstractions.CPU()
    H64(A) = Float64.(Array(A))
    XH = zeros(Float64,size(Metric.X))
    XL = zeros(Float64,size(Metric.X))
    KFillXKernel! = FillXKernel!(backendH,group)
    KFillXKernel!(XH,XL,Float64(Grid.Rad),Grid.AdaptGrid,H64(FE.ksi),H64(FE.xwZ),H64(F),H64(Grid.z),H64(zS),
      Grid.Type,Grid.Form;ndrange=ndrange)
    KernelAbstractions.synchronize(backendH)
    copyto!(Metric.X,eltype(Metric.X).(XH))
  end
  return XL, XH
end  

# Rotation (spherical frame) or normal column (Cartesian frame), J and the shallow scaling.
# Below Float64 on the CPU in Float64 from the Float64 positions X64: the rotation of the
# large vertical row J grad zeta leaves a remainder eps |J grad zeta| in its tangential
# components, i.e. a spurious horizontal force eps g, if it is evaluated in Float32.
# Returns the metric with tangential rows (Cartesian frame) for the end of MetricCompute.
function OnFrameBackend!(f,backend,Metric,X64)
  if eltype(Metric.dXdxI) == Float64
    dXdxIT = f(backend,Metric)
  else
    MetricH = (dXdxI = zeros(Float64,size(Metric.dXdxI)), J = zeros(Float64,size(Metric.J)), X = X64)
    dXdxIT = f(KernelAbstractions.CPU(),MetricH)
    KernelAbstractions.synchronize(KernelAbstractions.CPU())
    copyto!(Metric.dXdxI,eltype(Metric.dXdxI).(MetricH.dXdxI))
    copyto!(Metric.J,eltype(Metric.J).(MetricH.J))
  end
  return isnothing(dXdxIT) ? nothing : eltype(Metric.dXdxI).(Array(dXdxIT))
end

# Grid size dz and height zP of the layers from the Float64 positions X64 (a host array below
# Float64), r2 - r1 of the rounded positions would be wrong by about 1 m in Float32
function OnGridSizeBackend!(f,Metric,FE,X64)
  if eltype(Metric.dz) == Float64
    f(Metric,FE)
  else
    MetricH = (dz = zeros(Float64,size(Metric.dz)), zP = zeros(Float64,size(Metric.zP)), X = X64)
    f(MetricH,(Glob = Array(FE.Glob),))
    KernelAbstractions.synchronize(KernelAbstractions.CPU())
    copyto!(Metric.dz,eltype(Metric.dz).(MetricH.dz))
    copyto!(Metric.zP,eltype(Metric.zP).(MetricH.zP))
  end
end

@kernel inbounds = true function FillXKernel!(X,XL,Rad,AdaptGrid,@Const(ksi),@Const(zeta),@Const(F),@Const(z),@Const(zs),
  ElemType,GridForm)

  ID, K, iz   = @index(Local, NTuple)
  _,_,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]
  H = @uniform z[Nz+1]

  if Iz <= Nz
    z1 = z[Iz]
    z2 = z[Iz+1]
    @views XPoint!(AdaptGrid,X[ID,K,:,Iz,IF],Rad,
    ksi[1,ID],ksi[2,ID],zeta[K],F[:,:,IF],z1,z2,H,zs[ID,IF],ElemType,GridForm)
    @views XLocal!(AdaptGrid,XL[ID,K,:,Iz,IF],Rad,ksi[1,ID],ksi[2,ID],zeta[K],ksi[1,1],ksi[2,1],zeta[1],
      F[:,:,IF],z1,z2,zs[ID,IF],zs[1,IF],ElemType,GridForm)
  end
end  

# point of the bilinear (quadrilateral) or linear (triangle) element map
@inline function XFlat(ksi1,ksi2,F,::Grids.Quad)
  one = eltype(F)(1)
  quarter = eltype(F)(1/4)
  w1 = quarter * (one-ksi1)*(one-ksi2)
  w2 = quarter * (one+ksi1)*(one-ksi2)
  w3 = quarter * (one+ksi1)*(one+ksi2)
  w4 = quarter * (one-ksi1)*(one+ksi2)
  return (w1 * F[1,1] + w2 * F[2,1] + w3 * F[3,1] + w4 * F[4,1],
    w1 * F[1,2] + w2 * F[2,2] + w3 * F[3,2] + w4 * F[4,2],
    w1 * F[1,3] + w2 * F[2,3] + w3 * F[3,3] + w4 * F[4,3])
end

@inline function XFlat(ksi1,ksi2,F,::Grids.Tri)
  one = eltype(F)(1)
  half = eltype(F)(1/2)
  w1 = half * (-ksi1 - ksi2)
  w2 = half * (one + ksi1)
  w3 = half * (one + ksi2)
  return (w1 * F[1,1] + w2 * F[2,1] + w3 * F[3,1],
    w1 * F[1,2] + w2 * F[2,2] + w3 * F[3,2],
    w1 * F[1,3] + w2 * F[2,3] + w3 * F[3,3])
end

@inline function XHeight(AdaptGrid,ksi3,z1,z2,zs)
  one = eltype(z1)(1)
  half = eltype(z1)(1/2)
  zLoc = half * ((one-ksi3) * z1 + (one+ksi3) * z2)
  hR, = AdaptGrid(zLoc,zs)
  return hR
end

@inline function XUnit(ksi1,ksi2,F,ElemType)
  X1, X2, X3 = XFlat(ksi1,ksi2,F,ElemType)
  XMax = max(abs(X1), abs(X2), abs(X3))
  X1 = X1 / XMax
  X2 = X2 / XMax
  X3 = X3 / XMax
  r = sqrt(X1 * X1 + X2 * X2 + X3 * X3)
  return X1 / r, X2 / r, X3 / r
end

@inline function XLocal!(AdaptGrid,XL,Rad,ksi1,ksi2,ksi3,ksiR1,ksiR2,ksiR3,F,z1,z2,zs,zsR,ElemType,
  ::Grids.SphericalGrid)
  e1, e2, e3 = XUnit(ksi1,ksi2,F,ElemType)
  eR1, eR2, eR3 = XUnit(ksiR1,ksiR2,F,ElemType)
  h = XHeight(AdaptGrid,ksi3,z1,z2,zs)
  hR = XHeight(AdaptGrid,ksiR3,z1,z2,zsR)
  dh = h - hR
  RR = Rad + hR
  XL[1] = dh * e1 + RR * (e1 - eR1)
  XL[2] = dh * e2 + RR * (e2 - eR2)
  XL[3] = dh * e3 + RR * (e3 - eR3)
end

@inline function XLocal!(AdaptGrid,XL,Rad,ksi1,ksi2,ksi3,ksiR1,ksiR2,ksiR3,F,z1,z2,zs,zsR,ElemType,
  ::Grids.CartesianGrid)
  X1, X2, X3 = XFlat(ksi1,ksi2,F,ElemType)
  XR1, XR2, XR3 = XFlat(ksiR1,ksiR2,F,ElemType)
  h = XHeight(AdaptGrid,ksi3,z1,z2,zs)
  hR = XHeight(AdaptGrid,ksiR3,z1,z2,zsR)
  XL[1] = X1 - XR1
  XL[2] = X2 - XR2
  XL[3] = (X3 - XR3) + (h - hR)
end

function FillDet!(backend,Metric,FE,Grid)
  DoF = FE.DoF
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  group = (DoF,M,1,1)
  ndrange = (DoF,M,Nz,NF)
  KDetKernel! = DetKernel!(backend,group)
  KDetKernel!(Metric.J,Metric.dXdxI,FE.Glob;ndrange=ndrange)
end  

function FillDet!(backend,Metric,FE::CGElement,Grid)
  DoF = FE.DoF
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  group = (DoF,M,1,1)
  ndrange = (DoF,M,Nz,NF)
  KDetCGKernel! = DetCGKernel!(backend,group)
  KDetCGKernel!(Metric.J,Metric.dXdxI;ndrange=ndrange)
end  

@kernel inbounds = true function DetCGKernel!(J,@Const(dXdxI))

  ID, K, iz   = @index(Local, NTuple)
  _,_,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]
  dXdxILoc = @private eltype(J) (3,3)

  if Iz <= Nz && IF <= NF
    @unroll for j = 1 : 3
      @unroll for i = 1 : 3
        dXdxILoc[i,j] = dXdxI[i,j,K,ID,Iz,IF]
      end
    end  
    J[ID,K,Iz,IF] = sqrt(abs(Det3(dXdxILoc)))
  end
end  

# Shallow atmosphere: the tangential rows of the Jacobian in the spherical frame are
# scaled by a/r (metric of Guba), adj(S*L) = adj(L)*adj(S) with S = diag(a/r,a/r,1)
function ShallowMetric!(backend,Metric,FE::CGElement,Grid,::Grids.SphericalGrid,
  ::Union{Models.CompressibleShallow,Models.Advection,Models.ShallowWater},Frame)
  DoF = FE.DoF
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  group = (DoF,M,1,1)
  ndrange = (DoF,M,Nz,NF)
  KShallowMetricKernel! = ShallowMetricKernel(backend,group,Frame)
  KShallowMetricKernel!(Metric.dXdxI,Metric.J,Metric.X,Grid.Rad;ndrange=ndrange)
end  

function ShallowMetric!(backend,Metric,FE,Grid,GridForm,Equation,Frame)
end  

ShallowMetricKernel(backend,group,::Models.SphericalFrame) = ShallowMetricKernel!(backend,group)
ShallowMetricKernel(backend,group,::Models.CartesianFrame) = ShallowMetricCartKernel!(backend,group)

# Shallow metric in the Cartesian frame: tangential part scaled by s = a/r, normal part by s^2,
# J grad xi^a -> s P J grad xi^a + s^2 (n . J grad xi^a) n
@kernel inbounds = true function ShallowMetricCartKernel!(dXdxI,J,@Const(X),Rad)

  ID, K, iz   = @index(Local, NTuple)
  _,_,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if Iz <= Nz && IF <= NF
    r = sqrt(X[ID,K,1,Iz,IF]^2 + X[ID,K,2,Iz,IF]^2 + X[ID,K,3,Iz,IF]^2)
    n1 = X[ID,K,1,Iz,IF] / r
    n2 = X[ID,K,2,Iz,IF] / r
    n3 = X[ID,K,3,Iz,IF] / r
    s = Rad / r
    @unroll for a = 1 : 3
      c = dXdxI[a,4,K,ID,Iz,IF]
      dXdxI[a,1,K,ID,Iz,IF] = s * dXdxI[a,1,K,ID,Iz,IF] + (s * s - s) * c * n1
      dXdxI[a,2,K,ID,Iz,IF] = s * dXdxI[a,2,K,ID,Iz,IF] + (s * s - s) * c * n2
      dXdxI[a,3,K,ID,Iz,IF] = s * dXdxI[a,3,K,ID,Iz,IF] + (s * s - s) * c * n3
      dXdxI[a,4,K,ID,Iz,IF] = s * s * c
    end
    J[ID,K,Iz,IF] *= s * s
  end
end  

@kernel inbounds = true function ShallowMetricKernel!(dXdxI,J,@Const(X),Rad)

  ID, K, iz   = @index(Local, NTuple)
  _,_,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if Iz <= Nz && IF <= NF
    r = sqrt(X[ID,K,1,Iz,IF]^2 + X[ID,K,2,Iz,IF]^2 + X[ID,K,3,Iz,IF]^2)
    s = Rad / r
    @unroll for a = 1 : 3
      dXdxI[a,1,K,ID,Iz,IF] *= s
      dXdxI[a,2,K,ID,Iz,IF] *= s
      dXdxI[a,3,K,ID,Iz,IF] *= s * s
    end
    J[ID,K,Iz,IF] *= s * s
  end
end  

@kernel inbounds = true function DetKernel!(J,@Const(dXdxI),@Const(Glob))

  ID, K, iz   = @index(Local, NTuple)
  _,_,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]
  dXdxILoc = @private eltype(J) (3,3)

  if Iz <= Nz && IF <= NF
    ind = Glob[ID,IF]  
    @unroll for j = 1 : 3
      @unroll for i = 1 : 3
        dXdxILoc[i,j] = dXdxI[i,j,K,ID,Iz,IF]
      end
    end  
    JLoc = Det3(dXdxILoc)
    J[K,Iz,ind] = sqrt(abs(JLoc))
  end
end  

@inline function XPoint!(AdaptGrid,X,Rad,ksi1,ksi2,ksi3,F,z1,z2,H,zs,::Grids.Quad,::Grids.SphericalGrid)
  zero = eltype(X)(0)
  one = eltype(X)(1)
  half = eltype(X)(1/2)
  quarter = eltype(X)(1/4)
  X1 = quarter * (F[1,1] * (one-ksi1)*(one-ksi2) +
   F[2,1] * (one+ksi1)*(one-ksi2) +
   F[3,1] * (one+ksi1)*(one+ksi2) +
   F[4,1] * (one-ksi1)*(one+ksi2))
  X2 = quarter * (F[1,2] * (one-ksi1)*(one-ksi2) +
   F[2,2] * (one+ksi1)*(one-ksi2) +
   F[3,2] * (one+ksi1)*(one+ksi2) +
   F[4,2] * (one-ksi1)*(one+ksi2))
  X3 = quarter * (F[1,3] * (one-ksi1)*(one-ksi2) +
   F[2,3] * (one+ksi1)*(one-ksi2) +
   F[3,3] * (one+ksi1)*(one+ksi2) +
   F[4,3] * (one-ksi1)*(one+ksi2))
  zLoc = half * ((one-ksi3) * z1 + (one+ksi3) * z2)
  hR, = AdaptGrid(zLoc,zs)
  XMax = max(abs(X1), abs(X2), abs(X3))
  X1 = X1 / XMax
  X2 = X2 / XMax
  X3 = X3 / XMax
  r = sqrt(X1 * X1 + X2 * X2 + X3 * X3)
  X[1] = X1 / r * (Rad + hR)
  X[2] = X2 / r * (Rad + hR)
  X[3] = X3 / r * (Rad + hR)
end

@inline function XPoint!(AdaptGrid,X,Rad,ksi1,ksi2,ksi3,F,z1,z2,H,zs,::Grids.Quad,::Grids.CartesianGrid)
  zero = eltype(X)(0)
  one = eltype(X)(1)
  half = eltype(X)(1/2)
  quarter = eltype(X)(1/4)
  X1 = quarter * (F[1,1] * (one-ksi1)*(one-ksi2) +
   F[2,1] * (one+ksi1)*(one-ksi2) +
   F[3,1] * (one+ksi1)*(one+ksi2) +
   F[4,1] * (one-ksi1)*(one+ksi2))
  X2 = quarter * (F[1,2] * (one-ksi1)*(one-ksi2) +
   F[2,2] * (one+ksi1)*(one-ksi2) +
   F[3,2] * (one+ksi1)*(one+ksi2) +
   F[4,2] * (one-ksi1)*(one+ksi2))
  X3 = quarter * (F[1,3] * (one-ksi1)*(one-ksi2) +
   F[2,3] * (one+ksi1)*(one-ksi2) +
   F[3,3] * (one+ksi1)*(one+ksi2) +
   F[4,3] * (one-ksi1)*(one+ksi2))
  zLoc = half * ((one-ksi3) * z1 + (one+ksi3) * z2)
  hR, = AdaptGrid(zLoc,zs)
  X[1] = X1
  X[2] = X2
  X[3] = X3 + hR
end

@inline function XPoint!(AdaptGrid,X,Rad,ksi1,ksi2,ksi3,F,z1,z2,H,zs,::Grids.Tri,::Grids.SphericalGrid)
  zero = eltype(X)(0)
  one = eltype(X)(1)
  half = eltype(X)(1/2)
  quarter = eltype(X)(1/4)
  X1 = half * (F[1,1] * (-ksi1 - ksi2) +
   F[2,1] * (eltype(X)(1)+ksi1) +
   F[3,1] * (eltype(X)(1)+ksi2))
  X2 = half * (F[1,2] * (-ksi1 - ksi2) +
   F[2,2] * (eltype(X)(1)+ksi1) +
   F[3,2] * (eltype(X)(1)+ksi2))
  X3 = half * (F[1,3] * (-ksi1 - ksi2) +
   F[2,3] * (eltype(X)(1)+ksi1) +
   F[3,3] * (eltype(X)(1)+ksi2))
  zLoc = half * ((one-ksi3) * z1 + (one+ksi3) * z2)
  hR, = AdaptGrid(zLoc,zs)
  r = sqrt(X1 * X1 + X2 * X2 + X3 * X3)
  X[1] = X1 / r * (Rad + hR)
  X[2] = X2 / r * (Rad + hR)
  X[3] = X3 / r * (Rad + hR)
end


function PointsFromGrid(backend,FT,Grid)
  if Grid.Type == Grids.Quad()
    nP = 4
  elseif Grid.Type == Grids.Tri()  
    nP = 3
  end  
  NF = Grid.NumFaces
  F = zeros(nP,3,NF)
  FGPU = KernelAbstractions.zeros(backend,FT,nP,3,NF)
  for iF = 1 : NF
    for iP = 1 : nP  
      F[iP,1,iF] = Grid.Faces[iF].P[iP].x
      F[iP,2,iF] = Grid.Faces[iF].P[iP].y
      F[iP,3,iF] = Grid.Faces[iF].P[iP].z
    end  
  end  
  copyto!(FGPU,F)
  return FGPU
end  

@inline function Det3(A)
  A[1,1] * (A[2,2] * A[3,3] - A[2,3] * A[3,2]) -
  A[1,2] * (A[2,1] * A[3,3] - A[2,3] * A[3,1]) +
  A[1,3] * (A[2,1] * A[3,2] - A[2,2] * A[3,1])
end

function NormalH!(backend,Metric,FE::DGQuad,Grid,NumberThreadGPU)
  N = FE.OrdPoly + 1
  M = FE.OrdPolyZ + 1
  NE = Grid.NumEdges
  Nz = Grid.nz
  NzG = min(div(NumberThreadGPU,N*M),Nz)
  group = (M,N,NzG)
  ndrange = (M,N,Nz,NE)
  FT = eltype(Metric.dXdxI)
  KNormalHQuadKernel! = NormalHQuadKernel!(backend,group)
  Metric.VolSurfH = KernelAbstractions.zeros(backend,FT,M,Nz,N,NE)
  Metric.NH = KernelAbstractions.zeros(backend,FT,M,Nz,N,NE,3)
  KNormalHQuadKernel!(Metric.VolSurfH,Metric.NH,
    Metric.dXdxI,Grid.EF,Grid.FE,ndrange=ndrange)
end  

@kernel inbounds = true function NormalHQuadKernel!(VolSurfH,NH,
  @Const(dXdxI),@Const(EF),@Const(FE))

# Normal NH(3,I,K,iz,IE)

  K,I,Iz,IE = @index(Global, NTuple)

  NE = @uniform @ndrange()[4]
  NZ = @uniform @ndrange()[3]
  N = @uniform @ndrange()[2]

  if IE <= NE && Iz <= NZ
    IF1 = EF[1,IE]
    IF2 = EF[2,IE]
    if IF1 < IF2
      if IF1 > 0  
        IF = IF1  
        IS = FE[1,IE]  
      else  
        IF = IF2
        IS = FE[2,IE]  
      end  
    else
      if IF2 > 0  
        IF = IF2
        IS = FE[2,IE]  
      else
        IF = IF1  
        IS = FE[1,IE]  
      end  
    end  
    if IS == 1
      ID = I  
      nSLoc1 = -dXdxI[2,1,K,ID,Iz,IF]
      nSLoc2 = -dXdxI[2,2,K,ID,Iz,IF]
      nSLoc3 = -dXdxI[2,3,K,ID,Iz,IF]
    elseif IS == 2
      ID = N + (I - 1) * N  
      nSLoc1 = dXdxI[1,1,K,ID,Iz,IF]
      nSLoc2 = dXdxI[1,2,K,ID,Iz,IF]
      nSLoc3 = dXdxI[1,3,K,ID,Iz,IF]
    elseif IS == 3
      ID = I + (N - 1) * N  
      nSLoc1 = -dXdxI[2,1,K,ID,Iz,IF]
      nSLoc2 = -dXdxI[2,2,K,ID,Iz,IF]
      nSLoc3 = -dXdxI[2,3,K,ID,Iz,IF]
    elseif IS == 4
      ID = 1 + (I - 1) * N  
      nSLoc1 = dXdxI[1,1,K,ID,Iz,IF]
      nSLoc2 = dXdxI[1,2,K,ID,Iz,IF]
      nSLoc3 = dXdxI[1,3,K,ID,Iz,IF]
    end  
    n1Norm = sqrt(nSLoc1 * nSLoc1 + nSLoc2 * nSLoc2 + nSLoc3 * nSLoc3)
    nSLoc1 = nSLoc1 / n1Norm
    nSLoc2 = nSLoc2 / n1Norm
    nSLoc3 = nSLoc3 / n1Norm
    VolSurfH[K,Iz,I,IE] = n1Norm
    NH[K,Iz,I,IE,1] = nSLoc1
    NH[K,Iz,I,IE,2] = nSLoc2
    NH[K,Iz,I,IE,3] = nSLoc3
  end
end

function NormalH!(backend,Metric,FE::DGTri,Grid,NumberThreadGPU)
  FT = eltype(Metric.dXdxI)
  N = FE.DoFE
  M = FE.OrdPolyZ + 1
  NE = Grid.NumEdges
  Nz = Grid.nz
  NzG = min(div(NumberThreadGPU,N*M),Nz)
  group = (M,N,NzG)
  ndrange = (M,N,Nz,NE)
  KNormalHTriKernel! = NormalHTriKernel!(backend,group)
  Metric.VolSurfH = KernelAbstractions.zeros(backend,FT,M,Nz,N,NE)
  Metric.NH = KernelAbstractions.zeros(backend,FT,M,Nz,N,NE,3)
  KNormalHTriKernel!(Metric.VolSurfH,Metric.NH,
    Metric.dXdxI,Grid.EF,Grid.FE,FE.PosDoFE,ndrange=ndrange)
end

@kernel inbounds = true function NormalHTriKernel!(VolSurfH,NH,
  @Const(dXdxI),@Const(EF),@Const(FE),@Const(PosDoFE))

# Normal NH(3,I,K,iz,IE)

  K,I,Iz,IE = @index(Global, NTuple)

  NE = @uniform @ndrange()[4]
  NZ = @uniform @ndrange()[3]
  N = @uniform @ndrange()[2]

  if IE <= NE && Iz <= NZ
    IF1 = EF[1,IE]
    IF2 = EF[2,IE]
    # edge node I is PosDoFE[I,.] in the first and PosDoFE[N-I+1,.] in the second element (GlobE)
    if IF1 < IF2
      IF = IF1
      IS = FE[1,IE]
      ID = PosDoFE[I,IS]
    else
      IF = IF2
      IS = FE[2,IE]
      ID = PosDoFE[N-I+1,IS]
    end
    if IS == 1
      nSLoc1 = -dXdxI[2,1,K,ID,Iz,IF]
      nSLoc2 = -dXdxI[2,2,K,ID,Iz,IF]
      nSLoc3 = -dXdxI[2,3,K,ID,Iz,IF]
    elseif IS == 2
      nSLoc1 = +dXdxI[1,1,K,ID,Iz,IF] + dXdxI[2,1,K,ID,Iz,IF]
      nSLoc2 = +dXdxI[1,2,K,ID,Iz,IF] + dXdxI[2,2,K,ID,Iz,IF]
      nSLoc3 = +dXdxI[1,3,K,ID,Iz,IF] + dXdxI[2,3,K,ID,Iz,IF]
    elseif IS == 3
      nSLoc1 = -dXdxI[1,1,K,ID,Iz,IF]
      nSLoc2 = -dXdxI[1,2,K,ID,Iz,IF]
      nSLoc3 = -dXdxI[1,3,K,ID,Iz,IF]
    end  
    n1Norm = sqrt(nSLoc1 * nSLoc1 + nSLoc2 * nSLoc2 + nSLoc3 * nSLoc3)
    nSLoc1 = nSLoc1 / n1Norm
    nSLoc2 = nSLoc2 / n1Norm
    nSLoc3 = nSLoc3 / n1Norm
    VolSurfH[K,Iz,I,IE] = n1Norm
    if IF1 < IF2
      NH[K,Iz,I,IE,1] = nSLoc1
      NH[K,Iz,I,IE,2] = nSLoc2
      NH[K,Iz,I,IE,3] = nSLoc3
    else  
      NH[K,Iz,I,IE,1] = -nSLoc1
      NH[K,Iz,I,IE,2] = -nSLoc2
      NH[K,Iz,I,IE,3] = -nSLoc3
    end  
  end
end

function NormalV!(backend,Metric,FE::DGElement,Grid,NumberThreadGPU)  
  DoF = FE.DoF
  NumI = FE.NumI
  M = FE.OrdPolyZ + 1
  NF = Grid.NumFaces
  Nz = Grid.nz
  FT = eltype(Metric.dXdxI)
  DoFG = min(div(NumberThreadGPU,Nz+1),DoF)
  group = (Nz,DoFG)
  ndrange = (Nz+1,DoF,NF)
  KNormalVKernel! = NormalVKernel!(backend,group)
  Metric.VolSurfV = KernelAbstractions.zeros(backend,FT,Nz+1,NumI)
  Metric.VolSurfVV = KernelAbstractions.zeros(backend,FT,M,Nz,NumI)
  Metric.NV = KernelAbstractions.zeros(backend,FT,3,Nz+1,NumI)
  Metric.NVV = KernelAbstractions.zeros(backend,FT,3,M,Nz,NumI)
  KNormalVKernel!(Metric.VolSurfV,Metric.VolSurfVV,Metric.NV,Metric.NVV,M,Metric.dXdxI,FE.Glob,FE.wZ,ndrange=ndrange)
end  

@kernel inbounds = true function NormalVKernel!(VolSurfV,VolSurfVV,NV,NVV,M,@Const(dXdxI),@Const(Glob),@Const(w))

  # Normal NV(3,I,J,2,iz,IF)

  Iz,ID,IF = @index(Global, NTuple)
  NZ = @uniform @ndrange()[1]
  ND = @uniform @ndrange()[2]
  NF = @uniform @ndrange()[3]

  if IF <= NF && ID <= ND
    ind = Glob[ID,IF]  
    invw = eltype(VolSurfV)(1) / w[1]
    if Iz < NZ  
      for k = 1 : M
        nSLoc1 = dXdxI[3,1,k,ID,Iz,IF]
        nSLoc2 = dXdxI[3,2,k,ID,Iz,IF]
        nSLoc3 = dXdxI[3,3,k,ID,Iz,IF]
        n1Norm = sqrt(nSLoc1 * nSLoc1 + nSLoc2 * nSLoc2 + nSLoc3 * nSLoc3)
        VolSurfVV[k,Iz,ind] = n1Norm
        NVV[1,k,Iz,ind] = nSLoc1 / n1Norm
        NVV[2,k,Iz,ind] = nSLoc2 / n1Norm
        NVV[3,k,Iz,ind] = nSLoc3 / n1Norm
      end  
      nSLoc1 = dXdxI[3,1,1,ID,Iz,IF]
      nSLoc2 = dXdxI[3,2,1,ID,Iz,IF]
      nSLoc3 = dXdxI[3,3,1,ID,Iz,IF]
    else
      nSLoc1 = dXdxI[3,1,M,ID,Iz-1,IF]
      nSLoc2 = dXdxI[3,2,M,ID,Iz-1,IF]
      nSLoc3 = dXdxI[3,3,M,ID,Iz-1,IF]
    end  
    n1Norm = sqrt(nSLoc1 * nSLoc1 + nSLoc2 * nSLoc2 + nSLoc3 * nSLoc3)
    nSLoc1 = nSLoc1 / n1Norm
    nSLoc2 = nSLoc2 / n1Norm
    nSLoc3 = nSLoc3 / n1Norm
    VolSurfV[Iz,ind] = n1Norm * invw
    NV[1,Iz,ind] = nSLoc1
    NV[2,Iz,ind] = nSLoc2
    NV[3,Iz,ind] = nSLoc3
  end
end

function GridSizeDGKernel!(DG,Metric,Rad,NumberThreadGPU,::Grids.CartesianGrid)
  backend = get_backend(Metric.dz)
  nz = size(Metric.dz,1) 
  DoF = size(Metric.X,1)
  NF = size(Metric.X,5)
  NzG = min(div(NumberThreadGPU,DoF),nz)
  group = (DoF,NzG,1)
  ndrange = (DoF,nz,NF)
  KGridSizeDGKernel! = GridSizeCartDGKernel!(backend,group)
  KGridSizeDGKernel!(Metric.dz,Metric.X,DG.Glob,ndrange=ndrange)
end

@kernel inbounds = true function GridSizeCartDGKernel!(dz,@Const(X),@Const(Glob))

  ID,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[2]
  NF = @uniform @ndrange()[3]

  if Iz <= Nz && IF <= NF
    ind = Glob[ID,IF]
    dz[Iz,ind] = X[ID,end,3,Iz,IF] - X[ID,1,3,Iz,IF]
  end
end

function GridSizeDGKernel!(DG,Metric,Rad,NumberThreadGPU,::Grids.SphericalGrid)
  backend = get_backend(Metric.dz)
  nz = size(Metric.dz,1) 
  DoF = size(Metric.X,1)
  NF = size(Metric.X,5)
  NzG = min(div(NumberThreadGPU,DoF),nz)
  group = (DoF,NzG,1)
  ndrange = (DoF,nz,NF)
  KGridSizeDGKernel! = GridSizeSphereDGKernel!(backend,group)
  KGridSizeDGKernel!(Metric.dz,Metric.zP,Metric.X,DG.Glob,Rad,ndrange=ndrange)
end

@kernel inbounds = true function GridSizeSphereDGKernel!(dz,zP,@Const(X),@Const(Glob),Rad)

  ID,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[2]
  NF = @uniform @ndrange()[3]
  
  if Iz <= Nz && IF <= NF
    ind = Glob[ID,IF]
    rS = sqrt(X[ID,1,1,Iz,IF]^2 + X[ID,1,2,Iz,IF]^2 + X[ID,1,3,Iz,IF]^2)
    rE = sqrt(X[ID,end,1,Iz,IF]^2 + X[ID,end,2,Iz,IF]^2 + X[ID,end,3,Iz,IF]^2)
    dz[Iz,ind] = rE - rS
    zP[Iz,ind] = eltype(dz)(0.5) * (rE + rS)  - Rad
  end
end

# Cartesian grids: xS = (x, y) of the lowest node of the column
function MetricLowerBoundary!(backend,Metric,FE::DGElement,Grid,NumberThreadGPU,::Grids.CartesianGrid)
  XH = Array(Metric.X)
  GlobH = Array(FE.Glob)
  xSH = zeros(eltype(XH),size(Metric.xS))
  for IF in axes(GlobH,2), ID in axes(GlobH,1)
    xSH[1,GlobH[ID,IF]] = XH[ID,1,1,1,IF]
    xSH[2,GlobH[ID,IF]] = XH[ID,1,2,1,IF]
  end
  copyto!(Metric.xS,xSH)
end  

function MetricLowerBoundary!(backend,Metric,FE::DGElement,Grid,NumberThreadGPU,::Grids.SphericalGrid)
  DoF = FE.DoF
  NF = Grid.NumFaces
  NFG = min(div(NumberThreadGPU,DoF),NF)
  group = (DoF, NFG)
  ndrange = (DoF, NF)
  KMetricLowerBoundaryKernel! = MetricLowerBoundaryDGKernel!(backend,group)
  KMetricLowerBoundaryKernel!(Metric.xS,Metric.X,FE.Glob,ndrange=ndrange)
end  


@kernel inbounds = true function MetricLowerBoundaryDGKernel!(xS,@Const(X),@Const(Glob))

  ID,IF = @index(Global, NTuple)

  NF = @uniform @ndrange()[2]

  if IF <= NF
    ind = Glob[ID,IF]
    x = X[ID,1,1,1,IF]
    y = X[ID,1,2,1,IF]
    z = X[ID,1,3,1,IF]
    lon,lat,_ = Grids.cart2sphere(x,y,z)
    xS[1,ind] = lon
    xS[2,ind] = lat
  end
end

function EdgeFace!(backend,Grid)
  NE = Grid.NumEdges
  EFCPU = zeros(Int,2,NE)
  FECPU = zeros(Int,2,NE)
  for iE = 1 : NE
    EFCPU[:,iE] = Grid.Edges[iE].F
    FECPU[:,iE] = Grid.Edges[iE].FE
  end
  Grid.EF = KernelAbstractions.zeros(backend,Int,2,NE)
  Grid.FE = KernelAbstractions.zeros(backend,Int,2,NE)
  copyto!(Grid.EF,EFCPU)
  copyto!(Grid.FE,FECPU)
end  

function MassMatrix!(backend,FT,Metric,FE::CGElement,Exchange,NumberThreadGPU)
  N = FE.OrdPoly + 1
  DoF = FE.DoF
  NumG = FE.NumG
  w = FE.w
  J = Metric.J
  Glob = FE.Glob
  Nz = size(J,3)
  NF = size(Glob,2)
  Metric.M = KernelAbstractions.zeros(backend,FT,Nz,NumG,2)
  Metric.MMass = KernelAbstractions.zeros(backend,FT,Nz,NumG)
  M = Metric.M
  MMass = Metric.MMass

  M .= FT(0)
  MMass .= FT(0)


  NzG = min(div(NumberThreadGPU,N*N),Nz)
  group = (N, N, NzG, 1)
  ndrange = (N, N, Nz, NF)

  KMassCGKernel! = MassCGKernel!(backend,group)
  KMassCGKernel!(M,MMass,J,w,Glob,ndrange=ndrange)
  KernelAbstractions.synchronize(backend)

  @views Parallels.ExchangeData!(M[:,:,1],Exchange)
  @views Parallels.ExchangeData!(M[:,:,2],Exchange)
  Parallels.ExchangeData!(MMass,Exchange)

  # face areas of the layer interfaces, assembled like M: the vertical fluxes of the boundary
  # layer (diffusion, surface fluxes) are flux * AreaV / (M[:,:,1] + M[:,:,2]) like the vertical
  # transport fluxes (for a flat layer AreaV / M = 1 / dz)
  Metric.AreaV = KernelAbstractions.zeros(backend,FT,Nz+1,NumG)
  KAreaVCGKernel! = AreaVCGKernel!(backend,group)
  KAreaVCGKernel!(Metric.AreaV,Metric.dXdxI,Glob,ndrange=ndrange)
  KernelAbstractions.synchronize(backend)
  Parallels.ExchangeData!(Metric.AreaV,Exchange)
end

# |J grad xi_3| at the bottom (k = 1) and top (k = 2) of the layer, the interior interfaces get
# the mean of both sides as the vertical mass flux of the transport kernels
@kernel inbounds = true function AreaVCGKernel!(AreaV,@Const(dXdxI),@Const(Glob))
  I,J,Iz,IF = @index(Global, NTuple)

  N = @uniform @groupsize()[1]
  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if Iz <= Nz && IF <= NF
    FT = eltype(AreaV)
    ID = I + (J - 1) * N
    ind = Glob[ID,IF]
    AB = sqrt(dXdxI[3,1,1,ID,Iz,IF]^2 + dXdxI[3,2,1,ID,Iz,IF]^2 + dXdxI[3,3,1,ID,Iz,IF]^2)
    AT = sqrt(dXdxI[3,1,2,ID,Iz,IF]^2 + dXdxI[3,2,2,ID,Iz,IF]^2 + dXdxI[3,3,2,ID,Iz,IF]^2)
    @atomic :monotonic AreaV[Iz,ind] += (Iz == 1 ? FT(1) : FT(0.5)) * AB
    @atomic :monotonic AreaV[Iz+1,ind] += (Iz == Nz ? FT(1) : FT(0.5)) * AT
  end
end

@kernel inbounds = true function MassCGKernel!(M,MMass,@Const(JJ),@Const(w),@Const(Glob))
  I,J,Iz,IF = @index(Global, NTuple)

  N = @uniform @groupsize()[1]
  Nz = @uniform @ndrange()[3]
  NF = @uniform @ndrange()[4]

  if Iz <= Nz && IF <= NF
    ID = I + (J - 1) * N  
    ind = Glob[ID,IF]  
    @atomic :monotonic M[Iz,ind,1] += JJ[ID,1,Iz,IF]
    @atomic :monotonic M[Iz,ind,2] += JJ[ID,2,Iz,IF]
    @atomic :monotonic MMass[Iz,ind] += eltype(M)(0.5) * (JJ[ID,1,Iz,IF] + JJ[ID,2,Iz,IF]) * w[I] * w[J]
  end  
end

@kernel inbounds = true function GridSizeSphereKernel!(zP,dz,@Const(X),@Const(Glob),Rad)

  ID,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[2]
  NF = @uniform @ndrange()[3]


  if Iz <= Nz && IF <= NF
    ind = Glob[ID,IF]
    x = eltype(X)(0.5) * (X[ID,1,1,Iz,IF] + X[ID,2,1,Iz,IF])
    y = eltype(X)(0.5) * (X[ID,1,2,Iz,IF] + X[ID,2,2,Iz,IF])
    z = eltype(X)(0.5) * (X[ID,1,3,Iz,IF] + X[ID,2,3,Iz,IF])
    r = sqrt(x * x + y * y + z * z)
    zP[Iz,ind] = max(r-Rad, eltype(X)(0))
    x = X[ID,1,1,Iz,IF]
    y = X[ID,1,2,Iz,IF]
    z = X[ID,1,3,Iz,IF]
    r1 = sqrt(x * x + y * y + z * z)
    x = X[ID,2,1,Iz,IF]
    y = X[ID,2,2,Iz,IF]
    z = X[ID,2,3,Iz,IF]
    r2 = sqrt(x * x + y * y + z * z)
    dz[Iz,ind] =  r2 - r1
  end
end

@kernel inbounds = true function GridSizeCartKernel!(zP,dz,@Const(X),@Const(Glob))

  ID,Iz,IF = @index(Global, NTuple)

  Nz = @uniform @ndrange()[2]
  NF = @uniform @ndrange()[3]


  if Iz <= Nz && IF <= NF
    ind = Glob[ID,IF]
    z1 = X[ID,1,3,Iz,IF]
    z2 = X[ID,2,3,Iz,IF]
    zP[Iz,ind] = eltype(X)(0.5) * (z1 + z2)
    dz[Iz,ind] =  z2 - z1
  end
end

@kernel inbounds = true function SurfaceNormalKernel!(FS,nS,@Const(dXdxI))

  ID,IF = @index(Global, NTuple)

  NF = @uniform @ndrange()[2]

  if IF <= NF
    FS[ID,IF] = sqrt(dXdxI[3,1,1,ID,1,IF] * dXdxI[3,1,1,ID,1,IF] +
      dXdxI[3,2,1,ID,1,IF] * dXdxI[3,2,1,ID,1,IF] +
      dXdxI[3,3,1,ID,1,IF] * dXdxI[3,3,1,ID,1,IF])
    nS[ID,1,IF] = dXdxI[3,1,1,ID,1,IF] / FS[ID,IF]
    nS[ID,2,IF] = dXdxI[3,2,1,ID,1,IF] / FS[ID,IF]
    nS[ID,3,IF] = dXdxI[3,3,1,ID,1,IF] / FS[ID,IF]
  end
end

@kernel inbounds = true function CenterJacobiansKernel!(N,JC,JCW,@Const(J),@Const(w))
  Iz,IF = @index(Global, NTuple)

  FT = eltype(JC)
  Nz = @uniform @ndrange()[1]
  if Iz <= Nz
    @views sumJ = sum(J[:,:,Iz,IF])
    for j = 1 : N
      for i = 1 : N
        ID = i + (j - 1) * N 
        JC[ID,Iz,IF] = J[ID,1,Iz,IF] + J[ID,2,Iz,IF]
        JCW[ID,Iz,IF] = JC[ID,Iz,IF] * w[i] * w[j] / sumJ
      end
    end 
  end 
end

@kernel inbounds = true function MetricLowerBoundaryKernel!(nS,xS,@Const(dXdxI),@Const(X),@Const(M),@Const(Glob))

  ID,IF = @index(Global, NTuple)

  NF = @uniform @ndrange()[2]

  if IF <= NF
    ind = Glob[ID,IF]
    @atomic :monotonic nS[1,ind] += dXdxI[3,1,1,ID,1,IF] / (M[1,ind,1] + M[1,ind,2])
    @atomic :monotonic nS[2,ind] += dXdxI[3,2,1,ID,1,IF] / (M[1,ind,1] + M[1,ind,2])
    @atomic :monotonic nS[3,ind] += dXdxI[3,3,1,ID,1,IF] / (M[1,ind,1] + M[1,ind,2])
    x = X[ID,1,1,1,IF]
    y = X[ID,1,2,1,IF]
    z = X[ID,1,3,1,IF]
    lon,lat,_ = Grids.cart2sphere(x,y,z)
    xS[1,ind] = lon
    xS[2,ind] = lat
  end
end

@kernel inbounds = true function MetricLowerBoundaryScaleKernel!(nS)

  IC, = @index(Global, NTuple)

  NumG = @uniform @ndrange()[1]

  if IC <= NumG
    fac = eltype(nS)(1) / sqrt(nS[1,IC]^2 + nS[2,IC]^2 + nS[3,IC]^2)
    nS[1,IC] *= fac
    nS[2,IC] *= fac
    nS[3,IC] *= fac
  end
end
