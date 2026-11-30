@inline function triSolve!(x,tri,b)
# Thomas algorithm, b and x used as intermediate storage
# b is destroyed after the elemination
  n = size(tri,2)
  x[1] = tri[2,1]
  for i=1:n-1
    x[i+1] = tri[2,i+1]-tri[3,i]/x[i]*tri[1,i+1]  
    b[i+1] = b[i+1]-tri[3,i]/x[i]*b[i]  
  end
  x[n] = b[n]/x[n]
  for i=n-1:-1:1
    x[i]=(b[i] - tri[1,i+1]*x[i+1])/x[i]  
  end
end

@inline function triSolve!(x,triD,SN,C,invfac,b)
# Thomas algorithm, b and x used as intermediate storage
# b is destroyed after the elemination
  n = size(triD,2)
  x[1] = SN * triD[2,1] + invfac + C 
  for i=1 : n - 1
    x[i+1] = (SN * triD[2,i+1] + invfac) -triD[3,i] / x[i] * triD[1,i+1]  
    b[i+1] = b[i+1]- SN * triD[3,i] / x[i] * b[i]  
  end
  x[n] = b[n] / x[n]
  for i = n - 1 : -1 : 1
    x[i]=(b[i] - SN * triD[1,i+1] *x[i+1]) / x[i]  
  end
end

@inline function mulUL!(tri,biU,biL)
  n = size(biL,2)
  tri[2,1] = tri[2,1] - biU[2,1]*biL[1,1] - biU[1,1]*biL[2,1]
  tri[3,1] = tri[3,1] - biU[2,2]*biL[2,1]
  for i=2:n-1
    tri[1,i] = tri[1,i] - biU[1,i-1]*biL[1,i]
    tri[2,i] = tri[2,i] - biU[2,i]*biL[1,i] - biU[1,i]*biL[2,i]
    tri[3,i] = tri[3,i] - biU[2,i+1]*biL[2,i]
  end
  tri[1,n] = tri[1,n] - biU[1,n-1]*biL[1,n]
  tri[2,n] = tri[2,n] - biU[2,n]*biL[1,n] - biU[1,n]*biL[2,n]
end

@inline function mulbiUv!(u,biU,v)
  n = size(biU,2)
  for i=1:n
    u[i] = u[i] + biU[2,i]*v[i] + biU[1,i]*v[i+1]
  end
end

@inline function mulbiLv!(u,biL,v)
  n = size(biL,2)
  u[1] = u[1] + biL[1,1]*v[1]
  for i=2:n
    u[i] = u[i] + biL[2,i-1]*v[i-1] + biL[1,i]*v[i]
  end
  u[n+1] = u[n+1] + biL[2,n]*v[n]
end

@kernel inbounds = true function TriDiagKernel!(tri,@Const(JRhoW),@Const(JWRho),@Const(JWRhoTh),@Const(JRhoThW),fac)
  Iz,IC, = @index(Global, NTuple)
  NumG = @uniform @ndrange()[2]
  Nz = @uniform @ndrange()[1]

  invfac = eltype(tri)(1) / fac
  invfac2 = invfac / fac
  if IC <= NumG
    if Iz == 1  
      tri[1,Iz,IC] = eltype(tri)(0)
      tri[2,Iz,IC] = invfac2  - JWRho[2,Iz,IC] * JRhoW[1,Iz,IC] - JWRho[1,Iz,IC] * JRhoW[2,Iz,IC] -
        JWRhoTh[2,Iz,IC] * JRhoThW[1,Iz,IC] - JWRhoTh[1,Iz,IC] * JRhoThW[2,Iz,IC]
      tri[3,Iz,IC] = - JWRho[2,Iz+1,IC] * JRhoW[2,Iz,IC] -
        JWRhoTh[2,Iz+1,IC] * JRhoThW[2,Iz,IC]
    elseif Iz == Nz  
      tri[1,Iz,IC] = - JWRho[1,Iz-1,IC] * JRhoW[1,Iz,IC] -
        JWRhoTh[1,Iz-1,IC] * JRhoThW[1,Iz,IC]
      tri[2,Iz,IC] = invfac2 - JWRho[2,Iz,IC] * JRhoW[1,Iz,IC] - JWRho[1,Iz,IC] * JRhoW[2,Iz,IC] -
        JWRhoTh[2,Iz,IC] * JRhoThW[1,Iz,IC] - JWRhoTh[1,Iz,IC] * JRhoThW[2,Iz,IC]
      tri[3,Iz,IC] = eltype(tri)(0)
    else  
      tri[1,Iz,IC] = - JWRho[1,Iz-1,IC] * JRhoW[1,Iz,IC] -
        JWRhoTh[1,Iz-1,IC] * JRhoThW[1,Iz,IC]
      tri[2,Iz,IC] = invfac2 - JWRho[2,Iz,IC] * JRhoW[1,Iz,IC] - JWRho[1,Iz,IC] * JRhoW[2,Iz,IC] -
       JWRhoTh[2,Iz,IC] * JRhoThW[1,Iz,IC] - JWRhoTh[1,Iz,IC] * JRhoThW[2,Iz,IC]
      tri[3,Iz,IC] = - JWRho[2,Iz+1,IC] * JRhoW[2,Iz,IC] -
        JWRhoTh[2,Iz+1,IC] * JRhoThW[2,Iz,IC]
    end  
  end
end

@kernel inbounds = true function SchurSolveFKernel!(k,v,@Const(JWRho),@Const(JWRhoTh),fac)
  Iz,IC, = @index(Global, NTuple)
  NumG = @uniform @ndrange()[2]
  Nz = @uniform @ndrange()[1]
  if IC <= NumG
    if Iz < Nz
      v[1,Iz,IC,4] = v[1,Iz,IC,4] / fac + JWRho[2,Iz,IC] * v[1,Iz,IC,1] +
        JWRho[1,Iz,IC] * v[1,Iz+1,IC,1] +
        JWRhoTh[2,Iz,IC] * v[1,Iz,IC,5] + JWRhoTh[1,Iz,IC] * v[1,Iz+1,IC,5]          
    else
      k[1,Iz,IC,4] = 0
    end    
  end  
end

@kernel inbounds = true function SchurSolveBKernel!(NumVTr,NumV,NumTr,k,v,@Const(JRhoW),@Const(JRhoThW),
  @Const(JTrW),fac)
  Iz,IC, = @index(Global, NTuple)
  NumG = @uniform @ndrange()[2]
  Nz = @uniform @ndrange()[1]

  if IC <= NumG
    if Iz == 1
      v[1,Iz,IC,1] += JRhoW[1,Iz,IC] * k[1,Iz,IC,4] 
      v[1,Iz,IC,5] += JRhoThW[1,Iz,IC] * k[1,Iz,IC,4] 
    elseif Iz == Nz  
      v[1,Iz,IC,1] += JRhoW[2,Iz-1,IC] * k[1,Iz-1,IC,4] 
      v[1,Iz,IC,5] += JRhoThW[2,Iz-1,IC] * k[1,Iz-1,IC,4] 
    else    
      v[1,Iz,IC,1] += JRhoW[1,Iz,IC] * k[1,Iz,IC,4] + JRhoW[2,Iz-1,IC] *  k[1,Iz-1,IC,4] 
      v[1,Iz,IC,5] += JRhoThW[1,Iz,IC] * k[1,Iz,IC,4] + JRhoThW[2,Iz-1,IC] *  k[1,Iz-1,IC,4] 
    end  
    k[1,Iz,IC,1] = fac * v[1,Iz,IC,1]
    k[1,Iz,IC,2] = fac * v[1,Iz,IC,2]
    k[1,Iz,IC,3] = fac * v[1,Iz,IC,3]
    k[1,Iz,IC,5] = fac * v[1,Iz,IC,5]
    for iT = 1 : NumTr
      if Iz == 1
        v[1,Iz,IC,NumV+iT] += JTrW[1,Iz,IC,iT] * k[1,Iz,IC,4]
      elseif Iz == Nz
        v[1,Iz,IC,NumV+iT] += JTrW[2,Iz-1,IC,iT] * k[1,Iz-1,IC,4]
      else
        v[1,Iz,IC,NumV+iT] += JTrW[1,Iz,IC,iT] * k[1,Iz,IC,4] + JTrW[2,Iz-1,IC,iT] * k[1,Iz-1,IC,4]
      end
    end
    for iT = 6 : NumVTr
      k[1,Iz,IC,iT] = fac * v[1,Iz,IC,iT]
    end
  end
end

@kernel inbounds = true function SchurSolveTriKernel!(::Val{Nz},k,@Const(v),@Const(tri)) where {Nz}
  IG,   = @index(Local, NTuple)
  IC, = @index(Global, NTuple)

  TilesDim = @uniform @groupsize()[1]
  NumG = @uniform @ndrange()[1]

  triCol = @localmem eltype(v) (3,Nz,TilesDim)
  vCol = @localmem eltype(v) (Nz,TilesDim)
  kCol = @localmem eltype(v) (Nz,TilesDim)

  if IC <= NumG
    @. @views triCol[:,:,IG] = tri[:,:,IC]
    @. @views vCol[:,IG] = v[1,:,IC]
  end
  if IC <= NumG
    @views triSolve!(kCol[:,IG],triCol[:,:,IG],vCol[:,IG])
  end
  if IC <= NumG
    @. @views k[1,:,IC] = kCol[:,IG]
  end
end

# Implicit vertical diffusion of the listed variables, one thread per column:
# (invfac I + D) x = v, v <- invfac x. D is JDiffMom for u and v (plus the surface drag JDrag
# in the lowest row), JDiff for the density-weighted scalars, plus the TKE sinks JDiss for TKE.
# The LU factors (sub-diagonal a, c and 1/m) are computed only when the matrix changes, i.e.
# once for u and v and once for the scalars; each variable then needs only the substitutions.
@kernel inbounds = true function SchurSolveDiffKernel!(::Val{Nz},NT,v,@Const(JDiff),@Const(JDiffMom),
  @Const(JDrag),@Const(JDiss),invfac,@Const(ListTracer),TkePos,Drag::Bool,Diss::Bool) where {Nz}
  IG,   = @index(Local, NTuple)
  IC, = @index(Global, NTuple)

  TilesDim = @uniform @groupsize()[1]
  NumG = @uniform @ndrange()[1]

  aCol = @localmem eltype(v) (Nz,TilesDim)
  cCol = @localmem eltype(v) (Nz,TilesDim)
  mCol = @localmem eltype(v) (Nz,TilesDim)
  bCol = @localmem eltype(v) (Nz,TilesDim)

  if IC <= NumG
    FT = eltype(v)
    PrevMom = false
    PrevTke = false
    for iT = 1 : NT
      ind = ListTracer[iT]
      Mom = ind == 2 || ind == 3
      Tke = ind == TkePos && Diss
      if iT == 1 || Mom != PrevMom || Tke || PrevTke
        # LU factors of the matrix of this variable
        Tri = Mom ? JDiffMom : JDiff
        d = invfac + Tri[2,1,IC]
        if Mom && Drag
          d += JDrag[IC]
        end
        if Tke
          d += JDiss[1,1,IC]
        end
        mInv = FT(1) / d
        mCol[1,IG] = mInv
        cCol[1,IG] = Nz > 1 ? Tri[1,2,IC] * mInv : FT(0)
        for i = 2 : Nz
          a = Tri[3,i-1,IC]
          d = invfac + Tri[2,i,IC]
          if Tke
            d += JDiss[1,i,IC]
          end
          mInv = FT(1) / (d - a * cCol[i-1,IG])
          aCol[i,IG] = a
          mCol[i,IG] = mInv
          cCol[i,IG] = i < Nz ? Tri[1,i+1,IC] * mInv : FT(0)
        end
      end
      PrevMom = Mom
      PrevTke = Tke
      # forward elimination
      b = v[1,1,IC,ind] * mCol[1,IG]
      bCol[1,IG] = b
      for i = 2 : Nz
        b = (v[1,i,IC,ind] - aCol[i,IG] * b) * mCol[i,IG]
        bCol[i,IG] = b
      end
      # back substitution
      x = bCol[Nz,IG]
      v[1,Nz,IC,ind] = invfac * x
      for i = Nz - 1 : -1 : 1
        x = bCol[i,IG] - cCol[i,IG] * x
        v[1,i,IC,ind] = invfac * x
      end
    end
  end
end

@kernel inbounds = true function SchurSolveTriDiffKernel!(::Val{Nz},NT,v,@Const(triD),
  @Const(SN),@Const(C),invfac,@Const(ListTracer)) where {Nz}
  IG,   = @index(Local, NTuple)
  IC, = @index(Global, NTuple)

  TilesDim = @uniform @groupsize()[1]
  NumG = @uniform @ndrange()[1]

  triCol = @localmem eltype(v) (3,Nz,TilesDim)
  vCol = @localmem eltype(v) (Nz,TilesDim)
  kCol = @localmem eltype(v) (Nz,TilesDim)

  if IC <= NumG
    @. @views triCol[:,:,IG] = triD[:,:,IC]
  end
  for iT = 1 : NT
    ind = ListTracer[iT]  
    if IC <= NumG
      @. @views vCol[:,IG] = v[1,:,IC,ind]
    end
    if IC <= NumG
      @views triSolve!(kCol[:,IG],triCol[:,:,IG],SN[iT],C[iT],invfac,vCol[:,IG])
    end
    if IC <= NumG
      @. @views v[1,:,IC,ind] = invfac * kCol[:,IG]
    end
  end
end

function Solve!(k,v,J,fac,CG::FiniteElements.CGElement,Metric,Global)
  backend = get_backend(k)
  FT = eltype(k)

  Nz = size(k,2)
  NumG = size(k,3)
  NumVTr = size(k,4)

  # columns per block: at most 1024 threads
  NGC = max(1, min(10, 1024 ÷ Nz))
  group = (Nz,NGC)
  ndrange = (Nz,NumG)
  groupTriDiag = (Nz-1,NGC)
  ndrangeTriDiag = (Nz-1,NumG)
  # the column solve keeps 5 Nz values per column in shared memory (48 kB per block)
  TilesTri = max(1, min(Global.ParallelCom.NumberThreadTriGPU, 49152 ÷ (5 * Nz * sizeof(eltype(v)))))
  groupTri = (TilesTri)
  ndrangeTri = (NumG)
  invfac = 1 / fac
  NTDiff = length(J.ListTracer)

  if Global.Model.JacVerticalDiffusion
    TilesDiff = max(1, min(Global.ParallelCom.NumberThreadTriGPU, 49152 ÷ (4 * Nz * sizeof(eltype(v)))))
    KSchurSolveDiffKernel! = SchurSolveDiffKernel!(backend,TilesDiff)
    KSchurSolveDiffKernel!(Val(Nz),NTDiff,v,J.JDiff,J.JDiffMom,J.JDrag,J.JDiss,invfac,
      J.ListTracer,Global.Model.TkePos,Global.Model.SurfaceFluxMom,Global.Model.Turbulence,
      ndrange=NumG)
  end

  if J.CompTri
    KTriDiagKernel! = TriDiagKernel!(backend,groupTriDiag)
    KTriDiagKernel!(J.tri,J.JRhoW,J.JWRho,J.JWRhoTh,J.JRhoThW,fac,ndrange=ndrangeTriDiag)
    J.CompTri = false
  end
  KSchurSolveFKernel! = SchurSolveFKernel!(backend,group)
  KSchurSolveFKernel!(k,v,J.JWRho,J.JWRhoTh,fac,ndrange=ndrange)
  KSchurSolveTriKernel! = SchurSolveTriKernel!(backend,groupTri)
  @views KSchurSolveTriKernel!(Val(Nz-1),k[:,1:Nz-1,:,4],v[:,1:Nz-1,:,4],J.tri,ndrange=ndrangeTri)
  KSchurSolveBKernel! = SchurSolveBKernel!(backend,group)
  KSchurSolveBKernel!(NumVTr,Global.Model.NumV,Global.Model.NumTr,k,v,J.JRhoW,J.JRhoThW,J.JTrW,fac,
    ndrange=ndrange)
end

function SchurSolve!(k,v,J,fac,Cache,Global)
#   sw=(spdiags(repmat(invfac2,n,1),0,n,n)-invfac*JWW-JWRho*JRhoW-JWRhoTh*JRhoThW)\
#     (invfac*rw+JWRho*rRho+JWRhoTh*rTh)
  n1 = size(v,1)
  n2 = size(v,2)
  n = n1 * n2
  tri = J.tri
  JWRho = J.JWRho
  JRhoW = J.JRhoW
  JWRhoTh = J.JWRhoTh
  JRhoThW=J.JRhoThW
  JTrW=J.JTrW
  JWW=J.JWW
  JDiff = J.JDiff
  JAdvC = J.JAdvC
  JAdvF = J.JAdvF
  @views CdTh = Cache.Aux2DG[:,:,1]
  @views CdTr = Cache.Aux2DG[:,:,2:end]
  NumV = Global.Model.NumV
  if size(k,3) > Global.Model.NumV
    NumTr = Global.Model.NumTr
  else
    NumTr = 0
  end  

  invfac=1/fac
  invfac2=invfac/fac

  if Global.Model.JacVerticalDiffusion && Global.Model.JacVerticalAdvection
    for in2=1:n2
      if J.CompTri
        @views @. JAdvC[2,:,in2] += invfac
        @views @. JAdvF[2,:,in2] += invfac
        @views @. JDiff[:,:,in2] += JAdvC[:,:,in2]  
      end
      JDiff[2,1,in2] += CdTh[1,in2]  
      @views rTh = v[:,in2,5]
      @views sTh = k[:,in2,5]
      @views triSolve!(sTh,JDiff[:,:,in2],rTh)
      @. rTh = invfac * sTh
      JDiff[2,1,in2] -= CdTh[1,in2] 

      @views rTh = v[:,in2,2]
      @views sTh = k[:,in2,2]
      @views triSolve!(sTh,JAdvC[:,:,in2],rTh)
      @. rTh = invfac * sTh

      @views rTh=v[:,in2,3]
      @views sTh=k[:,in2,3]
      @views triSolve!(sTh,JAdvC[:,:,in2],rTh)
      @. rTh = invfac * sTh

      @views rTh=v[1:n1-1,in2,4]
      @views sTh=k[1:n1-1,in2,4]
      @views triSolve!(sTh,JAdvF[:,:,in2],rTh)
      @. rTh = invfac * sTh
    end
    if Global.Model.Equation == "CompressibleMoist"
      for in2=1:n2
        JDiff[2,1,in2] += CdTr[1,in2,1] 
        @views rTh=v[:,in2,NumV+1]
        @views sTh=k[:,in2,NumV+1]
        @views triSolve!(sTh,JDiff[:,:,in2],rTh)
        @. rTh = invfac * sTh
        JDiff[2,1,in2] -= CdTr[1,in2,1] 
      end  
    end    
  elseif Global.Model.JacVerticalAdvection
    for in2=1:n2
      if J.CompTri
        @views @. JAdvC[2,:,in2] += invfac
        @views @. JAdvF[2,:,in2] += invfac
      end
      @views rTh = v[:,in2,1]
      @views sTh = k[:,in2,1]
      @views triSolve!(sTh,JAdvC[:,:,in2],rTh)
      @. rTh = invfac * sTh

      @views rTh = v[:,in2,5]
      @views sTh = k[:,in2,5]
      @views triSolve!(sTh,JAdvC[:,:,in2],rTh)
      @. rTh = invfac * sTh

      @views rTh = v[:,in2,2]
      @views sTh = k[:,in2,2]
      @views triSolve!(sTh,JAdvC[:,:,in2],rTh)
      @. rTh = invfac * sTh

      @views rTh=v[:,in2,3]
      @views sTh=k[:,in2,3]
      @views triSolve!(sTh,JAdvC[:,:,in2],rTh)
      @. rTh = invfac * sTh

      @views rTh=v[1:n1-1,in2,4]
      @views sTh=k[1:n1-1,in2,4]
      @views triSolve!(sTh,JAdvF[:,:,in2],rTh)
      @. rTh = invfac * sTh
    end
    if Global.Model.Equation == "CompressibleMoist"
      for in2=1:n2
        @views rTh=v[:,in2,NumV+1]
        @views sTh=k[:,in2,NumV+1]
        @views triSolve!(sTh,JAdvC[:,:,in2],rTh)
        @. rTh = invfac * sTh
      end  
    end    
  end    

  if Global.Model.Equation == "Compressible"
    for in2=1:n2
      @views rRho=v[:,in2,1]
      @views rTh=v[:,in2,5]
      @views rw=v[1:n1-1,in2,4]
      @views sw=k[1:n1-1,in2,4]
      k[n1,in2,4] = 0
      if Global.Model.Damping
        if J.CompTri
          @views @. tri[1,:,in2] = 0
          @views @. tri[2,:,in2] = invfac2  - invfac * JWW[1,:,in2]
          @views @. tri[3,:,in2] = 0
          @views mulUL!(tri[:,:,in2],JWRho[:,:,in2],JRhoW[:,:,in2])
          @views mulUL!(tri[:,:,in2],JWRhoTh[:,:,in2],JRhoThW[:,:,in2])
        end
        @. rw = invfac * rw
        @views mulbiUv!(rw,JWRho[:,:,in2],rRho)
        @views mulbiUv!(rw,JWRhoTh[:,:,in2],rTh)
        @views triSolve!(sw,tri[:,:,in2],rw)
      else
        if J.CompTri  
          @views @. tri[1,:,in2] = 0
          @views @. tri[2,:,in2] = invfac2   
          @views @. tri[3,:,in2] = 0
          @views mulUL!(tri[:,:,in2],JWRho[:,:,in2],JRhoW[:,:,in2])
          @views mulUL!(tri[:,:,in2],JWRhoTh[:,:,in2],JRhoThW[:,:,in2])
        end
        @. rw = invfac * rw
        @views mulbiUv!(rw,JWRho[:,:,in2],rRho)
        @views mulbiUv!(rw,JWRhoTh[:,:,in2],rTh)
        @views triSolve!(sw,tri[:,:,in2],rw)
      end
      @views mulbiLv!(rRho,JRhoW[:,:,in2],sw)
      @views mulbiLv!(rTh,JRhoThW[:,:,in2],sw)

      @views @. k[:,in2,1] = fac * rRho
      @views @. k[:,in2,2:3] = fac * v[:,in2,2:3]
      @views @. k[:,in2,5] = fac * rTh
      for iT = 1 : NumTr
        @views mulbiLv!(v[:,in2,5+iT],JTrW[:,:,in2,iT],sw)  
        @views @. k[:,in2,5+iT] = fac * v[:,in2,5+iT]
      end  
      if Global.Model.Damping
        @views @. sw = sw / (1.0 - invfac * JWW[1,:,in2])   
      end  
    end
  elseif Global.Model.Equation == "CompressibleMoist"
    RhoVPos = Global.Model.RhoVPos
    JWRhoV=J.JWRhoV
    for in2=1:n2
      @views rRho=v[:,in2,1]
      @views rTh=v[:,in2,5]
      @views rRhoV=v[:,in2,RhoVPos]
      @views rw=v[:,in2,4]
      @views sw=k[:,in2,4]
      invfac=1/fac
      invfac2=invfac/fac
      if Global.Model.Damping
        if J.CompTri
          @views @. tri[1,:,in2] = 0
          @views @. tri[2,:,in2] = invfac2  - invfac * JWW[1,:,in2]
          @views @. tri[3,:,in2] = 0
          @views mulUL!(tri[:,:,in2],JWRho[:,:,in2],JRhoW[:,:,in2])
          @views mulUL!(tri[:,:,in2],JWRhoTh[:,:,in2],JRhoThW[:,:,in2])
          @views mulUL!(tri[:,:,in2],JWRhoV[:,:,in2],JTrW[:,:,in2,RhoVPos])
        end
        @. rw = invfac * rw
        @views mulbiUv!(rw,JWRho[:,:,in2],rRho)
        @views mulbiUv!(rw,JWRhoV[:,:,in2],rRhoV)
        @views mulbiUv!(rw,JWRhoTh[:,:,in2],rTh)
        @views triSolve!(sw,tri[:,:,in2],rw)
      else
        if J.CompTri  
          @views @. tri[1,:,in2] = 0
          @views @. tri[2,:,in2] = invfac2   
          @views @. tri[3,:,in2] = 0
          @views mulUL!(tri[:,:,in2],JWRho[:,:,in2],JRhoW[:,:,in2])
          @views mulUL!(tri[:,:,in2],JWRhoTh[:,:,in2],JRhoThW[:,:,in2])
          @views mulUL!(tri[:,:,in2],JWRhoV[:,:,in2],JTrW[:,:,in2,RhoVPos])
        end
        @. rw = invfac * rw
        @views mulbiUv!(rw,JWRho[:,:,in2],rRho)
        @views mulbiUv!(rw,JWRhoV[:,:,in2],rRhoV)
        @views mulbiUv!(rw,JWRhoTh[:,:,in2],rTh)
        @views triSolve!(sw,tri[:,:,in2],rw)
      end
      @views mulbiLv!(rRho,JRhoW[:,:,in2],sw)
      @views mulbiLv!(rTh,JRhoThW[:,:,in2],sw)

      @views @. k[:,in2,1] = fac * rRho
      @views @. k[:,in2,2:3] = fac * v[:,in2,2:3]
      @views @. k[:,in2,5] = fac * rTh
      for iT = 1 : NumTr
        @views mulbiLv!(v[:,in2,5+iT],JTrW[:,:,in2,iT],sw)  
        @views @. k[:,in2,5+iT] = fac * v[:,in2,5+iT]
      end  
      if Global.Model.Damping
        @views @. sw = sw / (1.0 - invfac * JWW[1,:,in2])   
      end  
    end
  end
  J.CompTri=false
end


