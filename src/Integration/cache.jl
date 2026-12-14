function CacheJac(backend,FT,M,nz,Model,FE::FiniteElements.DGElement)
  JCache = DGSEM.JacHEVI(backend,FT,M,nz,FE,Model.HEVISolver,Model.NumTr)
  # HDG has the tracers in its vertical solve, the other solvers get them by the wrapper
  if Model.NumTr > 0 && !(JCache isa DGSEM.JacHDG)
    JCache = DGSEM.JacTracer(backend,FT,M,nz,FE,JCache,Model.NumTr)
  end
  # vertical diffusion as a second factor after the solve of the dynamics (AMF)
  if Model.VerticalDiffusion || Model.VerticalDiffusionMom || Model.ImplicitVerticalAdvection
    JCache = DGSEM.JacDiff(backend,FT,M,nz,FE,JCache,Model.NumV + Model.NumTr)
  end
  return JCache
end
function CacheJac(backend,FT,M,nz,Model,FE::FiniteElements.CGElement)
  JCache = CGSEM.JStruct{FT}(backend,FE.NumG,nz,Model.NumTr,Model.TkePos)
end
function CacheAuxStruct(backend,FT,FE::FiniteElements.CGElement,M,nz,Model,Grid)
  CGSEM.CacheAuxStruct(backend,FT,FE::FiniteElements.CGElement,M,nz,Model,Grid)
end
function CacheAuxStruct(backend,FT,FE::FiniteElements.DGElement,M,nz,Model,Grid)
  DGSEM.CacheAuxStruct(backend,FT,FE::FiniteElements.DGElement,M,nz,Model,Grid)
end
