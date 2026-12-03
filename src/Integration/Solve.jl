# DGSEM works with Cartesian velocity components only and does not take the
# velocity form, CGSEM gets it as the last argument.
CallFcn!(Fcn,F,U,FE::FiniteElements.DGElement,Metric,Phys,Aux,Exchange,Global,VelForm) =
  Fcn(F,U,FE,Metric,Phys,Aux,Exchange,Global)
CallFcn!(Fcn,F,U,FE::FiniteElements.CGElement,Metric,Phys,Aux,Exchange,Global,VelForm) =
  Fcn(F,U,FE,Metric,Phys,Aux,Exchange,Global,VelForm)

# Cartesian velocity frame of CGSEM: after every step the tangential velocity of the state
# is projected onto the tangent plane. The tendencies are tangential, but the rounding of the
# state update (each Cartesian component separately) has the same sign step by step in a
# nearly steady flow, so that n . uh grows linearly (2e-3 m/s in two days in Float32).
# Open lateral boundaries: the inflow values are reset after every step as well.
# Large-scale condensation as saturation adjustment (--TypeMicrophysics="Adjustment").
# DGSEM: implicit vertical diffusion step, Zhang-Shu limiter of the tracers (--HorLimit=true)
# and the saturation adjustment.
function ProjectState!(U,FE::FiniteElements.CGElement,Metric,Global)
  CGSEM.ProjectTangential!(U,Metric,Global,Global.Model.VelocityFrame)
  CGSEM.OpenBoundaryReset!(U,Global.Model.LateralBC,Global.ParallelCom.NumberThreadGPU)
  CGSEM.CondensationAdjust!(U,Metric,Global,Global.Model.Condensation)
end
function ProjectState!(U,FE::FiniteElements.DGElement,Metric,Global,Cache)
  DGSEM.VerticalDiffusionStep!(U,Cache,FE,Metric,Global)
  if Global.Model.HorLimit
    DGSEM.PositivityLimiter!(U,Metric,FE,Global)
  end
  DGSEM.CondensationAdjust!(U,Metric,FE,Global,Global.Model.Condensation)
end
ProjectState!(U,FE,Metric,Global) = nothing
ProjectState!(U,FE,Metric,Global,Cache) = ProjectState!(U,FE,Metric,Global)

CallJac!(Jac,U,fac,FE::FiniteElements.DGElement,Metric,Phys,Aux,JCache,Global,VelForm) =
  Jac(U,fac,FE,Metric,Phys,Aux,JCache,Global)
CallJac!(Jac,U,fac,FE::FiniteElements.CGElement,Metric,Phys,Aux,JCache,Global,VelForm) =
  Jac(U,fac,FE,Metric,Phys,Aux,JCache,Global,VelForm)

function Solve!(k,v,Jac,fac,DG::FiniteElements.DGElement,Metric,Global,VelForm)
  DGSEM.Solve!(k,v,Jac,fac,DG,Metric,Global)
end
function Solve!(k,v,Jac,fac,DG::FiniteElements.CGElement,Metric,Global,VelForm)
  CGSEM.Solve!(k,v,Jac,fac,DG,Metric,Global)
end
