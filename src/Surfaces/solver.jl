function Most()

#RiB  = Grav/Tgn*((AbsT-Tgn)*(dz(iz)-z0M))/(VT*VT+Eps)
end
@inline function VertProfile(uf,z0,z,zeta,tt)
  log(z / z0) - psi(uf, zeta, tt) +
  psi(uf, z0 / z * zeta, tt)
end  

@inline function MOSTIteration(uf,z0M,z0H,z,U,theta,thetaS,zeta,Phys)
  FT = eltype(theta)
  Karm = FT(0.4)
  Pr = FT(uf.Pr)
  U2 = U^2
  Ri_b = max(min(Phys.Grav / thetaS *(theta - thetaS) * z  / U2, FT(0.2)), FT(-10.0))
  for Iter = 1 : 10
    f = Ri_b - Pr * zeta *
      VertProfile(uf, z0H, z, zeta, HeatTransport()) / 
      VertProfile(uf, z0M, z, zeta, MomentumTransport())^2 
    zetaP = zeta * (FT(1) + sqrt(eps(FT))) + flipsign(sqrt(eps(FT)), zeta)
    fP = Ri_b - Pr * zetaP *
      VertProfile(uf, z0H, z, zetaP, HeatTransport()) / 
      VertProfile(uf, z0M, z, zetaP, MomentumTransport())^2 
    df = (fP - f) /(zetaP - zeta)
    zetaNew = zeta - f/df
    if abs(zetaNew-zeta) < eps(FT)^FT(1/3)
      zeta  = zetaNew 
      break
    else
      zeta = zetaNew  
    end  
  end  

  CM = Karm^2 / (log(z/z0M) - psi(uf, zeta, MomentumTransport()))^2
  # heat profile Pr (log(z/z0H) - psi_h) / Karm, consistent with Ri_b above
  CT = Karm^2 / (log(z/z0M) - psi(uf, zeta, MomentumTransport())) /
    (Pr * (log(z/z0H) - psi(uf, zeta, HeatTransport())))
  uStar = Karm * U / VertProfile(uf, z0M, z, zeta, MomentumTransport())
  return CM, CT, uStar, zeta

end

# Roughness lengths over sea of COARE 3.5 (Edson et al. 2013, J. Phys. Oceanogr. 43, 1589-1610):
# z0M = alpha u*^2 / g + 0.11 nu / u* with the Charnock parameter alpha = 0.0017 U10N - 0.005
# (constant above U10N = 19 m/s), z0H = z0Q = min(1.6e-4, 5.8e-5 Re_r^-0.72), Re_r = u* z0M / nu
# (Fairall et al. 2003); until 2026-11-30 z0M = exp((2.7 u* - 14.4) / (u* + 1.39)) and z0H = z0M
@inline function SeaRoughness(uStar,U10N,Grav)
  FT = eltype(uStar)
  Nu = FT(1.5e-5)
  Alpha = clamp(FT(0.0017) * U10N - FT(0.005), FT(0), FT(0.0017 * 19 - 0.005))
  z0M = Alpha * uStar^2 / Grav + FT(0.11) * Nu / uStar
  z0H = min(FT(1.6e-4), FT(5.8e-5) * (uStar * z0M / Nu)^FT(-0.72))
  return z0M, z0H
end

@inline function MOSTSeaIteration(uf,z0M,z0H,z,U,theta,thetaS,zeta,uStar,Phys)
  FT = eltype(theta)
  Karm = FT(0.4)
  Pr = FT(uf.Pr)
  U2 = U^2
  Ri_b = max(min(Phys.Grav / thetaS *(theta - thetaS) * z  / U2, FT(0.2)), FT(-10.0))
  uStar = max(uStar, FT(0.01))
  z0M = max(z0M, FT(1.0e-5))
  for Iter = 1 : 10
    U10N = uStar / Karm * log(FT(10) / z0M)
    z0M, z0H = SeaRoughness(uStar,U10N,Phys.Grav)
    f = Ri_b - Pr * zeta *
      VertProfile(uf, z0H, z, zeta, HeatTransport()) / 
      VertProfile(uf, z0M, z, zeta, MomentumTransport())^2 
    zetaP = zeta * (FT(1) + sqrt(eps(FT))) + flipsign(sqrt(eps(FT)), zeta)
    fP = Ri_b - Pr * zetaP *
      VertProfile(uf, z0H, z, zetaP, HeatTransport()) / 
      VertProfile(uf, z0M, z, zetaP, MomentumTransport())^2 
    df = (fP - f) /(zetaP - zeta)
    zetaNew = zeta - f/df
    if abs(zetaNew-zeta) < eps(FT)^FT(1/3)
      zeta  = zetaNew 
      break
    else
      zeta = zetaNew  
    end  
    uStar = max(Karm * U / VertProfile(uf, z0M, z, zeta, MomentumTransport()), FT(0.01))
  end  

  CM = Karm^2 / (log(z/z0M) - psi(uf, zeta, MomentumTransport()))^2
  # heat profile Pr (log(z/z0H) - psi_h) / Karm, consistent with Ri_b above
  CT = Karm^2 / (log(z/z0M) - psi(uf, zeta, MomentumTransport())) /
    (Pr * (log(z/z0H) - psi(uf, zeta, HeatTransport())))
  uStar = Karm * U / VertProfile(uf, z0M, z, zeta, MomentumTransport())
  return CM, CT, uStar, zeta

end

function RichardIteration(z0M,z0H,dz,RiB,LandClass)
  FT = eltype(RiB)
  RiB = max(RiB,-FT(10))
  chi = RiB
  Iter = 0
  Karm = 0.4
  for Iter = 1 : 21
    @show Iter, chi  
    fchi = RiB - RiBulk(dz, z0M, z0H, chi, RiB, LandClass)
    @show fchi
    chiS = chi * (FT(1) + sqrt(eps(FT))) + flipsign(sqrt(eps(FT)), chi)
    fchiS = RiB - RiBulk(dz, z0M, z0H, chiS, RiB, LandClass)
    @show fchiS
    dfdchi = (fchiS - fchi) /(chiS - chi)
    @show fchi, dfdchi
    chiNew = chi - fchi/dfdchi
    @show chi, chiNew
    if abs(chi-chiNew) < eps(FT)^FT(1/3)
      chi  = chiNew 
      break
    elseif Iter>20
      stop
    else
      chi = chiNew  
    end  
  end
  @show Iter
  TermH = log((dz + z0M) / z0H) -      
    PsiH(chi * (FT(1) + z0M / dz), dz, z0M, z0H, RiB, LandClass) +
    PsiH(chi * z0H / dz, dz, z0M, z0H, RiB, LandClass)
  TermM = log((dz+z0M)/z0M) -       
    PsiM(chi*(FT(1) + z0M / dz), dz, z0M, z0H, RiB, LandClass) +
    PsiM(chi * z0M / dz, dz, z0M, z0H, RiB, LandClass)
  Cm = Karm * Karm / TermM / TermM
  Ch = Karm * Karm / TermM / TermH
  return Cm, Ch
end     

