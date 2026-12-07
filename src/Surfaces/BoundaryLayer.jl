"""
Notation:

CM Drag coefficient momentum
CT Drag coefficient temperature
CH Drag coefficient water vapor
uStar
RiBSurf surface bulk Richardson number
hBL Boundary layer height
"""
abstract type BoundaryLayerHeight end

Base.@kwdef struct BLHRichardson{FT} <: BoundaryLayerHeight 
  Ri_C::FT
end

function (::BLHRichardson)(Phys,uPos,vPos,ThPos)
  @inline function BoundaryLayerHeight(hBL,U,z)
    Theta_1 = U[1,ThPos]
    hBL = z[end]
    for iz = 2 : length(z)
      norm_uh = U[iz,uPos]^2 + U[iz,vPos]^2
      Ri = Phys.Grav * z[iz] * (U[iz,ThPos] - Theta_1) / Theta_1 / norm_uh  
      if Ri > Ri_C
        hBL = z[i]
        break
      end
    end  
    return hBL
  end
  return BoundaryLayerHeight
end

abstract type EddyKoefficient end

Base.@kwdef struct SimpleKoefficient <: EddyKoefficient end

function (profile::SimpleKoefficient)(Param,Phys,za=50.0)
  @inline function Eddy(U,Surf,p,L,LenScale)
    zA = za > 0 ? eltype(U)(za) : L
    K = Param.CE * Surf[UaPos] * zA
    if p < Param.p_pbl
      dpR = (Param.p_pbl - p) / Param.p_strato
      K = K * exp(-dpR * dpR)
    end
    return K * U[1]
  end
  return Eddy
end

# boundary-layer diffusion of Reed and Jablonowski (2012): K = C_E |v_a| z_a below p_pbl,
# decaying with exp(-((p_pbl - p) / p_strato)^2) above, p of the node, p_pbl fixed; C_E from the
# surface data. z_a = za fixed (--EddyZa, default 50 m, the same in all models and orders);
# za = 0: the length L of the caller, z_a of the discretization (CG: dz_1 / 2, DG: J_1 w_1 / A
# of the surface node, the inverse of the factor of the surface flux)
Base.@kwdef struct BulkKoefficient <: EddyKoefficient end

function (profile::BulkKoefficient)(Param,Phys,za=50.0)
  @inline function Eddy(U,Surf,p,L,LenScale)
    zA = za > 0 ? eltype(U)(za) : L
    K = Surf[CTPos] * Surf[UaPos] * zA
    if p < Param.p_pbl
      dpR = (Param.p_pbl - p) / Param.p_strato
      K = K * exp(-dpR * dpR)
    end
    return K * U[1]
  end
  return Eddy
end

# constant eddy diffusivity K [m^2/s] (test cases)
Base.@kwdef struct ConstKoefficient <: EddyKoefficient end

function (profile::ConstKoefficient)(K)
  @inline function Eddy(U,Surf,p,dz,LenScale)
    return eltype(U)(K) * U[1]
  end
  return Eddy
end

Base.@kwdef struct TkeKoefficient <: EddyKoefficient end

function (profile::TkeKoefficient)(Param,Phys,TkePos,RhoPos)
  @inline function Eddy(U,uStar,p,dz,LenScale)
    sqrTke = sqrt(max(abs(U[TkePos] / U[RhoPos]),eltype(U)(1.e-8)))
    K = Phys.Cd * U[RhoPos] * sqrTke / LenScale
    return K 
  end
  return Eddy
end  

Base.@kwdef struct FriersonKoefficient <: EddyKoefficient end

function (profile::FriersonKoefficient)(Param,Phys,RhoPos,uPos,vPos,ThPos,TS,hBL,CM,RiBSurf)
  @inline function Eddy(U,Surf,p,dz)
    FT = eltype(U)
    norm_uh = U[uPos]^2 + U[vPos]^2
    Th = U[ThPos] / U[RhoPos]
    Ri = Phys.Grav * z[iz] * (Th - Surf[TS]) / Surf[TS] / norm_uh
    zbl = Param.f_b * Surf[hBL]
    if z < zbl
      if Surf[RiBSurf] < FT(0)
        K = Phys.Karm * Surf[uStarPos] * sqrt(Surf[CM]) * z  
      else
        K = Phys.Karm * Surf[uStarPos] * sqrt(Surf[CM]) * z /
          (FT(1) + Ri / Param.Ri_C * log(z / Param.zM) / (FT(1) - Ri / Param.Ri_C))
      end    
    elseif z < hBL  
      if Surf[RiBSurf] < FT(0)
        Kb = Phys.Karm * Surf[uStarPos] * sqrt(Surf[CM]) * zbl  
      else
        Kb = Phys.Karm * Surf[uStarPos] * sqrt(Surf[CM]) * zbl /
          (FT(1) + Ri / Param.Ri_C * log(zbl / zM) / (FT(1) - Ri / Param.Ri_C))
      end    
      K = Kb * z / zbl * (FT(1) - (z - zbl) / (h - zbl))^2
    end    
    return K * U[RhoPos]
  end
  return Eddy
end  
