# Physics of CGDycore.jl

*Parameterizations shared by CGSEM and DGSEM and the principles of their coupling*

The parameterizations of CGDycore.jl (surface layer, eddy diffusivity, TKE closure, moist
thermodynamics, saturation adjustment, Held–Suarez/TJ16 forcing) are functions of the modules
`Surfaces`, `Models` and `Examples`, called per column or per node by both dynamical cores. This
note describes them in continuous form, together with the rules that the coupling to a
discretization has to follow. The discretizations are described in
[CGSEMScheme.md](CGSEMScheme.md) (Section "Vertical diffusion and surface fluxes") and
[DGSEMPhysics.md](DGSEMPhysics.md). History and tests of the CGSEM boundary layer are in
[CGSEMTurbulenceSurface.md](CGSEMTurbulenceSurface.md). LaTeX version: `Physics.tex`.

## 1 What is shared and what is specific

| part | shared (module) | CGSEM | DGSEM |
|---|---|---|---|
| moist pressure law | `Models` | pressure kernel | `MoistDG` per node |
| initial state, forcing | `Examples` | per node | per node, Cartesian velocity |
| saturation adjustment | `CGSEM.CondensationState` | per node | `CondensationDGKernel!` |
| surface values, exchange coefficients | `Surfaces` | lowest layer | mean of the lowest element |
| eddy diffusivity $K$ | `Surfaces` (`Model.Eddy`) | layer interfaces | every node |
| TKE closure | `Models.TKEModel` | `TkeColumnKernel!` | `TkeDGKernel!` |
| vertical diffusion | – | finite volume, `AreaV` | LDG |
| surface fluxes | `Model.SurfaceFluxRhs` | lowest layer, `AreaV` | bottom face, `VolSurfV` |
| implicit treatment | principles of Section 6 | in the Schur solve | AMF after HDG |
| positivity | – | limiter of the transport | Zhang–Shu |

## 2 Moist thermodynamics

Prognostic variables: $\rho$, momentum, $\rho\theta$ and the tracers $\rho q_v$, $\rho q_c$
(`RhoVPos`, `RhoCPos`) and $\rho e$ (`TkePos`). With `--State=Moist`

$$
\rho_d = \rho - \rho q_v - \rho q_c,\quad R_m = R_d\rho_d + R_v\rho q_v,\quad
c_{pm} = c_{pd}\rho_d + c_{pv}\rho q_v + c_l\rho q_c,
$$

$$
\kappa_m = R_m/c_{pm},\qquad
p = \left(\frac{R_d\,\rho\theta}{p_0^{\kappa_m}}\right)^{1/(1-\kappa_m)},\qquad T = p/R_m .
$$

$\partial p/\partial(\rho\theta)$ in the Jacobians uses the dry $\kappa$ (approximate Jacobian
of the W-method only). The buoyancy terms of the closure use
$\theta_v = \theta\,(1 + (R_v/R_d - 1)q_v - q_c)$.

**Saturation adjustment** (`--TypeMicrophysics=Adjustment`), per node after every step, at
constant volume. With the deficit $a = \rho q_{vs}(T) - \rho q_v$ and its derivative with respect
to the condensed mass (`CGSEM.CondensationState`), at most five Newton steps

$$
d = \max\!\left(\frac{-a}{\partial a/\partial d},\,-C\right),\qquad
\rho \mathrel{-}= d,\quad \rho q_v \mathrel{-}= d,\quad
\rho\theta \mathrel{+}= \frac{\partial(\rho\theta)}{\partial d}\,d,\quad C \mathrel{+}= d
$$

drive $a$ to zero (full adjustment). Heating at constant volume, $\mathrm{d}T = (L - R_vT)/c_{vm}$ per
condensed mass; the condensate falls out at once. The precipitation is summed with the vertical
quadrature of the discretization, so that $\mathrm{d}W/\mathrm{d}t = E - P$ closes.

**Relaxation towards saturation** (`--TypeMicrophysics=SimpleMicrophysicsPot`,
`Models.SimpleMicrophysicsPot`), a tendency in the right-hand side of every stage, no extra
step. With $a = \rho q_{vs}(T) - \rho q_v$ and $b = \rho q_c$ the phase change is the
Fischer–Burmeister function

$$
F_{ph} = \frac{R_c}{2}\left(a + b - \sqrt{a^2 + b^2}\right),\qquad F_R = -\mathrm{Rain}\,F_{ph},
$$

$F_{ph} = 0$ exactly for $a \ge 0$, $b \ge 0$, $ab = 0$ (saturated or cloud free), rate $R_c$
(`--RelCloud`), fall-out fraction `--Rain`. With Rain = 1 the condensate leaves at once,
$b = 0$ and $F_{ph} = R_c\min(a,0)$: supersaturation relaxes towards saturation, nothing happens
in subsaturated air. Tendencies $\rho q_v \mathrel{+}= F_{ph}$, $\rho q_c \mathrel{+}= -F_{ph} - F_R$,
$\rho \mathrel{+}= -F_R$, $\rho\theta$ from the moist pressure law (heating at constant volume).
Explicit; with the latent heat feedback $a$ decays with
$\lambda \approx R_c\,(1 + (L/c_p)\,\partial q_s/\partial T)$, several times $R_c$ in warm air
($R_c = 3.3\cdot10^{-3}$ s$^{-1}$ gave $\lambda\Delta t = 2.1$ in the CGSEM TJ16 runs, $10^{-3}$
was stable).
The precipitation is $P = \mathrm{Rain}\,R_c\int\max(-a,0)\,\mathrm{d}z$.

## 3 Initial states and forcing

- `HeldSuarezMoistSphere`: TJ16 (Thatcher and Jablonowski 2016): balanced initial state,
  Newtonian relaxation of $T$, Rayleigh friction below $\sigma_b = 0.7$ (`Friction=false`, in
  `DriverDG` with `--SurfaceFluxMom`), SST
  $T_s = \Delta T_s\exp(-\varphi^2/(2\Delta\varphi^2)) + T_{s,\min}$ (29 K, 271 K, 26°),
  saturated surface humidity (`HeldSuarezMoistSurface`). The default $T_{0P} = 240$ K puts
  cold air over the 271 K SST at the poles (polar spin-up of the lowest node with surface
  fluxes); the aquaplanet tests use `CGPARAM="T0E=299,T0P=270"` (surface air at most 1 K
  below the SST, still balanced), see [DGSEMPhysics.md](DGSEMPhysics.md), Sections 4 and 14.
- `HeldSuarezMoistCart`: the same physics in a doubly periodic $f$-plane box
  ($L_x = L_y = 2\cdot10^7$ m, $f_0 = 1.03\cdot10^{-4}$ s⁻¹) with the latitude
  $\varphi(y) = \pi/2 - |\pi y/L_y - \pi/2|$ in the forcing and the SST
  (`HeldSuarezMoistCartSurface`). Initial atmosphere close to the surface: surface air
  $T_s(\varphi) - 1$ K, lapse rate 6.5 K/km down to 210 K, isothermal above, hydrostatic, a wind
  bump at $(L_x/4, L_y/4)$, TJ16 humidity. A start far from the SST produced violent initial
  convection.
- `ColumnCart` / `ColumnThetaCart`: resting column in a small periodic box, the latter with a
  Gaussian $\theta$ perturbation (`ThAmp`, `zTh`, `sigmaTh`) and a warm surface
  (`TSurf` = 305 K): diffusion, surface heating and the implicit solvers on uniform and
  stretched grids.
- `RotorCart`: mountain-wave rotors after Doyle and Durran (2002), MOST, TKE, free slip upstream
  (`DragFac`).

Forcing and sponge are evaluated per node. Profiles return spherical velocity components; a
discretization with Cartesian components must request them in Cartesian form
(`Cartesian=true`).

## 4 Surface layer

`Model.SurfaceValues` gives $T_s$ and $\rho_{vs}$ per column (`SurfaceData`).
`Model.SurfaceFluxValues` gives the exchange coefficients from the state at the exchange height
$z_a$ (tangential wind speed $U_a \ge 0.1$ m/s, optionally $U_a = (|\mathbf v_t|^2+u_g^2)^{1/2}$
with gustiness $u_g$):

- `--SurfaceScheme=Bulk`: $C_M = C_T = C_H = C_E$ (`--BulkCE`), Reed and Jablonowski (2012).
- `--SurfaceScheme=MOST`: Monin–Obukhov with Businger et al. (1971) ($a = 4.7$, Pr = 0.74).
  $Ri_b = g z_a(\theta_a - \theta_s)/(\theta_s U_a^2)$, clipped to $[-10, 0.2]$, is inverted
  for $\zeta = z_a/L$ by Newton iteration;
  $C_M = \kappa^2/(\ln(z_a/z_{0m}) - \psi_m)^2$,
  $C_T = C_H = \kappa^2/(\mathrm{Pr}\,(\ln(z_a/z_{0m}) - \psi_m)(\ln(z_a/z_{0h}) - \psi_h))$,
  $u_* = \sqrt{C_M}\,U_a$, $\theta_s = T_s(p_0/p_s)^\kappa$, $p_s = p_a + \rho_a g z_a$.
  Over sea (`--LandClass=2`) $z_0$ follows from $u_*$ (Charnock type).

Upward surface fluxes:

$$
F_S^{\rho\mathbf v} = -f_D\,C_M U_a\,(\rho\mathbf v)_t,\qquad
F_S^{\rho\theta} \leftarrow -C_T U_a\,(\theta_a - \theta_s),\qquad
F_S^{\rho q_v} = -C_H U_a\,(\rho q_{v,a} - \rho_{vs}),
$$

$f_D$ = `DragFac` (0 for free slip). The flux of $\rho\theta$ includes the change of $\theta$ by
the evaporated vapour; the mass flux equals the vapour flux. `Model.SurfaceFluxRhs` returns the
fluxes divided by the thickness of the exchange layer; both cores multiply by it again.

## 5 Eddy diffusivity and TKE closure

`Model.Eddy(U,Surf,p,dz,l)` returns $\rho K$ for the height $z = dz/2$:

- `ConstKoefficient`: constant $K$ (`--KConst`).
- `BulkKoefficient`: $K = C_T U_a z$, decaying with $\exp(-((p_{pbl}-p)/p_{strato})^2)$ above
  $p_{pbl}$ = 850 hPa (Reed and Jablonowski 2012), evaluated at the height of the point of the
  discretization (layer interface in CGSEM, node in DGSEM).
- `SimpleKoefficient`: as `Bulk` with the constant $C_E$.
- `--Turbulence=true`: TKE closure.

**TKE closure** (`Models.TKEModel`, Mellor–Yamada level 2.5 constants):

$$
l = \frac{\kappa z}{1 + \kappa z/\lambda},\ \ l \le c_r\sqrt{e/N^2}\ (N^2>0),\ \ l\ge l_{\min},\qquad
K = C_m\,l\sqrt e,\qquad \varepsilon = C_\varepsilon\,e^{3/2}/l,
$$

$$
\frac{\partial(\rho e)}{\partial t} = \ldots + \rho K\,(S^2 - N^2) - \rho\,\varepsilon,\qquad
S^2 = |\partial_z\mathbf v_t|^2,\quad N^2 = \frac{g}{\theta_v}\partial_z\theta_v,
$$

$C_m = 0.554$, $C_\varepsilon = C_m^3$ (neutral surface layer: $K = \kappa u_* z$,
$e = u_*^2/C_m^2$), $c_r = 0.75$, $\lambda$ = `--MixingLength`, $e \ge 10^{-4}$ in the
coefficients. Surface production $u_*^3/(\kappa z_a)$ plus the buoyancy flux
$g\,(\overline{w'\theta'}/T_a + (R_v/R_d-1)\overline{w'q_v'})$.

**Sinks linear in $\rho e$.** The coefficients use $e = \max(\rho e/\rho, e_{\min})$, but the
sinks must vanish with $\rho e$. DGSEM uses

$$
\frac{\partial(\rho e)}{\partial t} \mathrel{+}= \rho K\,(S^2 + \max(-N^2,0)) - r\,\rho e,\qquad
r = \frac{\varepsilon + K\max(N^2,0)}{e},
$$

with $r$ on the diagonal of the implicit solve. Sinks at the clamped $e_{\min}$ drove whole DG
elements to $\rho e < 0$ in the rotor case. CGSEM still uses $\rho(K(S^2-N^2) - \varepsilon)$
with $\partial\varepsilon/\partial e$ on the diagonal; the linear form can be taken over
unchanged.

## 6 Principles of the coupling to a discretization

1. **Flux form.** The vertical diffusion of $\phi = U/\rho$,
   $\partial(\rho\phi)/\partial t = A^{-1}\partial_z(A\,\rho K\,\partial_z\phi)$ ($A$ the
   horizontal area), is written as face fluxes times face area, added to the right-hand side
   before the division by the (lumped) mass matrix, like the Riemann fluxes of DG or the
   vertical transport fluxes of CGSEM. Interior fluxes telescope.
2. **Surface flux as a boundary flux**: transfer velocity ($C U_a$ or $u_*$) times the
   difference to the surface value times the bottom face area, divided by the mass matrix
   later; not a volume source.
3. **Implicit only where necessary, inside the Rosenbrock stages.** Vertical diffusion, the
   surface coupling and the TKE sinks enter the approximate Jacobian of the W-method; there is
   no separate (split) diffusion step. Vertical advection stays explicit unless a test shows
   that it limits the time step.
4. **Conservation of the approximate Jacobian**: $\mathbf 1^T M\tilde J = 0$ (apart from real
   sources), so the stage solve keeps the column integrals. If vertical advection is ever
   implicit, it is combined with the diffusion into one transport matrix (upwind advection plus
   diffusion, ASAM).
5. **Dependence on $\rho$.** For $\phi = U/\rho$

   $$
   J_D\,\delta U = L\,R^{-1}(\delta U - \phi\,\delta\rho),\qquad R = \mathrm{diag}(\rho).
   $$

   The term $-\phi\,\delta\rho$ is as stiff as $L$. With $J_D = LR^{-1}$ ($\rho$ frozen) a 1D
   finite-difference model ($\rho'$, $(\rho\theta)'$, $w$, stretched from 10 m,
   $K$ = 10 m²/s, SSP-Knoth) has the spectral radius 26 at $\Delta t$ = 30 s and $4\cdot10^4$ at
   300 s; with the full $J_D$ it is below 1, also in the factorized (AMF) form. With $k_\rho$
   known:
   $(R - \gamma\Delta t\,L)\,y = k - \phi\,k_\rho$, $k \leftarrow R\,y + \phi\,k_\rho$.
   DGSEM uses this; the CGSEM `JDiff` still freezes $\rho$.

## 7 Tests

- Columns (`ColumnDiffusion`, `ColumnTKE`, `ColumnThetaCart`): analytic diffusion, neutral log
  layer, heated surface, uniform and stretched grids, implicit against explicit.
- Cartesian box `HeldSuarezMoistCart`: full boundary layer without the sphere, Mac-sized.
- TJ16 aquaplanet on the cubed sphere: the main target.
- Rotor case with terrain (side project).

Order: first uniform vertical grids with all physics, then stretched grids (lowest element
about 100 m, lowest node spacing 20–30 m in the applications).

## References

- J. A. Businger et al., Flux-profile relationships in the atmospheric surface layer,
  J. Atmos. Sci. 28, 181–189 (1971).
- J. D. Doyle, D. R. Durran, The dynamics of mountain-wave-induced rotors, J. Atmos. Sci. 59,
  186–201 (2002).
- G. L. Mellor, T. Yamada, Development of a turbulence closure model for geophysical fluid
  problems, Rev. Geophys. 20, 851–875 (1982).
- K. A. Reed, C. Jablonowski, Idealized tropical cyclone simulations of intermediate complexity,
  J. Adv. Model. Earth Syst. 4, M04001 (2012).
- T. Thatcher, C. Jablonowski, A moist aquaplanet variant of the Held–Suarez test, Geosci. Model
  Dev. 9, 1263–1292 (2016).
