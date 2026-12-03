# Moist physics in the discontinuous Galerkin spectral element dynamical core of CGDycore.jl (`src/DGSEM`)

*Tracers, moist thermodynamics, surface fluxes, vertical diffusion and positivity*

Summary of the implementation

*Converted from `DGSEMPhysics.tex`; the PDF is the reference for layout.*

**Abstract.** This note describes how the physics of the continuous Galerkin core
(`CGSEM`) has been carried over to the discontinuous Galerkin spectral
element core (`DGSEM`) of CGDycore.jl. The dynamics is the
conservative split form with the Kennedy–Gruber two-point flux, the LMARS
interface flux and the HDG (hybridized) vertical implicit solve inside a
Rosenbrock W-method. New are tracers in all parts of the dynamics, the
moist pressure law, the Held–Suarez/TJ16 moist forcing, saturation
adjustment, a surface layer that uses the bulk and Monin–Obukhov routines
of CGSEM, a local DG (LDG) vertical diffusion with the surface fluxes as
boundary fluxes at the bottom face, its implicit treatment either as a
separate step or as a second factor of the Rosenbrock stage matrix
(approximate matrix factorization, AMF), and a Zhang–Shu positivity limiter
for the tracers. The physical parameterizations themselves are the functions
of CGSEM; only their coupling to the DG discretization is new.

## 1 Overview and order of operations

The prognostic variables at the nodes of an element are
$\rho$, the Cartesian momentum $\rho\mathbf{v} = (\rho u_1,\rho u_2,\rho u_3)$,
$\rho\theta$ and the tracer densities $\rho q_i$ (positions $6,\dots,NV$,
$NV$ = `NumV` + `NumTr`; for the moist cases $q_v$ at
`RhoVPos` = 6 and $q_c$ at `RhoCPos` = 7). In the vertical each
element has $M$ Gauss–Lobatto–Legendre (GLL) nodes $\xi_k\in[-1,1]$ with
weights $w_k$, the element height is $h$ and $J_k$ is the Jacobian of the
element mapping at the node (it contains the factor $h/2$). The mass of a
quantity $U$ in a column is $\sum_{\text{elements}}\sum_k w_k J_k U_k$ times
the horizontal weights.

One time step with the Rosenbrock method (`TimeStepper.jl`,
`Rosenbrock.jl`) consists of

1. per stage the right-hand side `FcnSplit!` (`DGSEM/Fcn.jl`):
   pressure and temperature from the moist pressure law, volume and interface
   fluxes of all variables including the tracers, forcing (Held–Suarez/TJ16),
   sponge layer, and `SurfaceDG!` (surface data, eddy coefficients,
   surface fluxes, and with `--JacVerticalDiffusion` the vertical diffusion);
2. per stage the linear solve with the approximate Jacobian: the HDG
   vertical solve including the tracers, then, with
   `--JacVerticalDiffusion`, the column solve of the vertical diffusion
   (Section 9.2);
3. after the step `ProjectState!` (`Integration/Solve.jl`):
   1. the implicit vertical diffusion step if the diffusion is not part of
      the Rosenbrock stages (process splitting, Section 9.1),
   2. the Zhang–Shu limiter of the tracers (`--HorLimit=true`),
   3. the saturation adjustment (`--TypeMicrophysics=Adjustment`).

## 2 Tracers in the dynamics

### 2.1 Volume flux

In the split form every pair of nodes $(L,R)$ on a line of the element
exchanges a two-point flux. For the tracers it is the density flux times the
arithmetic mean of the mixing ratio (`TracerFlux` in `VolumeFlux.jl`),

$$
F^{\rho q_i}_{LR} = F^{\rho}_{LR}\,\tfrac12\,(q_{i,L} + q_{i,R}),
$$

exactly as $\rho\theta$ is treated in `KennedyGruberGrav`. A tracer
with $q_i = 1$ reproduces the density flux, so a constant mixing ratio is
preserved, and $q_i = \theta$ gives the flux of $\rho\theta$. The flux
functions return the five dynamic components, `TracerFlux` appends the
tracers (the antisymmetric part of the density flux is zero). For the
vector-invariant form the primitive variable of all components from
position 5 on is $U/\rho$.

### 2.2 Interface flux

After the Riemann solver for the dynamic variables (LMARS) the tracer flux
at a face is the density flux times the upwind mixing ratio
(`RiemannTracer!` in `RiemannNonLin.jl`),

$$
F^{\rho q_i} = F^{\rho}\, q_{i,\text{upwind}},\qquad
q_{i,\text{upwind}} = q_{i,L}\ \text{if}\ F^\rho > 0,\ \text{else}\ q_{i,R}.
$$

The horizontal interface fluxes are accumulated without atomics in the slot
array `FC`, which now has $NV$ instead of `NumV` components.

### 2.3 Vertical implicit solve

In the HDG solve (`JacHDG.jl`) the vertical flux of $\rho q_i$ is
linearized as $q_i$ times the vertical mass flux, with $q_i$ frozen at the
state of the Jacobian. The tracer rows are therefore those of $\rho\theta$
with $\theta$ replaced by $q_i$: the face corrections and the vertical flux
divergence of the solved momentum $r_3$ are applied after the Schur solve,
the tracers do not feed back into the Schur complement. For the other
vertical solvers (`TwoSidedSplit`, `OneSided`) the wrapper
`JacTracer` (`JacCommon.jl`) gives the same result in closed form,

$$
k_{q_i} = \gamma\Delta t\, v_{q_i} + q_i\,(k_\rho - \gamma\Delta t\, v_\rho),
$$

so that a tracer with constant $q_i$ remains $q_i\rho$ (as in the vertical
Schur solve of CGSEM).

## 3 Moist pressure law

With `--State=Moist` the pressure kernel uses `Models.MoistDG`,
the pressure law of the moist CGSEM model,

$$
\begin{aligned}
\rho_d &= \rho - \rho q_v - \rho q_c,\qquad
R_m = R_d\rho_d + R_v\rho q_v,\qquad
c_{pm} = c_{pd}\rho_d + c_{pv}\rho q_v + c_l\rho q_c,\\
\kappa_m &= R_m/c_{pm},\qquad
p = \left(\frac{R_d\,\rho\theta}{p_0^{\kappa_m}}\right)^{1/(1-\kappa_m)},\qquad
T = p/R_m .
\end{aligned}
$$

The temperature is stored in the auxiliary field `TAuxPos` for the
forcing, the surface and the diagnostics. The derivative
$\partial p/\partial(\rho\theta)$ in the Jacobian uses the dry $\kappa$,
as in CGSEM; this only changes the approximate Jacobian of the W-method.

## 4 Initial state and forcing

The DG initial conditions take the velocity components 2:4 of the profile
function as Cartesian components. The moist Held–Suarez/TJ16 profile
(`HeldSuarezMoistExample`) therefore returns
$\mathbf{v}$ = `VelSphere2Cart`$(u,v,w)$ when called with
`Cartesian=true`; the DG driver uses this form. Returning the
spherical components $(u,v,w)$ instead was the cause of all early
instabilities of the moist DG runs (a spurious initial flow with large
vertical velocities). DG uses the deep-atmosphere geometry, so the balanced
initial state is the deep one (`Param.Deep=true`).

The forcing of TJ16 (Thatcher and Jablonowski 2016) and the sponge layer
are the functions of CGSEM, evaluated per node. The sponge kernel passes
views of $F$ and $U$ to the damping function instead of private arrays,
which is required on Metal.

## 5 Saturation adjustment

After every step each node is adjusted at constant volume with the routine
of CGSEM (`CondensationDGKernel!` in `DGSEM/Condensation.jl`).
With the saturation deficit $a = \rho q_{vs}(T) - \rho q_v$ and its
derivative with respect to the condensed mass from
`CGSEM.CondensationState`, at most five Newton steps

$$
d = \max\!\left(\frac{a_T - a}{\partial a/\partial d},\,-C\right),\qquad
\rho \mathrel{-}= d,\quad \rho q_v \mathrel{-}= d,\quad
\rho\theta \mathrel{+}= \frac{\partial(\rho\theta)}{\partial d}\,d,\quad
C \mathrel{+}= d
$$

drive $a$ to the target $a_T = (1-f)\,a$ with $f = \Delta t/\tau_R$
($f=1$ for $\tau_R\le\Delta t$). The heating is at constant volume,
$\mathrm{d}T = (L - R_vT)/c_{vm}$ per condensed mass. The condensate falls out at
once. The column precipitation adds the condensed mass with the vertical
quadrature weights, $P = \sum_{\text{elements}}\sum_k C_k\,w_k h/2$, so that
the water budget $\mathrm{d}W/\mathrm{d}t = E - P$ closes with the same quadrature as
the tracer mass.

## 6 Surface layer

The lowest element plays the role of the lowest CGSEM layer
(`SurfaceDGKernel!` in `DGSEM/BoundaryLayer.jl`). Its mass
weighted mean

$$
\bar U = \frac{1}{V}\sum_k w_k J_k U_k,\qquad V = \sum_k w_k J_k,
$$

with the velocity rotated to the local (east, north) components on the
sphere and in Cartesian components on Cartesian grids, is the input of the
CGSEM routines:

- `Model.SurfaceValues` (sea surface temperature and saturation
  humidity of TJ16, or the default surface),
- `Model.SurfaceFluxValues` at the height $z_a = h_1/2$ (bulk
  coefficients with `--SurfaceScheme=Bulk`, Monin–Obukhov with
  `MOST`; sea roughness after COARE 3.5), which stores
  $C_M$, $C_T$, $C_H$ and $|\mathbf{v}_a|$ in `SurfaceData`,
- `Model.Eddy` for $\rho K$ at every node (constant, bulk or
  simple coefficient), stored in `KV`.

The exchange point is the element mean at $z_a = h_1/2$, away from the
wall; Section 12 discusses this choice. The surface normal
$\mathbf{n}_S$ is $(0,0,1)$ in the local frame on the sphere and the unit
normal of the bottom face (`NVV`, the terrain normal) on Cartesian
grids; the wind speed $|\mathbf{v}_a|$ is the tangential part with respect to
$\mathbf{n}_S$.

## 7 Vertical diffusion with local DG

### 7.1 Continuous form

For $\phi = U/\rho$ (the Cartesian velocity components with
`--VerticalDiffusionMom`, $\theta$ and the $q_i$ with
`--VerticalDiffusion`) the vertical diffusion is

$$
\frac{\partial(\rho\phi)}{\partial t} =
\frac{1}{A}\frac{\partial}{\partial z}\left(A\,\rho K\,\frac{\partial\phi}{\partial z}\right),
\qquad A = \frac{2J}{h},
$$

where $A$ is the area factor of the column (the horizontal area of a node,
which grows with height on the sphere).

### 7.2 Discrete operator

In each element with $c = 2/h$ and the GLL derivative matrix
$D_{ij} = \ell_j'(\xi_i)$ the LDG scheme with alternating fluxes
(`VerticalDiffusionDGKernel!`) is

$$
\begin{aligned}
g_i &= \sum_j D_{ij}\phi_j + \frac{\delta_{i1}}{w_1}\,(\phi_1 - \phi_M^{\downarrow})
\quad\text{(interior faces, } \phi^* \text{ from the element below)},\\
\sigma_i &= J_i\,c\,(\rho K)_i\,c\,g_i,\\
r_i &= \sum_l D_{il}\sigma_l
     + \frac{\delta_{iM}}{w_M}\,(\sigma^{*}_{\text{top}} - \sigma_M)
     - \frac{\delta_{i1}}{w_1}\,(\sigma^{*}_{\text{bot}} - \sigma_1),\\
\frac{\partial(\rho\phi)_i}{\partial t} &\mathrel{+}= \frac{r_i}{J_i}.
\end{aligned}
$$

The diffusive flux at a face is taken from the element above,
$\sigma^*_{\text{top}} = \sigma_1^{\uparrow}$ (with its own corrected
gradient), so at the lower face of an interior element
$\sigma^*_{\text{bot}} = \sigma_1$ and the correction vanishes. At the
model top $\sigma^*_{\text{top}} = 0$. At the surface
$\sigma^*_{\text{bot}} = -J_1 c\,F_S$ with the upward surface flux $F_S$
(Section 8); without surface flux $F_S = 0$, and at the
surface no jump term enters the gradient.

### 7.3 Conservation and dissipation

The summation-by-parts property $\sum_i w_i D_{il} = \delta_{lM} - \delta_{l1}$
gives for one element

$$
\sum_i w_i J_i\,\frac{r_i}{J_i} = \sigma^*_{\text{top}} - \sigma^*_{\text{bot}},
$$

which telescopes over the column because both sides of a face use the same
flux. The column integral $\sum w_k J_k\,\rho\phi$ changes only by the
surface flux $J_1 c\,F_S = A_S F_S$. With the frozen $\rho$ the operator
$\phi\mapsto r$ is symmetric negative semi-definite in the inner product
of the weights $w_k$ (alternating LDG fluxes), so the scheme is dissipative.
A unit test (`DIFFTEST` in the test script) confirms conservation to
$10^{-16}$ and the decay of $\sum w J\rho\phi^2$.

## 8 Surface fluxes as the flux at the bottom face

The surface fluxes are not distributed over the lowest element as a volume
source, they are the flux at the bottom face of the LDG diffusion. In the
strong form above this is the source

$$
\frac{\partial(\rho\phi)_1}{\partial t} \mathrel{+}= \frac{A_S\,F_S}{w_1 J_1},
\qquad A_S = |J\,\nabla\xi_3|_{k=1},
$$

at the surface node $k=1$ of the lowest element only
(`SurfaceSourceDGKernel!`). $A_S$ is the area factor of the bottom
face (`VolSurfVV`); without terrain $A_S = 2J_1/h_1$ and the source is
$2F_S/(w_1h_1)$, with terrain it contains the inclination of the face. For $M=4$ GLL nodes $w_1 = 1/6$, i.e. the
node sees the flux as if it was deposited in a layer of thickness
$w_1h_1/2 = h_1/12$; the diffusion carries it upwards.

- Scalars: $F_S$ of $\rho$, $\rho\theta$ and $\rho q_v$ from the CGSEM
  function `Model.SurfaceFluxRhs` (which returns $F_S/h_1$ and is
  evaluated with the element mean at $z_a = h_1/2$),
  e.g. $F_S^{\rho q_v} = -C_H|\mathbf{v}_a|\,(\rho q_v - \rho q_{vs})$ and the
  sensible heat flux $-C_T|\mathbf{v}_a|\,(T_a - T_S)$ converted to $\rho\theta$
  including the enthalpy of the evaporated vapour.
- Momentum: the stress $-f_D\,C_M|\mathbf{v}_a|\,(\overline{\rho\mathbf{v}})_t$ of the
  part of the mean momentum tangential to the bottom face (normal
  $\mathbf{n}_S$ from `NVV`), $f_D$ = `DragFac`.

The total mass (dry and moist) changes only by the evaporated water.

## 9 Implicit treatment of the vertical diffusion

Write the diffusion operator as $L\phi$ with $\phi = R^{-1}U$,
$R = \operatorname{diag}(\rho)$, $\rho$ and $\rho K$ frozen. Two variants
use the same column solver.

### 9.1 Process splitting

Without `--JacVerticalDiffusion` the diffusion is not part of the
right-hand side. After the step of the dynamics an implicit Euler step

$$
(R - \Delta t\,L)\,y = U,\qquad U \leftarrow R\,y
$$

is taken (`VerticalDiffusionStep!`). The surface fluxes are explicit
in the right-hand side.

### 9.2 Second factor of the Rosenbrock stage matrix (AMF)

With `--JacVerticalDiffusion=true` the diffusion $L\phi$ is part of
the right-hand side, and the stage matrix $I - \gamma\Delta t\,(J_A + J_D)$ is
approximated by the product of two factors,

$$
I - \gamma\Delta t\,(J_A + J_D) \approx
(I - \gamma\Delta t\,J_A)\,(I - \gamma\Delta t\,J_D),
\qquad J_D = L R^{-1},
$$

with the error $(\gamma\Delta t)^2 J_A J_D$, which the W-method tolerates as
part of its approximate Jacobian. Every stage solves two linear systems one
after the other (wrapper `JacDiff` around the Jacobian of the
dynamics):

1. the HDG vertical solve of the acoustics and buoyancy (with tracers),
   $k \leftarrow (I - \gamma\Delta t J_A)^{-1}\,k$;
2. the column solve of the diffusion,
   $(R - \gamma\Delta t\,L)\,y = k$, $k \leftarrow R\,y$.

$\rho$ and $\rho K$ are frozen at the first stage (`Jac!`).

### 9.3 Implicit surface coupling

In the AMF variant the bottom-face flux is linearized,

$$
F_S \approx -C_v\,\bar\rho\,(\bar\phi - \phi_S),\qquad
\bar\rho\,\frac{\partial\bar\phi}{\partial\phi_j} = \frac{w_j J_j \rho_j}{V},
$$

with the transfer velocity $C_v = f_D C_M|\mathbf{v}_a|$ for the momentum,
$C_T|\mathbf{v}_a|$ for $\theta$, $C_H|\mathbf{v}_a|$ for $q_v$ and $0$ otherwise
(array `Cs`, filled in `Jac!` from `SurfaceData`). The first
row of the lowest block gets

$$
(R - \gamma\Delta t\,L)_{1j} \mathrel{+}=
\gamma\Delta t\,\frac{A_S}{w_1 J_1}\,C_v\,\frac{w_j J_j\rho_j}{V},
$$

so the surface flux is implicit with respect to the state of the lowest
element. The explicit flux in the right-hand side is the full nonlinear
one; the linearization enters only the stage matrix. For the momentum the
linearization uses all three Cartesian components (the flux acts on the
tangential part only); this is again an approximation of the Jacobian.

### 9.4 Block Thomas algorithm

The matrix $R - \gamma\Delta t\,L$ of a column is block tridiagonal with
$M\times M$ blocks. The coupling to the element below enters only through
$\phi_M^{\downarrow}$ (a column vector $a$), the coupling to the element
above only in row $M$ through the full row $\sigma_1^{\uparrow}$ (a row
vector $c^T$). The off-diagonal blocks have rank one, so the forward
elimination needs only $b = B^{-1}e_M$ per element and the update of the
next diagonal block is $B^{\uparrow} \leftarrow B^{\uparrow} - a\,b_M\,c^T$.
Each $M\times M$ block is factorized by LU without pivoting (the matrix is a
diagonal scaling of a symmetric positive definite matrix), the backward
sweep subtracts $b\,(c^T y^{\uparrow})$. One GPU thread handles one column
(`SolveDiffusionDGKernel!`); with surface coupling the matrices differ
between the variables, so the factorization is repeated per variable.
The solver reproduces a dense solve to $5\cdot 10^{-15}$.

## 10 TKE closure

With `--Turbulence=true` the one-and-a-half order closure of CGSEM
(`Models.TKEModel`) is used with $\rho e$ as the first tracer
(`TkePos` = `NumV` + 1). Transport and diffusion are those of
every tracer (Sections 2 and 7); the source and the eddy
diffusivity are computed per node in `TkeDGKernel!` (one thread per
column):

$$
\begin{aligned}
e &= \max(\rho e/\rho,\ e_{\min}),\qquad
S^2 = \Big|\frac{\partial\mathbf{v}_t}{\partial z}\Big|^2,\qquad
N^2 = \frac{g}{\theta_v}\frac{\partial\theta_v}{\partial z},\\
l &= \min\!\left(\frac{\kappa z}{1+\kappa z/l_{\max}},\
     c_r\sqrt{e/N^2}\right),\qquad K = C_m\,l\sqrt e,\\
\frac{\partial(\rho e)}{\partial t} &\mathrel{+}= \rho\left(K(S^2-N^2) - C_\varepsilon\frac{e^{3/2}}{l}\right),
\end{aligned}
$$

with $C_m = 0.554$, $C_\varepsilon = C_m^3$, $c_r = 0.75$, $l \ge l_{\min}$.
The vertical derivatives are element-local,
$\partial/\partial z = (2/h)\sum_j D_{ij}(\cdot)_j$; $\mathbf{v}_t$ is the velocity
tangential to the vertical face normal of the node. $z$ is the height above
the surface along the column, at least $w_1h_1/2$ (the surface node). At
the surface node the shear production is $u_*^3/(\kappa z)$ of the surface
layer (with `--SurfaceFluxMom`). $\rho K$ at the nodes replaces the
coefficient of `Model.Eddy` for all diffused variables. In the AMF
variant the derivative of the sinks
$\partial(\varepsilon + K N^2)/\partial e$ (`DTke`) is added to the
diagonal of the TKE rows of the column solve, as in CGSEM. The Zhang–Shu
limiter keeps $\rho e$ non-negative.

## 11 Positivity of the tracers

The Zhang–Shu limiter (`ZhangShuKernel!`) works per three-dimensional
element on $\rho q_i$ with the quadrature weights
$w_k\,w_i^H w_j^H J$:

$$
\overline{\rho q} = \frac{\sum w\,\rho q}{\sum w},\qquad
\theta = \frac{\overline{\rho q}}{\overline{\rho q} - \min\rho q},\qquad
\rho q \leftarrow \overline{\rho q} + \theta\,(\rho q - \overline{\rho q})
$$

if the minimum is negative. The limiter conserves the element mass and
makes all nodal values non-negative if the mean is positive; an element
with a non-positive mean is set to its mean. It is applied after every
step (`--HorLimit=true`).

Alternatives kept on the list: subcell limiting with invariant domain
preservation or FCT as in Trixi.jl (tracer flux = mass flux times upwind
$q$ on the GLL subcells), a hybrid vertical scheme (explicit where the
subcell Courant number is at most one, implicit upwind otherwise), CAAS,
column mass borrowing, modified Patankar Runge–Kutta (MPRK) and a
vertical Lagrangian remap. The vertical Courant number on the GLL subcells,
$|w|\Delta t/(w_k h/2)$, is part of the diagnostics.

## 12 Wall models in DG discretizations

The treatment of the surface layer follows the practice of wall-modelled
large-eddy simulation with DG methods:

- The wall model provides the flux at the wall face, it is imposed
  weakly through the numerical (viscous) flux and not as a volume source.
  In FLEXI (DGSEM, BR1 lifting) the viscous flux at the wall is replaced by
  the wall shear stress of the wall function, the wall-normal part is
  computed as without the model (Klose et al.; Spalding law in FLEXI).
  ClimateMachine (nodal DG for atmospheric LES, Sridhar et al. 2022) imposes
  the bulk drag $-\rho C_d|\mathbf{v}|\mathbf{v}$, the evaporation and the moist static
  energy flux $-\rho C_h|\mathbf{v}|(\mathrm{MSE}-\mathrm{MSE}_S)$ as inhomogeneous
  Neumann conditions on the diffusive flux at the bottom face, using only
  the interior gradients to avoid over-specification.
- The state that drives the wall model is taken away from the wall.
  Frère et al. (2017) found that the input at the top of the first element
  or at the wall nodes gives poor results because the solution in the wall
  element is under-resolved, and recommend the bottom of the second element
  (available through the neighbour data); the DLR DGSEM study uses the same
  point, flux reconstruction studies the interface between the first and the
  second element.
- The time integration of the surface terms is rarely discussed;
  ClimateMachine integrates vertically implicit (HEVI/IMEX).

CGDycore uses the mean of the lowest element at $z_a = h_1/2$, which
corresponds to the lowest CGSEM layer. Taking the face between the first and
the second element ($z_a = h_1$) is a possible alternative.

## 13 Implementation notes for GPUs and Metal

- One thread per column for the surface layer, the diffusion solve and
  the saturation adjustment; one thread per element for Zhang–Shu.
- No private arrays in kernels that call model functions (the damping
  receives views); closures in `ntuple` must not capture reassigned
  variables (boxing breaks Metal), hence `SumLowestElement` and a
  constant $1/V$.
- Floating-point constants of the setup (e.g. the bulk coefficient
  $C_E$) are converted to the working precision.
- Float32 on Metal uses the variants `KennedyGruberGravDiff` and
  `RiemannLMARSDiff` with `MetricType=Double`.

## 14 Tests

Moist TJ16 aquaplanet, conservative split form, Rosenbrock SSP-Knoth,
$\Delta t = 300$ s, cubed sphere $n_{\text{Panel}} = 4$, 16 uniform
elements of 1875 m, polynomial order 3, bulk surface fluxes
($C_E = 4.4\cdot10^{-3}$), sponge, Zhang–Shu, 10 days, no condensation:

| diffusion / surface flux | device | max \|w\| | Courant | max $q_v$ | dry mass |
|---|---|---:|---:|---:|---:|
| split, spread source, $\theta,q$ | CPU F64 | 0.141 | 0.25 | 0.0196 | 0 |
| AMF, spread source, $\theta,q$ | CPU F64 | 0.141 | 0.25 | 0.0197 | 0 |
| AMF, spread source, $+\mathbf{v}$, drag | CPU F64 | 0.186 | 0.27 | 0.0223 | 0 |
| AMF, bottom face, $\theta,q$ | CPU F64 | 0.146 | 0.28 | 0.0237 | 7e-11 |
| AMF, bottom face, $+\mathbf{v}$, drag | CPU F64 | 0.155 | 0.28 | 0.0242 | -1e-10 |
| AMF, bottom face, $+\mathbf{v}$, drag | Metal F32 | 0.155 | 0.28 | 0.0242 | 1e-8 |

All runs are stable; Metal and CPU agree. With the flux at the bottom face
the surface node is moister (the runs have no condensation). With
condensation the run at $n_{\text{Panel}} = 4$ fails after about five days
(grid-scale convection on 2500 km elements, CGSEM is unstable at this
resolution as well); the test at $n_{\text{Panel}} = 32$ runs on Levante.
Open: stretched grids with a 120 m lowest element, the exchange point of
the surface layer, the subcell and vertical positivity methods.

### Rotor case (Doyle and Durran 2002)

The CGSEM rotor case (`Jobs/NHCart/CG/RotorCart`) runs with the DG
setup `Jobs/NHCart/DG/RotorCartDG`: two-layer stratification
($N = 0.025$ s$^{-1}$ below 3 km, $0.01$ s$^{-1}$ above), $U = 25$ m/s,
Witch of Agnesi ridge $h_0 = 600$ m, $a = 10$ km, $z_0 = 0.1$ m, MOST
surface layer with the drag at the bottom face, free slip upstream of
$x=-20$ km, TKE closure, AMF. The figures show a test on the Mac (Metal,
Float32) with 1.6 km elements of order 4 (400 m node spacing, four times
coarser than the production setup), 55 elements of order 3 from 30 m to
300 m, $\Delta t = 0.25$ s, after 30 minutes
(`Examples/PlotRotorDG.jl`). The lee-side downslope wind reaches
44 m/s, followed by a hydraulic jump with up- and downdrafts of 4 m/s near
$x = 12$–$17$ km; the TKE is produced in the surface layer of the lee
slope and in the jump. Mass and $\rho\theta$ are conserved to the Float32
round-off. With sinks linear in the actual $\rho e$ (Section 10)
$\rho e$ stays non-negative; with the sinks evaluated at the clamped
$e_{\min}$ the stable layer had driven whole elements to $\rho e < 0$.

![u](DGSEMRotor_u.png)
![w](DGSEMRotor_w.png)
![TKE](DGSEMRotor_tke.png)

### Stretched vertical grid

TJ16 without condensation on 16 elements stretched from 120 m at the
ground ($n_{\text{Panel}}=4$, AMF, bottom-face fluxes) fails after 3.5 days
with $\Delta t = 300$ s and after 4.4 days with $\Delta t = 100$ s
(negative $\rho\theta$), so it is not a Courant limit of the explicit
vertical advection: at day 4 the subcell Courant number is below 0.4. The
growth starts in the lowest elements at the pole, in the cold stable
surface layer ($|\mathbf{v}|$ of 9 m/s and a rising Courant number in the 120 m
element). Open.

## References

- C. Frère, C. Carton de Wiart, K. Hillewaert, P. Chatelain,
  G. Winckelmans, Application of wall-models to discontinuous Galerkin LES,
  Phys. Fluids 29, 085111 (2017).
- B. Klose et al., wall-modelled LES with DGSEM (FLEXI) for a transonic
  cascade, DLR, <https://elib.dlr.de/193414/>.
- A. Sridhar et al., Large-eddy simulations with ClimateMachine v0.2.0,
  Geosci. Model Dev. 15, 6259–6284 (2022).
- X. Zhang, C.-W. Shu, On maximum-principle-satisfying high order schemes
  for scalar conservation laws, J. Comput. Phys. 229, 3091–3120 (2010).
- B. Cockburn, C.-W. Shu, The local discontinuous Galerkin method for
  time-dependent convection-diffusion systems, SIAM J. Numer. Anal. 35,
  2440–2463 (1998).
- T. Thatcher, C. Jablonowski, A moist aquaplanet variant of the
  Held–Suarez test, Geosci. Model Dev. 9, 1263–1292 (2016).
