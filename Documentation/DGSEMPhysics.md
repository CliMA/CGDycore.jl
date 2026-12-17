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
boundary fluxes at the bottom face, its implicit treatment as a second
factor of the Rosenbrock stage matrix (approximate matrix factorization,
AMF), and a Zhang–Shu positivity limiter for the tracers. The physical
parameterizations themselves are the functions shared with CGSEM; they and
the principles of the coupling are described in [Physics.md](Physics.md).
This note contains only what is specific to the DG discretization.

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
   sponge layer, and `SurfaceFluxDG!` before `ScaleMassMatrix!` (surface data,
   eddy coefficients, TKE sources,
   surface fluxes and the vertical diffusion);
2. per stage the linear solve with the approximate Jacobian: the HDG
   vertical solve including the tracers, then the column solve of the
   vertical diffusion (Section 9.1);
3. after the step `ProjectState!` (`Integration/Solve.jl`):
   1. the Zhang–Shu limiter of the tracers (`--HorLimit=true`),
   2. the saturation adjustment (`--TypeMicrophysics=Adjustment`).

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

With `--State=Moist` the pressure kernel uses `Models.MoistDG`, the moist
pressure law of [Physics.md](Physics.md) (Section 2), per node. The
temperature is stored in the auxiliary field `TAuxPos` for the forcing, the
surface and the diagnostics.

### 3.1 Moist vector invariant form

The vector invariant form (`--ModelType=VectorInvariant`) writes the pressure
gradient as `cpd θ ∇Π` with the dry Exner pressure. With moisture (2026-12-12)
the prognostic `ρθ` is the same `θ_m = T_v (p0/p)^κm`, `κm = Rm/cpm`, as in the
conservative form (`Models.MoistDG`). A reversible adiabatic parcel conserves
`θ_m`, so `(ρθ)_t + ∇·(ρθ v)` has no adiabatic source, and the physics
(condensation, radiation, surface, initial state) is that of the conservative
form. For any mixture `(1/ρ) ∇p = Rd T_v ∇ln p`, so with the dry Exner
pressure of the moist pressure

    Π = (p/p0)^κd,   θ_ρ = p / (Rd ρ Π) = T_v (p0/p)^κd = θ_m (p/p0)^(κm−κd),

    (1/ρ) ∇p = cpd θ_ρ ∇Π

exactly; the form `(Rd cpm/Rm) θ_m ∇Π_m − cpm T ln(p/p0) ∇κm` with the moist
`Π_m = (p/p0)^κm` is the same, the `∇κm` term is hidden in `θ_ρ`.
`DGSEM.PressureExner!` stores `Π` at `ExnerAuxPos = 3` and `θ_ρ` at
`ThRhoAuxPos = 5` (`--NumAux=5`). The volume flux and the Riemann solver
take `cpd θ_ρ^num [[Π]]` with the mean of `θ_ρ` (`--ThetaMeanDG`), the flux of
`ρθ` keeps the mean of `θ_m`. The HDG Jacobian takes `Ps = cpd θ_ρ`, `Π` and
`dΠ/d(ρθ_m) = κd/(1 − κm) Π/(ρθ_m)` at every node, the sound speed
`sqrt(γ p/ρ)` with the moist `p`.

A first version (2026-12-12) carried `θ_ρ` as prognostic variable with the dry
pressure law and the source `ρθ_ρ (κd − κm)(cpm/cvm) ∇·v`, which is active
wherever there is vapour. With `∇·v` from the element polynomial (strong form,
`w = 0` at the ground only weak) it doubled the jump of θ at the lowest node
(2.95 K instead of 1.48 K after 12 h); without the source the jump was that of
the conservative form. It was replaced by the diagnostic `θ_ρ` above.

`U[2:4]` are velocities: the surface exchange state is not divided by ρ; the
momentum physics (surface stress, momentum diffusion, TKE) is not available
with the moist vector invariant form (the driver stops).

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

The Ullrich state with the default $T_{0E} = 310$ K, $T_{0P} = 240$ K puts
air of 240 K over the 271 K SST at the poles. With the surface fluxes this
gives a superadiabatic surface node and a spin-up of the polar lowest node
(Section 14, step 2). The aquaplanet tests therefore use
`CGPARAM="T0E=299,T0P=270"`: the surface air is at most 1 K colder than the
SST (at the pole) and 4–10 K warmer between 30° and 60°; the state stays
balanced, the initial jet is weaker (11.6 instead of 27.5 m/s). `CGPARAM`
overrides any field of the parameter struct (`Examples.SetParameters`) in
DriverDG and DriverCG.

The forcing of TJ16 and of the Cartesian box `HeldSuarezMoistCart`
([Physics.md](Physics.md), Section 3) and the sponge layer are evaluated
per node; with `--SurfaceFluxMom` the Rayleigh friction of TJ16 is replaced
by the surface drag. The sponge kernel passes
views of $F$ and $U$ to the damping function instead of private arrays,
which is required on Metal.

### 4.1 Gray radiation (`--Radiation=Gray`)

`src/DGSEM/Radiation.jl` replaces the temperature relaxation of TJ16 by the
longwave gray radiation of Frierson, Held and Zurita-Gotor (2006). The
shortwave is absorbed at the surface only; with the fixed TJ16 sea surface
temperature $T_S$ it does not enter the atmosphere and is not computed (a
slab ocean would need it). The drag is the surface momentum flux
(`--SurfaceFluxMom`) with the vertical diffusion. With $\sigma = p/p_S$
($p_S$ at the surface node) the optical depth is
$$
\tau = \tau_0(\varphi)\,\bigl(f_l\,\sigma + (1-f_l)\,\sigma^4\bigr),\qquad
\tau_0 = \tau_{0e} + (\tau_{0p}-\tau_{0e})\sin^2\varphi ,
$$
$\tau_{0e} = 6$, $\tau_{0p} = 1.5$, $f_l = 0.1$ (`Param.TauE`, `TauP`, `FL`).
The two-stream equations
$$
\frac{dU}{d\tau} = U - B,\qquad \frac{dD}{d\tau} = B - D,\qquad B = \sigma_{SB}T^4,
\qquad U_S = \sigma_{SB}T_S^4,\quad D_{\rm top} = 0
$$
are integrated per column (one thread per column, `GrayFluxDGKernel!`) from
node to node within each element with the exact transmission
$t = e^{-\Delta\tau}$ and the mean $\bar B$ of the two nodes,
$U_{k+1} = t\,U_k + (1-t)\,\bar B$ upward and the same for $D$ downward.
Across an element face the fluxes are passed on unchanged, so the net flux
$F = U - D$ is single valued at the faces. The heating is the derivative of
the element polynomial,
$$
H_k = -\frac{2}{h}\sum_l D_{kl}F_l,\qquad
\partial_t(\rho\theta)_k \mathrel{+}= \frac{(\rho\theta)_k}{T_k}\,\frac{H_k}{(\rho c_p)_k},
$$
$(\rho c_p) = \rho_d c_{pd} + \rho_v c_{pv} + \rho_c c_l$, at constant
pressure as the TJ16 relaxation. With the GL weights the column integral
$\sum_e\sum_k w_k\,h_e/2\,H_k = F_S - F_{\rm top}$ holds exactly
(quadrature of the derivative of a polynomial of degree $M-1$), the energy
of the column changes only by the fluxes at the surface and the top. The
radiation is explicit in every stage (time scales of hours).

## 5 Large-scale condensation

Two options, both as in CGSEM ([Physics.md](Physics.md), Section 2):

- `--TypeMicrophysics=SimpleMicrophysicsPot` (`--RelCloud`, `--Rain`):
  relaxation towards saturation with the Fischer–Burmeister function as a
  tendency in every stage, `MicrophysicsDGKernel!` in `DGSEM/Condensation.jl`
  calls `Models.SimpleMicrophysicsPot` at every node after the division by
  the mass matrix (temperature from `Aux` at `TAuxPos`). Needs a `RhoCPos`.
- `--TypeMicrophysics=Adjustment`: full saturation adjustment after every
  step (`CondensationDGKernel!`, one thread per column). The column
  precipitation adds the condensed mass $C_k$ with the vertical quadrature
  weights, $P = \sum_{\text{elements}}\sum_k C_k\,w_k h/2$, the quadrature of
  the tracer mass, so that $\mathrm{d}W/\mathrm{d}t = E - P$ closes.

The relaxation inside the adjustment (`--CondRelaxTime`) was removed
(2026-12-11).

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
- `Model.Eddy` for $\rho K$ (constant, bulk or simple coefficient),
  stored in `KV`.

The schemes are those of [Physics.md](Physics.md), Section 4.

**Eddy coefficient.** Each node gets the coefficient of Reed and
Jablonowski (2012) with its own density and pressure,

$$
\rho K = \rho\, C\,|\mathbf{v}_S|\,L \cdot
\begin{cases} 1, & p \ge p_{\text{pbl}},\\
\exp\!\left[-\left(\frac{p_{\text{pbl}}-p}{p_{\text{strato}}}\right)^2\right], & p < p_{\text{pbl}},
\end{cases}
$$

with $p_{\text{pbl}}$ and $p_{\text{strato}}$ fixed. The length $L$ (the
$z_a$ of Reed and Jablonowski) is no free parameter but the length of the
surface flux: the flux $C|\mathbf{v}_S|(\phi_{\text{skin}}-\phi_S)\,A$
is added to the right hand side before the division by the mass matrix,
so it changes the lowest cell (node) with the rate $C|\mathbf{v}_S|\,A/M_1$,
and $L = M_1/A$. In CGSEM $L = \Delta z_1/2$, the share of the surface node of the linear lowest layer (`M[1,IC,1]`) and the height of the flux computation; in DGSEM the surface flux
is added like the Riemann interface flux with the area divided by the GLL
weight, $A/w_1$ (`VolSurfV`), and divided by $J_1$, so
$L = J_1 w_1/A = h_1 w_1/2$ (`J[1,1,IC]/VolSurfV[1,IC]`). With order $N$
and $w_1 = 2/(N(N+1))$, $L = h_1/(N(N+1))$; for $h_1 = N\,\Delta z$:
$L = \Delta z/(N+1)$, i.e. 50 m (DG order 1,
100 m), 25 m (DG order 3, 300 m). With this $L$ in $K$ the tracer flux of DG order 3 (300 m) was half that
of CGSEM and DG order 1 (tracer-only test, $E\propto L$). Since 2026-12-07
$K$ therefore uses a fixed $z_a = 50$ m in all models and orders
(`--EddyZa`, default 50; `--EddyZa=0` takes $L$); the surface flux keeps $L$. Until 2026-12-06 $L$ was $h_1/2$ (150 m
for order 3 with 300 m, three times the 50 m of CGSEM) and earlier each
node got $K$ with its own height (the surface node then had about six
times less $K$ and became superadiabatic).

**Surface state.** With `--SurfaceRobin=true` the bulk formula takes
$\mathbf{v}_S$ and $T_S$ of the surface node at $z=0$; CGSEM takes the
values of the lowest cell. $T_{\text{skin}} - T$ is formed without a
reduction of $T_{\text{skin}}$ to the pressure half a layer above the
surface (removed 2026-12-06 in both models).

Without `--SurfaceRobin` the exchange point is the element mean, away
from the wall; Section 12 discusses this choice. The surface normal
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

The operator is one-dimensional: each column of horizontal nodes is treated
on its own, the derivative is taken along the vertical reference coordinate
$\xi_3$ of the elements with $\partial/\partial z = (2/h)\,\partial/\partial\xi_3$, and $K$
is a scalar. There are no horizontal derivatives and no metric cross terms
($\partial\xi_{1,2}/\partial z$), so the implicit part is a block tridiagonal
system per column (Section 9.3). On the sphere without terrain the $\xi_3$ lines are
radial and $z$ is linear in $\xi_3$ in each element, so the operator is exact.
With terrain it differentiates along the terrain-following $\xi_3$ lines
(single-column approximation of boundary-layer schemes, good for slopes small
against the horizontal variation of the fields); only the bottom-face flux uses
the true surface normal and face area (Section 8). A 3-D diffusion
$\nabla\cdot(\rho K\nabla\phi)$ with the full metric would need horizontal LDG
gradients and couple the columns.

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

In the code $r_i$ is a flux sum like the interface fluxes: it is added to
the right-hand side before `ScaleMassMatrix!`, which divides all terms by
$J$ (flux form, [Physics.md](Physics.md), principle 1).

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

### 7.4 Three-dimensional diffusion (`--DiffusionTensor`)

`--DiffusionTensor=radial` or `isotropic` replaces the column operator in the
right-hand side by the 3-D LDG discretization of

$$
\frac{\partial(\rho\phi)}{\partial t} = \nabla\cdot\left(\rho\,\mathbf{K}\,\nabla\phi\right),
\qquad
\mathbf{K} = K\,\mathbf{k}\mathbf{k}^T \ (\text{radial}),\quad
\mathbf{K} = K\,\mathbf{I} \ (\text{isotropic}),
$$

$\mathbf{k}$ the radial unit vector on the sphere and $\mathbf{e}_z$ on
Cartesian grids, $\rho K$ the nodal values of the bulk or TKE closure, $\phi$
as in Section 7.1 (`DGSEM.Diffusion3DDG!`, `src/DGSEM/Diffusion3D.jl`). Both
passes use the weak form of the dynamics, $D^W = -W^{-1}D^TW$ and the face
factors $|J\nabla\xi_d|/w$ of the Riemann fluxes, on the element nodes with
the metric terms $J a^d_j = J\,\partial\xi_d/\partial x_j$:

$$
\begin{aligned}
J\sigma_j &= \sum_d D^W_d\,(J a^d_j\,\phi) + \sum_{\text{faces}} \pm\,\phi^*\,n_j\,\frac{|J\nabla\xi_d|}{w},
\qquad \boldsymbol\sigma = \nabla\phi,\\
\mathbf{q} &= \rho\,\mathbf{K}\,\boldsymbol\sigma,\\
J\,\frac{\partial(\rho\phi)}{\partial t} &\mathrel{+}= \sum_d D^W_d\,(J\mathbf{a}^d\cdot\mathbf{q})
  + \sum_{\text{faces}} \pm\,\mathbf{q}^*\cdot\mathbf{n}\,\frac{|J\nabla\xi_d|}{w},
\end{aligned}
$$

with $+$ on the side the normal points away from. Alternating fluxes:
$\phi^*$ from the left (horizontal faces) or lower side (vertical faces),
$\mathbf{q}^*$ from the other side; at the boundaries $\phi^*$ is the inner
value and $\mathbf{q}^*\cdot\mathbf{n} = 0$ (the surface fluxes stay the
bottom-face flux of Section 8). The face fluxes are single valued, so
$\sum J w\,\rho\phi$ is conserved, and for a positive semi-definite
$\mathbf{K}$ the operator dissipates (the argument of Section 7.3 with
$\mathbf{q}\cdot\boldsymbol\sigma \ge 0$). For radial $\mathbf{K}$ on a grid
whose $\xi_3$ lines are along $\mathbf{k}$ (sphere or box without terrain)
$J a^{1,2}\cdot\mathbf{k} = 0$ and the horizontal normals are orthogonal to
$\mathbf{k}$, so the operator equals the column operator of Section 7.2;
with terrain it contains the metric cross terms that the column operator
leaves out. The AMF factor of the Rosenbrock stages keeps the column matrix
$J_D$ of Section 9.1 (the horizontal parts are explicit, stable for
$\Delta t \lesssim \Delta x_{\min}^2/K$). The element nodes on two edges are
written through the slots of the Riemann fluxes (no atomics). MPI: the value
at a rank boundary edge comes from the halo of the state (exchanged for the
Riemann fluxes), the flux $q$ from its own halo exchange, sent after the flux
kernel and received after the volume and vertical face parts of the
divergence, which hide the exchange. 4 GPUs against 1 GPU (TJ16, nPanel 20,
6 h, 2026-12-16): relative difference 2–5e-9 with HyperDDG and Smagorinsky,
6e-9 without, i.e. round-off.

### 7.5 Smagorinsky–Lilly diffusion (`--Smagorinsky`)

DG has no horizontal diffusion apart from the upwind Riemann fluxes. In the
TJ16 comparison (2026-12-13) resolved convection starts on day 1 in DG and on
day 2.5–3 in CGSEM; CGSEM with the hyperviscosity reduced from 1e15 to 1e14
(1e13) starts on day 1–1.5 (day 1). The surface condition, the vertical order
and the momentum form do not change the onset. `--Smagorinsky=true`
(conservative form, needs `--VerticalDiffusion`) adds an eddy diffusion of
momentum, θ and the tracers with the 3-D LDG operator of 7.4. From the
gradient of the first pass at every node

    |S|² = 2 S:S,   S = (∇v + ∇vᵀ)/2,   N² = g/θ k·∇θ,
    |S_h|² = 2 S_h:S_h,   S_h = P S P,   P = I − k kᵀ,
    s_h = max(|S_h|, S0),   s_v = max( sqrt(max(|S|² − N²/Pr, 0)), S0 ),   Pr = 1/3,
    K_h = (Cs Δh)² s_h,   K_v = (Cs Δz)² s_v,

with `Cs` (`--SmagorinskyCs`, 0.2), the horizontal node spacing
`Δh` = mean element length / (OrdPoly + 1), `Δz` = element height / M and the
background rate `S0` (`--SmagorinskyS0`, 1e-5 1/s). `S0` keeps a small
diffusion without shear and in very stable air, where the Lilly factor
switches the Smagorinsky part off; in unstable air (N² < 0) `s_v` grows. The
buoyancy term acts only in the vertical: a first version with one `s` for both
directions went NaN within 1–1.5 days, the superadiabatic surface layer
(N² ≈ −6e-4 s⁻², s ≈ 0.04 s⁻¹) gave `K_h ≈ 1.5e7` m²/s with `Δh`, far beyond
the explicit limit. θ is the prognostic θ_m. The tensor is

    K_T = K_h (I − k kᵀ) + (K_B + K_v) k kᵀ,

`K_B` the boundary layer coefficient of 6, for the momentum only with
`--VerticalDiffusionMom`. The momentum is diffused as `∇·(ρK_T ∇v)` of the
Cartesian components. `ρ(K_B + K_v)` (`KV`) and the momentum value (`KM`)
enter the column matrix of the AMF factor (9.1), the horizontal part is
explicit (`K_h Δt/Δh²` is about 1e-5 for `s = S0`). Same K for momentum and
scalars. MPI as in 7.4.

TJ16 with the defaults (Cs 0.2, S0 1e-5, nPanel 20, ExpElem 16 o4, dt 50,
2026-12-16, jobs 29779508, 29780021): NaN between day 1.5 and 1.75, at the
onset of convection; P rises to 3.5–4.6 mm/day at day 1.25–1.5 (1.2–1.6 in the
other runs), max w 2.3 m/s, vertical Courant number 1.9. The run with
`--HyperDDG=1e14` passes 125 days; HyperDDG is the horizontal dissipation of
the long DG runs.

### 7.6 Horizontal hyperviscosity (`--HyperDDG`)

The counterpart of the CGSEM hyperviscosity (conservative form): with
`ν` = `--HyperDDG` [m⁴/s] and `φ = U/ρ` (velocity, θ, tracers)

    ψ = ∇_h·∇_h φ,          F −= ∇_h·(ρ ν ∇_h ψ),

each as one pass of the LDG operator of 7.4 with the horizontal tensor
`I − k kᵀ` (`DGSEM.HyperViscDG!`, `src/DGSEM/HyperViscosity.jl`). The first
pass gives `J ψ` in the weak form, the nodal `ψ` follows from the diagonal
mass matrix (`1/J`); the second pass reads `(ρ, ρψ)` like the state. Both
passes are in flux form with single valued face fluxes, so `Σ J w U` is
conserved. One coefficient for all components; the vector Laplacian of the
Cartesian velocity is `∇(∇·v) − ∇×∇×v`, the same as equal `HyperDGrad` and
`HyperDCurl` in CGSEM. Explicit; with the CGSEM value scaled by the fourth
power of the node spacing (CGSEM nPanel 32 order 3 about 104 km, DG
nPanel 20 order 4 about 93 km) `ν ≈ 6.4e14` corresponds to `1e15`. MPI as
in 7.4, with a third exchange of `(ρ, ρψ)` before the second pass.

## 8 Surface fluxes as the flux at the bottom face

The surface fluxes are not distributed over the lowest element as a volume
source, they are the flux at the bottom face of the LDG diffusion, treated
like a Riemann flux: the flux density (transfer velocity times the
difference to the surface value) times the area of the face, divided by the
mass matrix afterwards. With $A_S = |J\nabla\xi_3|$ at the surface node and
`VolSurfV` $= A_S/w_1$ (`SurfaceSourceDGKernel!`)

$$
F_1 \mathrel{+}= \frac{A_S}{w_1}\,F_S
\quad\Longrightarrow\quad
\frac{\partial(\rho\phi)_1}{\partial t} \mathrel{+}= \frac{A_S\,F_S}{w_1 J_1}
$$

at the surface node $k=1$ of the lowest element only. Without terrain
$A_S = 2J_1/h_1$ and the source is $2F_S/(w_1h_1)$; with terrain $A_S$
contains the inclination of the face. For $M=4$ GLL nodes $w_1 = 1/6$, i.e.
the node sees the flux as if it was deposited in a layer of thickness
$w_1h_1/2 = h_1/12$; the diffusion carries it upwards.

- Scalars: $F_S$ of $\rho$, $\rho\theta$ and $\rho q_v$ from the CGSEM
  function `Model.SurfaceFluxRhs` (which returns $F_S/h_1$, multiplied by
  $h_1$ again, evaluated with the element mean at $z_a = h_1/2$),
  e.g. $F_S^{\rho q_v} = -C_H|\mathbf{v}_a|\,(\rho q_v - \rho q_{vs})$ and the
  sensible heat flux $-C_T|\mathbf{v}_a|\,(T_a - T_S)$ converted to $\rho\theta$
  including the enthalpy of the evaporated vapour.
- Momentum: the stress $-f_D\,C_M|\mathbf{v}_a|\,(\overline{\rho\mathbf{v}})_t$ of the
  part of the mean momentum tangential to the bottom face (normal
  $\mathbf{n}_S$ from `NVV`), $f_D$ = `DragFac`.

The total mass (dry and moist) changes only by the evaporated water.

## 9 Implicit treatment of the vertical diffusion

Write the diffusion operator as $L\phi$ with $\phi = R^{-1}U$,
$R = \operatorname{diag}(\rho)$. The diffusion is part of the right-hand
side and implicit only through the stage matrix of the Rosenbrock method;
there is no separate diffusion step.

### 9.1 Second factor of the Rosenbrock stage matrix (AMF)

The stage matrix $I - \gamma\Delta t\,(J_A + J_D)$ is
approximated by the product of two factors,

$$
I - \gamma\Delta t\,(J_A + J_D) \approx
(I - \gamma\Delta t\,J_A)\,(I - \gamma\Delta t\,J_D),
\qquad J_D\,\delta U = L\,R^{-1}(\delta U - \phi\,\delta\rho),
$$

with the error $(\gamma\Delta t)^2 J_A J_D$, which the W-method tolerates as
part of its approximate Jacobian. Every stage solves two linear systems one
after the other (wrapper `JacDiff` around the Jacobian of the
dynamics):

1. the HDG vertical solve of the acoustics and buoyancy (with tracers),
   $k \leftarrow (I - \gamma\Delta t J_A)^{-1}\,k$;
2. the column solve of the diffusion,
   $(R - \gamma\Delta t\,L)\,y = k - \phi\,k_\rho$,
   $k \leftarrow R\,y + \phi\,k_\rho$, where $k_\rho$ is the density
   component of the HDG solution (the row of $\rho$ in $J_D$ is zero).

$\rho$, $\phi$ and $\rho K$ are frozen at the first stage (`Jac!`).
The term $-\phi\,\delta\rho$ is necessary: it is as stiff as $L$, and with
$J_D = L R^{-1}$ alone the W-method is unstable on thin elements (1D
finite-difference model with stretched grid: spectral radius of the
amplification matrix 26 at $\Delta t = 30$ s and $4\cdot10^4$ at
$\Delta t = 300$ s, stable with the full $J_D$). The solve conserves the
column mass weighted sums: the interior LDG fluxes telescope,
$\mathbf{1}^T M L = 0$, hence $\sum M k$ is unchanged.

### 9.2 Implicit surface coupling

The bottom-face flux is linearized,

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

The evaporation adds mass: `Surfaces.SurfaceFlux` puts the vapour flux also
into $\rho$, but the implicit surface term acts on $\rho q_v$ only, and $\rho$
is not part of the column solve. The solve therefore changes the column
integral $\sum w_Z J\,k_{\rho q_v}$ without changing $k_\rho$, and the dry mass
drifts (about $4\cdot10^{-8}$ in 300 days on nPanel 20). With surface fluxes
and State Moist the kernel adds this change to $k_\rho$ at the surface node,

$$
k_{\rho,1} \mathrel{+}= \frac{1}{w_1 J_1}\sum_i w_{Z,i} J_i
\left(k^{\rm new}_{\rho q_v,i} - k^{\rm old}_{\rho q_v,i}\right).
$$

Mac test (nPanel 6, 8 elements of order 4, 5 days): the dry mass stays at
round-off ($\le 2\cdot10^{-16}$, before up to $1.7\cdot10^{-10}$);
precipitation, evaporation, vapour and $\max w$ are unchanged.

### 9.3 Block Thomas algorithm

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

### 9.4 Implicit vertical advection (`--ImplicitVerticalAdvection`)

The vertical advection can be added to the second AMF factor, which then
reads `R − γΔt (L + A)` in every column; the right hand side is unchanged.
`A` is the strong DG form of `−∂(ρwφ)` with the vertical mass flux of the
frozen state at the nodes, `G = J (2/dz) ρ k·v`, and upwind face values with
`G* = (G_M^- + G_1^+)/2` (zero at the ground and the top):

    (ρφ)_i' = −1/J_i [ Σ_l D_il G_l φ_l + δ_iM/w_M (G*_t φ*_t − G_M φ_M)
                                        − δ_i1/w_1 (G*_b φ*_b − G_1 φ_1) ].

With `wᵀD = e_Mᵀ − e_1ᵀ` (LGL) the column sum `Σ w_i J_i (ρφ)_i'` is the
difference of the face fluxes, so the factor conserves mass like the
diffusion. The upwind value from below couples row 1 to node M of the lower
element, from above row M to node 1 of the upper element, the same pattern as
the diffusion, so the block Thomas algorithm of 9.3 is kept; the element
matrices are not symmetric and are factored with partial pivoting. Rows:
momentum (conservative form, momentum K only with `--VerticalDiffusionMom` or
Smagorinsky), θ and the tracers; in the vector invariant form θ and the
tracers.

## 10 TKE closure

With `--Turbulence=true` the closure `Models.TKEModel` of
[Physics.md](Physics.md) (Section 5) is used with $\rho e$ as the first
tracer (`TkePos` = `NumV` + 1). Transport and diffusion are those of every
tracer (Sections 2 and 7); the source and the eddy diffusivity are computed
per node in `TkeDGKernel!` (one thread per column):

- The vertical derivatives in $S^2$ and $N^2$ are element-local,
  $\partial/\partial z = (2/h)\sum_j D_{ij}(\cdot)_j$; $\mathbf{v}_t$ is the
  velocity tangential to the vertical face normal of the node.
- $z$ is the height of the node above the surface along the column, at least
  $w_1h_1/2$ (the surface node).
- The source is linear in $\rho e$:

  $$
  F^{\rho e}_i \mathrel{+}= J_i\bigl(\rho K\,(S^2 + \max(-N^2,0)) - r\,\rho e\bigr),\qquad
  r = \frac{\varepsilon + K\max(N^2,0)}{e},
  $$

  with $\rho e$ clipped at 0 in the sink. At the surface node the shear
  production is $u_*^3/(\kappa z)$ of the surface layer (with
  `--SurfaceFluxMom`).
- $\rho K$ at the nodes replaces the coefficient of `Model.Eddy` for all
  diffused variables.
- $r$ (`DTke`) is added to the diagonal of the TKE rows of the column solve,
  $\gamma\Delta t\,\rho\,r$.

With the sinks evaluated at the clamped $e_{\min}$ instead, the stable layer
of the rotor case drove whole elements to $\rho e < 0$; with the linear form
$\rho e$ stays non-negative.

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
| AMF, spread source, $\theta,q$ | CPU F64 | 0.141 | 0.25 | 0.0197 | 0 |
| AMF, spread source, $+\mathbf{v}$, drag | CPU F64 | 0.186 | 0.27 | 0.0223 | 0 |
| AMF, bottom face, $\theta,q$ | CPU F64 | 0.146 | 0.28 | 0.0237 | 7e-11 |
| AMF, bottom face, $+\mathbf{v}$, drag | CPU F64 | 0.155 | 0.28 | 0.0242 | -1e-10 |
| AMF, bottom face, $+\mathbf{v}$, drag | Metal F32 | 0.155 | 0.28 | 0.0242 | 1e-8 |

All runs are stable; Metal and CPU agree. With the flux at the bottom face
the surface node is moister (the runs have no condensation). With
condensation the run at $n_{\text{Panel}} = 4$ fails after about five days
(grid-scale convection on 2500 km elements, CGSEM is unstable at this
resolution as well).

### TJ16 with condensation on the GPU

$n_{\text{Panel}} = 32$ (elements of about 300 km, order 3), 16 uniform
elements, $\Delta t = 50$ s, saturation adjustment ($\tau_R = 300$ s), bulk
fluxes of $\theta$ and $q_v$ at the bottom face, Rayleigh friction, AMF,
Zhang–Shu, one A100, Float64: 100 days stable (2.8 h wall time).
Precipitation and evaporation balance ($P = 8.3$, $E = 8.3$ mm/day at day
100, column water 33 mm); $\max|w|$ 4–6.5 m/s, subcell Courant number up to
2.1, $\max|\mathbf{v}_h|$ 106–176 m/s, dry mass drift $-1.2\cdot10^{-6}$ after
100 days. The large wind maximum and the slow mass drift are still to be
checked. This run used the code before the $\rho$-dependence of $J_D$
(Section 9.1); the same setup with the current code gives NaN within the
first 10 days, which is under investigation.

### TJ16 comparison with CGSEM (2026-12)

Both models with the same physics: TJ16 forcing of the temperature $T$ of the
moist pressure law (CGSEM had relaxed $T_v$, about 3 K cooler in the
tropics), $K = C|\mathbf{v}_a|z_a$ of the lowest layer or element,
$\Delta t = 50$ s, sponge on $w$ (`--Relax`) and on the horizontal wind
(`--RelaxH=1e-4`, without it the top node reached 150–225 m/s),
$n_{\text{Panel}} = 32$. Results over 10 days:

- Uniform grids: the exchange state of a 1875 m lowest element (order 3,
  16 elements) is too dry and cold, the evaporation of a passive tracer
  (`SurfaceFluxPassive`, sensible heat and a tracer with the latent heat
  formula, no feedback) is nine times that of CGSEM. Order 1 with 48
  elements agrees with CGSEM (0.25 against 0.20 mm/day). Uniform 48 levels
  give grid-scale equatorial convection in both models; DG has $w$ up to
  12 m/s and a vertical Courant number of 4 at $\Delta t = 50$ s (the
  vertical advection is explicit) and fails, $\Delta t = 25$ s survives.
- Geometric stretching from 100 m: CGSEM (48 layers to 1500 m) is stable,
  $P = 1.4$ mm/day at day 10, $\max|\mathbf{v}_h|$ 40–55 m/s,
  $\max|w| \le 3$ m/s. DG order 1 on the same levels is stable but
  $\max|w|$ 6–11 m/s, Courant number up to 1.9, $\max|\mathbf{v}_h|$
  55–95 m/s. DG order 3 (16 elements to 4000 m) fails at day 2.5.
- In both DG runs the lowest node at 65–90° latitude spins up from day 1.5
  (67 m/s, 120–155 m/s at day 2), while the surface node is 15–25 K warmer
  in $\theta$ than the next node (CGSEM 8–15 K between the two lowest
  layers, no spin-up). Cold polar air over the 271 K SST is heated faster
  than the diffusion removes the heat. Without surface fluxes the spin-up
  does not occur, with $\Delta t = 25$ s it is unchanged: the sensible heat
  flux into the bottom node of the DG element is the cause, not the time
  step or the condensation.

### Aquaplanet step by step (2026-12-07 to 12-10)

Three setups with the same physics: $n_{\text{Panel}} = 32$, horizontal order
3, geometric stretching, $H = 30$ km, $\Delta t = 50$ s, `--RelaxH=1e-4`,
$K = C|\mathbf{v}_S|\cdot 50$ m (`--EddyZa=50`), surface flux with the state of
the surface node (DG, `--SurfaceRobin=true`) or of the lowest layer (CGSEM),
no pressure shift of $T_S$, 10 days in 12 h chunks (`bench/cgtj16.sh`,
`bench/dgtj16.sh`).

| setup | vertical grid | columns | values per column | DOF per variable |
|---|---|---|---|---|
| CGSEM | 48 layers, 100 → 1500 m | 55 298 | 48 | 2.65 M |
| DG order 1 | 48 elements, 100 → 1500 m | 98 304 | 96 | 9.44 M |
| DG order 3 | 16 elements, 300 → 4000 m | 98 304 | 64 | 6.29 M |

The left and right values at a DG element face are independent unknowns, so
at the same $n_{\text{Panel}}$ DG has 1.78 times the horizontal DOF of CGSEM
and 1.33 (order 3) or 2 (order 1) times the vertical DOF; these runs are not
at comparable resolution. Comparable: DG with $n_{\text{Panel}} = 24$
(6·24²·16 = 55 296 columns) and 64 values per column (order 1: 32 elements
100 → 1500 m; order 3: 16 elements 300 → 4000 m).

**Step 1: passive tracer** (`--State=Dry --NumTr=1 --TracerOnly=true`), surface
flux and diffusion of the tracer only, flow identical in all runs. Evaporation
in mm/day:

| day | CGSEM | DG order 1 | DG order 3 ($z_a = L = 25$ m) | DG order 3 ($z_a = 50$ m) |
|---|---|---|---|---|
| 0.5 | 0.036 | 0.040 | 0.033 | 0.034 |
| 2 | 0.049 | 0.032 | 0.024 | 0.034 |
| 5 | 0.024 | 0.022 | 0.011 | 0.022 |
| 10 | 0.071 | 0.069 | 0.035 | 0.068 |

$E \propto L$: the flux is limited by the mixing $K$; with the fixed
$z_a = 50$ m the three setups agree.

**Step 2: moisture without condensation** (`--State=Moist --NumTr=2
--Microphysics=false`, sensible and latent heat flux, $q_v$ diffusion).

- Default initial state ($T_{0P} = 240$ K): the surface node at 65–90° becomes
  8 K (CGSEM), 12 K (DG order 1) and 15 K (DG order 3) warmer in $\theta$
  than the next node within one day. The lowest node spins up: DG order 3
  from day 1.5 (118 m/s at 72°), DG order 1 from day 1.5 (57, then 102 m/s),
  CGSEM from day 7.5 (37 m/s at 84°). $K \propto |\mathbf{v}_S|$ is small in
  the weak polar winds and cannot remove the heat.
- $T_{0E} = 299$ K, $T_{0P} = 270$ K: no polar spin-up ($\Delta\theta_{12} \le
  4$ K). $E < 0$ on days 1–2.5 (the TJ16 humidity of about 13 g/kg at 30° is
  above $q_s$ of the 286 K SST, vapour is deposited). From day 2.5 (DG) or 7
  (CGSEM) the lowest node at the equator overturns ($|w|$ 0.4 m/s, wind
  maximum 31–54 m/s at node 1, $\Delta q_{12}$ up to 12 g/kg), again in the
  weak surface winds; without condensation only the vapour buoyancy and the
  sensible heat drive it.

**Step 3: with condensation** (saturation adjustment, `--CondRelaxTime=300`,
$T_{0E} = 299$ K, $T_{0P} = 270$ K). All three stable for 10 days. Resolved
convection at the equator starts on day 1 (DG) or 2.5–3 (CGSEM); the wind
maximum moves to the equatorial upper troposphere (outflow), not to the
lowest node. mm/day and m/s:

| day | CGSEM $P$ / $E$ / $\max|w|$ | DG o1 $P$ / $E$ / $\max|w|$ | DG o3 $P$ / $E$ / $\max|w|$ |
|---|---|---|---|
| 1 | 0.44 / −0.04 / 0.003 | 0.84 / −0.04 / 2.5 | 1.44 / −0.05 / 2.5 |
| 3 | 2.51 / 0.34 / 2.0 | 0.99 / 0.55 / 3.5 | 1.35 / 0.56 / 3.8 |
| 5 | 1.09 / 0.90 / 1.2 | 1.29 / 0.78 / 3.5 | 1.38 / 0.86 / 3.9 |
| 10 | 1.44 / 1.19 / 1.4 | 1.52 / 1.23 / 4.2 | 1.48 / 1.22 / 4.2 |

$\max|\mathbf{v}_h|$ at day 10: 42, 50, 42 m/s. The maximal vertical Courant
number $|w|\Delta t/(w_k h/2)$ is 0.2 (CGSEM), 1.1 (DG order 1) and 2.1 (DG
order 3).

**Cost** on one A100 (Float64), ms per time step (864 steps per 12 h chunk):

| setup | step 1 | step 2 | step 3 | step 3 / step 1 | ns per DOF and step (step 3) |
|---|---|---|---|---|---|
| CGSEM | 39.0 | 45.6 | 47.0 | 1.20 | 17.7 |
| DG order 1 | 88.7 | 160 | 163 | 1.83 | 17.2 |
| DG order 3 | 39.3 | 58.8 | 59.9 | 1.52 | 9.5 |

The condensation costs 1–3 %. From step 1 to 2 the number of variables grows
from 6 to 7 (+17 %), which explains CGSEM; DG grows by 52 % (order 3) and
83 % (order 1), so the moist parts of DG (moist pressure, diffusion of
$\theta$ and $q_v$ in the AMF column solve) are more expensive than their
share and need a profile. DG order 1 is slow because of its 3.6 times as many
DOF, not because of its cost per DOF. The bench wrappers spend another 22–46 s
per chunk on the diagnostics on the CPU and 4–6 min on start-up and
compilation, 40 % of the wall time of these 10-day runs.

**Comparable resolution** ($n_{\text{Panel}} = 24$, 64 values per column,
step 3, 10 days):

| setup | DOF per variable | $P$ / $E$ day 10 | $\max|\mathbf{v}_h|$ / $\max|w|$ | vertical Courant | ms per step |
|---|---|---|---|---|---|
| CGSEM ($n_{\text{Panel}}$ 32, 48 layers) | 2.65 M | 1.44 / 1.19 | 42 / 1.4 | 0.2 | 47.0 |
| DG order 1 (32 elements, 100 → 1500 m) | 3.54 M | 1.25 / 1.12 | 40 / 3.1 | 0.52 | 46.9 |
| DG order 3 (16 elements, 300 → 4000 m) | 3.54 M | 1.45 / 1.17 | 45 / 3.7 | 1.66 | 33.2 |

At comparable resolution DG order 3 is 30 % cheaper per step than CGSEM and
DG order 1 costs the same; convection starts on day 1 (DG) against day 2.5–3
(CGSEM), the evaporation agrees within 2–6 %.

**Profile** (Nsight Systems, DG order 3, $n_{\text{Panel}}$ 24, 144 steps,
`bench/dgprof.sh`), GPU kernel time in ms per step, passive tracer (step 1)
against moisture with condensation (step 3):

| kernel | tracer | moist + condensation |
|---|---|---|
| column diffusion solve (AMF, `SolveDiffusionDGKernel!`) | 2.84 | 8.27 |
| vertical diffusion right-hand side (`VerticalDiffusionDGKernel!`) | 1.32 | 3.91 |
| volume fluxes | 4.71 | 5.54 |
| Riemann fluxes, horizontal and vertical | 2.15 | 2.89 |
| pressure and Exner function | 0.17 | 0.37 |
| forcing | 1.37 | 0.94 |
| saturation adjustment | – | 0.42 |
| total | 22.1 | 32.8 |

The wall time per step equals the kernel time, there is no launch overhead.
The moist step costs 48 % more, two thirds of it in the vertical diffusion,
which treats three fields ($\theta$, $q_v$, $q_c$) instead of one and is
37 % of the step. $\rho q_c$ is diffused although it is zero with the
saturation adjustment, kept for later microphysics with cloud water. The two
diffusion kernels use one thread per column and loop over the fields and
nodes, the memory access of neighbouring threads is 512 bytes apart (not
coalesced); a thread per column and field would make them about 3 times
faster (open).

**Zonal means** (`--ZonalMeanHours`, `--StartAverageDays`) as for CGSEM
(`Statistics.ZonalMeanStructDG`): the levels are the $M$ nodes of each
element (OrdPolyZ + 1 per element), weights $J w_Z w_H$, the Cartesian
momentum in east, north and up components, the surface fluxes at the surface
node. The averaging clock goes on across the chunks of the bench runs.

**Water budget** (`--WaterBudgetHours`) as for CGSEM
(`Statistics.WaterBudgetStructDG`, `<vtkFileName>_budget.txt`): vapour,
condensate and dry mass with the weights $J w_Z w_H$ of the zonal means,
precipitation and evaporation at the surface node, columns 1:NumI (each column
on one rank). The column "vapour_noweights" equals the vapour. Tested on the
Mac (nPanel 6, 2 days): the precipitation agrees with the bench lines,
$dW/dt = E - P$.

### One-dimensional tracer column

A tracer in a 3 km column with constant $K$, the LDG operator and the
bottom-face flux of Sections 7 and 8, against the CGSEM finite volumes and the
exact solution (cosine series), integrated exactly in time. With a constant
flux $F$ DG of order 3 with 100 m elements reproduces the exact nodal values
and the exact mean of the lowest 100 m to $10^{-2}$ after one hour
($K = 1$ m$^2$/s); order 1 has an error of 13.5 at the surface node at one
hour (exact 67.7), which decays within six hours; the FV cell mean is 5 %
low. The exact solution itself has a large gradient at the ground,
$\phi(0) - \phi(50\,\text{m}) = 38.6$ at one hour, $F/K$ at the surface. With
the bulk flux $F = C|\mathbf{v}_a|(\phi_s - \phi_a)$ ($C|\mathbf{v}_a| =
0.022$ m/s, $K = C|\mathbf{v}_a|\,z_a$) and the element mean as $\phi_a$ the
flux of DG order 1 and 3 with 100 m elements agrees with a 1 m FV reference
within 2 % at one hour and exactly after six hours; the FV 100 m flux is 4 %
high at one hour. The surface node approaches the surface value $\phi_s$ (as
the exact solution does), the FV layer at 50 m cannot show this. A 300 m
element overestimates the flux by 50 % at one hour (exchange state too far
from the surface value) and its surface node overshoots $\phi_s$ by 30 %. The
surface node as exchange state underestimates the flux by 30 %. Hence the LDG
diffusion and the bottom-face flux are correct, and the surface node of the
3-D runs 15–25 K warmer than the next node is the air–sea difference
($\theta_s - \theta$) that the vertical resolution of DG resolves; the polar
spin-up is the response of the dynamics to it.

With 300 m elements of order 3 (node spacing about 100 m, 10 elements)
against 30 FV cells of 100 m: for the constant flux the means of the DG
polynomial over the 100 m layers agree with the FV values and the exact
solution (DG closer to the exact one, e.g. 122.03, FV 120.71, exact 122.16
after 6 h). With the bulk flux the element mean over 300 m as exchange
state gives 50 % too much flux and air warmer than the surface
(layer 1: 1.22 at 6 h against $\phi_s = 1$); the mean of the polynomial over
the lowest 100 m (the FV cell 1) reproduces the 1 m reference (flux 0.0111
at 1 h, layers to $10^{-3}$), the value at $z = 50$ m nearly so (0.0115,
as FV). The exchange state should therefore be the mean over the lowest
sub-cell $h_1/(M-1)$, not over the element.

### Cartesian box

`HeldSuarezMoistCart` ($2\cdot10^4$ km box, surface air 1 K below the SST,
[Physics.md](Physics.md), Section 3), bulk surface layer with nodal $K$,
bottom-face fluxes, AMF: stable on uniform grids with and without drag and
momentum diffusion; on a grid stretched from 120 m stable for 10 days with
the full boundary layer once $J_D$ contains the $\rho$-dependence (before:
failure after 32 steps).

### Column

`ColumnThetaCart` ($\theta$ perturbation, surface 305 K, $K$ = 10 m²/s,
$\Delta t = 300$ s, order 3): stable for one day with 500 m elements and with
a lowest element of 100 m (lowest node spacing 28 m), which is the
resolution of the applications. With 10 m (2.8 m lowest node spacing) and
72 m lowest elements it still fails at $\Delta t = 300$ s (stable at
$\Delta t = 30$ s); a 50 m element with a different stretching was stable,
so the limit is not only a function of the lowest element.

Open: the GPU regression, stretched grids (after the uniform grids work with
all physics), the exchange point of the surface layer, the subcell and
vertical positivity methods.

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

TJ16 without condensation on 16 elements stretched from 120 m at the ground
($n_{\text{Panel}}=4$, AMF, bottom-face fluxes, $\Delta t = 300$ s): with the
$\rho$-dependence of $J_D$ stable for 10 days with momentum diffusion and
drag (subcell Courant number up to 3.2 in the lowest element); without
momentum diffusion and drag it fails after 4.5 days. Before the
$\rho$-dependence the runs failed after 3.5–4.4 days. Postponed until the
uniform grids work with all physics.

### Vertical grid comparable to CGSEM (2026-12-13/14)

`--StretchType=ExpElem` (`Grids.AddExpElemStretchVerticalGrid!`): the
exponential stretching of CGSEM for nz·OrdPolyZ layers, every OrdPolyZ-th
face kept as element face. The mean node distance of the elements is then
the layer thickness of the CGSEM grid. TJ16 standard of CGSEM (64 layers,
30 m to 1500 m, $H$ = 30 km) gives 16 elements of order 4 with faces at 0,
162, 443, 855, 1414 m, …, 65 nodes per column against 64 layers, lowest
node distance 28 m (the former DG standard, 13 Geom elements of 400 m to
4500 m, has 69 m and 53 nodes).

TJ16 with condensation (SimpleMicrophysicsPot, $R_c = 10^{-3}$ s$^{-1}$),
DG Conservative, nPanel 20, order 4/4, $\Delta t$ = 50 s, against CGSEM
(nPanel 32, order 3, $\Delta t$ = 150 s, hyperviscosity $10^{15}$):

- the difference $	heta$ of the two lowest levels was 1.5–1.9 K (unstable)
  and −3.8 K (stable) with the Geom grid, 1.1 K and −2.2 K with ExpElem,
  CGSEM 0.9–1.0 K and −2.3 K; the near-surface gradient is the same
  ($pprox$ 0.03 K/m), the larger DG values were the larger node distance,
  not missing vertical transport;
- SST minus the air temperature of the lowest level (moist, $p = p_0(R_d
ho	heta/p_0)^{1/(1-\kappa_m)}$,
  $T = p/(
ho R_m)$): max / area mean / min 2.1 / −1.4 / −4.7 K (DG) and
  2.6 / −1.6 / −5.4 K (CGSEM) at day 0.5, mean about +0.2 K (DG) and
  +0.4 K (CGSEM) after day 10;
- the onset of convection depends on the horizontal dissipation only:
  DG without dissipation day 1, DG with `--HyperDDG=1e14` day 1.5–2, CGSEM
  with $10^{15}$ day 2.5–3 ($10^{14}$: day 1–1.5, $10^{13}$: day 1). DG is stable
  without horizontal dissipation; the dissipation is not needed for stability,
  it delays the transition into convection. After day 3–5 all runs have
  P = 1.2–1.6 mm/day (2 mm/day at day 25–30) and E = P from day 10; max $w$
  is 2.5–4.5 m/s in DG and 1.1–1.3 m/s in CGSEM.
- 30 days: both DG runs stable, CGSEM with $\Delta t$ = 150 s NaN between day 23
  and 24 (the job file uses 100 s).

## References

- D. M. W. Frierson, I. M. Held, P. Zurita-Gotor, A gray-radiation
  aquaplanet moist GCM. Part I, J. Atmos. Sci. 63, 2548–2566 (2006).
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
