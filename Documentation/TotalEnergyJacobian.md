# Vertical HDG Jacobian for the total energy (notes, 2026-12-25)

State `DryTotalEnergy` of the conservative DGSEM: rho, rho v, rho E with
rho E = rho e + 1/2 rho |v|^2 + rho phi, the fluxes TotalEnergyEC (volume) and
RiemannLMARSTotal (interface), time integration HEVI Rosenbrock-W (SSP-Knoth)
with the vertical HDG solver (`src/DGSEM/JacHDG.jl`). Option `--JacTE`.

## 1 Problem

With the exact vertical linearisation of the rho E equations (`--JacTE=Exact`)
the dry baroclinic wave crashed:

| case | Exact |
|---|---|
| Mac CPU, nPanel 6, ExpElem dzBottom 30 / dzTop 1500, nz 16, dt 80 | NaN day 6-7 |
| Levante GPU, nPanel 20, nz 13, dt 85 | NaN day 10.4 |
| Mac CPU, dry Held-Suarez, nPanel 6, stretched nz 16, dt 50 | NaN day 0.3 |

rho theta and rho e (internal energy) with the same grids and time steps are
stable.

## 2 Cause

In the HEVI Rosenbrock-W step the horizontal momentum rows of the Jacobian are
zero, so the horizontal momentum increment is x_h = b_h (no vertical
coupling). The pressure

    p = (gamma - 1) (rho E - 1/2 |rho v|^2 / rho - rho phi)

depends on the horizontal momentum, dp/d(rho v_h) = -(gamma - 1) v_h. The
vertical solve has to contain this term with the known increment x_h,
otherwise the pressure increment of the stage is wrong by
(gamma - 1) v_h . x_h. In the jet (|v_h| ~ 50-80 m/s) this error is large and
the run blows up once the baroclinic wave grows.

rho theta has no such term (p depends only on rho theta), rho e neither.

## 3 Fix (`--JacTE=ExactH`, default)

Change of variables E~ = E - v_h . (rho v_h) in the energy row of the vertical
system, per node with the horizontal velocity v_h = v - n (n . v) of the
linearisation state (n the vertical unit vector):

    in:   b_X~ = b_E - phi b_rho - v_h . b_rhov
    out:  x_E  = x_X~ + phi x_rho + v_h . x_rhov

The shift is linear and pointwise, the stage increments stay in flux form,
total energy is conserved to round-off.

Code: `JacHDG.TH`, `FillHorizontalVelocity!` / `HorizontalVelocityKernel!`
(TrV = v_h), input and output of `ldivHDGVerticalKernel!`.

The other options:

- `Exact`: without the v_h term (crashes, kept for comparison).
- `Theta`: rho theta Jacobian with the change of variables
  rho E <-> rho theta as in TrixiAtmo (`JacobianVerticalTwoSided`). It contains
  the term implicitly through v . b_rhov. Stable, but dE drifts (~1e-8 at
  day 12).

## 4 Study with TrixiAtmo

TrixiAtmo f59ae02, baroclinic wave, polydeg 4, 20 x 13 trees, 30 km uniform,
SSPRW32, dt 85, A100 Float64, 12 days. The stock solver uses the rho theta
Jacobian (change of variables). A generic banded column Jacobian
(`genjac.jl`, verified against the stock solver to 1e-12) was used for the
rho E variants: E0 (pure flux Jacobian), + gravity work -g rho w in the
energy row (G), + 1/2 |v|^2 in dp/drho (R), + w terms (W), all (FULL), and
pressure-based variants (P0, PQ, PFULL).

- without the v_h term (energyJ and all generic variants): NaN day 9
  (P0 day 1), they follow the stable trajectory until day 8;
- with the v_h term (suffix H): all variants stable 12 days.

| variant | day-12 max\|w\| | max\|v\| | min ps [hPa] |
|---|---|---|---|
| E0H | 1.132 | 86.22 | 903.95 |
| EGH | 1.043 | 80.95 | 903.93 |
| ERH | 1.097 | 86.59 | 903.90 |
| EGRWH | 1.027 | 80.04 | 903.93 |
| EFULLH | 1.026 | 79.97 | 903.93 |
| PQH | 1.034 | 80.20 | 903.93 |
| PFULLH | 1.033 | 80.17 | 903.93 |
| stock (rho theta, change of variables) | 1.031 | 80.05 | 903.93 |

The gravity work term in the energy row improves the accuracy (E0H, ERH
differ in max|v| by 6 m/s), the v_h term decides the stability.

## 5 Results of ExactH in CGDycore

Mac CPU, DG nPanel 6, OrdPoly 4/4, ExpElem dzBottom 30 / dzTop 1500, nz 16,
dt 80, 12 days:

| day | ExactH dE | Ekin | max\|rho w / rho\| | Theta dE | Theta Ekin |
|---|---|---|---|---|---|
| 7 | 0.0 | 1.007 | 25.4 | -5e-11 | 1.007 |
| 10 | 0.0 | 1.071 | 65.4 | 2.2e-9 | 1.071 |
| 12 | 0.0 | 1.146 | 36.2 | 4.6e-9 | 1.146 |

Levante A100, nPanel 20, nz 13, dt 85, 12 days (ExactH 30226060,
Theta 30212254):

| day | ExactH dE | dS | Ekin | max\|rho w / rho\| | Theta dE | Theta Ekin |
|---|---|---|---|---|---|---|
| 7 | -2e-16 | 1.17e-9 | 1.007 | 23.8 | -3.6e-11 | 1.007 |
| 10 | 0.0 | 2.5e-7 | 1.077 | 37.1 | -3.4e-9 | 1.077 |
| 12 | 2e-16 | 8.85e-7 | 1.169 | 43.7 | -9.2e-9 | 1.169 |

Same trajectory as Theta, dE at round-off.

## 6 Open

- Dry Held-Suarez with rho E and ExactH (crashed with Exact at day 0.3).
- Strong surface jet in the stretched-grid runs (|v|max 64 m/s at the lowest
  node, 67.5 N at day 12) for all energy forms, to be checked.
- Moist total energy.
