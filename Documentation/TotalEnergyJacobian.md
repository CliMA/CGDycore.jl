# Vertical HDG Jacobian for the total energy (notes, 2026-12-25)

State `DryTotalEnergy` of the conservative DGSEM: rho, rho v, rho E with
rho E = rho e + 1/2 rho |v|^2 + rho phi, the fluxes TotalEnergyEC (volume) and
RiemannLMARSTotalPM (interface, default since 2026-12-31, section 6.4),
time integration HEVI Rosenbrock-W (SSP-Knoth)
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

## 6 Dry Held-Suarez: rho theta, rho e, rho E

Setup: Levante A100, DG nPanel 20, nz 13 uniform, H 30 km, OrdPoly 4/4,
SSP-Knoth + HDG, Rayleigh damping of the radial momentum above 20 km
(Relax 1e-3, RelaxH 0), averages of the zonal means over days 200-1000
(scratchpad scripts hstest.jl, zmplot.jl, zmsym.jl).

### 6.1 Forcing and sponge

The relaxation of Held and Suarez dT/dt = -k_T (T - T_eq) belongs to a
hydrostatic model, the heating is Q = -cp k_T (T - T_eq) at constant pressure:

- rho theta: F = -rho theta k_T (T - T_eq) / T (unchanged, already consistent),
- rho e, rho E: F = -rho cp k_T (T - T_eq) (was cv, too weak by gamma),
- rho E: Rayleigh friction without frictional heating, F_E += v . F_v.

The sponge damps only rho w; for rho E the damped kinetic energy is removed
from rho E as well (`--DampEnergy=true`, default), rho theta and rho e need
nothing.

### 6.2 Time step

dt 85: rho theta NaN at day 35 (30238456), rho E at day 61 (30238457), both
sudden, without hyperviscosity. dt 70: stable for 100 and 1000 days.

### 6.3 Comparison, dt 70, 1000 days

| run | job | fluxes | result |
|---|---|---|---|
| rho theta | 30244082 | KennedyGruberGrav / RiemannLMARS | 1000 d |
| rho e | 30269743 | EnergyEC / RiemannEnergyES | 1000 d |
| rho E ExactH | 30244083 | TotalEnergyEC / RiemannLMARSTotal | 1000 d |
| rho E JacTE=Theta | 30288674 | as above | NaN day 352 |
| rho E NoPhi | 30288675 | as above, no phi in E | 1000 d |
| rho E DampEnergy=false | 30300456 | as above | NaN day 260 |
| rho E RiemannLMARSTotalPM | 30324790 | f_E = vM (rho E)_up + pM vM | NaN day 662 |

Troposphere: all forms agree (T < 0.5 K, jets 30.4-31.4 m/s, eddy fluxes
within 6 %). rms(rho theta - rho e) is at the noise level rms(NH - SH)
(u 0.58 vs 0.47-0.77 m/s, EKE 4.7 vs 4.5).

Equatorial upper layer (|lat| < 10, mean):

| z km | rho theta u/T/EKE | rho e u/T/EKE | rho E u/T/EKE | rho E PM u/T/EKE |
|---|---|---|---|---|
| 23.1 | 0.7/196.2/40 | 0.4/196.3/45 | 2.4/197.3/33 | -3.1/196.4/42 |
| 25.4 | -4.2/195.3/101 | -2.9/195.3/108 | 4.3/196.6/30 | -13.3/195.7/51 |
| 27.7 | -4.8/194.9/79 | -7.4/195.0/103 | 7.1/195.5/39 | -5.2/196.4/74 |

(PM averaged over days 200-661 only.) rho E has westerlies, a warm anomaly
of 1.0-1.3 K at 23-26 km and a third of the eddy kinetic energy. Not the
cause: internal variability (rho theta and rho e agree), the Jacobian (Theta),
phi in E (NoPhi identical to rho E, rms du 0.73 = noise), the sponge energy
term (DampEnergy=false, EKE 25-32).

### 6.4 Interface flux

CGDycore TotalEnergyEC + RiemannLMARSTotal is the TrixiAtmo formulation
(flux_ranocha, flux_nonconservative_isothermal, FluxLMARS with
f_E = vM (rho E + p_up)_up). The momentum flux does the pressure work with pM,
the energy flux with p_up; the difference (p_up - pM) vM =
vM (+-1/2 [[p]] + 1/2 cS rho [[v_n]]) goes into the internal energy. With the
pressure work pM vM (`--InterfaceFluxDG=RiemannLMARSTotalPM`) the warm anomaly
disappears and the EKE rises to 50-74, about half way to rho theta / rho e.
PM breaks down at dt 70 (day 662) but runs 1000 days at dt 60 (30356767,
10:59 h, dE -0.0204):

| z km | rho theta u/T/EKE | rho E PM dt 60 u/T/EKE |
|---|---|---|
| 23.1 | 0.7/196.2/40 | 1.1/196.6/42 |
| 24.2 | -0.4/195.5/59 | 2.5/195.9/43 |
| 25.4 | -4.2/195.3/101 | 1.5/195.5/64 |
| 26.5 | -4.2/195.5/77 | -0.9/195.0/73 |
| 27.7 | -4.8/194.9/79 | -3.8/194.5/80 |

rms(PM dt 60 - rho theta) over the zonal mean: u 0.94 m/s, T 0.21 K, EKE 5.6
(rho E default: 1.99, -, 9.0); noise rms(NH - SH) u 0.41, EKE 3.6. The warm
anomaly is gone (for wind and EKE see 6.5: rho theta at dt 60 differs from
dt 70 by as much).
RiemannLMARSTotalPM is therefore the default interface flux for rho E.

`--InterfaceFluxDG=RiemannTotalEnergyES` is RiemannEnergyES in total energy
form: f_rho = {{rho}}_log vM, v and e upwinded with f_rho and

    f_E = f_rho (e^ - 1/2 sign(f_rho) [[e]] + 1/2 |v_up|^2 - 1/4 |[[v]]|^2 + {{phi}}) + pM vM,

the left/right internal energy fluxes of RiemannEnergyES plus the kinetic
energy implied by the momentum and mass fluxes (the frictional heating dK is
the term -1/4 |[[v]]|^2). At dt 70 (30356882) it breaks down suddenly at day
75 (day 74: dE -0.0181, Ekin 5.40, max|w| 57 m/s), with Tmin 181-182 K at the
top level (27.7-28.8 km) on the equator just before, earlier than all LMARS
variants.

### 6.5 dt 60: rho theta and RiemannTotalEnergyES

Both run 1000 days: rho theta 30377962 (10:08 h), RiemannTotalEnergyES
30377963 (11:03 h, dE -0.0206, dmass 6e-16).

| z km | rho theta dt 70 | rho theta dt 60 | rho E PM dt 60 | rho E ES dt 60 | rho E default dt 70 |
|---|---|---|---|---|---|
| 23.1 | 0.7/196.2/40 | 2.3/196.0/28 | 1.1/196.6/42 | 2.9/197.0/37 | 2.4/197.3/33 |
| 24.2 | -0.4/195.5/59 | 1.6/195.5/31 | 2.5/195.9/43 | 4.5/196.3/31 | 3.3/196.8/31 |
| 25.4 | -4.2/195.3/101 | 0.4/195.0/47 | 1.5/195.5/64 | 4.3/195.9/34 | 4.3/196.6/30 |
| 27.7 | -4.8/194.9/79 | -6.6/193.9/106 | -3.8/194.5/80 | 2.0/194.5/45 | 7.1/195.5/39 |

(u/T/EKE, mean over |lat| < 10.) rms of the zonal-mean difference:

| pair | u | T | EKE |
|---|---|---|---|
| rho theta dt 60 - dt 70 | 1.13 | 0.26 | 6.9 |
| PM dt 60 - rho theta dt 60 | 0.96 | 0.23 | 6.3 |
| rho e - rho theta dt 60 | 1.17 | 0.29 | 7.3 |
| ES dt 60 - rho theta dt 60 | 1.61 | 0.35 | 8.8 |
| default dt 70 - rho theta dt 60 | 2.07 | 0.38 | 8.2 |

rho theta itself moves by as much between dt 70 and dt 60 as PM does from
rho theta: at dt 60 it has the westerlies and the low EKE at 22-25 km that
were taken as the rho E signature. The wind and EKE of this layer (a slow,
QBO-like oscillation) are not converged in 800 days and do not separate the
forms. The robust signal is the temperature at 23-26 km relative to rho
theta (both dt): default +1.1-1.3 K, ES +0.6-0.9 K, PM +0.2-0.5 K, rho e
+0.0-0.2 K. ES runs at dt 60 but, although it has the pressure work pM vM,
stays close to the default in temperature; the reason (log-mean mass flux,
upwinding of e) is open.

Where rho theta dt 60 and dt 70 differ (mean of dt 60 - dt 70 in boxes, both
hemispheres folded): below 18 km at most 0.7 m/s, 0.3 K, 4 m2/s2, below the
hemispheric asymmetry of the runs (up to 2 m/s). Over the equator (|lat| < 20)
dt 60 has westerlies at 20-26 km (+3 to +6 m/s, max +9 at 20.8 km) and
easterlies above 28.5 km (-3.5), EKE -19 to -33 at 20-26 km and +11 to +18
above, T +0.3-0.4 K at 15-23 km and -1.0 K at 26-28.5 km, in thermal wind
balance with the shear: the two runs average different phases of the slow
equatorial oscillation. The noise estimate rms(NH - SH) does not see this,
the band |lat| < 10 is its own mirror and the oscillation is symmetric
(asymmetry 0.01 K, 0.1-0.4 m/s there). The rho E default is 1.6 K warmer than
rho theta dt 60 at 23-26 km, where the rho theta phase shift changes T by
only -0.2 K; this warm anomaly is the one difference larger than the spread
of rho theta. RiemannLMARSTotalPM stays the default as the flux with the
smallest warm anomaly.

## 7 Open

- The equatorial layer 21-28 km is not converged in 800-day means (6.5).
- The rho E runs other than ExactH/NoPhi break down suddenly at dt 70
  (day 260-662), each with T 182 K at 16 km near the equator just before.
- Strong surface jet in the stretched-grid runs (|v|max 64 m/s at the lowest
  node, 67.5 N at day 12) for all energy forms, to be checked.
- Moist total energy.
