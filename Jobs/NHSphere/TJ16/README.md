# TJ16 aquaplanet (moist Held-Suarez) on Levante

Job files with the full setups:

- `Jobs/NHSphere/CG/TJ16Sphere_32Elem` (CGSEM, nPanel 32, 64 layers)
- `Jobs/NHSphere/DG/TJ16SphereDGQuad_20Elem` (DGSEM, order 4, nPanel 20, 16 elements)

The scripts here run them in chunks and print one line of global diagnostics after each
chunk (precipitation, evaporation, vapour, dry-mass drift, max horizontal and vertical wind
with their location, surface-layer theta and q_v jumps, SST minus air temperature, q_v range,
vertical Courant number):

- `cgtj16.jl`, `dgtj16.jl`: the drivers `Examples/DriverCG.jl` and `Examples/DriverDG.jl`
  followed by the chunk loop (env `NCHUNK`, `CHUNKDAYS`, `CHUNKHOURS`). `dgtj16.jl` works on
  several MPI ranks.
- `cgtj16.sh`, `dgtj16.sh`: Slurm scripts (account bb1143, A100), submitted from the
  CGDycore.jl directory; the output goes to `$OUT` (default `/scratch/b/$USER/{cg,dg}tj16/<job>`).

## 300-day runs (2026-12-16/17)

Restart every 10 days, chain of 12 h jobs (`Jobs/chain.sh`, `Documentation/RestartPlan.md`),
zonal means every 6 h from day 100, water budget once a day:

```bash
export CGPARAM="T0E=299,T0P=270"
M="--State=Moist --NumTr=2 --RhoVPos=6 --RhoCPos=7 --Microphysics=true
   --TypeMicrophysics=SimpleMicrophysicsPot --RelCloud=1e-3 --Rain=1 --RelaxH=1.0e-4 --EddyZa=50
   --StartAverageDays=100 --ZonalMeanHours=6 --WaterBudgetHours=24 --RestartHours=240"
O=/scratch/b/$USER/aqua300
# CGSEM, 1 GPU, days 95-300 in 4 h
Jobs/chain.sh 2 $O/cg/restart 300 Jobs/NHSphere/TJ16/cgtj16.sh --exclude=l50060 \
  --export=ALL,CHUNKDAYS=5,NCHUNK=60 -- $M --dtau=100 --SurfaceRobin=false --vtkFileName=$O/cg/run
# DGSEM, 4 GPUs, 300 days in 6.5 h
Jobs/chain.sh 2 $O/dg/restart 300 Jobs/NHSphere/TJ16/dgtj16.sh --exclude=l50060 --gpus=4 --ntasks=4 \
  --export=ALL,CHUNKDAYS=5,NCHUNK=60 -- $M --vtkFileName=$O/dg/run
```

Days 100-300:

| | P = E [mm/day] | jet | equatorial P [mm/day] | max w [m/s] | dry mass day 300 |
|---|---|---|---|---|---|
| CG | 2.05 | 63.5 m/s, 29 deg, 174 hPa | 12.1 | 1.0-1.7 | 1e-15 |
| DG | 2.01 | 60.5 m/s, 29 deg, 182 hPa | 12.5 | 2.7-4.4 | 4e-8 (fixed in 431d0e3) |

DG with saturation adjustment: the same call with `--TypeMicrophysics=Adjustment`.
