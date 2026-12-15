# Restart for DGSEM and CGSEM (plan, 2026-12-14)

Decisions: ADIOS2 BP5, restart independent of the decomposition. Interpolated
starts (CG → DG, other orders) are a later, separate step.

## 1 Present state

- No restart: `Integration.TimeStepper` starts with `time = 0`, the bench
  scripts chain TimeStepper calls inside one Slurm job (12 h limit).
- ADIOS2 (BP5, MPI) is used for the CGSEM sphere output
  (`src/Outputs/adiosSphere.jl`); ADIOS2_jll is built without CUDA, Levante has
  no ADIOS2 module.

## 2 Format

- One ADIOS2 BP5 directory per restart time, `restart_<day>.bp`.
- Key: global element number `FG` (`Grid.Faces[iF].FG`). Variable `U` with
  global shape `(N^2, M, nz, NumFacesGlobal, NV)`, Float64. DG writes its
  element nodes, CG the element-local copy of its continuous nodes (gathered
  with `Glob`; shared nodes appear more than once with the same values).
  Every rank writes one block per contiguous run of its FG numbers.
  A restart written on p GPUs can be read on any number of GPUs.
- Per-column fields (`PrecipAcc`): global shape `(N^2, NumFacesGlobal)`,
  for CG gathered the same way.
- Attributes, checked on reading: format version, CG/DG, OrdPoly, OrdPolyZ,
  nPanel, nz, H, StretchType, dzBottom, dzTop, grid type, ModelType, State,
  NumV, NumTr, the positions of the tracers, FloatType, dt, git commit, time.
- Atomic: written to `restart_<day>.bp.tmp`, renamed by rank 1 after close;
  the last `--RestartKeep` restarts are kept.

## 3 Contents

| item | note |
|---|---|
| `U`, all columns (NumV, TKE, tracers, EDMF) | Float64 |
| time, step, dt | Rosenbrock is one-step, no history |
| `Model.Condensation.PrecipAcc` | per column |
| `UAver`, `iAv` | if averaging is active |
| `ZonalMean`, `WaterBudget` accumulators | statistics continue |

Not saved (recomputed from U or static): Aux, KV, surface data, Jacobian,
caches, metric, land classes.

## 4 Output from the GPU

1. Pack kernel on the device (restart layout, FG order), one asynchronous copy
   into pinned host memory, ADIOS2 BP5 `AsyncWrite`. Works for CUDA, CPU, Metal.
2. Optional: ADIOS2 built with CUDA on Levante (via Preferences),
   `adios2_set_memory_space(var, GPU)`, no host copy.

## 5 Reading

- Options: `--RestartRead`, `--RestartWriteDays`, `--RestartWriteHours`,
  `--RestartDir` (default `/scratch/b/b383021/restart/<job name>`),
  `--RestartKeep`, `--RestartWallMargin`.
- Each rank reads the FG runs of its elements, one copy to the device;
  DG unpacks, CG scatters with `Glob`.
- Drivers skip `InitialConditions` with `--RestartRead`; TimeStepper gets a
  start time t0 (SimDays counted from t0, output numbering and averaging
  start continue).

## 6 Long runs on Slurm

- Write a restart and stop when `SLURM_JOB_END_TIME` minus now is below
  `--RestartWallMargin` (default 10 min).
- `Jobs/chain.sh`: N jobs with `--dependency=afterok`, each starts from the
  newest restart in `RestartDir`; `--EndDays` ends the whole run (Section 13).
- Bench scripts keep their diagnostics, the chunks continue the time.

## 7 Tests

1. Same decomposition, CPU and GPU, CG and DG: 2 days against 1 + restart + 1
   day, difference 0 in Float64.
2. Write on 1 GPU, read on 4 and vice versa: identical state after reading.
3. Wrong nz or order: clear error.
4. Short time limit: restart written, next job of the chain continues.
5. PrecipAcc, zonal means, water budget continue.

## 8 Steps

| step | content | estimate | status |
|---|---|---|---|
| A | `src/Outputs/Restart.jl`: pack/unpack (DG, CG), ADIOS2 write/read, metadata | 1 day | done 2026-12-14, tested |
| B | TimeStepper start time, restart interval, wall-time check | 0.5 day | done 2026-12-14, tested |
| C | drivers, command-line options, accumulators | 0.5 day | done 2026-12-14, tested |
| D | tests 1–3, CPU (nPanel 2) and GPU | 0.5 day | done 2026-12-15, tested |
| E | chain script, tests 4–5, documentation | 0.5 day | done 2026-12-15, tested |
| F | CUDA-enabled ADIOS2 (optional) | open | |

## 9 Test of step A (2026-12-14, job 29737251)

`bench/restarttest.sh` / `bench/restarttest.jl` (on Levante): TJ16 initial state, nPanel 6, nz 8,
DG (ExpElem, order 4/4) and CG (job file of the TJ16 standard). Written on 1 rank, read on 2,
the read data written again and compared with the first file on 1 rank; the same from 2 to 1 rank.

- round trip on the same ranks: U and the column field exact (difference 0), DG and CG;
- file written from the data read with the other number of ranks: bitwise identical to the
  first file, DG and CG, 1 → 2 and 2 → 1 ranks;
- DG: the read state equals the own initial state of the other decomposition exactly; CG
  differs by 2.7e-11 (7.8e-14 relative), also lon by 1e-16: the CG initial state and metric
  average the shared nodes over the ranks, they are not bitwise independent of the
  decomposition, the restart is;
- a wrong nz is refused with a message.

Known: an Int scalar (step) comes back as Float64; step B stores the step as Float64 and rounds.

## 10 Test of step B (2026-12-14, jobs 29740117, 29740708)

`bench/restartBtest.sh` / `restartBtest.jl` (on Levante), same setups as in Section 9, 1 and 2
GPUs: one hour with a restart every 30 min, then from the 30-min restart the second half again;
wall-time margin larger than the rest of the job; RestartKeep = 2.

- DG: continuation bitwise equal to the uninterrupted run (1 and 2 GPUs);
- CG: differences of 2e-13 to 6e-13 (round-off). `restartBdiag.jl`: two continuations from the
  same restart differ by the same amount from each other, and one step from the same state twice
  differs by 1e-14: CGSEM is not bitwise reproducible from run to run on the GPU (the assembly
  of the shared nodes adds with `@atomic`, the order of the additions varies). DGSEM has no atomic
  assembly. The restart itself is exact for both;
- wall stop after 10 steps with a restart, 2 restarts kept, `latest` correct;
- write time 0.01–0.09 s per restart for this grid (the first one 0.8–1.6 s with compilation);
  the asynchronous copy is postponed until a measurement on the TJ16 grid (step D) shows a need.

`TimeStepper.StartTime` is the end time of the last call, so the chunks of the bench scripts
continue the time (before: every call started at 0).

## 11 Step C (2026-12-14, jobs 29741668, 29742142)

Options `--RestartHours` (0: none), `--RestartDir` (default vtkFileName * "_restart"),
`--RestartKeep` (2), `--RestartWallMargin` (600 s), `--RestartRead` (a restart_*.bp file or a
restart directory, then the restart named in its `latest`; SimDays etc. count from its time).
The drivers call `Outputs.RestartReadState!` directly before the time stepper. The restart holds
in addition the output counter, the zonal-mean sums (MPI-reduced, after reading on rank 0) and
clocks, the next water-budget time; the time average UAver is read by the first TimeStepper call
(`RestartReadAverage!`). After a restart the ADIOS2 output and the water budget are appended.
The averaging is active when it starts before StartTime + SimTime (before: before SimTime).
Removed in the TimeStepper: a call of `unstructured_vtkSphere` for UAver with missing arguments
(no method for DG, never reached in CG).

Test `bench/restartCtest.sh` (TJ16 small grid as in Section 9): A one hour with restarts every
30 min, averaging from the start, zonal means every 15 min (CG: water budget, ADIOS2 output);
C1 (1 GPU) and C2 (2 GPUs) from the restart of A at 30 min.

- DG C1: U, UAver, zonal sums, zonal-mean file bitwise equal to A; C2: 1e-10 relative
  (other decomposition);
- CG C1: U 1e-15, PrecipAcc 5e-14, zonal sums 1e-13 relative (atomic assembly); water-budget
  lines appended, equal to those of A; ADIOS2 output appended (6 steps after A, C1, C2);
- CG C2: zonal sums 23 % and water budget 3 % too large. Not the restart: CGSEM counted the
  columns on the boundaries between ranks on each rank, the samples after the restart are taken
  on 2 ranks. Fixed 2026-12-15 (6abc5e6): the weights are masked with CG.MasterSlave; C2 now
  1e-13 relative (job 29756818);
- CG had no time average UAver: DriverCG did not pass StartAverageDays to Global.Output (fixed
  in 6abc5e6);
- the output counter of C is larger by one: the continued run writes its start state again
  (in a chain it overwrites the last output of the job before with the same state).

## 12 Step D (2026-12-15, jobs 29757354, 29758232, 29759285)

`bench/restartDtest.sh` on the TJ16 grids of the 125-day runs: A two hours with a restart every
hour, C1 (same ranks) and C2 (other ranks) from the restart of A at one hour.

| case | C1 | C2 | restart size | write / read |
|---|---|---|---|---|
| DG ExpElem 16 o4, nPanel 20, dt 50, 4 GPUs, C2 on 1 | bitwise | 1.2e-9 rel. | 512 MB | 0.8–2.7 s / 1.8–2.0 s |
| DG with HyperDDG 1e14, 1 GPU | bitwise | – | 512 MB | 0.8–2.7 s / 1.9 s |
| CG TJ16Sphere_32Elem, dt 100, 4 GPUs, C2 on 1 | 2e-15 rel. | 2e-15 rel. | 656 MB | 0.6–3.2 s / 2.1–2.5 s |
| CPU DG nPanel 4, nz 4, 1 rank | bitwise | – | 5 MB | 0.6–1.7 s / 1.5 s |
| CPU CG nPanel 6, nz 8, 1 rank | bitwise | – | 3 MB | 0.9–1.7 s / 1.5 s |

- the first write of a run includes the compilation; at one restart per day the time is
  negligible, the asynchronous copy (and step F) is not needed;
- the C2 difference of DG grows from 1e-10 (30 min, Section 11) to 1e-9 (1 h): other order of
  the sums on 1 GPU;
- `--HyperDDG` stops with more than one process (`DGSEM/HyperViscosity.jl`); the stable long DG
  runs therefore run on 1 GPU until the hyperviscosity has an MPI exchange;
- CPU CG with the restart crashed in the garbage collector: ADIOS2.jl `data(attribute)` reads a
  string attribute into a buffer of exactly its length, the C library writes the terminating 0
  behind it; with a length that is a multiple of 8 (`zFaces`, 264 characters) this overwrites the
  Julia heap. `RestartRead!` reads string attributes with `adios_attribute_value` (buffer + 64);
- CPU CG on nPanel 4, nz 16 runs into NaN between 1 and 1.5 h, on the GPU the same (equal to 13
  digits before): the coarse grid, not the backend or the restart;
- the water budget gave half the Earth's surface and mass: `Metric.MMass` had a factor 0.5 too
  much (the reference element is -1..1); fixed in 6abc5e6, area now 5.101e14 m^2.

## 13 Step E (2026-12-15, jobs 29769652–29769660)

- `--EndDays` (`TimeStepper.EndTime`): end of the whole run; a job does not integrate beyond it,
  whatever SimDays says, and at the end writes `RestartDir/finished`;
- `TimeStepper.WallStop`: true when the job stopped at `--RestartWallMargin`; the TJ16 bench
  scripts end their chunk loop with it and count the chunks in model time;
- `Jobs/chain.sh N RESTARTDIR ENDDAYS jobscript [sbatch options --] [driver options]`: copies the
  job script to `RESTARTDIR/chain_<script>` with a check in front (exit 0 if `finished` exists,
  `--RestartRead=RESTARTDIR` if `latest` exists) and submits N jobs with `--dependency=afterok`.
  A cut chain is continued by the same call.

Test `bench/chainDG.sh`: DG TJ16, nPanel 6, nz 8, ExpElem o4, dt 50, 1 GPU, `--EndDays=1.5`.
Reference one job (`--RestartHours=36`); chain of 6 jobs of 15 min, `--RestartHours=6`,
`--RestartWallMargin=720`:

| job | result |
|---|---|
| 1 | wall stop at 500 s, restart written |
| 2 | read the restart at 500 s, ran to 129600 s, wrote `finished` |
| 3–6 | `chain: run finished`, exit after 1 s |

The final restart of the chain is bitwise equal to the reference in U, UAver, the zonal sums and
clocks, step and time (only the vtk counter differs by 1, the restarted job writes its first
output again). The restart interval counts from the start of each job (restarts at 500 + k 21600
s), the end of the run always gets a restart.
