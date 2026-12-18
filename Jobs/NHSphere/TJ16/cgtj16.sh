#!/bin/bash
#SBATCH --job-name=cgtj16
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=12:00:00
#SBATCH --account=bb1143
#SBATCH --constraint=a100_80
#SBATCH --output=cgtj16-%j.log
# CGSEM TJ16 aquaplanet (Jobs/NHSphere/CG/TJ16Sphere_32Elem) on Levante in chunks with the
# diagnostics of Jobs/NHSphere/TJ16/cgtj16.jl. Submit from the CGDycore.jl directory:
#   sbatch Jobs/NHSphere/TJ16/cgtj16.sh [driver options]
# env NCHUNK, CHUNKDAYS, CHUNKHOURS (chunk length and number), OUT (output directory)
cd ${SLURM_SUBMIT_DIR:-.}
export JuliaDevice="GPU" JuliaGPU="CUDA" UCX_ERROR_SIGNALS=""
nvidia-smi -L
OUT=${OUT:-/scratch/b/$USER/cgtj16/$SLURM_JOB_ID}
mkdir -p $OUT
julia --project -e "using CGDycore, CUDA, MPI" 2>&1 | tail -2
sed 's|Examples/DriverCG.jl|Jobs/NHSphere/TJ16/cgtj16.jl|' Jobs/NHSphere/CG/TJ16Sphere_32Elem > $OUT/run.sh
srun --mpi=pmix -n 1 bash $OUT/run.sh --vtkFileName=$OUT/run --SimDays=${CHUNKDAYS:-10} \
  --SimHours=${CHUNKHOURS:-0} --PrintDays=10000 --OutputType=VTK "$@" 2>&1 | \
  grep --line-buffered -v "sum(abs\|Info: Iteration"
