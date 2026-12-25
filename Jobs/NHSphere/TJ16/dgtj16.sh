#!/bin/bash
#SBATCH --job-name=dgtj16
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=12:00:00
#SBATCH --account=bb1143
#SBATCH --constraint=a100_80
#SBATCH --output=dgtj16-%j.log
# DGSEM TJ16 aquaplanet (Jobs/NHSphere/DG/TJ16SphereDGQuad_20Elem) on Levante in chunks with the
# diagnostics of Jobs/NHSphere/TJ16/dgtj16.jl. Submit from the CGDycore.jl directory:
#   sbatch [--gpus=4 --ntasks=4] Jobs/NHSphere/TJ16/dgtj16.sh [driver options]
# env NCHUNK, CHUNKDAYS, CHUNKHOURS, CHUNKMINUTES (chunk length and number), OUT (output
# directory), COLDUMP=1 (columns of max |w| and max u_h after every chunk)
cd ${SLURM_SUBMIT_DIR:-.}
export JuliaDevice="GPU" JuliaGPU="CUDA" UCX_ERROR_SIGNALS=""
nvidia-smi -L
OUT=${OUT:-/scratch/b/$USER/dgtj16/$SLURM_JOB_ID}
mkdir -p $OUT
julia --project -e "using CGDycore, CUDA, MPI" 2>&1 | tail -2
sed 's|Examples/DriverDG.jl|Jobs/NHSphere/TJ16/dgtj16.jl|' Jobs/NHSphere/DG/TJ16SphereDGQuad_20Elem > $OUT/run.sh
srun --mpi=pmix -n ${SLURM_NTASKS:-1} bash $OUT/run.sh --vtkFileName=$OUT/run --SimDays=${CHUNKDAYS:-10} \
  --SimHours=${CHUNKHOURS:-0} --SimMinutes=${CHUNKMINUTES:-0} "$@" 2>&1 | grep --line-buffered -v "sum(abs\|Info: Iteration"
