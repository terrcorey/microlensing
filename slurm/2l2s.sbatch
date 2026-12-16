#!/bin/bash
# scratch/fit_2l2s.py: every argument is passed on.
# Pool() sizing: see 2l1s_fit.sbatch's PYTHON_CPU_COUNT note.

#SBATCH --job-name=2l2s
#SBATCH --partition=large-short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem-per-cpu=2G
#SBATCH --time=1-12:00:00   # ~1 s per chi2: two finite sources through a binary lens
#SBATCH --output=output/slurm-%x-%j.out
#SBATCH --error=errors/slurm-%x-%j.err

set -euo pipefail
cd "$HOME/work/microlensing"

source .venv/bin/activate
# lc_models.py probes torch.cuda on import; on these CPU nodes that emits a
# driver-too-old UserWarning per process (and per Pool worker) -- noise in .err.
export PYTHONWARNINGS="ignore::UserWarning:torch.cuda"
# stdout to a file is block-buffered -- without this, prints only reach .out in chunks.
export PYTHONUNBUFFERED=1
export PYTHON_CPU_COUNT=$SLURM_CPUS_PER_TASK
# one BLAS thread per worker: 24 workers x a BLAS pool each would oversubscribe the 24 cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 scratch/fit_2l2s.py "$@"
