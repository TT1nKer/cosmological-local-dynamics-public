#!/bin/bash
#SBATCH --job-name=12-comet-twin
#SBATCH --array=0-23%6
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=01:30:00
#SBATCH --output=logs/twin_%A_%a.log
# Noise-only twins on Queen's CAC Frontenac. Submit from the repository root:
#   sbatch scripts/slurm/comet_twin.sbatch [draws] [source directory] [output directory] [model] [scale]
# Frontenac is shared across projects: keep the %6 throttle and the 12- name prefix.
module load python/3.13.2
source "${COMET_VENV:-$HOME/comet_twins/venv}/bin/activate"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd scripts
python comet_twin.py --draws "${1:-1000}" --workers "$SLURM_CPUS_PER_TASK" \
  --source "../${2:-results/comet_weighting}" --out "../${3:-tmp/comet_twins/gaussian}" \
  --model "${4:-gaussian}" --scale "${5:-1}" --shard "$SLURM_ARRAY_TASK_ID/$SLURM_ARRAY_TASK_COUNT"
