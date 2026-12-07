#!/bin/bash
#SBATCH -J vo_v4
#SBATCH -p shared,sapphire
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 0-12:00
#SBATCH -o logs/%x_%A_%a.out
# usage:  python cluster_run.py list v4   →  prints the exact sbatch line (only tasks that still have work)
module load python
source activate chem10
cd ~/voacac2_deuteration
python cluster_run.py "$1" --task "$SLURM_ARRAY_TASK_ID" --workers "$SLURM_CPUS_PER_TASK"
