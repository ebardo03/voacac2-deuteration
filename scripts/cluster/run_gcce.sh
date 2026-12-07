#!/bin/bash
#SBATCH -J vo_gcce
#SBATCH -p shared,sapphire
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 1-00:00
#SBATCH -o logs/%x_%A_%a.out
# usage:  sbatch --array=0-7 run_gcce.sh gcce      (one task per composition × r_dipole)
module load python
source activate chem10
cd ~/voacac2_deuteration
python cluster_run.py "$1" --task "$SLURM_ARRAY_TASK_ID" --workers "$SLURM_CPUS_PER_TASK"
