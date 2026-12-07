#!/bin/bash
#SBATCH -J vo_cce
#SBATCH -p shared,sapphire
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 0-06:00
#SBATCH -o logs/%x_%A_%a.out
# usage:  sbatch --array=0-80 run_array.sh heatmap63      (one array task per composition)
module load python
source activate chem10
cd ~/voacac2_deuteration
python cluster_run.py "$1" --task "$SLURM_ARRAY_TASK_ID" --workers "$SLURM_CPUS_PER_TASK"
