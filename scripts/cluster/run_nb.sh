#!/bin/bash
#SBATCH -J vo_nb
#SBATCH -p shared,sapphire
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 1-00:00
#SBATCH -o logs/%x_%j.out
# Runs the whole v4 notebook on the cluster. Anything missing from the cache is computed here (16 cores)
# and saved to cache/vo_cce_cache_combined*.pkl, so the notebook can never come back with gaps.
module load python
source activate chem10
cd ~/voacac2_deuteration
export VO_WORKERS=$SLURM_CPUS_PER_TASK
jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 voacac2_T2_pipeline_v4.ipynb
echo "NOTEBOOK DONE"
