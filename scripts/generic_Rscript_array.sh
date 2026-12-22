#!/bin/bash
#SBATCH --job-name=rscript_exec
#SBATCH --partition=cpu
#SBATCH --time=20:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=100G
#SBATCH --array=0-29%4
#SBATCH --output=/home/vreffo/scFound_bench/outputs/rscript_exec-%A_%a.out
#SBATCH --error=/home/vreffo/scFound_bench/logs/rscript_exec-%A_%a.err

set -euo pipefail

SCE=/projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS
DATASETS=(raw_log libsize scran scGPT geneformer)
CLASSIFIERS=(rf knn)
SEEDS=(4 40 400)
USE_RANDOM=TRUE

# Converte l'indice dell'array in (sce, dataset, classifier)
i=$SLURM_ARRAY_TASK_ID
nC=${#CLASSIFIERS[@]}
nD=${#DATASETS[@]}
nS=${#SEEDS[@]}
CLASSIFIER=${CLASSIFIERS[$(( i % nC ))]}
DATASET=${DATASETS[$(( (i / nC) % nD ))]}
SEED=${SEEDS[$(( i / (nC * nD) % nS ))]}

echo "Job: ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} | Host: $(hostname) | Start: $(date)"
echo "dataset=$DATASET | classifier=$CLASSIFIER | seed=$SEED"

module purge
module load micromamba/bioc-3.23

Rscript /home/vreffo/scFound_bench/r_scripts/predicts/quality_prediction/pipeline.R \
  "$SCE" "$DATASET" "$CLASSIFIER" "$SEED" "$USE_RANDOM"

echo "End: $(date)"