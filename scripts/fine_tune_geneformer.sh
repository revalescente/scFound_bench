#!/bin/bash
#SBATCH --job-name=fine_tune_geneformer
#SBATCH --output=/home/%u/scFound_bench/outputs/geneformer-%j.out
#SBATCH --error=/home/%u/scFound_bench/logs/geneformer-%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16            # 16 core CPU per velocizzare i dataloader e il multithreading
#SBATCH --mem=128G                    # RAM di sistema abbondante per dataset single-cell
#SBATCH --time=24:00:00               # Limite di tempo (hh:mm:ss)
#SBATCH --partition=gpu
#SBATCH --gres=gpu:nvidia_h200_nvl:1 

# ==============================================================================
# 1. AMBIENTE E MODULI
# ==============================================================================
set -euo pipefail


# ==============================================================================
# 2. MONITORAGGIO E VERIFICA GPU
# ==============================================================================
echo "Job ID: $SLURM_JOB_ID"
echo "iniziato il: $(date)"
echo "Esecuzione sul nodo: $(hostname)"
echo "--- GPU Assegnata ---"
nvidia-smi

# Carica l'ambiente
module purge
module load micromamba/huggingface

# Ottimizzazioni d'ambiente
export TOKENIZERS_PARALLELISM=false
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True


# ==============================================================================
# 3. ESECUZIONE DELLO SCRIPT PYTHON
# ==============================================================================
python /home/vreffo/scFound_bench/py_scripts/Geneformer/fine_tuning/fine_tune_v1.py

echo "Job completato il: $(date)"