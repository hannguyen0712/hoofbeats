#!/bin/bash
# Language-model-only referral baseline on Sol. Submit from the repo root:
#   sbatch scripts/sol_llm_referral.sbatch                       # dev notes
#   ARGS="--half fresh" sbatch scripts/sol_llm_referral.sbatch   # a fresh set (the model is not tuned on it)
#SBATCH -J hoofbeats-llm-referral
#SBATCH -p public
#SBATCH -q class
#SBATCH -A class_cse57669240fall2026
#SBATCH -G a100:1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 0-02:00:00
#SBATCH -o hoofbeats-llm-referral-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load mamba/latest
source activate hoofbeats
nvidia-smi --query-gpu=name,memory.total --format=csv
git log -1 --format='[sol] code at commit %h %s'
SCRIPT=evaluation/eval_llm_referral.py bash scripts/sol_run.sh ${ARGS:---half dev}
