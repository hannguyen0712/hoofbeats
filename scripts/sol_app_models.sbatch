#!/bin/bash
# Model servers for testing the review app on the laptop with the full pipeline: the image describer (Qwen3.5-9B,
# port 8001) and the explanation model (Qwen2.5-7B-Instruct, port 8000) on one A100 for 3 hours.
# Submit from the repo root, with the hoofbeats env active:
#   sbatch --export=ALL,PY=$CONDA_PREFIX/bin/python scripts/sol_app_models.sbatch
# When the log says "ready", it prints the ssh command to run on the laptop.
# The servers listen on the compute node's network so the login node can forward to them: use public data only.
#SBATCH -J hoofbeats-app
#SBATCH -p public
#SBATCH -q class
#SBATCH -A class_cse57669240fall2026
#SBATCH -G a100:1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 0-03:00:00
#SBATCH -o hoofbeats-app-%j.out
cd "$SLURM_SUBMIT_DIR"
BIN=$(dirname "${PY:?give the env python: --export=ALL,PY=\$CONDA_PREFIX/bin/python}")
export HF_HOME=${HF_HOME:-/scratch/$USER/hf_cache} HF_HUB_OFFLINE=1 VLLM_USE_FLASHINFER_SAMPLER=0
mkdir -p logs
up() { "$PY" -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:$1/v1/models', timeout=3)" 2>/dev/null; }
wait_for() {   # port, log: one server at a time, since vLLM measures free GPU memory while it starts
    for _ in $(seq 1 240); do up $1 && return 0; kill -0 $! 2>/dev/null || break; sleep 5; done
    up $1 || { echo "port $1 did not start; see $2"; tail -20 "$2"; exit 1; }
}
"$BIN/vllm" serve Qwen/Qwen2.5-7B-Instruct --served-model-name Qwen/Qwen2.5-7B-Instruct --host 0.0.0.0 --port 8000 \
    --max-model-len 16384 --gpu-memory-utilization 0.40 --seed 0 --generation-config vllm > logs/app-reader-$SLURM_JOB_ID.log 2>&1 &
wait_for 8000 logs/app-reader-$SLURM_JOB_ID.log
"$BIN/vllm" serve Qwen/Qwen3.5-9B --served-model-name Qwen/Qwen3.5-9B --host 0.0.0.0 --port 8001 \
    --max-model-len 8192 --gpu-memory-utilization 0.45 --max-num-seqs 8 --seed 0 --generation-config vllm \
    --limit-mm-per-prompt '{"image": 2}' > logs/app-vision-$SLURM_JOB_ID.log 2>&1 &
wait_for 8001 logs/app-vision-$SLURM_JOB_ID.log
echo "ready on $(hostname). On the laptop (PowerShell), keep this open:"
echo "  ssh -N -L 8000:$(hostname):8000 -L 8001:$(hostname):8001 $USER@sol.asu.edu"
wait
