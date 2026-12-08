#!/bin/bash
# Follow-up round trip (scripts/followup_roundtrip.py) on the workup-eval cases: written test results read back with
# the old and the new wording of negative results, once with rules + numbers and once with the Stage 1 LLM reader
# (Qwen2.5-7B-Instruct, the frozen configs/stage1_v1.json model). About an hour on one GPU.
# Submit from the repo root, with the hoofbeats env active:
#   sbatch --export=ALL,PY=$CONDA_PREFIX/bin/python scripts/sol_followup_roundtrip.sbatch
# Optional: SAMPLE (cases, default 300), TAG (output folder name), CACHE (LLM reply cache).
#SBATCH -J hoofbeats-fu-roundtrip
#SBATCH -p public
#SBATCH -q class
#SBATCH -A class_cse57669240fall2026
#SBATCH -G a100:1
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 0-02:00:00
#SBATCH -o hoofbeats-fu-roundtrip-%j.out
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
PY=${PY:-}
if [ -z "$PY" ] || ! "$PY" -c "import numpy, vllm, torch, transformers" 2>/dev/null; then
    echo "[rt] give the hoofbeats env's python: sbatch --export=ALL,PY=\$CONDA_PREFIX/bin/python scripts/sol_followup_roundtrip.sbatch"; exit 1
fi
BIN=$(dirname "$PY")
export PATH="$BIN:$PATH"
export HF_HOME=${HF_HOME:-/scratch/$USER/hf_cache} HF_HUB_OFFLINE=1 VLLM_USE_FLASHINFER_SAMPLER=0 OMP_NUM_THREADS=8
export PYTHONDONTWRITEBYTECODE=1
SAMPLE=${SAMPLE:-300}
TAG=${TAG:-$(date +%Y-%m-%d)_$(git rev-parse --short HEAD)}
O=results/followup_roundtrip/$TAG
CACHE=${CACHE:-$O/llm_cache}
READER=Qwen/Qwen2.5-7B-Instruct
mkdir -p $O/logs
git log -1 --format='[rt] code at commit %h %ad %s' --date=short | tee $O/commit.txt

echo "[rt] $(date +%H:%M) rules + numbers"
"$PY" scripts/followup_roundtrip.py --out $O/rules --sample "$SAMPLE" -- --common none > $O/logs/rules.txt 2>&1 \
    && echo "[rt]   ok" || echo "[rt]   FAILED (see $O/logs/rules.txt)"

free_port() { "$PY" -c 'import socket; s = socket.socket(); s.bind(("127.0.0.1", 0)); print(s.getsockname()[1])'; }
port=$(free_port)
"$BIN/vllm" serve "$READER" --served-model-name "$READER" --host 127.0.0.1 --port "$port" --max-model-len 8192 \
    --gpu-memory-utilization 0.85 --max-num-seqs 16 --seed 0 --generation-config vllm > $O/logs/vllm-reader.log 2>&1 &
pid=$!
trap 'kill $pid 2>/dev/null' EXIT
URL=""
for _ in $(seq 1 240); do
    "$PY" -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:$port/v1/models', timeout=3)" 2>/dev/null \
        && { URL="http://127.0.0.1:$port/v1/chat/completions"; break; }
    kill -0 $pid 2>/dev/null || break
    sleep 5
done
if [ -n "$URL" ]; then
    echo "[rt] $(date +%H:%M) rules + numbers + LLM reader"
    "$PY" scripts/followup_roundtrip.py --out $O/llm --sample "$SAMPLE" -- --common none --llm-endpoint "$URL" \
        --llm-model "$READER" --llm-cache "$CACHE" > $O/logs/llm.txt 2>&1 \
        && echo "[rt]   ok" || echo "[rt]   FAILED (see $O/logs/llm.txt)"
else
    echo "[rt] the reader did not start (see $O/logs/vllm-reader.log): LLM run skipped"
fi

echo "[rt] $(date +%H:%M) done -> $O"
for f in $O/rules/roundtrip.md $O/llm/roundtrip.md; do
    if [ -f "$f" ]; then echo "=== $f"; cat "$f"; fi
done
exit 0
