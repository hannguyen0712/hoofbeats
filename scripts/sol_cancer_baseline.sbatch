#!/bin/bash
# Cancer baseline of the current code: images, ranking, next tests and follow-ups, on cancer cases only.
# Run it once now, and again after each change; compare the two output folders.
#   images      MedPix tumour cases (data/cancer_baseline/medpix_oncology.csv): text alone, + image description,
#               + radiologist findings; Qwen3.5-9B describes (2 images per request), Qwen2.5-7B reads; default
#               scoring (a_none) and the three scoring fixes (e_all), as in sol_ranking_fixes.sbatch
#   ranking     masked case-report notes, tuning half only (evaluation/eval_cancer_sets.py notes --half dev) and the TP53 database;
#               the test half stays locked
#   next tests  workup-eval on Phenopacket Store cases with a cancer predisposition syndrome (stored calibration)
#   follow-ups  the fixed written results in results/baseline_2026-12-07/followup_probes.json
# Submit from the repo root, with the hoofbeats env active:
#   sbatch --export=ALL,PY=$CONDA_PREFIX/bin/python scripts/sol_cancer_baseline.sbatch
# Paths (set when submitting if yours differ): MEDPIX, LABELS, CACHE, NOTES (space-separated), TP53, TAG (output name).
# PARTS: which parts to run, any of sets,ranking,next_tests,images,scorecard (default: all), e.g. PARTS=images,scorecard
#SBATCH -J hoofbeats-cancer-base
#SBATCH -p public
#SBATCH -q class
#SBATCH -A class_cse57669240fall2026
#SBATCH -G a100:1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 0-05:00:00
#SBATCH -o hoofbeats-cancer-base-%j.out
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
PY=${PY:-}
if [ -z "$PY" ] || ! "$PY" -c "import numpy, vllm, torch, transformers" 2>/dev/null; then
    echo "[base] give the hoofbeats env's python: sbatch --export=ALL,PY=\$CONDA_PREFIX/bin/python scripts/sol_cancer_baseline.sbatch"; exit 1
fi
BIN=$(dirname "$PY")
export PATH="$BIN:$PATH"
export HF_HOME=${HF_HOME:-/scratch/$USER/hf_cache} HF_HUB_OFFLINE=1 VLLM_USE_FLASHINFER_SAMPLER=0 OMP_NUM_THREADS=8
export PYTHONDONTWRITEBYTECODE=1
MEDPIX=${MEDPIX:-data/medpix-src/MedPix-2-0}
LABELS=${LABELS:-overnight/medpix_rare_labels.csv}
CACHE=${CACHE:-results/vision_models/llm_cache}
NOTES=${NOTES:-data/cancer_sets/pmc_selected.jsonl data/cancer_sets/multicare_selected.jsonl}
TP53=${TP53:-GermlineDownload_r21.csv}
TAG=${TAG:-$(date +%Y-%m-%d)_$(git rev-parse --short HEAD)}
PARTS=${PARTS:-sets,ranking,next_tests,images,scorecard}
want() { [[ ",$PARTS," == *",$1,"* ]]; }
ORPHA=data/kb/ORPHA_ICD10_mapping_en.xml     # Orphanet synonyms: the case lists were matched with them
O=results/baseline_cancer/$TAG
READER=Qwen/Qwen2.5-7B-Instruct
QWEN35=Qwen/Qwen3.5-9B
NOTHINK='{"chat_template_kwargs": {"enable_thinking": false}}'
mkdir -p $O/logs
git log -1 --format='[base] code at commit %h %ad %s' --date=short | tee $O/commit.txt
git status --short -- hoofbeats '*.py' | grep -v '^??' > $O/uncommitted.txt && echo "[base] uncommitted code changes: $O/uncommitted.txt"

step() {    # name, command...: log to $O/logs/<name>.txt, keep going on failure
    local name=$1; shift
    echo "[base] $(date +%H:%M) $name"
    "$@" > "$O/logs/$name.txt" 2>&1 && echo "[base]   ok" || echo "[base]   FAILED (see $O/logs/$name.txt)"
}

# ---- 0. frozen case lists (made once; kept for later runs)
want sets && step sets "$PY" scripts/cancer_baseline_sets.py --medpix "$MEDPIX" --labels "$LABELS"
cp data/cancer_baseline/sets.json data/cancer_baseline/medpix_oncology.csv $O/

# ---- 1. CPU parts first (a few minutes)
# evaluation/eval_cancer_sets.py writes into results/cancer_sets/; keep the saved files and move the new ones here
if want ranking; then
keep=$(mktemp -d); cp -r results/cancer_sets "$keep/"
notes_ok=1; for f in $NOTES; do [ -f "$f" ] || notes_ok=0; done
if [ $notes_ok = 1 ]; then
    step ranking_notes_dev "$PY" evaluation/eval_cancer_sets.py notes $NOTES --half dev
    mkdir -p $O/ranking; cp results/cancer_sets/notes_dev.md results/cancer_sets/notes_dev_cases.csv $O/ranking/ 2>/dev/null
else
    echo "[base] notes not found ($NOTES): ranking on notes skipped (set NOTES=)"
fi
if [ -f "$TP53" ]; then
    step ranking_tp53 "$PY" evaluation/eval_cancer_sets.py tp53 "$TP53"
    mkdir -p $O/ranking; cp results/cancer_sets/tp53.md results/cancer_sets/tp53_cases.csv $O/ranking/ 2>/dev/null
else
    echo "[base] $TP53 not found: TP53 ranking skipped (set TP53=)"
fi
rm -rf results/cancer_sets && cp -r "$keep/cancer_sets" results/ && rm -rf "$keep"
fi

want next_tests && step next_tests "$PY" -m hoofbeats --common none workup-eval --phenopackets data/cancer_baseline/phenopackets \
    --calibration-cases 0 --sample 1000 --out $O/next_tests

# ---- 2. images (GPU)
free_port() { "$PY" -c 'import socket; s = socket.socket(); s.bind(("127.0.0.1", 0)); print(s.getsockname()[1])'; }
serve() {   # tag, model, GPU share, extra vllm args -> prints the chat URL once the server answers
    local tag=$1 model=$2 share=$3 port log pid
    shift 3
    port=$(free_port); log=$O/logs/vllm-$tag.log
    "$BIN/vllm" serve "$model" --served-model-name "$model" --host 127.0.0.1 --port "$port" --max-model-len 8192 \
        --gpu-memory-utilization "$share" --max-num-seqs 8 --seed 0 --generation-config vllm "$@" > "$log" 2>&1 &
    pid=$!
    echo $pid > $O/logs/$tag.pid
    for _ in $(seq 1 240); do
        "$PY" -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:$port/v1/models', timeout=3)" 2>/dev/null \
            && { echo "http://127.0.0.1:$port/v1/chat/completions"; return 0; }
        kill -0 $pid 2>/dev/null || { echo "[base] $model failed to start; see $log" >&2; tail -30 "$log" >&2; return 1; }
        sleep 5
    done
    echo "[base] $model not ready after 20 minutes; see $log" >&2; return 1
}
trap 'for f in $O/logs/*.pid; do [ -f "$f" ] && kill "$(cat "$f")" 2>/dev/null; done' EXIT
CASES=$("$PY" -c "import pandas as pd; print(','.join(pd.read_csv('data/cancer_baseline/medpix_oncology.csv').case))")
images() {  # name, ranker options...
    local name=$1; shift
    step "images_$name" "$PY" -m hoofbeats --common none --llm-cache "$CACHE" "$@" \
        --llm-endpoint "$RURL" --llm-model "$READER" \
        --context-model "$QWEN35" --context-endpoint "$URL" --context-max-tokens 4096 --context-extra "$NOTHINK" \
        --context-samples 5 --context-agree 2 \
        medpix-context --conditions text,context,consensus,reference --max-images 2 --images-per-call 2 \
        --medpix "$MEDPIX" --labels "$LABELS" --orphadata-xml "$ORPHA" --cases "$CASES" --out "$O/images_$name"
}
if want images && [ -n "$CASES" ] && RURL=$(serve reader "$READER" 0.30) && URL=$(serve qwen35 "$QWEN35" 0.40 --limit-mm-per-prompt '{"image": 2}'); then
    images a_none --no-image-region-filter
    images e_all --reliability '{"image_context": 0.2}' --series-prior 4,0.3
elif want images; then
    echo "[base] image models did not start: images skipped"
fi

# ---- 3. follow-ups and the scorecard
want scorecard && step scorecard "$PY" results/baseline_2026-12-07/baseline_parts.py --out $O/scorecard --workup $O/next_tests

echo "[base] $(date +%H:%M) done -> $O"
for f in $O/logs/images_*.txt $O/logs/next_tests.txt $O/ranking/*.md; do
    [ -f "$f" ] && { echo "=== $f"; grep -E "^\| " "$f" | head -30; }
done
