#!/usr/bin/env bash
# deeptmhmm2_gpu.sh — DeepTMHMM2 recompute on the Linux GPU host (RTX 3090), end to end.
# Plan: docs/DEEPTMHMM2_RECOMPUTE_PLAN.md. Runs the repo straight from the Pufferfish mount;
# env, weights, temp files and the v2 cache live on local NVMe (DTM2_WORK). Reports and the
# sample files go to $REPO/data/deeptmhmm2/ so they are readable from the Mac.
#
# Usage:  DTM2_WORK=/nvme/deeptmhmm2 DTM2_SHA=<commit> scripts/deeptmhmm2_gpu.sh <step>
#   setup      create the env on NVMe, install DeepTMHMM2 at DTM2_SHA, write the v2 config keys
#   check      mount, GPU, torch CUDA, dtm2 flags, cores, disk
#   smoke      frh-1 / fdx-2 / nlg-1 against BioLib's calls (first run downloads the weights)
#   estimate   200 random + every UniProt transit-peptide protein; time, VRAM, size  -> STOP
#   benchmark  cpu re-run of a 20-protein subset, then the comparison report       -> STOP
#   full       whole proteome, resumable (needs FULL_OK=1, after approval)
#   sync       copy the v2 cache to $REPO/data/reference/topology_cache_v2/
#   prepare    setup + check + smoke + estimate
# Optional: REPO, CONFIG, DTM2_ENV, DB, V1_CACHE, BATCH_SIZE, BATCH_RESIDUES, N_RANDOM.

set -euo pipefail

REPO=${REPO:-/mnt/PUFFERFISH/mattrich/TAGSITES}
: "${DTM2_WORK:?set DTM2_WORK to a directory on the local NVMe}"
DTM2_ENV=${DTM2_ENV:-$DTM2_WORK/env}
PY=$DTM2_ENV/bin/python
CONFIG=${CONFIG:-$REPO/batch.config.3090.json}
DB=${DB:-$REPO/data/runs/proteome_v1/proteome.sqlite3}
V1_CACHE=${V1_CACHE:-$REPO/data/reference/topology_cache}
V2_CACHE=$DTM2_WORK/topology_cache_v2
OUT=$REPO/data/deeptmhmm2
N_RANDOM=${N_RANDOM:-200}
export TAGSITES_BATCH_CONFIG=$CONFIG
export PYTHONDONTWRITEBYTECODE=1   # no __pycache__ written onto the shared volume

log() { echo "[deeptmhmm2_gpu $(date +%H:%M:%S)] $*"; }

# batch knobs only when given, so the config's values apply otherwise
builder_args() {
  local a=()
  [[ -n ${BATCH_SIZE:-} ]] && a+=(--batch-size "$BATCH_SIZE")
  [[ -n ${BATCH_RESIDUES:-} ]] && a+=(--max-residues "$BATCH_RESIDUES")
  echo "${a[@]:-}"
}

# the cache builder, niced, under the DeepTMHMM2 env's python (it needs only the stdlib)
build() {
  # shellcheck disable=SC2046
  nice -n 10 "$PY" "$REPO/scripts/build_topology_cache.py" --model v2 $(builder_args) "$@"
}

bench() { "$PY" "$REPO/scripts/deeptmhmm2_benchmark.py" "$@"; }

# the protein FASTA as reference_data resolves it under this config
fasta() {
  "$PY" -c "import sys; sys.path.insert(0, '$REPO/scripts'); \
from reference_data import _load_config; print(_load_config()['protein_fasta'])"
}

# nvidia-smi memory log in the background; its PID is the only one ever stopped
start_vram_log() {
  nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -lms 1000 > "$1" &
  VRAM_PID=$!
}
stop_vram_log() { [[ -n ${VRAM_PID:-} ]] && kill "$VRAM_PID" 2>/dev/null || true; }
trap stop_vram_log EXIT

step_setup() {
  : "${DTM2_SHA:?set DTM2_SHA to the DeepTMHMM2 commit to pin}"
  mkdir -p "$DTM2_WORK"/{models,torch,tmp} "$V2_CACHE" "$OUT"
  if [[ ! -x $PY ]]; then
    log "creating env at $DTM2_ENV"
    mamba create -y -p "$DTM2_ENV" python=3.11
  fi
  log "installing DeepTMHMM2 @ $DTM2_SHA"
  "$PY" -m pip install --upgrade pip
  "$PY" -m pip install "git+https://github.com/fteufel/DeepTMHMM2@$DTM2_SHA"
  local threads
  threads=$(nproc)
  log "writing v2 keys into $CONFIG (backup: $CONFIG.bak)"
  [[ -f $CONFIG ]] && cp "$CONFIG" "$CONFIG.bak"
  # merge only the deeptmhmm v2 keys; every other key of the config is kept as it is
  "$PY" - "$CONFIG" <<EOF
import json, os, sys
path = sys.argv[1]
cfg = json.load(open(path)) if os.path.exists(path) else {}
block = cfg.setdefault("deeptmhmm", {})
block.update({
    "v2_python": "$PY",
    "v2_model_dir": "$DTM2_WORK/models",
    "v2_torch_home": "$DTM2_WORK/torch",
    "v2_tmp_dir": "$DTM2_WORK/tmp",
    "v2_cache_dir": "$V2_CACHE",
    "v2_threads": $threads,
    "v2_sha": "$DTM2_SHA",
    "v2_args": ["--simplify-io"],
    "device": "cuda",
})
tmp = path + ".tmp"
with open(tmp, "w") as f:
    json.dump(cfg, f, indent=1)
os.replace(tmp, path)
EOF
  step_check
}

step_check() {
  log "repo: $REPO"
  test -f "$REPO/scripts/build_topology_cache.py" || { log "repo not found at $REPO"; exit 1; }
  test -f "$(fasta)" || { log "protein FASTA missing: $(fasta)"; exit 1; }
  test -f "$DB" || { log "proteome DB missing: $DB"; exit 1; }
  test -d "$V1_CACHE" || log "warning: v1 cache missing at $V1_CACHE (compare skips v1)"
  nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
  "$PY" -c "import torch; assert torch.cuda.is_available(), 'CUDA not available'; \
print('torch', torch.__version__, 'cuda', torch.version.cuda, torch.cuda.get_device_name(0))"
  local help
  help=$("$DTM2_ENV/bin/dtm2" --help 2>&1) || { log "dtm2 --help failed:"; echo "$help"; exit 1; }
  # the runner passes these flags; a missing one means the pinned commit differs from the plan
  for flag in --simplify-io --model-dir --device --threads; do
    grep -q -- "$flag" <<<"$help" || { log "dtm2 has no $flag flag; adjust v2_args / runner"; \
      echo "$help"; exit 1; }
  done
  log "cores: $(nproc); NVMe free:"
  df -h "$DTM2_WORK" | tail -1
}

step_smoke() {
  mkdir -p "$OUT"
  bench genes --fasta "$(fasta)" --db "$DB" --genes frh-1 fdx-2 nlg-1 --out "$OUT/smoke.names.tsv"
  cut -f1 "$OUT/smoke.names.tsv" > "$OUT/smoke.names.txt"
  build --names "$OUT/smoke.names.txt" --cache-dir "$DTM2_WORK/smoke" --force
  bench show --cache-dir "$DTM2_WORK/smoke" --names "$OUT/smoke.names.tsv" --check
  log "weights now cached: $(du -sh "$DTM2_WORK/models" "$DTM2_WORK/torch" | tr '\n' ' ')"
}

step_estimate() {
  mkdir -p "$OUT"
  bench sample --fasta "$(fasta)" --db "$DB" --n "$N_RANDOM" --out "$OUT/sample.names.txt" \
    --truth "$OUT/sample.truth.tsv" --cmp-out "$OUT/cpu.names.txt"
  start_vram_log "$OUT/sample.vram.csv"
  build --names "$OUT/sample.names.txt"
  stop_vram_log
  bench estimate --cache-dir "$V2_CACHE" --names "$OUT/sample.names.txt" --fasta "$(fasta)" \
    --vram-log "$OUT/sample.vram.csv" --out "$OUT/estimate.md"
  log "STOP: review $OUT/estimate.md before the benchmark / full run"
}

step_benchmark() {
  build --names "$OUT/cpu.names.txt" --device cpu --cache-dir "$DTM2_WORK/cpu_cache" --force
  bench compare --truth "$OUT/sample.truth.tsv" --v1 "$V1_CACHE" --v2 "$V2_CACHE" \
    --cpu "$DTM2_WORK/cpu_cache" --cpu-names "$OUT/cpu.names.txt" --out "$OUT/benchmark.md"
  log "STOP: review $OUT/benchmark.md before the full run"
}

step_full() {
  [[ ${FULL_OK:-} == 1 ]] || { log "full run needs FULL_OK=1 (after the estimate is approved)"; \
    exit 1; }
  start_vram_log "$OUT/full.vram.csv"
  build 2>&1 | tee -a "$OUT/full.log"
  stop_vram_log
  log "done; failures (if any): $V2_CACHE/_failed.tsv. Next: $0 sync"
}

step_sync() {
  local dest=$REPO/data/reference/topology_cache_v2
  mkdir -p "$dest"
  rsync -a --exclude '*.tmp' "$V2_CACHE/" "$dest/"
  log "synced $(ls "$dest" | grep -c '_topology.txt$') topology files -> $dest"
}

case ${1:-} in
  setup) step_setup ;;
  check) step_check ;;
  smoke) step_smoke ;;
  estimate) step_estimate ;;
  benchmark) step_benchmark ;;
  full) step_full ;;
  sync) step_sync ;;
  prepare) step_setup; step_smoke; step_estimate ;;
  *) sed -n '2,20p' "$0"; exit 1 ;;
esac
