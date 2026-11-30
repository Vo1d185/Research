#!/usr/bin/env bash
# Step 2 of reports/sprime_new_01/plan.md (section 7): GPU gates, the three conditions on every available dataset,
# decisions. Needs step 1 (run_prepare.sh, main) committed: reports/sprime_new_01/scores/.
#
#   cd /home/liu/Research/isoform_commot
#   bash reports/sprime_new_01/run.sh --smoke --runs analysis_spn_smoke --jobs 8 --gpu-jobs 2
#   bash reports/sprime_new_01/run.sh --runs analysis_spn_main --results reports/sprime_new_01/summary --jobs 8 --gpu-jobs 2
#   # interrupted: add --resume (finished conditions are skipped)
#
# Environments: commot-research (tests, original COMMOT on its official CPU solver, evaluation of COMMOT, summary);
# --gpu-env (torch + CUDA, default inject-gpu): our two conditions (sprime_ot.py run --device cuda) and the GPU gates.
set -euo pipefail

PLAN=reports/sprime_new_01/plan.md ; DATASETS=reports/sprime_new_01/datasets.csv
AMEND=reports/sprime_new_01/amendment_01.md
SCORES=reports/sprime_new_01/scores ; PREV=reports/plm_ot_multi_01
BENCH_ENV=commot-research ; GPU_ENV=inject-gpu ; CONDA=${CONDA_EXE:-conda}
RUNS= ; RES= ; JOBS=8 ; GPU_JOBS=2 ; SMOKE=0 ; RESUME=0 ; WALL=0 ; SPARSE_MIN_SPOTS=15000
GPU_TOL=1e-6      # plan 6.3: receptor partial Spearman, GPU run vs the committed CPU run
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --jobs) JOBS=$2; shift 2;;                --gpu-jobs) GPU_JOBS=$2; shift 2;;
    --scores) SCORES=${2%/}; shift 2;;        --bench-env) BENCH_ENV=$2; shift 2;;
    --gpu-env) GPU_ENV=$2; shift 2;;          --smoke) SMOKE=1; shift;;
    --resume) RESUME=1; shift;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" ]] || { echo "--runs is required" >&2; exit 2; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/summary"; NITER=200
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  for f in "$PLAN" "$DATASETS" "$AMEND" "$SCORES/availability.json"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$DATASETS" "$AMEND" "$SCORES" sprime_new.py sprime_ot.py gpu_unot.py stage2_s.py commot_baseline.py exp2x.py \
    || { echo "plan, datasets, step-1 results or code have uncommitted changes" >&2; exit 1; }
  NITER=50000
fi
[[ -f "$SCORES/availability.json" ]] || { echo "$SCORES/availability.json missing: run step 1 first" >&2; exit 1; }
if [[ $RESUME -eq 0 ]]; then [[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs or --resume" >&2; exit 1; }; fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RUNS/cmds" "$RUNS/gates"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[spn $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE resume=$RESUME jobs=$JOBS gpu_jobs=$GPU_JOBS plan_commit=$PLAN_COMMIT"

log "1/6 unit tests; GPU environment"
run "$BENCH_ENV" python -m unittest test_sprime_new test_sprime_ot test_plm_ot_multi test_stage2_s 2>&1 \
    | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }
run "$GPU_ENV" python -c "import torch; assert torch.cuda.is_available(), 'no GPU'; print(torch.__version__, torch.cuda.get_device_name(0))" \
    | tee "$RUNS/gates/gpu_env.txt" || { echo "$GPU_ENV sees no GPU" >&2; exit 1; }

run "$BENCH_ENV" python sprime_new.py list --datasets "$DATASETS" --available "$SCORES/availability.json" > "$RUNS/datasets.tsv"
if [[ $SMOKE -eq 1 ]]; then head -2 "$RUNS/datasets.tsv" > "$RUNS/d.tsv"; mv "$RUNS/d.tsv" "$RUNS/datasets.tsv"; fi
log "   $(wc -l < "$RUNS/datasets.tsv") datasets"
sargs() {   # key species input genes db scores-dir -> sprime_ot.py run arguments
  local s="$6/$2"
  echo "--dataset $1 --input $3 --genes $4 --db $5 --designs $s/gene/designs_$(basename "$3").csv --ppi-scores $s/gene/ppi_scores.csv --protein-map $s/gene/protein_map.csv --isoforms $s/isoforms --combo-scores $s/combo/combo_scores.csv --cases $RUNS/$1/cases.json --output $RUNS/$1 --nitermax $NITER --device cuda"
}

log "2/6 GPU gate 1: GPU port vs official CPU solver on the posterior input, 500 fixed iterations (max rel diff <= 1e-9)"
if [[ ! -f "$RUNS/gates/gpu_equivalence.json" ]]; then
  run "$GPU_ENV" python gpu_unot.py equivalence --input stage2_input_post --variant none --eps 0.2 --rho 1 --iters 500 \
      --diffusion-cutoff-um 363.0757 --device cuda --output "$RUNS/gates/gpu_equivalence.json" > "$RUNS/logs/gpu_gate.log" 2>&1 \
    || { echo "GPU equivalence gate failed; see $RUNS/logs/gpu_gate.log" >&2; exit 1; }
fi

log "3/6 GPU gate 2: no_s and new S' on the posterior slice (GPU) vs plm_ot_multi_01's committed CPU results (<= $GPU_TOL)"
mkdir -p "$RUNS/gate_post"
[[ -f "$RUNS/gate_post/cases.json" ]] || run "$BENCH_ENV" python sprime_ot.py cases --output "$RUNS/gate_post/cases.json"
for c in collapse_no_ppi iso_sprime; do
  [[ -f "$RUNS/gate_post/$c/case.json" ]] && continue
  run "$GPU_ENV" python sprime_ot.py run --dataset post --input stage2_input_post --genes stage2_genes_post_v2 --db data/scseqcomm \
      --designs "$PREV/scores/mouse/gene/designs_stage2_input_post.csv" --ppi-scores "$PREV/scores/mouse/gene/ppi_scores.csv" \
      --protein-map "$PREV/scores/mouse/gene/protein_map.csv" --isoforms "$PREV/scores/mouse/isoforms" \
      --combo-scores "$PREV/scores/mouse/combo/combo_scores.csv" --cases "$RUNS/gate_post/cases.json" --output "$RUNS/gate_post" \
      --case "$c" --nitermax "$NITER" --device cuda > "$RUNS/logs/gate_post_$c.log" 2>&1
done
if [[ $SMOKE -eq 1 ]]; then log "   smoke: gate 2 not applied (200 iterations)"; else
  for pair in "collapse_no_ppi no_s" "iso_sprime new_sprime"; do
    set -- $pair
    [[ -f "$RUNS/gates/gpu_regression_$1.json" ]] && continue
    run "$BENCH_ENV" python sprime_new.py gate --runs "$RUNS/gate_post" --case "$1" \
        --reference "$PREV/summary/post_receptor_partial_spearman.csv" --column "$2" --tol "$GPU_TOL" \
        --output "$RUNS/gates/gpu_regression_$1.json" | tee -a "$RUNS/run.log" || { echo "GPU regression gate ($1) failed" >&2; exit 1; }
  done
fi

log "4/6 conditions: original COMMOT on CPU ($JOBS processes) and our two conditions on the GPU ($GPU_JOBS processes), in parallel"
T0=$(date +%s); : > "$RUNS/cpu_cmds.txt"; : > "$RUNS/gpu_cmds.txt"; rm -f "$RUNS"/cmds/*.sh
while IFS=$'\t' read -r -u 3 key species group input genes db; do
  [[ -f "$RUNS/$key/cases.json" ]] || run "$BENCH_ENV" python sprime_ot.py cases --output "$RUNS/$key/cases.json"
  todo=""; for c in collapse_no_ppi iso_sprime; do [[ -f "$RUNS/$key/$c/case.json" ]] || todo="$todo $c"; done
  [[ -n "$todo" ]] && echo "$CONDA run --no-capture-output -n $GPU_ENV python sprime_ot.py run $(sargs "$key" "$species" "$input" "$genes" "$db" "$SCORES") --case$todo >> $RUNS/logs/${key}_ours.log 2>&1" >> "$RUNS/gpu_cmds.txt"
  if [[ ! -f "$RUNS/$key/ref_commot/case.json" ]]; then
    spots=$(run "$BENCH_ENV" python -c "import json,sys; print(json.load(open(sys.argv[1]))['spots'])" "$input/preparation.json")
    sp=""; [[ $spots -ge $SPARSE_MIN_SPOTS ]] && sp="--sparse-distance"
    echo "rm -rf $RUNS/commot_$key $RUNS/$key/ref_commot && $CONDA run --no-capture-output -n $BENCH_ENV python commot_baseline.py --input $input --output $RUNS/commot_$key --dis-thr-um 363.0757 --weights 1 0 0 0 --nitermax $NITER --stopthr 1e-11 --eps 0.2 --rho 1 $sp > $RUNS/logs/${key}_commot.log 2>&1 && $CONDA run --no-capture-output -n $BENCH_ENV python exp2x.py eval-commot --input $input --genes $genes --db $db --results $RUNS/commot_$key --output $RUNS/$key/ref_commot --name ref_commot >> $RUNS/logs/${key}_commot.log 2>&1" >> "$RUNS/cpu_cmds.txt"
  fi
done 3< "$RUNS/datasets.tsv"
pool() {   # commands file, prefix, parallel processes
  local k=0
  while IFS= read -r line; do k=$((k + 1)); printf '#!/usr/bin/env bash\nset -euo pipefail\n%s\n' "$line" > "$RUNS/cmds/$2_$(printf %04d $k).sh"; done < "$1"
  [[ $k -eq 0 ]] || ls "$RUNS"/cmds/"$2"_*.sh | xargs -P "$3" -n 1 bash || log "   some $2 runs failed (see $RUNS/logs); reported as failed in the summary"
}
pool "$RUNS/cpu_cmds.txt" cpu "$JOBS" & CPU_PID=$!
pool "$RUNS/gpu_cmds.txt" gpu "$GPU_JOBS"
wait $CPU_PID || true
WALL=$(( $(date +%s) - T0 )); log "   conditions took ${WALL} s"

log "5/6 summary"
cut -f1 "$RUNS/datasets.tsv" > "$RUNS/keys.txt"
run "$BENCH_ENV" python - "$DATASETS" "$RUNS/keys.txt" "$RUNS/datasets_used.csv" "$SMOKE" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], dtype=str, keep_default_na=False); keys = open(sys.argv[2]).read().split()
d[d.key.isin(keys) | (sys.argv[4] == '0')].to_csv(sys.argv[3], index=False)   # unavailable datasets stay listed (excluded)
EOF
# amendment_01: no pooling with plm_ot_multi_01 (its S' used an incomplete isoform list)
run "$BENCH_ENV" python sprime_new.py summarise --datasets "$RUNS/datasets_used.csv" --runs "$RUNS" --output "$RES" \
    | tee "$RUNS/logs/summary.log"

log "6/6 copy gates and case records"
mkdir -p "$RES/gates" "$RES/cases"
cp "$RUNS"/gates/* "$RES/gates/" 2>/dev/null || true
for c in collapse_no_ppi iso_sprime; do [[ -f "$RUNS/gate_post/$c/case.json" ]] && cp "$RUNS/gate_post/$c/case.json" "$RES/gates/post_${c}_case.json"; done
while IFS=$'\t' read -r -u 3 key rest; do
  for c in collapse_no_ppi iso_sprime ref_commot; do
    [[ -f "$RUNS/$key/$c/case.json" ]] && cp "$RUNS/$key/$c/case.json" "$RES/cases/${key}_${c}.json"
  done
  [[ -f "$RUNS/$key/iso_sprime/row_mass.csv" ]] && cp "$RUNS/$key/iso_sprime/row_mass.csv" "$RES/cases/${key}_iso_sprime_row_mass.csv"
  [[ -f "$RUNS/commot_$key/summary.csv" ]] && cp "$RUNS/commot_$key/summary.csv" "$RES/cases/${key}_commot_summary.csv"
done 3< "$RUNS/datasets.tsv"
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "resumed": $RESUME, "runs_dir": "$RUNS", "scores": "$SCORES", "datasets": "$DATASETS",
  "jobs": $JOBS, "gpu_jobs": $GPU_JOBS, "gpu_env": "$GPU_ENV", "nitermax": $NITER, "gpu_tolerance": $GPU_TOL,
  "sparse_distance_min_spots": $SPARSE_MIN_SPOTS, "wall_seconds": $WALL,
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
