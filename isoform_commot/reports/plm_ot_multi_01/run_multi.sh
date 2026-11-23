#!/usr/bin/env bash
# Step 2 of reports/plm_ot_multi_01/plan.md (section 8): four conditions on every available dataset, gates, decisions.
# Needs step 1 (run_multi_prepare.sh, main) committed: reports/plm_ot_multi_01/scores/.
#
#   cd /home/liu/Research/isoform_commot
#   bash reports/plm_ot_multi_01/run_multi.sh --smoke --runs analysis_multi_smoke --jobs 8
#   bash reports/plm_ot_multi_01/run_multi.sh --runs analysis_multi_main --results reports/plm_ot_multi_01/summary --jobs 8
#   # interrupted: add --resume (finished conditions are skipped)
#
# Environment: commot-research (CPU). --runs is git-ignored (analysis*/); --results is committed.
set -euo pipefail

PLAN=reports/plm_ot_multi_01/plan.md ; DATASETS=reports/plm_ot_multi_01/datasets.csv
AMEND=reports/plm_ot_multi_01/amendment_01.md ; AMEND2=reports/plm_ot_multi_01/amendment_02.md
EXEMPT=reports/plm_ot_multi_01/score_gate_exempt.csv
BENCH_ENV=commot-research ; CONDA=${CONDA_EXE:-conda}
RUNS= ; RES= ; JOBS=8 ; SMOKE=0 ; RESUME=0 ; WALL=0
SCORES=reports/plm_ot_multi_01/scores ; SPARSE_MIN_SPOTS=15000
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --jobs) JOBS=$2; shift 2;;                --scores) SCORES=${2%/}; shift 2;;
    --datasets) DATASETS=$2; shift 2;;        --bench-env) BENCH_ENV=$2; shift 2;;
    --smoke) SMOKE=1; shift;;                 --resume) RESUME=1; shift;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" ]] || { echo "--runs is required" >&2; exit 2; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/summary"; NITER=200
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  git ls-files --error-unmatch "$PLAN" >/dev/null 2>&1 || { echo "$PLAN is not committed" >&2; exit 1; }
  for f in "$AMEND" "$AMEND2" "$EXEMPT"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$DATASETS" "$AMEND" "$AMEND2" "$EXEMPT" \
    || { echo "plan, datasets, amendments or exempt list have uncommitted changes" >&2; exit 1; }
  git ls-files --error-unmatch "$SCORES/availability.json" >/dev/null 2>&1 || { echo "step 1 results are not committed" >&2; exit 1; }
  NITER=50000
fi
[[ -f "$SCORES/availability.json" ]] || { echo "$SCORES/availability.json missing: run step 1 first" >&2; exit 1; }
if [[ $RESUME -eq 0 ]]; then [[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs or --resume" >&2; exit 1; }; fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RUNS/cmds" "$RUNS/gates"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[multi $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE resume=$RESUME jobs=$JOBS plan_commit=$PLAN_COMMIT"

log "1/5 unit tests"
run "$BENCH_ENV" python -m unittest test_plm_ot_multi test_sprime_ot test_exp2x test_stage2_s 2>&1 | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }

run "$BENCH_ENV" python plm_ot_multi.py list --datasets "$DATASETS" --available "$SCORES/availability.json" > "$RUNS/datasets.tsv"
if [[ $SMOKE -eq 1 ]]; then   # smoke: the first two available datasets
  head -2 "$RUNS/datasets.tsv" > "$RUNS/datasets_smoke.tsv"; mv "$RUNS/datasets_smoke.tsv" "$RUNS/datasets.tsv"
fi
log "   $(wc -l < "$RUNS/datasets.tsv") datasets"
sargs() {   # key species input genes db -> sprime_ot.py run arguments
  local s="$SCORES/$2"
  echo "--dataset $1 --input $3 --genes $4 --db $5 --designs $s/gene/designs_$(basename "$3").csv --ppi-scores $s/gene/ppi_scores.csv --protein-map $s/gene/protein_map.csv --isoforms $s/isoforms --combo-scores $s/combo/combo_scores.csv --cases $RUNS/$1/cases.json --output $RUNS/$1 --nitermax $NITER"
}

log "2/5 case lists"
while IFS=$'\t' read -r -u 3 key species group input genes db ref refcol old; do
  [[ -f "$RUNS/$key/cases.json" ]] || run "$BENCH_ENV" python sprime_ot.py cases --output "$RUNS/$key/cases.json"
done 3< "$RUNS/datasets.tsv"

log "3/5 regression gate on the 4 seen datasets: no_s must equal the committed no-S receptor table (<= 1e-12)"
while IFS=$'\t' read -r -u 3 key species group input genes db ref refcol old; do
  [[ $group == seen ]] || continue
  [[ -f "$RUNS/gates/gate_$key.json" ]] && continue
  run "$BENCH_ENV" python sprime_ot.py run $(sargs "$key" "$species" "$input" "$genes" "$db") --case collapse_no_ppi \
      > "$RUNS/logs/${key}_collapse_no_ppi.log" 2>&1
  if [[ $SMOKE -eq 1 ]]; then log "   smoke: gate not applied ($key)"; continue; fi
  run "$BENCH_ENV" python plm_ot_multi.py gate --runs "$RUNS/$key" --reference "$ref" --column "$refcol" \
      --output "$RUNS/gates/gate_$key.json" | tee -a "$RUNS/run.log" || { echo "regression gate ($key) failed" >&2; exit 1; }
done 3< "$RUNS/datasets.tsv"

log "4/5 all conditions (one process per condition, $JOBS in parallel)"
T0=$(date +%s); : > "$RUNS/cmds.txt"; rm -f "$RUNS"/cmds/run_*.sh
while IFS=$'\t' read -r -u 3 key species group input genes db ref refcol old; do
  for c in collapse_no_ppi collapse_raw iso_sprime; do
    [[ -f "$RUNS/$key/$c/case.json" ]] && continue
    echo "$CONDA run --no-capture-output -n $BENCH_ENV python sprime_ot.py run $(sargs "$key" "$species" "$input" "$genes" "$db") --case $c >> $RUNS/logs/${key}_$c.log 2>&1" >> "$RUNS/cmds.txt"
  done
  if [[ ! -f "$RUNS/$key/ref_commot/case.json" ]]; then
    spots=$(run "$BENCH_ENV" python -c "import json,sys; print(json.load(open(sys.argv[1]))['spots'])" "$input/preparation.json")
    sp=""; [[ $spots -ge $SPARSE_MIN_SPOTS ]] && sp="--sparse-distance"
    echo "rm -rf $RUNS/commot_$key $RUNS/$key/ref_commot && $CONDA run --no-capture-output -n $BENCH_ENV python commot_baseline.py --input $input --output $RUNS/commot_$key --dis-thr-um 363.0757 --weights 1 0 0 0 --nitermax $NITER --stopthr 1e-11 --eps 0.2 --rho 1 $sp > $RUNS/logs/${key}_commot.log 2>&1 && $CONDA run --no-capture-output -n $BENCH_ENV python exp2x.py eval-commot --input $input --genes $genes --db $db --results $RUNS/commot_$key --output $RUNS/$key/ref_commot --name ref_commot >> $RUNS/logs/${key}_commot.log 2>&1" >> "$RUNS/cmds.txt"
  fi
done 3< "$RUNS/datasets.tsv"
k=0; while IFS= read -r line; do k=$((k + 1)); printf '#!/usr/bin/env bash\nset -euo pipefail\n%s\n' "$line" > "$RUNS/cmds/run_$(printf %04d $k).sh"; done < "$RUNS/cmds.txt"
if [[ $k -gt 0 ]]; then
  ls "$RUNS"/cmds/run_*.sh | xargs -P "$JOBS" -n 1 bash || log "   some conditions failed (see $RUNS/logs); they are reported as failed in the summary"
fi
WALL=$(( $(date +%s) - T0 )); log "   conditions took ${WALL} s"

log "5/5 summary"
cut -f1 "$RUNS/datasets.tsv" > "$RUNS/keys.txt"
run "$BENCH_ENV" python - "$DATASETS" "$RUNS/keys.txt" "$RUNS/datasets_used.csv" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], dtype=str, keep_default_na=False); keys = open(sys.argv[2]).read().split()
d[d.key.isin(keys) | (d.group == 'new')].to_csv(sys.argv[3], index=False)   # unavailable new datasets stay listed (excluded)
EOF
run "$BENCH_ENV" python plm_ot_multi.py summarise --datasets "$RUNS/datasets_used.csv" --runs "$RUNS" --output "$RES" \
    | tee "$RUNS/logs/summary.log"
mkdir -p "$RES/gates" "$RES/cases"
cp "$RUNS"/gates/*.json "$RES/gates/" 2>/dev/null || true
while IFS=$'\t' read -r -u 3 key rest; do
  for c in collapse_no_ppi collapse_raw iso_sprime ref_commot; do
    [[ -f "$RUNS/$key/$c/case.json" ]] && cp "$RUNS/$key/$c/case.json" "$RES/cases/${key}_${c}.json"
  done
  [[ -f "$RUNS/commot_$key/summary.csv" ]] && cp "$RUNS/commot_$key/summary.csv" "$RES/cases/${key}_commot_summary.csv"
done 3< "$RUNS/datasets.tsv"
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "resumed": $RESUME, "runs_dir": "$RUNS", "scores": "$SCORES", "datasets": "$DATASETS",
  "jobs": $JOBS, "nitermax": $NITER, "sparse_distance_min_spots": $SPARSE_MIN_SPOTS, "wall_seconds": $WALL,
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
