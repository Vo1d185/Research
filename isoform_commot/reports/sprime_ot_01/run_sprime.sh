#!/usr/bin/env bash
# Step 2 of reports/sprime_ot_01/plan.md (section 9): new S' in the OT on Exp2's two slices, gates, decisions.
# Needs step 1 (run_sprime_prepare.sh, main) committed: reports/sprime_ot_01/scores/.
#
#   cd /home/liu/Research/isoform_commot
#   bash reports/sprime_ot_01/run_sprime.sh --smoke --runs analysis_sprime_smoke --jobs 7
#   bash reports/sprime_ot_01/run_sprime.sh --runs analysis_sprime_main --results reports/sprime_ot_01/summary --jobs 7
#   # interrupted: add --resume (finished cases are skipped)
#
# Environment: commot-research (CPU). --runs is git-ignored (analysis*/); --results is committed.
set -euo pipefail

PLAN=reports/sprime_ot_01/plan.md
BENCH_ENV=commot-research ; CONDA=${CONDA_EXE:-conda}
RUNS= ; RES= ; JOBS=7 ; SMOKE=0 ; RESUME=0 ; DEVICE=cpu ; WALL=0
SCORES=reports/sprime_ot_01/scores ; EXP2_SCORES=reports/stage2_ppi_01/scores
REF_POST=reports/stage2_ppi_02/summary/post_main_receptor_partial_spearman.csv
REF_ANT=reports/stage2_ppi_02/summary/ant_main_receptor_partial_spearman.csv
POST=stage2_input_post ; ANT=stage2_input_ant ; PGENES=stage2_genes_post_v2 ; AGENES=stage2_genes_ant ; DB=data/scseqcomm
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --jobs) JOBS=$2; shift 2;;                --device) DEVICE=$2; shift 2;;
    --scores) SCORES=${2%/}; shift 2;;        --exp2-scores) EXP2_SCORES=${2%/}; shift 2;;
    --ref-post) REF_POST=$2; shift 2;;        --ref-ant) REF_ANT=$2; shift 2;;
    --post-input) POST=${2%/}; shift 2;;      --ant-input) ANT=${2%/}; shift 2;;
    --post-genes) PGENES=$2; shift 2;;        --ant-genes) AGENES=$2; shift 2;;
    --db) DB=$2; shift 2;;                    --bench-env) BENCH_ENV=$2; shift 2;;
    --smoke) SMOKE=1; shift;;                 --resume) RESUME=1; shift;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" ]] || { echo "--runs is required" >&2; exit 2; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/summary"; SETS=(post); NITER=(--nitermax 200)
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  git ls-files --error-unmatch "$PLAN" >/dev/null 2>&1 || { echo "$PLAN is not committed" >&2; exit 1; }
  git diff --quiet HEAD -- "$PLAN" || { echo "$PLAN has uncommitted changes" >&2; exit 1; }
  git ls-files --error-unmatch "$SCORES/combo/combo_scores.csv" >/dev/null 2>&1 || { echo "step 1 results are not committed" >&2; exit 1; }
  SETS=(post ant); NITER=()
fi
[[ -f "$SCORES/combo/score_report.json" ]] || { echo "$SCORES/combo/score_report.json missing: run step 1 first" >&2; exit 1; }
if [[ $RESUME -eq 0 ]]; then [[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs or --resume" >&2; exit 1; }; fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RUNS/cmds"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[sprime $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
args_of() {   # slice -> run arguments
  case $1 in
    post) echo "--input $POST --genes $PGENES --db $DB --designs $EXP2_SCORES/designs_$(basename "$POST").csv";;
    ant)  echo "--input $ANT --genes $AGENES --db $DB --designs $EXP2_SCORES/designs_$(basename "$ANT").csv";;
  esac
}
common() { echo "--ppi-scores $EXP2_SCORES/ppi_scores.csv --protein-map $EXP2_SCORES/protein_map.csv --isoforms $SCORES/isoforms --combo-scores $SCORES/combo/combo_scores.csv"; }
ref_of() { case $1 in post) echo "$REF_POST";; ant) echo "$REF_ANT";; esac; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE resume=$RESUME jobs=$JOBS device=$DEVICE plan_commit=$PLAN_COMMIT"

log "1/5 unit tests"
run "$BENCH_ENV" python -m unittest test_sprime_ot test_exp2x test_stage2_s 2>&1 | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }

log "2/5 case lists"
for ds in "${SETS[@]}"; do
  [[ -f "$RUNS/$ds/cases.json" ]] || run "$BENCH_ENV" python sprime_ot.py cases --output "$RUNS/$ds/cases.json"
done

log "3/5 regression gate: collapse_no_ppi / collapse_raw must equal Exp2's committed receptor tables (<= 1e-12)"
for ds in "${SETS[@]}"; do
  [[ -f "$RUNS/gate_$ds.json" ]] && continue
  run "$BENCH_ENV" python sprime_ot.py run --dataset "$ds" $(args_of "$ds") $(common) --cases "$RUNS/$ds/cases.json" \
      --output "$RUNS/$ds" --case collapse_no_ppi collapse_raw --device "$DEVICE" ${NITER[@]+"${NITER[@]}"} \
      > "$RUNS/logs/gate_run_$ds.log" 2>&1
  if [[ $SMOKE -eq 1 ]]; then
    log "   smoke: gate not applied (nitermax 200)"
  else
    run "$BENCH_ENV" python sprime_ot.py gate --runs "$RUNS/$ds" --reference "$(ref_of "$ds")" --output "$RUNS/gate_$ds.json" \
        | tee -a "$RUNS/run.log" || { echo "regression gate ($ds) failed" >&2; exit 1; }
  fi
done

log "4/5 isoform cases (one process per case, $JOBS in parallel)"
T0=$(date +%s); : > "$RUNS/cmds.txt"; rm -f "$RUNS"/cmds/run_*.sh
for ds in "${SETS[@]}"; do for c in iso_one iso_count iso_sprime iso_raw iso_sprime_canon50; do
  echo "$CONDA run --no-capture-output -n $BENCH_ENV python sprime_ot.py run --dataset $ds $(args_of "$ds") $(common) --cases $RUNS/$ds/cases.json --output $RUNS/$ds --case $c --device $DEVICE ${NITER[*]:-} >> $RUNS/logs/${ds}_$c.log 2>&1" >> "$RUNS/cmds.txt"
done; done
k=0; while IFS= read -r line; do k=$((k + 1)); printf '#!/usr/bin/env bash\nset -euo pipefail\n%s\n' "$line" > "$RUNS/cmds/run_$(printf %03d $k).sh"; done < "$RUNS/cmds.txt"
ls "$RUNS"/cmds/run_*.sh | xargs -P "$JOBS" -n 1 bash || { echo "some runs failed; see $RUNS/logs" >&2; exit 1; }
WALL=$(( $(date +%s) - T0 )); log "   isoform cases took ${WALL} s"

log "5/5 summary"
if [[ $SMOKE -eq 1 ]]; then
  run "$BENCH_ENV" python sprime_ot.py summarise --runs-post "$RUNS/post" --runs-ant "$RUNS/post" --reference-post "$REF_POST" \
      --reference-ant "$REF_POST" --output "$RES" | tee "$RUNS/logs/summary.log"
else
  run "$BENCH_ENV" python sprime_ot.py summarise --runs-post "$RUNS/post" --runs-ant "$RUNS/ant" --reference-post "$REF_POST" \
      --reference-ant "$REF_ANT" --output "$RES" | tee "$RUNS/logs/summary.log"
  mkdir -p "$RES/gates" "$RES/cases" "$RES/row_mass"
  cp "$RUNS"/gate_*.json "$RES/gates/"
  for ds in "${SETS[@]}"; do
    cp "$RUNS/$ds/cases.json" "$RES/cases/${ds}.json"
    for c in collapse_no_ppi collapse_raw iso_one iso_count iso_sprime iso_raw iso_sprime_canon50; do
      cp "$RUNS/$ds/$c/case.json" "$RES/cases/${ds}_${c}.json"
      if [[ -f "$RUNS/$ds/$c/row_mass.csv" && $c == iso_* ]]; then cp "$RUNS/$ds/$c/row_mass.csv" "$RES/row_mass/${ds}_${c}.csv"; fi
    done
  done
fi
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "resumed": $RESUME, "runs_dir": "$RUNS", "scores": "$SCORES", "exp2_scores": "$EXP2_SCORES",
  "slices": "${SETS[*]}", "jobs": $JOBS, "device": "$DEVICE", "iso_wall_seconds": $WALL,
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
