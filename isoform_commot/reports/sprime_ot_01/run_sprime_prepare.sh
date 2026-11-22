#!/usr/bin/env bash
# Step 1 of reports/sprime_ot_01/plan.md (section 9): UniProt isoforms + PLM-interact humanV12 scores of every
# isoform combination. No OT, no evaluation.
#
#   cd /home/liu/Research/isoform_commot
#   # smoke (6 LR pairs with >= 2 combinations; the UniProt fetch is complete and reused by the main run)
#   bash reports/sprime_ot_01/run_sprime_prepare.sh --smoke --runs analysis_sprime_prep_smoke \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#   # main (plan.md committed and unchanged)
#   bash reports/sprime_ot_01/run_sprime_prepare.sh --runs analysis_sprime_prep --results reports/sprime_ot_01/scores \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#
# Environments: commot-research (tests, fetch, jobs, import); plminteract (plm_score.py).
# Every path has a default below and can be changed with the option of the same name.
set -euo pipefail

PLAN=reports/sprime_ot_01/plan.md
BENCH_ENV=commot-research ; PLM_ENV=plminteract ; CONDA=${CONDA_EXE:-conda}
CKPT_NAME=danliu1226/PLM-interact-650M-humanV12 ; CKPT_REV=2d0e7fb3deef94efa3f217daccc79092a6a42ceb
RUNS= ; RES= ; CKPT= ; BASE= ; SMOKE=0
POST=stage2_input_post ; ANT=stage2_input_ant ; EXP2_SCORES=reports/stage2_ppi_01/scores
UNIPROT=data/sprime_uniprot
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --checkpoint) CKPT=$2; shift 2;;          --base-model) BASE=$2; shift 2;;
    --post-input) POST=${2%/}; shift 2;;      --ant-input) ANT=${2%/}; shift 2;;
    --exp2-scores) EXP2_SCORES=${2%/}; shift 2;; --uniprot) UNIPROT=${2%/}; shift 2;;
    --bench-env) BENCH_ENV=$2; shift 2;;      --plm-env) PLM_ENV=$2; shift 2;;
    --smoke) SMOKE=1; shift;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" && -n "$CKPT" && -n "$BASE" ]] || { echo "--runs, --checkpoint and --base-model are required" >&2; exit 2; }
[[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs" >&2; exit 1; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/scores"; LIMIT=(--limit-pairs 6 --seed 0)
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  git ls-files --error-unmatch "$PLAN" >/dev/null 2>&1 || { echo "$PLAN is not committed" >&2; exit 1; }
  git diff --quiet HEAD -- "$PLAN" || { echo "$PLAN has uncommitted changes" >&2; exit 1; }
  LIMIT=()
fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[sprime-prep $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE plan_commit=$PLAN_COMMIT"

log "1/4 unit tests"
run "$BENCH_ENV" python -m unittest test_sprime_ot test_exp2x test_stage2_s test_stage2_ppi 2>&1 | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }

log "2/4 UniProt isoforms of the Exp2 panel genes (reused if $UNIPROT/fetch.json exists)"
if [[ ! -f "$UNIPROT/fetch.json" ]]; then
  run "$BENCH_ENV" python sprime_ot.py fetch --protein-map "$EXP2_SCORES/protein_map.csv" --output "$UNIPROT" \
      2>&1 | tee "$RUNS/logs/fetch.log"
fi
mkdir -p "$RES/isoforms"
cp "$UNIPROT/isoforms.csv" "$UNIPROT/sequences.fasta" "$UNIPROT/fetch.json" "$RES/isoforms/"

log "3/4 isoform combinations and PLM jobs (posterior + anterior panels)"
run "$BENCH_ENV" python sprime_ot.py jobs --input "$POST" "$ANT" --isoforms "$RES/isoforms" --output "$RUNS/jobs" \
    ${LIMIT[@]+"${LIMIT[@]}"} | tee "$RUNS/logs/jobs.log"

log "4/4 humanV12 scores (both input orders, full length) and import (canonical gate)"
run "$PLM_ENV" python plm_score.py score --jobs "$RUNS/jobs/plm_input.csv" --checkpoint "$CKPT" --base-model "$BASE" \
    --checkpoint-name "$CKPT_NAME" --checkpoint-revision "$CKPT_REV" --output "$RUNS/scores.csv" --allow-long \
    > "$RUNS/logs/score.log" 2>&1
[[ -f "$RUNS/scores.csv.meta.json" ]] || { echo "scoring did not complete; see $RUNS/logs/score.log" >&2; exit 1; }
run "$BENCH_ENV" python sprime_ot.py import --jobs "$RUNS/jobs" --scores "$RUNS/scores.csv" --isoforms "$RES/isoforms" \
    --exp2-subunit-scores "$EXP2_SCORES/subunit_pair_scores.csv" --output "$RES/combo" | tee "$RUNS/logs/import.log"
cp "$RUNS/jobs/jobs.json" "$RUNS/jobs/combos.csv" "$RES/combo/"
cp "$RUNS/scores.csv.meta.json" "$RES/combo/scores.meta.json"
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "runs_dir": "$RUNS", "uniprot_dir": "$UNIPROT", "post_input": "$POST", "ant_input": "$ANT",
  "checkpoint_name": "$CKPT_NAME", "checkpoint_revision": "$CKPT_REV",
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
