#!/usr/bin/env bash
# Step 1 of reports/sprime_paper_01/plan.md (section 7): inputs of the cluster-level evaluation, step 0c (the paper's
# cluster-level numbers), UniProt isoforms and V12 scores of every isoform combination. No OT.
#
#   cd /home/liu/Research/isoform_commot
#   # smoke: 6 LR pairs scored per species; canonical gate recorded, not enforced
#   bash reports/sprime_paper_01/run_paper_prepare.sh --smoke --runs analysis_paper_prep_smoke \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#   # main (plan.md committed and unchanged)
#   bash reports/sprime_paper_01/run_paper_prepare.sh --runs analysis_paper_prep --results reports/sprime_paper_01/scores \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#
# Needs the B-line inputs of expanded Exp2 (stage2_input_xb_{post,breast,seqfish}; exp2x_data.py prepare-b), its
# committed scores (reports/stage2_ppi_03/scores/{mouse_B,human_B}), the Zenodo archives in data/zenodo_7272562 and
# the extracted paper outputs in data/paper_outputs (as in reports/stage2_ppi_03/run_prepare_x.sh).
# Environments: commot-research (tests, sprime_paper.py, sprime_ot.py); plminteract (plm_score.py).
set -euo pipefail

PLAN=reports/sprime_paper_01/plan.md ; AMEND=reports/sprime_paper_01/amendment_01.md
BENCH_ENV=commot-research ; PLM_ENV=plminteract ; CONDA=${CONDA_EXE:-conda}
CKPT_NAME=danliu1226/PLM-interact-650M-humanV12 ; CKPT_REV=2d0e7fb3deef94efa3f217daccc79092a6a42ceb
RUNS= ; RES= ; CKPT= ; BASE= ; SMOKE=0 ; SMOKE_PAIRS=6
ZEN=data/zenodo_7272562 ; WORK=data/paper_outputs ; UNIPROT=data/sprime_paper_uniprot
B_SCORES=reports/stage2_ppi_03/scores
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --checkpoint) CKPT=$2; shift 2;;          --base-model) BASE=$2; shift 2;;
    --zenodo-dir) ZEN=${2%/}; shift 2;;       --work) WORK=${2%/}; shift 2;;
    --uniprot-dir) UNIPROT=${2%/}; shift 2;;  --b-scores) B_SCORES=${2%/}; shift 2;;
    --bench-env) BENCH_ENV=$2; shift 2;;      --plm-env) PLM_ENV=$2; shift 2;;
    --smoke) SMOKE=1; shift;;                 --smoke-pairs) SMOKE_PAIRS=$2; shift 2;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" && -n "$CKPT" && -n "$BASE" ]] || { echo "--runs, --checkpoint and --base-model are required" >&2; exit 2; }
[[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs" >&2; exit 1; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/scores"; LIMIT=(--limit-pairs "$SMOKE_PAIRS" --seed 0); SMOKE_FLAG=(--smoke)
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  for f in "$PLAN" "$AMEND"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$AMEND" || { echo "$PLAN or $AMEND has uncommitted changes" >&2; exit 1; }
  LIMIT=(); SMOKE_FLAG=()
fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RES/gates"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[paper-prep $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
group() { case $1 in breast) echo human_B;; *) echo mouse_B;; esac; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE plan_commit=$PLAN_COMMIT"

log "1/5 unit tests"
run "$BENCH_ENV" python -m unittest test_sprime_paper test_sprime_ot test_exp2x test_stage2_s 2>&1 \
    | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }

log "2/5 the B-line inputs are the ones scored in expanded Exp2 (lr.csv and entities.csv checksums)"
for ds in post breast seqfish; do
  g=$(group "$ds")
  run "$BENCH_ENV" python - "stage2_input_xb_$ds" "$B_SCORES/$g/designs_stage2_input_xb_$ds.csv.json" <<'EOF' | tee -a "$RUNS/run.log"
import hashlib, json, sys
from pathlib import Path
import stage2
inp, meta = Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_text())
stage2.verified(inp)
for f, sha in meta['input_sha256'].items():
    assert hashlib.sha256((inp/f).read_bytes()).hexdigest() == sha, f'{inp}/{f} differs from the scored input'
print(f'   {inp}: verified, same as the scored B-line input')
EOF
done

log "3/5 cluster-level evaluation inputs and step 0c (the notebook's cluster-level means on the paper's own output)"
for ds in post breast seqfish; do
  run "$BENCH_ENV" python sprime_paper.py prepare-c --input "stage2_input_xb_$ds" --zenodo-dir "$ZEN" --work "$WORK" \
      --output "$RES/cluster/$ds" 2>&1 | grep -v -i warning | tee -a "$RUNS/run.log"
  run "$BENCH_ENV" python sprime_paper.py cluster-ref --input "stage2_input_xb_$ds" --cluster-eval "$RES/cluster/$ds" \
      --zenodo-zip "$ZEN/downstream_gene_correlation.zip" --output "$RUNS/cluster_ref_$ds" 2>&1 | grep -v -i warning \
      | tee -a "$RUNS/run.log"
  [[ -f "$RUNS/cluster_ref_$ds/cluster_ref.json" ]] || { echo "step 0c ($ds) did not run" >&2; exit 1; }
  cp "$RUNS/cluster_ref_$ds/cluster_ref.json" "$RES/gates/cluster_ref_$ds.json"
  grep -q '"reproduced": true' "$RES/gates/cluster_ref_$ds.json" || { echo "step 0c ($ds) not reproduced; stop" >&2; exit 1; }
done

log "4/5 new S': UniProt isoforms, isoform combinations, V12 scores, S' (canonical gate <= 1e-4)"
for g in mouse_B human_B; do
  case $g in mouse_B) inputs=(stage2_input_xb_post stage2_input_xb_seqfish);; human_B) inputs=(stage2_input_xb_breast);; esac
  d="$RUNS/$g"; out="$RES/$g"; u="$UNIPROT/$g"; mkdir -p "$d"
  # amendment_01: a folder left by an interrupted fetch (no fetch.json) is not reused or overwritten
  [[ -e "$u" && ! -f "$u/fetch.json" ]] && { echo "$u is an incomplete download (no fetch.json); move it aside and rerun" >&2; exit 1; }
  if [[ ! -f "$u/fetch.json" ]]; then
    run "$BENCH_ENV" python sprime_ot.py fetch --protein-map "$B_SCORES/$g/protein_map.csv" --output "$u" 2>&1 | tee "$d/fetch.log"
  fi
  mkdir -p "$out/isoforms"; cp "$u/isoforms.csv" "$u/sequences.fasta" "$u/fetch.json" "$out/isoforms/"
  run "$BENCH_ENV" python sprime_ot.py jobs --input "${inputs[@]}" --isoforms "$out/isoforms" --output "$d/iso_jobs" \
      ${LIMIT[@]+"${LIMIT[@]}"} | tee "$d/iso_jobs.log"
  run "$PLM_ENV" python plm_score.py score --jobs "$d/iso_jobs/plm_input.csv" --checkpoint "$CKPT" --base-model "$BASE" \
      --checkpoint-name "$CKPT_NAME" --checkpoint-revision "$CKPT_REV" --output "$d/iso_scores.csv" --allow-long \
      > "$d/iso_score.log" 2>&1
  [[ -f "$d/iso_scores.csv.meta.json" ]] || { echo "isoform scoring ($g) did not complete; see $d/iso_score.log" >&2; exit 1; }
  run "$BENCH_ENV" python sprime_ot.py import --jobs "$d/iso_jobs" --scores "$d/iso_scores.csv" --isoforms "$out/isoforms" \
      --exp2-subunit-scores "$B_SCORES/$g/subunit_pair_scores.csv" --output "$out/combo" ${SMOKE_FLAG[@]+"${SMOKE_FLAG[@]}"} \
      | tee "$d/iso_import.log"
  cp "$d/iso_jobs/jobs.json" "$d/iso_jobs/combos.csv" "$out/combo/"; cp "$d/iso_scores.csv.meta.json" "$out/combo/scores.meta.json"
done

log "5/5 provenance"
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "runs_dir": "$RUNS", "b_scores": "$B_SCORES", "zenodo_dir": "$ZEN", "work": "$WORK",
  "checkpoint_name": "$CKPT_NAME", "checkpoint_revision": "$CKPT_REV",
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
