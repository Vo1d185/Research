#!/usr/bin/env bash
# Step 2 of reports/ligand_norm_01/plan.md (section 7): regression gates, all conditions, summary.
# Needs step 1 (run_prepare.sh, main) committed: reports/ligand_norm_01/prep/.
#
#   cd /home/liu/Research/isoform_commot
#   bash reports/ligand_norm_01/run.sh --smoke --runs analysis_lnorm_smoke --jobs 8
#   bash reports/ligand_norm_01/run.sh --runs analysis_lnorm_main --results reports/ligand_norm_01/summary --jobs 8
#   # interrupted: add --resume (finished cases are skipped)
#
# Environment: commot-research (CPU). --runs is git-ignored (analysis*/); --results is committed.
set -euo pipefail

PLAN=reports/ligand_norm_01/plan.md ; DATASETS=reports/ligand_norm_01/datasets.csv
PREP=reports/ligand_norm_01/prep
BENCH_ENV=commot-research ; CONDA=${CONDA_EXE:-conda}
RUNS= ; RES= ; JOBS=8 ; SMOKE=0 ; RESUME=0 ; WALL=0 ; SPARSE_MIN_SPOTS=15000 ; NPERM=50 ; CHUNK=10
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --jobs) JOBS=$2; shift 2;;                --prep) PREP=${2%/}; shift 2;;
    --bench-env) BENCH_ENV=$2; shift 2;;      --smoke) SMOKE=1; shift;;
    --resume) RESUME=1; shift;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" ]] || { echo "--runs is required" >&2; exit 2; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/summary"; NITER=200; NPERM=2; SMOKE_ARG=(--smoke)
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  for f in "$PLAN" "$DATASETS" "$PREP/availability.json"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$DATASETS" "$PREP" ligand_norm.py multi_data.py \
    || { echo "plan, datasets, step-1 results or code have uncommitted changes" >&2; exit 1; }
  NITER=50000; SMOKE_ARG=()
fi
[[ -f "$PREP/availability.json" ]] || { echo "$PREP/availability.json missing: run step 1 first" >&2; exit 1; }
if [[ $RESUME -eq 0 ]]; then [[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs or --resume" >&2; exit 1; }; fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RUNS/cmds" "$RUNS/gates"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[lnorm $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE resume=$RESUME jobs=$JOBS plan_commit=$PLAN_COMMIT"

log "1/5 unit tests"
run "$BENCH_ENV" python -m unittest test_ligand_norm test_stage2_s test_plm_ot_multi 2>&1 | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }

run "$BENCH_ENV" python ligand_norm.py list --datasets "$DATASETS" --available "$PREP/availability.json" > "$RUNS/datasets.tsv"
if [[ $SMOKE -eq 1 ]]; then   # smoke: the first available new dataset and the first old one
  { grep -P '\tnew\t' "$RUNS/datasets.tsv" | head -1; grep -P '\told\t' "$RUNS/datasets.tsv" | head -1; } > "$RUNS/d.tsv"
  mv "$RUNS/d.tsv" "$RUNS/datasets.tsv"
fi
log "   $(wc -l < "$RUNS/datasets.tsv") datasets"
largs() {   # key input genes db -> ligand_norm.py run arguments
  echo "--dataset $1 --input $2 --genes $3 --db $4 --cases $RUNS/$1/cases.json --output $RUNS/$1 --nitermax $NITER"
}

log "2/5 case lists"
while IFS=$'\t' read -r -u 3 key species group input genes db ref uref; do
  [[ -f "$RUNS/$key/cases.json" ]] || run "$BENCH_ENV" python ligand_norm.py cases --group "$group" \
      --n-perm "$NPERM" ${SMOKE_ARG[@]+"${SMOKE_ARG[@]}"} --output "$RUNS/$key/cases.json"
done 3< "$RUNS/datasets.tsv"

log "3/5 regression gates on the old datasets (<= 1e-12): no_ppi vs plm_ot_multi_01 no_s; uniform vs stage2_ppi_03"
while IFS=$'\t' read -r -u 3 key species group input genes db ref uref; do
  [[ $group == old ]] || continue
  [[ -f "$RUNS/gates/no_ppi_$key.json" ]] && [[ $uref == - || -f "$RUNS/gates/uniform_$key.json" ]] && continue
  cs=(no_ppi); [[ $uref != - ]] && cs+=(uniform)
  run "$BENCH_ENV" python ligand_norm.py run $(largs "$key" "$input" "$genes" "$db") --case "${cs[@]}" \
      > "$RUNS/logs/${key}_gate.log" 2>&1
  if [[ $SMOKE -eq 1 ]]; then log "   smoke: gates not applied ($key)"; continue; fi
  run "$BENCH_ENV" python ligand_norm.py gate --runs "$RUNS/$key" --case no_ppi --reference "$ref" --column no_s \
      --output "$RUNS/gates/no_ppi_$key.json" | tee -a "$RUNS/run.log" || { echo "gate no_ppi ($key) failed" >&2; exit 1; }
  if [[ $uref != - ]]; then
    run "$BENCH_ENV" python ligand_norm.py gate --runs "$RUNS/$key" --case uniform --reference "$uref" --column uniform \
        --output "$RUNS/gates/uniform_$key.json" | tee -a "$RUNS/run.log" || { echo "gate uniform ($key) failed" >&2; exit 1; }
  fi
done 3< "$RUNS/datasets.tsv"

log "4/5 all conditions ($JOBS processes in parallel)"
T0=$(date +%s); : > "$RUNS/cmds.txt"; rm -f "$RUNS"/cmds/run_*.sh
while IFS=$'\t' read -r -u 3 key species group input genes db ref uref; do
  chunks=("no_ppi uniform const")
  if [[ $group == new ]]; then
    for ((s = 1; s <= NPERM; s += CHUNK)); do
      names=""; for ((k = s; k < s + CHUNK && k <= NPERM; k++)); do names="$names $(printf 'perm_%03d' $k)"; done
      chunks+=("${names# }")
    done
  fi
  i=0
  for ch in "${chunks[@]}"; do
    i=$((i + 1)); todo=""
    for c in $ch; do [[ -f "$RUNS/$key/$c/case.json" ]] || todo="$todo $c"; done
    [[ -n "$todo" ]] || continue
    echo "$CONDA run --no-capture-output -n $BENCH_ENV python ligand_norm.py run $(largs "$key" "$input" "$genes" "$db") --case$todo >> $RUNS/logs/${key}_chunk$i.log 2>&1" >> "$RUNS/cmds.txt"
  done
  if [[ $group == new && ! -f "$RUNS/$key/ref_commot/case.json" ]]; then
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
run "$BENCH_ENV" python - "$DATASETS" "$RUNS/keys.txt" "$RUNS/datasets_used.csv" "$SMOKE" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], dtype=str, keep_default_na=False); keys = open(sys.argv[2]).read().split()
keep = d.key.isin(keys) | ((d.group == 'new') & (sys.argv[4] == '0'))   # unavailable new datasets stay listed (excluded)
d[keep].to_csv(sys.argv[3], index=False)
EOF
run "$BENCH_ENV" python ligand_norm.py summarise --datasets "$RUNS/datasets_used.csv" --runs "$RUNS" --output "$RES" \
    --n-perm "$NPERM" | tee "$RUNS/logs/summary.log"
mkdir -p "$RES/gates" "$RES/cases"
cp "$RUNS"/gates/*.json "$RES/gates/" 2>/dev/null || true
while IFS=$'\t' read -r -u 3 key rest; do
  for c in no_ppi uniform const ref_commot; do
    [[ -f "$RUNS/$key/$c/case.json" ]] && cp "$RUNS/$key/$c/case.json" "$RES/cases/${key}_${c}.json"
  done
  [[ -f "$RUNS/commot_$key/summary.csv" ]] && cp "$RUNS/commot_$key/summary.csv" "$RES/cases/${key}_commot_summary.csv"
done 3< "$RUNS/datasets.tsv"
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "resumed": $RESUME, "runs_dir": "$RUNS", "prep": "$PREP", "datasets": "$DATASETS",
  "jobs": $JOBS, "nitermax": $NITER, "n_perm": $NPERM, "sparse_distance_min_spots": $SPARSE_MIN_SPOTS,
  "wall_seconds": $WALL, "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
