#!/usr/bin/env bash
# Step 2 of reports/sprime_paper_01/plan.md (section 7): the four conditions on the three COMMOT-paper datasets with
# the paper's parameters, both evaluations, gates and decisions. Needs step 1 committed (reports/sprime_paper_01/scores).
#
#   cd /home/liu/Research/isoform_commot
#   # smoke: seqFISH+ only, full iterations (as the B-line smoke of expanded Exp2); gates applied
#   bash reports/sprime_paper_01/run_paper.sh --smoke --runs analysis_paper_smoke --gpu-env inject-gpu
#   bash reports/sprime_paper_01/run_paper.sh --runs analysis_paper_main --results reports/sprime_paper_01/summary \
#       --jobs 3 --gpu-env inject-gpu --gpu-jobs 3
#   # interrupted: add --resume (finished parts are skipped)
#
# Environments: commot-research (CPU: tests, COMMOT reruns, evaluations, summary); --gpu-env (torch + CUDA, as the
# B line of expanded Exp2) for our cost (eps 0.1, rho 10). --runs is git-ignored (analysis*/); --results is committed.
set -euo pipefail

PLAN=reports/sprime_paper_01/plan.md ; AMEND=reports/sprime_paper_01/amendment_01.md
BENCH_ENV=commot-research ; GPU_ENV=inject-gpu ; CONDA=${CONDA_EXE:-conda}
RUNS= ; RES= ; JOBS=3 ; GPU_JOBS=3 ; SMOKE=0 ; RESUME=0 ; TEST_NITER=
SCORES=reports/sprime_paper_01/scores ; B_SCORES=reports/stage2_ppi_03/scores
B_LINE=reports/stage2_ppi_03/summary/b_line ; ZIP=data/zenodo_7272562/downstream_gene_correlation.zip
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --jobs) JOBS=$2; shift 2;;                --gpu-jobs) GPU_JOBS=$2; shift 2;;
    --bench-env) BENCH_ENV=$2; shift 2;;      --gpu-env) GPU_ENV=$2; shift 2;;
    --scores) SCORES=${2%/}; shift 2;;        --b-scores) B_SCORES=${2%/}; shift 2;;
    --b-line) B_LINE=${2%/}; shift 2;;        --zenodo-zip) ZIP=$2; shift 2;;
    --smoke) SMOKE=1; shift;;                 --resume) RESUME=1; shift;;
    --test-nitermax) TEST_NITER=$2; shift 2;;   # local code tests only; refused by the main run
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" ]] || { echo "--runs is required" >&2; exit 2; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/summary"; SETS=(seqfish); SMOKE_FLAG="--smoke"
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  for f in "$PLAN" "$AMEND"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$AMEND" || { echo "$PLAN or $AMEND has uncommitted changes" >&2; exit 1; }
  git ls-files --error-unmatch "$SCORES/run_info.json" >/dev/null 2>&1 || { echo "step 1 results are not committed" >&2; exit 1; }
  [[ -z "$TEST_NITER" ]] || { echo "--test-nitermax is not allowed in the main run" >&2; exit 2; }
  SETS=(post breast seqfish); SMOKE_FLAG=""
fi
NITER=""; CNITER=""; [[ -n "$TEST_NITER" ]] && { NITER="--nitermax $TEST_NITER"; CNITER="--nitermax $TEST_NITER"; }
[[ -f "$SCORES/run_info.json" ]] || { echo "$SCORES/run_info.json missing: run step 1 first" >&2; exit 1; }
if [[ $RESUME -eq 0 ]]; then [[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs or --resume" >&2; exit 1; }; fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RUNS/cmds" "$RUNS/gates"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[paper $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
group() { case $1 in breast) echo human_B;; *) echo mouse_B;; esac; }
b_args() { local g; g=$(group "$1"); echo "--input stage2_input_xb_$1 --designs $B_SCORES/$g/designs_stage2_input_xb_$1.csv --ppi-scores $B_SCORES/$g/ppi_scores.csv --protein-map $B_SCORES/$g/protein_map.csv --zenodo-zip $ZIP"; }
ce_args() { echo "--input stage2_input_xb_$1 --cluster-eval $SCORES/cluster/$1 --zenodo-zip $ZIP"; }
cutoff_of() { run "$BENCH_ENV" python -c "import json,sys; print(json.load(open(sys.argv[1]))['diffusion_cutoff_um'])" "$1/config.json"; }
PY="$CONDA run --no-capture-output -n $BENCH_ENV python"
GPY="$CONDA run --no-capture-output -n $GPU_ENV python"
execute() {   # command file, parallel
  local f=$1 k=0 tag; tag=$(basename "$f" .txt)
  rm -f "$RUNS"/cmds/"$tag"_*.sh
  while IFS= read -r line; do
    k=$((k + 1)); printf '#!/usr/bin/env bash\nset -euo pipefail\n%s\n' "$line" > "$RUNS/cmds/${tag}_$(printf %04d $k).sh"
  done < "$f"
  [[ $k -eq 0 ]] && return 0
  ls "$RUNS"/cmds/"$tag"_*.sh | xargs -P "$2" -n 1 bash || { echo "some runs failed; see $RUNS/logs" >&2; exit 1; }
}
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE resume=$RESUME jobs=$JOBS gpu_jobs=$GPU_JOBS plan_commit=$PLAN_COMMIT datasets=${SETS[*]} test_nitermax=${TEST_NITER:-none}"

log "1/8 unit tests"
run "$BENCH_ENV" python -m unittest test_sprime_paper test_sprime_ot test_exp2x test_stage2_s 2>&1 \
    | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }

log "2/8 step 0a (spot level) and step 0c (cluster level) on the paper's own output"
for ds in "${SETS[@]}"; do
  mkdir -p "$RUNS/$ds/cluster"
  [[ -f "$RUNS/$ds/paper_ref/paper_ref.json" ]] || { rm -rf "$RUNS/$ds/paper_ref"; run "$BENCH_ENV" python exp2x.py paper-ref \
      --input "stage2_input_xb_$ds" --zenodo-zip "$ZIP" --output "$RUNS/$ds/paper_ref" 2>&1 | grep -v -i warning | tee -a "$RUNS/run.log"; }
  [[ -f "$RUNS/$ds/cluster_ref/cluster_ref.json" ]] || { rm -rf "$RUNS/$ds/cluster_ref"; run "$BENCH_ENV" python sprime_paper.py \
      cluster-ref $(ce_args "$ds") --output "$RUNS/$ds/cluster_ref" 2>&1 | grep -v -i warning | tee -a "$RUNS/run.log"; }
done

log "3/8 COMMOT rerun (paper settings: default mixture, eps 0.1, rho 10, paper cutoff; CPU) and its evaluations"
: > "$RUNS/commot_cmds.txt"
for ds in "${SETS[@]}"; do
  [[ -f "$RUNS/$ds/cluster/receptor_only.csv" ]] && continue
  cut=$(cutoff_of "stage2_input_xb_$ds"); L="$RUNS/logs/commot_$ds.log"
  echo "rm -rf $RUNS/$ds/commot $RUNS/$ds/commot_eval $RUNS/$ds/cluster/commot_rerun.csv && $PY commot_baseline.py --input stage2_input_xb_$ds --output $RUNS/$ds/commot --dis-thr-um $cut $CNITER > $L 2>&1 && $PY exp2x.py eval-b --input stage2_input_xb_$ds --zenodo-zip $ZIP --results $RUNS/$ds/commot --output $RUNS/$ds/commot_eval >> $L 2>&1 && $PY sprime_paper.py eval-c $(ce_args "$ds") --source $RUNS/$ds/commot --output $RUNS/$ds/cluster/commot_rerun.csv >> $L 2>&1 && $PY sprime_paper.py eval-c $(ce_args "$ds") --source receptor_only --output $RUNS/$ds/cluster/receptor_only.csv >> $L 2>&1" >> "$RUNS/commot_cmds.txt"
done
T0=$(date +%s); execute "$RUNS/commot_cmds.txt" "$JOBS"; C_WALL=$(( $(date +%s) - T0 )); log "   COMMOT reruns took ${C_WALL} s"

log "4/8 GPU gate (gpu_unot.py equivalence, posterior B input, 200 iterations; as expanded Exp2)"
if [[ ! -f "$RUNS/gates/gpu_equivalence.json" ]]; then
  run "$GPU_ENV" python -c "import torch; assert torch.cuda.is_available(); print(torch.__version__, torch.cuda.get_device_name(0))" \
      | tee "$RUNS/gates/gpu_env.txt"
  run "$GPU_ENV" python gpu_unot.py equivalence --input stage2_input_xb_post --variant none --eps 0.1 --rho 10 --iters 200 \
      --device cuda --output "$RUNS/gates/gpu_equivalence.json" > "$RUNS/logs/gpu_gate.log" 2>&1 \
    || { echo "GPU equivalence gate failed; see $RUNS/logs/gpu_gate.log" >&2; exit 1; }
fi

log "5/8 our cost without S and with raw S (exp2x.py run-b, unchanged code; GPU) and their cluster-level evaluation"
T0=$(date +%s); : > "$RUNS/ours_cmds.txt"
for ds in "${SETS[@]}"; do for c in ours_no_ppi ours_raw; do
  [[ -f "$RUNS/$ds/cluster/$c.csv" ]] && continue
  L="$RUNS/logs/${ds}_$c.log"
  echo "rm -rf $RUNS/$ds/ours/$c && $GPY exp2x.py run-b $(b_args "$ds") --output $RUNS/$ds/ours --case $c --device cuda $NITER >> $L 2>&1 && $PY sprime_paper.py eval-c $(ce_args "$ds") --source $RUNS/$ds/ours/$c/signal.npz --output $RUNS/$ds/cluster/$c.csv >> $L 2>&1" >> "$RUNS/ours_cmds.txt"
done; done
execute "$RUNS/ours_cmds.txt" "$GPU_JOBS"

log "6/8 regression gate: spot-level metric of commot_rerun, ours_no_ppi, ours_raw vs the committed B line (mean <= 5e-5, max <= 1e-2)"
for ds in "${SETS[@]}"; do
  [[ -f "$RUNS/gates/regression_$ds.json" ]] && grep -q '"passed": true' "$RUNS/gates/regression_$ds.json" && continue
  if run "$BENCH_ENV" python sprime_paper.py regression --committed "$B_LINE/${ds}_per_lr.csv" \
       --condition commot_rerun ours_no_ppi ours_raw --output "$RUNS/gates/regression_$ds.json" \
       --table "$RUNS/$ds/commot_eval/commot_rerun_per_lr.csv" "$RUNS/$ds/ours/ours_no_ppi/per_lr.csv" "$RUNS/$ds/ours/ours_raw/per_lr.csv" \
       2>&1 | tee -a "$RUNS/run.log"; then :
  elif [[ -n "$TEST_NITER" ]]; then log "   --test-nitermax: regression recorded, not enforced"
  else echo "regression gate ($ds) failed; stop" >&2; exit 1; fi
done

log "7/8 new S' (isoform level, uniform pi; GPU) and its cluster-level evaluation"
: > "$RUNS/sprime_cmds.txt"
for ds in "${SETS[@]}"; do
  [[ -f "$RUNS/$ds/cluster/ours_sprime.csv" ]] && continue
  g=$(group "$ds"); L="$RUNS/logs/${ds}_ours_sprime.log"
  echo "rm -rf $RUNS/$ds/ours/ours_sprime && $GPY sprime_paper.py run-iso --input stage2_input_xb_$ds --isoforms $SCORES/$g/isoforms --combo-scores $SCORES/$g/combo/combo_scores.csv --zenodo-zip $ZIP --output $RUNS/$ds/ours --device cuda $NITER $SMOKE_FLAG >> $L 2>&1 && $PY sprime_paper.py eval-c $(ce_args "$ds") --source $RUNS/$ds/ours/ours_sprime/signal.npz --output $RUNS/$ds/cluster/ours_sprime.csv >> $L 2>&1" >> "$RUNS/sprime_cmds.txt"
done
execute "$RUNS/sprime_cmds.txt" "$GPU_JOBS"
G_WALL=$(( $(date +%s) - T0 )); log "   our conditions (GPU) took ${G_WALL} s"

log "8/8 summary and provenance"
run "$BENCH_ENV" python sprime_paper.py summarise --runs "$RUNS" --output "$RES" --dataset "${SETS[@]}" | tee "$RUNS/logs/summary.log"
mkdir -p "$RES/gates" "$RES/cases"
cp "$RUNS"/gates/* "$RES/gates/"
for ds in "${SETS[@]}"; do
  cp "$RUNS/$ds/paper_ref/paper_ref.json" "$RES/gates/paper_ref_$ds.json"
  cp "$RUNS/$ds/cluster_ref/cluster_ref.json" "$RES/gates/cluster_ref_$ds.json"
  [[ -f "$RUNS/$ds/commot_eval/eval_b.json" ]] && cp "$RUNS/$ds/commot_eval/eval_b.json" "$RES/gates/eval_b_$ds.json"
  for c in ours_no_ppi ours_raw ours_sprime; do
    [[ -f "$RUNS/$ds/ours/$c/case.json" ]] && cp "$RUNS/$ds/ours/$c/case.json" "$RES/cases/${ds}_$c.json"
  done
  [[ -f "$RUNS/$ds/ours/ours_sprime/row_mass.csv" ]] && cp "$RUNS/$ds/ours/ours_sprime/row_mass.csv" "$RES/cases/${ds}_ours_sprime_row_mass.csv"
  [[ -f "$RUNS/$ds/commot/summary.csv" ]] && cp "$RUNS/$ds/commot/summary.csv" "$RES/cases/${ds}_commot_summary.csv"
done
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "resumed": $RESUME, "runs_dir": "$RUNS", "scores": "$SCORES", "datasets": "${SETS[*]}",
  "jobs": $JOBS, "gpu_jobs": $GPU_JOBS, "commot_wall_seconds": $C_WALL, "gpu_wall_seconds": $G_WALL, "test_nitermax": "${TEST_NITER:-none}",
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
