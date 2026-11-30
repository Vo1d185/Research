#!/usr/bin/env bash
# Step 1 of reports/ligand_norm_01/plan.md (section 7): download, register and prepare the 13 new datasets;
# check that the inputs of the 22 old datasets (plm_ot_multi_01) are still in place. No OT, no evaluation, no PLM.
#
#   cd /home/liu/Research/isoform_commot
#   bash reports/ligand_norm_01/run_prepare.sh --smoke --runs analysis_lnorm_prep_smoke      # 2 new datasets
#   bash reports/ligand_norm_01/run_prepare.sh --runs analysis_lnorm_prep --results reports/ligand_norm_01/prep
#
# Environment: commot-research. Downloads (data/) and prepared inputs (stage2_input_n_*/, stage2_genes_n_*/) are
# git-ignored; an existing prepared folder is reused (checksums verified by every later step), never overwritten.
set -euo pipefail

PLAN=reports/ligand_norm_01/plan.md ; DATASETS=reports/ligand_norm_01/datasets.csv
BENCH_ENV=commot-research ; CONDA=${CONDA_EXE:-conda}
RUNS= ; RES= ; SMOKE=0
VIS=data/visium_ligand_norm ; CC_MOUSE=data/cellchatdb ; CC_HUMAN=data/cellchatdb_human
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --visium-dir) VIS=${2%/}; shift 2;;       --cellchat-mouse) CC_MOUSE=$2; shift 2;;
    --cellchat-human) CC_HUMAN=$2; shift 2;;  --bench-env) BENCH_ENV=$2; shift 2;;
    --smoke) SMOKE=1; shift;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" ]] || { echo "--runs is required" >&2; exit 2; }
[[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs" >&2; exit 1; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/prep"; SMOKE_KEYS=" hf_breast m_olfactory "
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  for f in "$PLAN" "$DATASETS"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$DATASETS" ligand_norm.py multi_data.py \
    || { echo "plan, datasets or code have uncommitted changes" >&2; exit 1; }
  SMOKE_KEYS=""
fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RES"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[lnorm-prep $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
want() { [[ -z "$SMOKE_KEYS" || "$SMOKE_KEYS" == *" $1 "* ]]; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE plan_commit=$PLAN_COMMIT"

log "1/4 unit tests"
run "$BENCH_ENV" python -m unittest test_ligand_norm test_stage2_s test_plm_ot_multi 2>&1 | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }
[[ -d "$CC_MOUSE" ]] || { echo "$CC_MOUSE missing (used by every earlier experiment)" >&2; exit 1; }
[[ -f "$CC_HUMAN/db.json" ]] || { echo "$CC_HUMAN missing (prepared by plm_ot_multi_01)" >&2; exit 1; }

run "$BENCH_ENV" python ligand_norm.py list --datasets "$DATASETS" > "$RUNS/datasets.tsv"
: > "$RUNS/availability.tsv"

log "2/4 old datasets: prepared inputs of plm_ot_multi_01 must still exist (checksums are verified when loaded)"
while IFS=$'\t' read -r -u 3 key species group input genes db ref uref; do
  [[ $group == old ]] || continue
  if [[ -f "$input/preparation.json" && -f "$genes/gene_export.json" ]]; then echo -e "$key\t1\texisting input" >> "$RUNS/availability.tsv"
  else echo -e "$key\t0\tinput $input or $genes missing" >> "$RUNS/availability.tsv"; log "   $key: input missing"; fi
done 3< "$RUNS/datasets.tsv"

log "3/4 new datasets: curl download (curl's default User-Agent), registration (format checks, SHA256), preparation"
while IFS=$'\t' read -r -u 3 key species group input genes db ref uref; do
  [[ $group == new ]] || continue
  want "$key" || continue
  mkdir -p "$VIS/$key"; ok=1
  while IFS=$'\t' read -r -u 4 sfx url name; do
    f="$VIS/$key/$name"
    [[ -f "$f" ]] && continue
    rm -f "$f.part"
    if curl -fsSL --retry 3 --retry-delay 10 -o "$f.part" "$url" >> "$RUNS/logs/download.log" 2>&1; then mv "$f.part" "$f"
    else rm -f "$f.part"; ok=0; echo "$key $sfx: curl failed for $url" >> "$RUNS/logs/download.log"; fi
  done 4< <(run "$BENCH_ENV" python multi_data.py urls --key "$key")
  if [[ $ok == 1 ]] && run "$BENCH_ENV" python multi_data.py register-visium --key "$key" --folder "$VIS/$key" \
       >> "$RUNS/logs/download.log" 2>&1; then :
  else echo -e "$key\t0\tdownload or registration failed" >> "$RUNS/availability.tsv"; log "   $key: download failed"; continue; fi
  cc=$CC_MOUSE; [[ $species == human ]] && cc=$CC_HUMAN
  if [[ -f "$input/preparation.json" ]]; then log "   reuse $input"
  else
    run "$BENCH_ENV" python multi_data.py prepare-visium --key "$key" --data "$VIS/$key" --cellchat "$cc" \
        --output "$input" --genes-output "$genes" --plan "$PLAN" 2>&1 | grep -v -i warning | tee -a "$RUNS/logs/prepare.log" || true
  fi
  if [[ -f "$input/preparation.json" ]]; then echo -e "$key\t1\tdownloaded (curl) and prepared" >> "$RUNS/availability.tsv"
  else echo -e "$key\t0\tpreparation failed" >> "$RUNS/availability.tsv"; log "   $key: preparation failed"; fi
done 3< "$RUNS/datasets.tsv"

log "4/4 availability and data report (no OT, no metric)"
run "$BENCH_ENV" python - "$RUNS/availability.tsv" "$RES" "$DATASETS" <<'EOF' | tee "$RUNS/logs/data_report.log"
import json, sys
from pathlib import Path
import pandas as pd
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if l.strip()]
res = Path(sys.argv[2]); ds = pd.read_csv(sys.argv[3], dtype=str, keep_default_na=False)
avail = {k: dict(available=ok == '1', note=why) for k, ok, why in rows}
(res/'availability.json').write_text(json.dumps(avail, indent=2))
out = {}
for r in ds.itertuples(index=False):
    a = avail.get(r.key, dict(available=False, note='not attempted (smoke)'))
    p = Path(r.input)/'preparation.json'
    if not a['available'] or not p.exists():
        out[r.key] = dict(group=r.group, available=False, note=a['note']); continue
    q = json.loads(p.read_text())
    out[r.key] = dict(group=r.group, available=True, species=r.species, cluster=r.cluster, preservation=r.preservation,
                      spots=q.get('spots'), genes=q.get('genes'), pairs=q.get('pairs_selected'), ligands=q.get('ligands'),
                      receptors=q.get('receptors'), spacing_um=q.get('neighbour_spacing_um'),
                      dropped_zero_count_spots=q.get('dropped_zero_count_spots'),
                      space_ranger_version=q.get('space_ranger_version'))
new = [k for k, v in out.items() if v['group'] == 'new' and v['available']]
clusters = {out[k]['cluster'] for k in new}
rep = dict(datasets=out, new_available=len(new), new_clusters_available=len(clusters),
           enough_for_decision=len(new) >= 8 and len(clusters) >= 6)
(res/'data_report.json').write_text(json.dumps(rep, indent=2))
print(json.dumps({k: (v.get('spots'), v.get('pairs'), v.get('receptors')) if v['available'] else v['note']
                  for k, v in out.items()}, indent=1))
print(f"new datasets available: {len(new)} of 13 ({len(clusters)} clusters); enough for the decision: {rep['enough_for_decision']}")
EOF
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "runs_dir": "$RUNS", "visium_dir": "$VIS",
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
