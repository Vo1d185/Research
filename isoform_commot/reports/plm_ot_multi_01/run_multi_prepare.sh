#!/usr/bin/env bash
# Step 1 of reports/plm_ot_multi_01/plan.md (section 8): data of the 18 new datasets, raw V12 scores (gene level)
# and new S' scores (isoform level) for all 22 datasets. No OT, no evaluation.
#
#   cd /home/liu/Research/isoform_commot
#   # smoke: 3 new datasets (slideseq, m_kidney, h_heart) prepared; 6 LR pairs scored per species; gates not applied
#   bash reports/plm_ot_multi_01/run_multi_prepare.sh --smoke --runs analysis_multi_prep_smoke \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#   # main (plan.md committed and unchanged)
#   bash reports/plm_ot_multi_01/run_multi_prepare.sh --runs analysis_multi_prep --results reports/plm_ot_multi_01/scores \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#
# Environments: commot-research (tests, downloads, preparation, proteins.py, stage2_ppi.py, sprime_ot.py);
# plminteract (plm_score.py). Prepared inputs (stage2_input_m_*/, stage2_genes_m_*/) and downloads (data/) are
# git-ignored; an existing prepared folder is reused (checksums verified by every later step), never overwritten.
set -euo pipefail

PLAN=reports/plm_ot_multi_01/plan.md ; DATASETS=reports/plm_ot_multi_01/datasets.csv
AMEND=reports/plm_ot_multi_01/amendment_01.md ; AMEND2=reports/plm_ot_multi_01/amendment_02.md
EXEMPT=reports/plm_ot_multi_01/score_gate_exempt.csv
BENCH_ENV=commot-research ; PLM_ENV=plminteract ; CONDA=${CONDA_EXE:-conda}
CKPT_NAME=danliu1226/PLM-interact-650M-humanV12 ; CKPT_REV=2d0e7fb3deef94efa3f217daccc79092a6a42ceb
RUNS= ; RES= ; CKPT= ; BASE= ; SMOKE=0 ; SMOKE_PAIRS=6
ZEN=data/zenodo_7272562 ; VIS=data/visium_multi ; UNIPROT=data/plm_ot_multi_uniprot
CC_MOUSE=data/cellchatdb ; CC_HUMAN=data/cellchatdb_human ; DB_HUMAN=data/scseqcomm_human
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --checkpoint) CKPT=$2; shift 2;;          --base-model) BASE=$2; shift 2;;
    --zenodo-dir) ZEN=${2%/}; shift 2;;       --visium-dir) VIS=${2%/}; shift 2;;
    --uniprot-dir) UNIPROT=${2%/}; shift 2;;  --cellchat-mouse) CC_MOUSE=$2; shift 2;;
    --cellchat-human) CC_HUMAN=$2; shift 2;;  --db-human) DB_HUMAN=$2; shift 2;;
    --datasets) DATASETS=$2; shift 2;;        --bench-env) BENCH_ENV=$2; shift 2;;
    --plm-env) PLM_ENV=$2; shift 2;;          --smoke) SMOKE=1; shift;;
    --smoke-pairs) SMOKE_PAIRS=$2; shift 2;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" && -n "$CKPT" && -n "$BASE" ]] || { echo "--runs, --checkpoint and --base-model are required" >&2; exit 2; }
[[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs" >&2; exit 1; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/scores"; LIMIT=(); [[ $SMOKE_PAIRS -gt 0 ]] && LIMIT=(--limit-pairs "$SMOKE_PAIRS" --seed 0); SMOKE_KEYS=" slideseq m_kidney h_heart "; SMOKE_FLAG=(--smoke)
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  git ls-files --error-unmatch "$PLAN" >/dev/null 2>&1 || { echo "$PLAN is not committed" >&2; exit 1; }
  for f in "$AMEND" "$AMEND2" "$EXEMPT"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$DATASETS" "$AMEND" "$AMEND2" "$EXEMPT" \
    || { echo "plan, datasets, amendments or exempt list have uncommitted changes" >&2; exit 1; }
  LIMIT=(); SMOKE_KEYS=""; SMOKE_FLAG=()
fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RES/gates"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[multi-prep $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE plan_commit=$PLAN_COMMIT"

log "1/7 unit tests"
run "$BENCH_ENV" python -m unittest test_plm_ot_multi test_sprime_ot test_exp2x test_stage2_s test_stage2_ppi 2>&1 \
    | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }

run "$BENCH_ENV" python plm_ot_multi.py list --datasets "$DATASETS" > "$RUNS/datasets.tsv"
want() { [[ -z "$SMOKE_KEYS" || "$SMOKE_KEYS" == *" $1 "* ]]; }

log "2/7 downloads (verified; existing files are checked, not replaced; a failed sample is recorded, not fatal)"
[[ -f "$CC_HUMAN/db.json" ]] || run "$BENCH_ENV" python exp2x_data.py fetch-cellchat --species human --output "$CC_HUMAN"
[[ -f "$DB_HUMAN/db.json" ]] || run "$BENCH_ENV" python exp2x_data.py fetch-db-human --output "$DB_HUMAN"
: > "$RUNS/availability.tsv"
while IFS=$'\t' read -r -u 3 key species group input genes db ref refcol old; do
  if [[ $group == seen ]]; then
    [[ -f "$input/preparation.json" ]] && echo -e "$key\t1\texisting input of Exp2 / expanded Exp2" >> "$RUNS/availability.tsv" \
      || echo -e "$key\t0\tinput $input missing" >> "$RUNS/availability.tsv"
    continue
  fi
  want "$key" || continue
  if [[ $key == slideseq ]]; then
    if run "$BENCH_ENV" python exp2x_data.py fetch-zenodo --output "$ZEN" --name slideseqv2-mouse-hippocampus.zip \
         >> "$RUNS/logs/download.log" 2>&1; then echo -e "$key\t1\tdownloaded" >> "$RUNS/availability.tsv"
    else echo -e "$key\t0\tdownload failed" >> "$RUNS/availability.tsv"; fi
  else
    # amendment_01: 10x refuses Python's HTTP client; download with curl (curl's own default User-Agent), then
    # register (format checks + SHA256 in source.json). Existing files are kept and verified, never replaced.
    mkdir -p "$VIS/$key"; ok=1
    while IFS=$'\t' read -r -u 4 sfx url name; do
      f="$VIS/$key/$name"
      [[ -f "$f" ]] && continue
      rm -f "$f.part"
      if curl -fsSL --retry 3 --retry-delay 10 -o "$f.part" "$url" >> "$RUNS/logs/download.log" 2>&1; then mv "$f.part" "$f"
      else rm -f "$f.part"; ok=0; echo "$key $sfx: curl failed for $url" >> "$RUNS/logs/download.log"; fi
    done 4< <(run "$BENCH_ENV" python multi_data.py urls --key "$key")
    if [[ $ok == 1 ]] && run "$BENCH_ENV" python multi_data.py register-visium --key "$key" --folder "$VIS/$key" \
         >> "$RUNS/logs/download.log" 2>&1; then
      echo -e "$key\t1\tdownloaded (curl)" >> "$RUNS/availability.tsv"
    else echo -e "$key\t0\tdownload or registration failed" >> "$RUNS/availability.tsv"; log "   $key: download failed (see logs/download.log)"; fi
  fi
done 3< "$RUNS/datasets.tsv"

log "3/7 inputs of the new datasets (rules of expanded Exp2 prepare-a)"
while IFS=$'\t' read -r -u 3 key ok why; do
  [[ $(awk -F'\t' -v k="$key" '$1==k {print $3}' "$RUNS/datasets.tsv") == new ]] || continue
  [[ $ok == 1 ]] || continue
  input="stage2_input_m_$key"; genes="stage2_genes_m_$key"
  if [[ -f "$input/preparation.json" ]]; then log "   reuse $input"; continue; fi
  species=$(awk -F'\t' -v k="$key" '$1==k {print $2}' "$RUNS/datasets.tsv")
  cc=$CC_MOUSE; [[ $species == human ]] && cc=$CC_HUMAN
  if [[ $key == slideseq ]]; then
    cmd=(python multi_data.py prepare-slideseq --zenodo-dir "$ZEN" --cellchat "$cc" --output "$input" --genes-output "$genes")
  else
    cmd=(python multi_data.py prepare-visium --key "$key" --data "$VIS/$key" --cellchat "$cc" --output "$input" --genes-output "$genes")
  fi
  if ! run "$BENCH_ENV" "${cmd[@]}" 2>&1 | grep -v -i warning | tee -a "$RUNS/logs/prepare.log"; then :; fi
  if [[ ! -f "$input/preparation.json" ]]; then
    sed -i "s/^$key\t1\t.*/$key\t0\tpreparation failed/" "$RUNS/availability.tsv"; log "   $key: preparation failed"
  fi
done 3< "$RUNS/availability.tsv"
run "$BENCH_ENV" python - "$RUNS/availability.tsv" "$RES/availability.json" <<'EOF'
import json, sys
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if l.strip()]
json.dump({k: dict(available=ok == '1', note=why) for k, ok, why in rows}, open(sys.argv[2], 'w'), indent=2)
print(sum(ok == '1' for _, ok, _ in rows), 'of', len(rows), 'datasets available')
EOF

log "4/7 raw V12 scores per species (both input orders, full length; complexes: max over subunit pairs)"
for species in mouse human; do
  inputs=()
  while IFS=$'\t' read -r -u 3 key sp group input rest; do inputs+=("$input"); done \
    3< <(run "$BENCH_ENV" python plm_ot_multi.py list --datasets "$DATASETS" --species "$species" --available "$RES/availability.json")
  [[ ${#inputs[@]} -gt 0 ]] || continue
  d="$RUNS/$species"; out="$RES/$species"; mkdir -p "$d" "$out"
  log "   $species: ${#inputs[@]} inputs"
  run "$BENCH_ENV" python stage2_ppi.py genes --input "${inputs[@]}" --output "$d/genes.csv"
  run "$BENCH_ENV" python proteins.py map --genes "$d/genes.csv" --species "$species" --synonyms --allow-unresolved \
      --output "$d/proteins" > "$d/proteins.log" 2>&1
  run "$BENCH_ENV" python stage2_ppi.py jobs --input "${inputs[@]}" --proteins "$d/proteins" --output "$d/jobs" \
      ${LIMIT[@]+"${LIMIT[@]}"} | tee "$d/jobs.log"
  run "$PLM_ENV" python plm_score.py score --jobs "$d/jobs/plm_input.csv" --checkpoint "$CKPT" --base-model "$BASE" \
      --checkpoint-name "$CKPT_NAME" --checkpoint-revision "$CKPT_REV" --output "$d/scores.csv" --allow-long > "$d/score.log" 2>&1
  [[ -f "$d/scores.csv.meta.json" ]] || { echo "scoring ($species) did not complete; see $d/score.log" >&2; exit 1; }
  run "$BENCH_ENV" python stage2_ppi.py import --jobs "$d/jobs" --scores "$d/scores.csv" --output "$out/gene" | tee "$d/import.log"
  for inp in "${inputs[@]}"; do
    run "$BENCH_ENV" python stage2_ppi.py designs --input "$inp" --ppi "$out/gene/ppi_scores.csv" \
        --output "$out/gene/designs_$(basename "$inp").csv" > /dev/null
  done
  cp "$d/proteins/protein_map.csv" "$d/proteins/proteins.json" "$out/gene/"
  cp "$d/jobs/jobs.json" "$d/jobs/entity_pairs.csv" "$out/gene/"; cp "$d/scores.csv.meta.json" "$out/gene/scores.meta.json"
done

log "5/7 score gate: raw V12 scores of the 4 seen datasets vs their committed scores (<= 1e-4)"
if [[ $SMOKE -eq 1 ]]; then log "   smoke: not applied (6 pairs per species)"; else
  failed=""   # amendment_02: all 4 datasets are checked before stopping; listed pairs via $EXEMPT
  while IFS=$'\t' read -r -u 3 key species group input genes db ref refcol old; do
    if ! run "$BENCH_ENV" python plm_ot_multi.py score-gate --new-designs "$RES/$species/gene/designs_$(basename "$input").csv" \
        --old-designs "$old" --exempt "$EXEMPT" --key "$key" --output "$RES/gates/score_gate_$key.json" \
        2>> "$RUNS/logs/score_gate.log" | tee -a "$RUNS/run.log"; then failed="$failed $key"; fi
  done 3< <(run "$BENCH_ENV" python plm_ot_multi.py list --datasets "$DATASETS" --group seen --available "$RES/availability.json")
  [[ -z "$failed" ]] || { echo "score gate failed for:$failed (see $RES/gates/ and logs/score_gate.log)" >&2; exit 1; }
fi

log "6/7 new S': UniProt isoforms, isoform combinations, V12 scores, S' (canonical gate <= 1e-4)"
for species in mouse human; do
  [[ -f "$RES/$species/gene/protein_map.csv" ]] || continue
  inputs=()
  while IFS=$'\t' read -r -u 3 key sp group input rest; do inputs+=("$input"); done \
    3< <(run "$BENCH_ENV" python plm_ot_multi.py list --datasets "$DATASETS" --species "$species" --available "$RES/availability.json")
  d="$RUNS/$species"; out="$RES/$species"; u="$UNIPROT/$species"
  if [[ ! -f "$u/fetch.json" ]]; then
    run "$BENCH_ENV" python sprime_ot.py fetch --protein-map "$out/gene/protein_map.csv" --output "$u" 2>&1 | tee "$d/fetch.log"
  fi
  mkdir -p "$out/isoforms"; cp "$u/isoforms.csv" "$u/sequences.fasta" "$u/fetch.json" "$out/isoforms/"
  run "$BENCH_ENV" python sprime_ot.py jobs --input "${inputs[@]}" --isoforms "$out/isoforms" --output "$d/iso_jobs" \
      ${LIMIT[@]+"${LIMIT[@]}"} | tee "$d/iso_jobs.log"
  run "$PLM_ENV" python plm_score.py score --jobs "$d/iso_jobs/plm_input.csv" --checkpoint "$CKPT" --base-model "$BASE" \
      --checkpoint-name "$CKPT_NAME" --checkpoint-revision "$CKPT_REV" --output "$d/iso_scores.csv" --allow-long \
      > "$d/iso_score.log" 2>&1
  [[ -f "$d/iso_scores.csv.meta.json" ]] || { echo "isoform scoring ($species) did not complete; see $d/iso_score.log" >&2; exit 1; }
  run "$BENCH_ENV" python sprime_ot.py import --jobs "$d/iso_jobs" --scores "$d/iso_scores.csv" --isoforms "$out/isoforms" \
      --exp2-subunit-scores "$out/gene/subunit_pair_scores.csv" --output "$out/combo" ${SMOKE_FLAG[@]+"${SMOKE_FLAG[@]}"} \
      | tee "$d/iso_import.log"
  cp "$d/iso_jobs/jobs.json" "$d/iso_jobs/combos.csv" "$out/combo/"; cp "$d/iso_scores.csv.meta.json" "$out/combo/scores.meta.json"
done

log "7/7 data report"
run "$BENCH_ENV" python - "$RES" "$DATASETS" <<'EOF' | tee "$RUNS/logs/data_report.log"
import json, sys
from pathlib import Path
import pandas as pd
res = Path(sys.argv[1]); ds = pd.read_csv(sys.argv[2], dtype=str, keep_default_na=False)
avail = json.loads((res/'availability.json').read_text()); out = {}
for r in ds.itertuples(index=False):
    p = Path(r.input)/'preparation.json'
    if not avail.get(r.key, {}).get('available') or not p.exists():
        out[r.key] = dict(available=False, note=avail.get(r.key, {}).get('note')); continue
    q = json.loads(p.read_text())
    out[r.key] = dict(available=True, species=r.species, group=r.group, spots=q.get('spots'), genes=q.get('genes'),
                      pairs=q.get('pairs_selected'), receptors=q.get('receptors'), spacing_um=q.get('neighbour_spacing_um'))
for sp in ['mouse', 'human']:
    for part in ['gene', 'combo']:
        f = res/sp/part/'score_report.json'
        if f.exists():
            r = json.loads(f.read_text())
            out[f'{sp}_{part}'] = {k: r.get(k) for k in ['n_pairs', 'n_scored', 'n_missing', 'n_pairs_2plus', 'n_combos',
                                                        'n_combos_unscored', 'canonical_gate', 'pairs_2plus_max_sprime_times_n']}
(res/'data_report.json').write_text(json.dumps(out, indent=2, default=str))
print(json.dumps({k: v for k, v in out.items()}, indent=1, default=str)[:4000])
EOF
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "runs_dir": "$RUNS", "visium_dir": "$VIS", "zenodo_dir": "$ZEN", "uniprot_dir": "$UNIPROT",
  "checkpoint_name": "$CKPT_NAME", "checkpoint_revision": "$CKPT_REV",
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
