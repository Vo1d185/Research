#!/usr/bin/env bash
# Step 1 of reports/sprime_new_01/plan.md (section 7): data of the 13 new datasets, raw V12 scores (gene level) and
# new S' scores (isoform level), both on the GPU (plminteract). No OT, no evaluation.
#
#   cd /home/liu/Research/isoform_commot
#   # smoke: 2 datasets (hf_breast, m_olfactory); 6 LR pairs scored per species; gates recorded, not enforced
#   bash reports/sprime_new_01/run_prepare.sh --smoke --runs analysis_spn_prep_smoke \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#   # main (plan, datasets and code committed and unchanged)
#   bash reports/sprime_new_01/run_prepare.sh --runs analysis_spn_prep --results reports/sprime_new_01/scores \
#       --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
#
# Environments: commot-research (tests, downloads, preparation, proteins.py, stage2_ppi.py, sprime_ot.py, gates);
# plminteract (plm_score.py on the GPU). Downloads (data/) and prepared inputs (stage2_input_n_*/, stage2_genes_n_*/)
# are git-ignored; an existing prepared folder is reused (checksums verified by every later step), never overwritten.
set -euo pipefail

PLAN=reports/sprime_new_01/plan.md ; DATASETS=reports/sprime_new_01/datasets.csv
AMEND=reports/sprime_new_01/amendment_01.md
PREV=reports/plm_ot_multi_01/scores
BENCH_ENV=commot-research ; PLM_ENV=plminteract ; CONDA=${CONDA_EXE:-conda}
CKPT_NAME=danliu1226/PLM-interact-650M-humanV12 ; CKPT_REV=2d0e7fb3deef94efa3f217daccc79092a6a42ceb
RUNS= ; RES= ; CKPT= ; BASE= ; SMOKE=0 ; SMOKE_PAIRS=6
VIS=data/visium_sprime_new ; UNIPROT=data/sprime_new_uniprot
CC_MOUSE=data/cellchatdb ; CC_HUMAN=data/cellchatdb_human
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runs) RUNS=${2%/}; shift 2;;            --results) RES=${2%/}; shift 2;;
    --checkpoint) CKPT=$2; shift 2;;          --base-model) BASE=$2; shift 2;;
    --visium-dir) VIS=${2%/}; shift 2;;       --uniprot-dir) UNIPROT=${2%/}; shift 2;;
    --cellchat-mouse) CC_MOUSE=$2; shift 2;;  --cellchat-human) CC_HUMAN=$2; shift 2;;
    --bench-env) BENCH_ENV=$2; shift 2;;      --plm-env) PLM_ENV=$2; shift 2;;
    --smoke) SMOKE=1; shift;;                 --smoke-pairs) SMOKE_PAIRS=$2; shift 2;;
    *) echo "unknown argument $1" >&2; exit 2;;
  esac
done
[[ -n "$RUNS" && -n "$CKPT" && -n "$BASE" ]] || { echo "--runs, --checkpoint and --base-model are required" >&2; exit 2; }
[[ -e "$RUNS" ]] && { echo "$RUNS exists; use a new --runs" >&2; exit 1; }
if [[ $SMOKE -eq 1 ]]; then
  RES="$RUNS/scores"; LIMIT=(--limit-pairs "$SMOKE_PAIRS" --seed 0); SMOKE_KEYS=" hf_breast m_olfactory "
  UNIPROT="$RUNS/uniprot"   # amendment_01: a smoke run never leaves a UniProt folder that a main run could pick up
  SMOKE_FLAG=(--smoke); RECORD=(--record-only)
else
  [[ -n "$RES" ]] || { echo "--results is required for the main run" >&2; exit 2; }
  [[ -e "$RES" ]] && { echo "$RES exists; use a new --results" >&2; exit 1; }
  for f in "$PLAN" "$DATASETS" "$AMEND"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "$f is not committed" >&2; exit 1; }
  done
  git diff --quiet HEAD -- "$PLAN" "$DATASETS" "$AMEND" sprime_new.py multi_data.py sprime_ot.py stage2_ppi.py proteins.py plm_score.py \
    || { echo "plan, datasets or code have uncommitted changes" >&2; exit 1; }
  LIMIT=(); SMOKE_KEYS=""; SMOKE_FLAG=(); RECORD=()
fi
PLAN_COMMIT=$(git log -1 --format=%H -- "$PLAN" 2>/dev/null || true); PLAN_COMMIT=${PLAN_COMMIT:-none}
mkdir -p "$RUNS/logs" "$RES/gates"
run() { local env=$1; shift; "$CONDA" run --no-capture-output -n "$env" "$@"; }
log() { echo "[spn-prep $(date -u +%H:%M:%S)] $*" | tee -a "$RUNS/run.log"; }
want() { [[ -z "$SMOKE_KEYS" || "$SMOKE_KEYS" == *" $1 "* ]]; }
START=$(date -u +%Y-%m-%dT%H:%M:%SZ)
log "smoke=$SMOKE plan_commit=$PLAN_COMMIT"

log "1/7 unit tests; GPU of the scoring environment"
run "$BENCH_ENV" python -m unittest test_sprime_new test_sprime_ot test_plm_ot_multi test_stage2_s test_stage2_ppi 2>&1 \
    | tee "$RUNS/logs/unittest.log" | tail -3
grep -q "^OK" "$RUNS/logs/unittest.log" || { echo "unit tests failed; see $RUNS/logs/unittest.log" >&2; exit 1; }
run "$PLM_ENV" python -c "import torch; assert torch.cuda.is_available(), 'no GPU'; print(torch.__version__, torch.cuda.get_device_name(0))" \
    | tee "$RES/gates/plm_gpu.txt" || { echo "the scoring environment sees no GPU" >&2; exit 1; }
[[ -d "$CC_MOUSE" && -f "$CC_HUMAN/db.json" ]] || { echo "CellChatDB folders missing ($CC_MOUSE, $CC_HUMAN)" >&2; exit 1; }

run "$BENCH_ENV" python sprime_new.py list --datasets "$DATASETS" > "$RUNS/datasets.tsv"
: > "$RUNS/availability.tsv"

log "2/7 downloads (curl, its default User-Agent), registration (format checks, SHA256), preparation"
while IFS=$'\t' read -r -u 3 key species group input genes db; do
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
  # plan 1.1: the files must be the ones checked when the plan was written (SHA256 in datasets.csv)
  if ! run "$BENCH_ENV" python - "$VIS/$key/source.json" "$DATASETS" "$key" <<'EOF' >> "$RUNS/logs/download.log" 2>&1
import json, sys
import pandas as pd
f = json.load(open(sys.argv[1]))['files']
r = pd.read_csv(sys.argv[2], dtype=str).set_index('key').loc[sys.argv[3]]
ok = f['filtered_feature_bc_matrix.h5'] == r.sha256_h5 and f['spatial.tar.gz'] == r.sha256_spatial
print(sys.argv[3], 'SHA256 as in datasets.csv' if ok else 'SHA256 DIFFERS from datasets.csv')
sys.exit(0 if ok else 1)
EOF
  then echo -e "$key\t0\tSHA256 differs from datasets.csv" >> "$RUNS/availability.tsv"; log "   $key: SHA256 differs"; continue; fi
  cc=$CC_MOUSE; [[ $species == human ]] && cc=$CC_HUMAN
  if [[ -f "$input/preparation.json" ]]; then log "   reuse $input"
  else
    run "$BENCH_ENV" python multi_data.py prepare-visium --key "$key" --data "$VIS/$key" --cellchat "$cc" \
        --output "$input" --genes-output "$genes" --plan "$PLAN" 2>&1 | grep -v -i warning | tee -a "$RUNS/logs/prepare.log" || true
  fi
  if [[ -f "$input/preparation.json" ]]; then echo -e "$key\t1\tdownloaded (curl) and prepared" >> "$RUNS/availability.tsv"
  else echo -e "$key\t0\tpreparation failed" >> "$RUNS/availability.tsv"; log "   $key: preparation failed"; fi
done 3< "$RUNS/datasets.tsv"

log "3/7 availability (plan 1.3: >= 8 datasets from >= 6 clusters, else stop before any scoring)"
run "$BENCH_ENV" python - "$RUNS/availability.tsv" "$RES" "$DATASETS" "$SMOKE" <<'EOF' | tee "$RUNS/logs/availability.log"
import json, sys
from pathlib import Path
import pandas as pd
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if l.strip()]
res = Path(sys.argv[2]); ds = pd.read_csv(sys.argv[3], dtype=str, keep_default_na=False)
avail = {k: dict(available=ok == '1', note=why) for k, ok, why in rows}
(res/'availability.json').write_text(json.dumps(avail, indent=2))
ok = [k for k, v in avail.items() if v['available']]
cl = set(ds.set_index('key').loc[ok, 'cluster']) if ok else set()
enough = len(ok) >= 8 and len(cl) >= 6
print(f'{len(ok)} of {len(ds)} new datasets available, {len(cl)} clusters; enough for the decision: {enough}')
if not enough and sys.argv[4] == '0':
    sys.exit('not enough datasets (plan 1.3): stop before scoring')
EOF

log "4/7 raw V12 scores per species on the GPU (both input orders, full length; complexes: max over subunit pairs)"
for species in mouse human; do
  inputs=()
  while IFS=$'\t' read -r -u 3 key sp group input rest; do inputs+=("$input"); done \
    3< <(run "$BENCH_ENV" python sprime_new.py list --datasets "$DATASETS" --species "$species" --available "$RES/availability.json")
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

log "5/7 new S': UniProt isoforms, isoform combinations, V12 scores on the GPU, S' (canonical gate <= 1e-4)"
for species in mouse human; do
  [[ -f "$RES/$species/gene/protein_map.csv" ]] || continue
  inputs=()
  while IFS=$'\t' read -r -u 3 key sp group input rest; do inputs+=("$input"); done \
    3< <(run "$BENCH_ENV" python sprime_new.py list --datasets "$DATASETS" --species "$species" --available "$RES/availability.json")
  d="$RUNS/$species"; out="$RES/$species"; u="$UNIPROT/$species"
  [[ -e "$u" && ! -f "$u/fetch.json" ]] && { echo "$u is an incomplete download (no fetch.json); move it aside and rerun" >&2; exit 1; }
  [[ -f "$u/fetch.json" ]] || run "$BENCH_ENV" python sprime_ot.py fetch --protein-map "$out/gene/protein_map.csv" --output "$u" 2>&1 | tee "$d/fetch.log"
  # amendment_01: the folder must have been fetched from THIS protein map and list every mapped accession
  run "$BENCH_ENV" python sprime_new.py uniprot-gate --protein-map "$out/gene/protein_map.csv" --fetch-dir "$u" \
      --output "$RES/gates/uniprot_$species.json" | tee -a "$RUNS/run.log" \
    || { echo "UniProt gate ($species) failed: $u was not fetched from this run's protein map; move it aside and rerun" >&2; exit 1; }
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

log "6/7 score gates: identical sequence pairs vs the committed plm_ot_multi_01 scores (<= 1e-4, both input orders)"
for species in mouse human; do
  out="$RES/$species"; prev="$PREV/$species"
  [[ -f "$out/gene/subunit_pair_scores.csv" ]] || continue
  run "$BENCH_ENV" python sprime_new.py seq-gate --new-scores "$out/gene/subunit_pair_scores.csv" \
      --new-seqs "$out/gene/protein_map.csv" --old-scores "$prev/gene/subunit_pair_scores.csv" \
      --old-seqs "$prev/gene/protein_map.csv" --id-column accession --output "$RES/gates/seq_gate_gene_$species.json" \
      ${RECORD[@]+"${RECORD[@]}"} | tee -a "$RUNS/run.log" || { echo "gene-level score gate ($species) failed" >&2; exit 1; }
  [[ -f "$out/combo/sequence_pair_scores.csv" ]] || continue
  run "$BENCH_ENV" python sprime_new.py seq-gate --new-scores "$out/combo/sequence_pair_scores.csv" \
      --new-seqs "$out/isoforms/isoforms.csv" --old-scores "$prev/combo/sequence_pair_scores.csv" \
      --old-seqs "$prev/isoforms/isoforms.csv" --id-column isoform_id --output "$RES/gates/seq_gate_isoform_$species.json" \
      ${RECORD[@]+"${RECORD[@]}"} | tee -a "$RUNS/run.log" || { echo "isoform-level score gate ($species) failed" >&2; exit 1; }
done

log "7/7 data report (no OT, no metric)"
run "$BENCH_ENV" python - "$RES" "$DATASETS" <<'EOF' | tee "$RUNS/logs/data_report.log"
import json, sys
from pathlib import Path
import pandas as pd
res = Path(sys.argv[1]); ds = pd.read_csv(sys.argv[2], dtype=str, keep_default_na=False)
avail = json.loads((res/'availability.json').read_text()); out = {}
for r in ds.itertuples(index=False):
    p = Path(r.input)/'preparation.json'
    if not avail.get(r.key, {}).get('available') or not p.exists():
        out[r.key] = dict(available=False, note=avail.get(r.key, {}).get('note', 'not attempted (smoke)')); continue
    q = json.loads(p.read_text())
    out[r.key] = dict(available=True, species=r.species, cluster=r.cluster, preservation=r.preservation,
                      spots=q.get('spots'), genes=q.get('genes'), pairs=q.get('pairs_selected'), ligands=q.get('ligands'),
                      receptors=q.get('receptors'), spacing_um=q.get('neighbour_spacing_um'),
                      dropped_zero_count_spots=q.get('dropped_zero_count_spots'))
scoring = {}
for sp in ['mouse', 'human']:
    g, c = res/sp/'gene'/'scores.meta.json', res/sp/'combo'/'score_report.json'
    if g.exists():
        m = json.loads(g.read_text())
        scoring[sp] = dict(gene={k: m.get(k) for k in ('device', 'n_rows', 'rows', 'seconds', 'checkpoint_sha256') if k in m})
    if c.exists():
        rep = json.loads(c.read_text())
        scoring.setdefault(sp, {})['canonical_gate'] = rep.get('canonical_gate')
(res/'data_report.json').write_text(json.dumps(dict(datasets=out, scoring=scoring), indent=2, default=str))
print(json.dumps({k: (v.get('spots'), v.get('pairs'), v.get('receptors')) if v['available'] else v['note']
                  for k, v in out.items()}, indent=1))
EOF
cat > "$RES/run_info.json" <<EOF
{
  "plan": "$PLAN", "plan_commit": "$PLAN_COMMIT", "head_commit": "$(git rev-parse HEAD 2>/dev/null || echo none)",
  "smoke": $SMOKE, "runs_dir": "$RUNS", "visium_dir": "$VIS", "uniprot_dir": "$UNIPROT",
  "checkpoint": "$CKPT", "checkpoint_name": "$CKPT_NAME", "checkpoint_revision": "$CKPT_REV",
  "run_started_utc": "$START", "run_finished_utc": "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
}
EOF
log "done -> $RES"
