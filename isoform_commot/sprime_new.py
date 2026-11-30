"""New S' vs original COMMOT vs our distance cost without S, on 13 datasets never used before
(reports/sprime_new_01/plan.md). The conditions themselves are run by existing code, unchanged:

  commot  original COMMOT (commot_baseline.py --weights 1 0 0 0, official CPU solver) -> folder ref_commot
  no_s    our cost log(1 + d/r0), no S              (sprime_ot.py case collapse_no_ppi, GPU solver)
  sprime  our cost with new S' (isoform level)      (sprime_ot.py case iso_sprime, GPU solver)

This script adds:
  uniprot-gate  the UniProt isoform folder must have been fetched from this run's protein map and list every
             mapped accession (amendment_01)
  seq-gate   V12 scores of this run vs the committed plm_ot_multi_01 scores, for sequence pairs whose two sequences
             are identical in both runs (SHA256): |diff| <= 1e-4 in both input orders
  gate       one case folder vs a committed receptor table (GPU run vs committed CPU run: |diff| <= --tol)
  summarise  per-dataset tables, pooled decisions D1-D3 (plan section 4), descriptive groups
  list       rows for the run scripts

Environment: commot-research. All paths are arguments; existing outputs are never overwritten.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research import check

CONDITIONS = {'commot': 'ref_commot', 'no_s': 'collapse_no_ppi', 'sprime': 'iso_sprime'}
DECISIONS = {'D1_sprime_vs_commot': ('sprime', 'commot'), 'D2_sprime_vs_no_s': ('sprime', 'no_s'),
             'D3_no_s_vs_commot': ('no_s', 'commot')}
TOP_TF = 10
SENS_TOP_TF = (5, 20)
SCORE_TOL = 1e-4
MIN_COMPARED = 20                  # seq-gate: at least this many identical sequence pairs must be compared
MIN_DATASETS, MIN_CLUSTERS = 8, 6  # plan 4.4
PREVIOUS = {'commot': 'commot', 'no_s': 'no_s', 'sprime': 'new_sprime'}   # plm_ot_multi_01 summary columns


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False,
                                     default=lambda x: x.item() if hasattr(x, 'item') else str(x)))


# ------------------------------------------------------------------ gates
def sequence_sha(path, id_column):
    t = pd.read_csv(path, dtype=str, keep_default_na=False)
    check({id_column, 'sequence_sha256'} <= set(t), f'{path}: needs {id_column} and sequence_sha256')
    t = t[t[id_column] != ''].drop_duplicates([id_column, 'sequence_sha256'])
    check(t[id_column].is_unique, f'{path}: one {id_column} with two sequences')
    return dict(zip(t[id_column], t.sequence_sha256))


def compare_scores(new, old, new_sha, old_sha):
    """Rows: key 'A__B', AB, BA. Compared: keys in both tables whose two ids have the same sequence in both runs."""
    m = new[['key', 'AB', 'BA']].merge(old[['key', 'AB', 'BA']], on='key', suffixes=('_new', '_old'))
    ids = m.key.str.split('__', n=1, expand=True) if len(m) else pd.DataFrame(columns=[0, 1])
    same = [bool(a in new_sha and a in old_sha and b in new_sha and b in old_sha and new_sha[a] == old_sha[a]
                 and new_sha[b] == old_sha[b]) for a, b in zip(ids[0], ids[1])] if len(m) else []
    m = m.assign(same_sequences=same)
    c = m[m.same_sequences]
    diff = float(np.nanmax(np.abs(np.r_[c.AB_new - c.AB_old, c.BA_new - c.BA_old]))) if len(c) else None
    nan_mismatch = int((c.AB_new.isna() != c.AB_old.isna()).sum() + (c.BA_new.isna() != c.BA_old.isna()).sum())
    return dict(common_keys=int(len(m)), compared=int(len(c)), skipped_sequence_changed=int((~m.same_sequences).sum()),
                max_abs_diff=diff, nan_mismatch=nan_mismatch)


def seq_gate(args):
    res = compare_scores(pd.read_csv(args.new_scores), pd.read_csv(args.old_scores),
                         sequence_sha(args.new_seqs, args.id_column), sequence_sha(args.old_seqs, args.id_column))
    passed = bool(res['compared'] >= MIN_COMPARED and res['max_abs_diff'] is not None
                  and res['max_abs_diff'] <= SCORE_TOL and res['nan_mismatch'] == 0)
    write_json(args.output, dict(created_utc=now(), new_scores=args.new_scores, old_scores=args.old_scores,
                                 id_column=args.id_column, tolerance=SCORE_TOL, min_compared=MIN_COMPARED,
                                 enforced=not args.record_only, passed=passed, **res))
    print(f'seq gate {Path(args.new_scores).name}: {res["compared"]} identical sequence pairs compared, '
          f'max |diff| {res["max_abs_diff"]}', 'passed' if passed else 'FAILED')
    check(passed or args.record_only, 'score gate failed; stop')


def file_sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def uniprot_check(protein_map, fetch_dir):
    """amendment_01: a UniProt isoform folder may only be used for the protein map it was fetched from, and must list
    every mapped accession (a smoke run's folder covers only the smoke datasets' genes)."""
    fetch_dir = Path(fetch_dir)
    if not (fetch_dir/'fetch.json').exists():
        return dict(passed=False, reason='no fetch.json (incomplete or missing download)')
    meta = json.loads((fetch_dir/'fetch.json').read_text())
    pm = pd.read_csv(protein_map, dtype=str)
    iso = pd.read_csv(fetch_dir/'isoforms.csv', dtype=str)
    wanted = set(pm.accession.dropna())
    missing = sorted(wanted - set(iso.accession))
    res = dict(status=meta.get('status'), fetched_from=meta.get('protein_map'), fetched_utc=meta.get('fetched_utc'),
               same_protein_map=meta.get('protein_map_sha256') == file_sha256(protein_map),
               isoforms_csv_unchanged=meta.get('isoforms_csv_sha256') == file_sha256(fetch_dir/'isoforms.csv'),
               accessions=len(wanted), missing=len(missing), missing_examples=missing[:20])
    res['passed'] = bool(res['status'] == 'complete' and res['same_protein_map'] and res['isoforms_csv_unchanged']
                         and not missing)
    return res


def uniprot_gate(args):
    res = uniprot_check(args.protein_map, args.fetch_dir)
    write_json(args.output, dict(created_utc=now(), protein_map=args.protein_map, fetch_dir=args.fetch_dir, **res))
    print(f'uniprot gate {args.fetch_dir}: {res.get("accessions")} accessions, missing {res.get("missing")}, '
          f'same protein map {res.get("same_protein_map")}', 'passed' if res['passed'] else 'FAILED')
    check(res['passed'], 'UniProt isoform folder does not belong to this protein map; stop (amendment_01)')


def metric_column(folder, top_tf=TOP_TF):
    m = pd.read_csv(Path(folder)/'metrics.csv')
    return m[m.top_tf.astype(str) == str(top_tf)].set_index('receptor').partial_spearman


def gate(args):
    """Every receptor of the committed table (non-missing in --column) must be defined here, |diff| <= --tol."""
    ours = metric_column(Path(args.runs)/args.case)
    theirs = pd.read_csv(args.reference, index_col=0)[args.column].dropna()
    missing = sorted(set(theirs.index) - set(ours.dropna().index))
    common = theirs.index.intersection(ours.dropna().index)
    diff = float((ours[common] - theirs[common]).abs().max()) if len(common) else None
    passed = bool(not missing and len(common) and diff <= args.tol)
    write_json(args.output, dict(created_utc=now(), runs=args.runs, case=args.case, reference=args.reference,
                                 column=args.column, receptors=int(len(theirs)), missing_here=missing,
                                 max_abs_diff=diff, tolerance=args.tol, passed=passed))
    print(f'gate {args.runs}/{args.case} vs {Path(args.reference).name}[{args.column}]: {len(common)} receptors, '
          f'max |diff| {diff}, missing {len(missing)}', 'passed' if passed else 'FAILED')
    check(passed, 'gate failed; stop')


# ------------------------------------------------------------------ summary
def dataset_table(folder, top_tf=TOP_TF):
    """Receptor x condition table (receptors defined in all three conditions), per-condition status, failed list."""
    folder = Path(folder)
    cols, status = {}, {}
    for cond, name in CONDITIONS.items():
        rec_path = folder/name/'case.json'
        if not rec_path.exists():
            status[cond] = dict(error='not run')
            continue
        rec = json.loads(rec_path.read_text())
        status[cond] = {k: rec.get(k) for k in ('error', 'device', 'niter', 'cap_reached', 'entries', 'rows', 'seconds',
                                                'total_transport')}
        if not rec.get('error') and (folder/name/'metrics.csv').exists():
            cols[cond] = metric_column(folder/name, top_tf)
        elif not rec.get('error'):
            status[cond]['error'] = 'metrics.csv missing'
    failed = [c for c in CONDITIONS if c not in cols]
    return pd.DataFrame(cols).dropna() if not failed else pd.DataFrame(cols), status, failed


def previous_tables(datasets, summary):
    """plm_ot_multi_01's 18 decision datasets (committed receptor tables), renamed to this script's conditions."""
    ds = pd.read_csv(datasets, dtype=str, keep_default_na=False)
    out, clusters = {}, {}
    for r in ds[ds.group == 'new'].itertuples(index=False):
        t = pd.read_csv(Path(summary)/f'{r.key}_receptor_partial_spearman.csv', index_col=0)
        out['prev_' + r.key] = t[list(PREVIOUS.values())].rename(columns={v: k for k, v in PREVIOUS.items()}).dropna()
        clusters['prev_' + r.key] = 'prev_' + r.cluster
    return out, clusters


def summarise(args):
    import plm_ot_multi as pm
    ds = pd.read_csv(args.datasets, dtype=str, keep_default_na=False)
    check(ds.key.is_unique and set(ds.group) == {'new'}, 'datasets.csv: unique keys, group new')
    runs, out = Path(args.runs), Path(args.output)
    check(not out.exists(), f'{out} exists')
    out.mkdir(parents=True)
    tables, per, excluded = {}, {}, {}
    for r in ds.itertuples(index=False):
        if not (runs/r.key).is_dir():
            excluded[r.key] = 'not run (data unavailable or preparation failed)'
            continue
        t, status, failed = dataset_table(runs/r.key)
        t0 = (status.get('no_s') or {}).get('total_transport')
        per[r.key] = dict(species=r.species, cluster=r.cluster, preservation=r.preservation, status=status, failed=failed,
                          transport_vs_no_s={c: (v.get('total_transport') / t0 if t0 and v.get('total_transport') else None)
                                             for c, v in status.items()})
        if failed:
            excluded[r.key] = f'failed conditions {failed}'
            continue
        t.to_csv(out/f'{r.key}_receptor_partial_spearman.csv')
        per[r.key].update(receptors=int(len(t)), M={c: float(t[c].mean()) for c in t} if len(t) else {})
        if len(t):
            tables[r.key] = t
        else:
            excluded[r.key] = 'no receptor defined in all three conditions'
    clusters = dict(zip(ds.key, ds.cluster))
    keys = [k for k in ds.key if k in tables]
    n_clusters = len({clusters[k] for k in keys})
    undetermined = len(keys) < MIN_DATASETS or n_clusters < MIN_CLUSTERS
    dec = dict(datasets=keys, clusters=n_clusters, undetermined=bool(undetermined))
    if len(keys) >= 2:
        dec.update({n: pm.pooled(tables, clusters, a, b) for n, (a, b) in DECISIONS.items()})
    desc = {}
    for g, sel in [('mouse', lambda k: per[k]['species'] == 'mouse'), ('human', lambda k: per[k]['species'] == 'human'),
                   ('ffpe', lambda k: per[k]['preservation'] == 'ffpe'),
                   ('fresh_frozen', lambda k: per[k]['preservation'] == 'fresh_frozen')]:
        sub = {k: tables[k] for k in keys if sel(k)}
        if len(sub) >= 2:
            desc[g] = dict(datasets=sorted(sub), **{n: pm.pooled(sub, clusters, a, b) for n, (a, b) in DECISIONS.items()})
    for k_tf in SENS_TOP_TF:
        sub = {}
        for key in keys:
            t, _, f = dataset_table(runs/key, top_tf=k_tf)
            if not f and len(t):
                sub[key] = t
        if len(sub) >= 2:
            desc[f'top_tf_{k_tf}'] = dict(datasets=sorted(sub), **{n: pm.pooled(sub, clusters, a, b)
                                                                    for n, (a, b) in DECISIONS.items()})
    if args.previous_datasets and args.previous_summary:
        prev, prev_clusters = previous_tables(args.previous_datasets, args.previous_summary)
        both = {**tables, **prev}
        cl = {**clusters, **prev_clusters}
        desc['this_plus_plm_ot_multi_01'] = dict(datasets=sorted(both), **{n: pm.pooled(both, cl, a, b)
                                                                          for n, (a, b) in DECISIONS.items()})
    write_json(out/'decisions.json', dict(created_utc=now(), plan='reports/sprime_new_01/plan.md', top_tf=TOP_TF,
               n_boot=pm.N_BOOT, seed=pm.SEED, excluded=excluded, decision=dec, descriptive=desc, per_dataset=per,
               note='decisions = pooled over the 13 new datasets; every other grouping is descriptive'))
    rows = [dict(key=k, species=per[k]['species'], preservation=per[k]['preservation'], receptors=per[k].get('receptors'),
                 **per[k].get('M', {}), **{f'transport_{c}': v for c, v in per[k]['transport_vs_no_s'].items()})
            for k in per]
    pd.DataFrame(rows).to_csv(out/'M_per_dataset.csv', index=False)
    brief = {n: (round(v['delta'], 4), [round(x, 4) for x in v['ci95']], v['label'],
                 f"{v['datasets_positive']}/{v['datasets']} datasets > 0")
             for n, v in dec.items() if isinstance(v, dict) and 'delta' in v}
    print(json.dumps(dict(undetermined=bool(undetermined), excluded=excluded, decisions=brief), indent=1))


def list_cmd(args):
    """Tab-separated rows for the run scripts: key species group input genes db."""
    ds = pd.read_csv(args.datasets, dtype=str, keep_default_na=False)
    if args.species:
        ds = ds[ds.species == args.species]
    if args.available:
        ok = json.loads(Path(args.available).read_text())
        ds = ds[[ok.get(k, {}).get('available', False) for k in ds.key]]
    for r in ds.itertuples(index=False):
        print('\t'.join([r.key, r.species, r.group, r.input, r.genes, r.db]))


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    s = sub.add_parser('seq-gate')
    for k in ('new-scores', 'new-seqs', 'old-scores', 'old-seqs', 'id-column', 'output'):
        s.add_argument('--' + k, required=True)
    s.add_argument('--record-only', action='store_true', help='smoke: record, do not stop')
    u = sub.add_parser('uniprot-gate')
    for k in ('protein-map', 'fetch-dir', 'output'):
        u.add_argument('--' + k, required=True)
    g = sub.add_parser('gate')
    for k in ('runs', 'case', 'reference', 'column', 'output'):
        g.add_argument('--' + k, required=True)
    g.add_argument('--tol', type=float, required=True)
    m = sub.add_parser('summarise')
    for k in ('datasets', 'runs', 'output'):
        m.add_argument('--' + k, required=True)
    m.add_argument('--previous-datasets'); m.add_argument('--previous-summary')
    l = sub.add_parser('list'); l.add_argument('--datasets', required=True); l.add_argument('--species')
    l.add_argument('--available')
    return p


if __name__ == '__main__':
    a = parser().parse_args()
    {'seq-gate': seq_gate, 'uniprot-gate': uniprot_gate, 'gate': gate, 'summarise': summarise, 'list': list_cmd}[a.command](a)
