"""PLM in the OT on 22 datasets (reports/plm_ot_multi_01/plan.md): gates and decisions.

Four conditions per dataset, all with eps 0.2, rho 1, cutoff 363.0757 um:
  commot      original COMMOT (commot_baseline.py, COMMOT's own cost, weights 1 0 0 0) -> folder ref_commot
  no_s        our cost without S                        (sprime_ot.py case collapse_no_ppi)
  raw_s       our cost with the raw V12 score, beta 1   (sprime_ot.py case collapse_raw)
  new_sprime  our cost with new S' (isoform level)      (sprime_ot.py case iso_sprime)

  score-gate  raw V12 scores of this run vs the committed scores of Exp2 / expanded Exp2 (|diff| <= 1e-4;
              pairs in score_gate_exempt.csv must show the recorded change, amendment_02)
  gate        no_s vs the committed no-S receptor table of Exp2 / expanded Exp2 (|diff| <= 1e-12)
  summarise   per-dataset tables and the pooled decisions (plan section 5)

Environment: commot-research. All paths are arguments.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research import check

CONDITIONS = {'commot': 'ref_commot', 'no_s': 'collapse_no_ppi', 'raw_s': 'collapse_raw', 'new_sprime': 'iso_sprime'}
DECISIONS = {'D1_raw_s_vs_no_s': ('raw_s', 'no_s'), 'D2_new_sprime_vs_no_s': ('new_sprime', 'no_s'),
             'D3_new_sprime_vs_raw_s': ('new_sprime', 'raw_s'), 'D4_raw_s_vs_commot': ('raw_s', 'commot'),
             'D5_new_sprime_vs_commot': ('new_sprime', 'commot')}
DESCRIPTIVE = {'no_s_vs_commot': ('no_s', 'commot')}
TOP_TF = 10
N_BOOT, SEED = 2000, 1
SCORE_TOL, REGRESSION_TOL = 1e-4, 1e-12
MAX_EXCLUDED_FRACTION = 0.25     # more decision datasets excluded than this -> undetermined


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False, default=str))


def load_datasets(path):
    d = pd.read_csv(path, dtype=str, keep_default_na=False)
    check(d.key.is_unique and set(d.group) <= {'seen', 'new'} and set(d.species) <= {'mouse', 'human'},
          'datasets.csv: unique keys, group seen|new, species mouse|human')
    return d


# ------------------------------------------------------------------ gates
def score_gate(args):
    """Same LR pairs, same set of scored pairs, |diff| <= 1e-4. amendment_02: pairs listed for this dataset in
    --exempt (key,ligand,receptor,gene,old_accession,reason) must show exactly the recorded change (scored before,
    unscored now, because the gene's synonym match is rejected in the merged panel); they are reported and left out of
    the comparison. Any other difference still fails."""
    new, old = pd.read_csv(args.new_designs), pd.read_csv(args.old_designs)
    m = new.merge(old, on=['ligand', 'receptor'], suffixes=('_new', '_old'), validate='one_to_one')
    same_pairs = len(m) == len(new) == len(old)
    exempt, exempt_ok = [], True
    if getattr(args, 'exempt', None):
        check(args.key, '--key is needed with --exempt')
        ex = pd.read_csv(args.exempt, dtype=str)
        check({'key', 'ligand', 'receptor', 'gene', 'old_accession', 'reason'} <= set(ex) and ex.reason.notna().all(),
              'exempt list needs key,ligand,receptor,gene,old_accession,reason')
        ex = ex[ex.key == args.key]
        for r in ex.itertuples(index=False):
            hit = m[(m.ligand == r.ligand) & (m.receptor == r.receptor)]
            ok = len(hit) == 1 and bool(hit.s_raw_old.notna().iloc[0]) and bool(hit.s_raw_new.isna().iloc[0])
            exempt_ok &= ok
            exempt.append(dict(ligand=r.ligand, receptor=r.receptor, gene=r.gene, old_accession=r.old_accession,
                               reason=r.reason, as_recorded=ok,
                               s_raw_old=float(hit.s_raw_old.iloc[0]) if len(hit) == 1 else None,
                               s_raw_new=float(hit.s_raw_new.iloc[0]) if len(hit) == 1 else None))
        keys = set(zip(ex.ligand, ex.receptor))
        m = m[[k not in keys for k in zip(m.ligand, m.receptor)]]
    same_scored = bool((m.s_raw_new.isna() == m.s_raw_old.isna()).all())
    diff = float((m.s_raw_new - m.s_raw_old).abs().max())
    passed = same_pairs and same_scored and diff <= SCORE_TOL and exempt_ok
    write_json(args.output, dict(created_utc=now(), new=args.new_designs, old=args.old_designs, pairs=int(len(m)),
                                 same_pairs=same_pairs, same_scored=same_scored, max_abs_diff=diff,
                                 tolerance=SCORE_TOL, exempt=exempt, exempt_as_recorded=exempt_ok, passed=passed))
    print(f'score gate {Path(args.new_designs).name}: pairs {len(m)} (+{len(exempt)} exempt), max |diff| {diff:.2e}',
          'passed' if passed else 'FAILED')
    check(passed, 'score gate failed; stop')


def metric_column(folder, top_tf=TOP_TF):
    m = pd.read_csv(Path(folder)/'metrics.csv')
    return m[m.top_tf.astype(str) == str(top_tf)].set_index('receptor').partial_spearman


def gate(args):
    ours = metric_column(Path(args.runs)/CONDITIONS['no_s']).dropna()
    theirs = pd.read_csv(args.reference, index_col=0)[args.column].dropna()
    same = set(ours.index) == set(theirs.index)
    diff = float((ours - theirs.reindex(ours.index)).abs().max()) if same else None
    passed = bool(same and diff <= REGRESSION_TOL)
    write_json(args.output, dict(created_utc=now(), runs=args.runs, reference=args.reference, column=args.column,
                                 receptors=int(len(ours)), same_receptors=same, max_abs_diff=diff,
                                 tolerance=REGRESSION_TOL, passed=passed))
    print(f'regression gate {args.runs}: {len(ours)} receptors, max |diff| {diff}', 'passed' if passed else 'FAILED')
    check(passed, 'regression gate failed; stop')


# ------------------------------------------------------------------ summary
def dataset_table(folder, top_tf=TOP_TF):
    """Receptor x condition table (receptors defined in all four conditions) and per-condition status."""
    folder = Path(folder)
    cols, status = {}, {}
    for cond, name in CONDITIONS.items():
        rec_path = folder/name/'case.json'
        if not rec_path.exists():
            status[cond] = dict(error='not run')
            continue
        rec = json.loads(rec_path.read_text())
        status[cond] = {k: rec.get(k) for k in ('error', 'niter', 'cap_reached', 'entries', 'rows', 'seconds', 'total_transport')}
        if not rec.get('error') and (folder/name/'metrics.csv').exists():
            cols[cond] = metric_column(folder/name, top_tf)
    table = pd.DataFrame(cols)
    failed = [c for c in CONDITIONS if c not in table or status[c].get('error')]
    return (table.dropna() if not failed else table), status, failed


def pooled(tables, clusters, a, b, n_boot=N_BOOT, seed=SEED):
    """Receptor-weighted mean of (a - b) over datasets; 95% interval by a two-level bootstrap: clusters (tissue blocks)
    with replacement, then receptors with replacement inside every drawn dataset."""
    from scipy.stats import binomtest
    diffs = {k: (t[a] - t[b]).to_numpy() for k, t in tables.items()}
    n_total = sum(len(v) for v in diffs.values())
    delta = float(sum(v.sum() for v in diffs.values()) / n_total)
    groups = {}
    for k in diffs:
        groups.setdefault(clusters[k], []).append(k)
    names = sorted(groups)
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        s = n = 0.0
        for c in rng.choice(len(names), size=len(names), replace=True):
            for k in groups[names[c]]:
                v = diffs[k]
                s += v[rng.integers(len(v), size=len(v))].sum()
                n += len(v)
        boots[i] = s / n
    lo, hi = (float(x) for x in np.percentile(boots, [2.5, 97.5]))
    means = {k: float(v.mean()) for k, v in diffs.items()}
    pos = sum(m > 0 for m in means.values()); neg = sum(m < 0 for m in means.values())
    sign_p = float(binomtest(pos, pos + neg, 0.5).pvalue) if pos + neg else None
    return dict(delta=delta, ci95=[lo, hi], label='improved' if lo > 0 else 'worse' if hi < 0 else 'uncertain',
                datasets=len(diffs), clusters=len(names), receptors=int(n_total), datasets_positive=int(pos),
                datasets_negative=int(neg), sign_test_p=sign_p, per_dataset_mean=means)


def summarise(args):
    ds = load_datasets(args.datasets)
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    out.mkdir(parents=True)
    tables, per, excluded = {}, {}, {}
    missing = [k for k in ds.key if not (Path(args.runs)/k).is_dir()]
    for r in ds.itertuples(index=False):
        if r.key in missing:
            excluded[r.key] = 'not run (data unavailable or preparation failed)'
            continue
        t, status, failed = dataset_table(Path(args.runs)/r.key)
        t.to_csv(out/f'{r.key}_receptor_partial_spearman.csv')
        per[r.key] = dict(species=r.species, group=r.group, cluster=r.cluster, status=status, failed=failed,
                          receptors=int(len(t)), M={c: float(t[c].mean()) for c in t} if len(t) else {})
        if failed or not len(t):
            excluded[r.key] = f'failed conditions {failed}' if failed else 'no receptor defined in all four conditions'
        else:
            tables[r.key] = t
            per[r.key]['paired'] = {k: dict(delta=float((t[a] - t[b]).mean())) for k, (a, b) in {**DECISIONS, **DESCRIPTIVE}.items()}
    clusters = dict(zip(ds.key, ds.cluster))
    groups = {'decision_new': [k for k in ds.key[ds.group == 'new'] if k in tables],
              'all': [k for k in ds.key if k in tables],
              'seen': [k for k in ds.key[ds.group == 'seen'] if k in tables],
              'mouse': [k for k in ds.key[ds.species == 'mouse'] if k in tables],
              'human': [k for k in ds.key[ds.species == 'human'] if k in tables]}
    n_new = int((ds.group == 'new').sum())
    undetermined = (n_new - len(groups['decision_new'])) > MAX_EXCLUDED_FRACTION * n_new
    res = {}
    for g, keys in groups.items():
        if len(keys) < 2:
            continue
        sub = {k: tables[k] for k in keys}
        res[g] = dict(datasets=keys, **{k: pooled(sub, clusters, a, b) for k, (a, b) in {**DECISIONS, **DESCRIPTIVE}.items()})
    write_json(out/'decisions.json', dict(created_utc=now(), plan='reports/plm_ot_multi_01/plan.md', top_tf=TOP_TF,
               n_boot=N_BOOT, seed=SEED, decision_group='decision_new', undetermined=bool(undetermined),
               excluded=excluded, per_dataset=per, pooled=res,
               note='decisions = pooled over the datasets of group "new"; "all", "seen", "mouse", "human" are descriptive'))
    rows = [dict(key=k, species=per[k]['species'], group=per[k]['group'], receptors=per[k]['receptors'], **per[k]['M'])
            for k in per if per[k]['M']]
    pd.DataFrame(rows).to_csv(out/'M_per_dataset.csv', index=False)
    dec = res.get('decision_new', {})
    print(json.dumps(dict(undetermined=bool(undetermined), excluded=excluded,
                          decisions={k: (round(v['delta'], 4), [round(x, 4) for x in v['ci95']], v['label'],
                                         f"{v['datasets_positive']}/{v['datasets']} datasets > 0")
                                     for k, v in dec.items() if isinstance(v, dict) and 'delta' in v}), indent=1))


def list_cmd(args):
    """Tab-separated rows for the run scripts: key species group input genes db reference reference_column old_designs."""
    ds = load_datasets(args.datasets)
    if args.species:
        ds = ds[ds.species == args.species]
    if args.group:
        ds = ds[ds.group == args.group]
    if args.available:
        ok = json.loads(Path(args.available).read_text())
        ds = ds[[ok.get(k, {}).get('available', False) for k in ds.key]]
    for r in ds.itertuples(index=False):
        print('\t'.join([r.key, r.species, r.group, r.input, r.genes, r.db, r.reference or '-', r.reference_column or '-',
                         r.old_designs or '-']))


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    l = sub.add_parser('list'); l.add_argument('--datasets', required=True); l.add_argument('--species')
    l.add_argument('--group'); l.add_argument('--available', help='availability.json of step 1')
    s = sub.add_parser('score-gate')
    for k in ('new-designs', 'old-designs', 'output'):
        s.add_argument('--' + k, required=True)
    s.add_argument('--exempt', help='score_gate_exempt.csv (amendment_02)'); s.add_argument('--key')
    g = sub.add_parser('gate')
    for k in ('runs', 'reference', 'output'):
        g.add_argument('--' + k, required=True)
    g.add_argument('--column', default='no_ppi')
    m = sub.add_parser('summarise')
    for k in ('datasets', 'runs', 'output'):
        m.add_argument('--' + k, required=True)
    return p


if __name__ == '__main__':
    a = parser().parse_args()
    {'list': list_cmd, 'score-gate': score_gate, 'gate': gate, 'summarise': summarise}[a.command](a)
