"""Ligand normalisation S = 1/k on datasets not used before (reports/ligand_norm_01/plan.md).

No PLM score is used. k = number of receptors of the ligand in the dataset's panel (lr.csv), as in stage2_s.py
'uniform'. Cost C = log(1 + d/r0) - log S (r0 = 50 um), eps 0.2, rho 1, cutoff 363.0757 um, CPU solver.

Conditions (plan section 3):
  no_ppi      S = 1
  uniform     S = 1/k_L
  const       S = exp(mean over pairs of log(1/k_L)), the same for every pair (same mean cost shift as uniform)
  perm_NNN    S = 1/k, with the ligand-level k values permuted between ligands of the same type signature (seed NNN)
  ref_commot  original COMMOT (commot_baseline.py + exp2x.py eval-commot; run by the run script, not here)

  cases      list the cases of one dataset (group new: core + permutations; group old: core only) -> cases.json
  run        solve cases (by name) and evaluate them (stage2_s.Evaluation: receptor-level partial Spearman)
  gate       one case vs a committed receptor table (|diff| <= 1e-12)
  summarise  per-dataset tables, pooled decisions H1-H4, descriptive groups (plan sections 4-5)

Environment: commot-research. All paths are arguments; existing outputs are never overwritten.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from research import check

SETTING = dict(eps=0.2, rho=1.0, nitermax=50000)
N_PERM = 50
TOP_TF = 10
SENS_TOP_TF = (5, 20)
CORE_NEW = ['no_ppi', 'uniform', 'const', 'ref_commot']
CORE_OLD = ['no_ppi', 'uniform', 'const']
DECISIONS = {'H1_uniform_vs_no_ppi': ('uniform', 'no_ppi'), 'H2_uniform_vs_const': ('uniform', 'const'),
             'H4_uniform_vs_commot': ('uniform', 'ref_commot')}
DESCRIPTIVE_NEW = {'const_vs_no_ppi': ('const', 'no_ppi'), 'no_ppi_vs_commot': ('no_ppi', 'ref_commot')}
DESCRIPTIVE_OLD = {'H1_uniform_vs_no_ppi': ('uniform', 'no_ppi'), 'H2_uniform_vs_const': ('uniform', 'const'),
                   'const_vs_no_ppi': ('const', 'no_ppi')}
GATE_TOL = 1e-12
MIN_DATASETS, MIN_CLUSTERS = 8, 6      # plan 5.4: fewer usable decision datasets / clusters -> undetermined
ALPHA = 0.05


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False,
                                     default=lambda x: x.item() if hasattr(x, 'item') else str(x)))


# ------------------------------------------------------------------ cases and S
def case_list(group, n_perm=N_PERM, smoke=False):
    check(group in ('new', 'old'), 'group must be new or old')
    out = [dict(name=n, s=n, perm=0) for n in ('no_ppi', 'uniform', 'const')]
    if group == 'new':
        out += [dict(name=f'perm_{k:03d}', s='perm', perm=k) for k in range(1, (2 if smoke else n_perm) + 1)]
    return out


def receptor_count(lr):
    """k_L per pair: number of pairs (= receptors) of the pair's ligand in the panel (stage2_s.effective 'uniform')."""
    return lr.groupby('ligand').receptor.transform('size').to_numpy(float)


def effective(lr, spec):
    """S per pair of lr (plan section 3)."""
    k = receptor_count(lr)
    if spec['s'] == 'no_ppi':
        return np.ones(len(lr))
    if spec['s'] == 'uniform':
        return 1.0 / k
    if spec['s'] == 'const':
        return np.full(len(lr), float(np.exp(np.mean(np.log(1.0 / k)))))
    check(spec['s'] == 'perm' and spec['perm'] > 0, f'unknown case {spec}')
    lig = lr.groupby('ligand', sort=True).agg(k=('receptor', 'size'), sig=('type', lambda t: '+'.join(sorted(set(t)))))
    rng = np.random.default_rng(spec['perm'])
    kp = lig.k.astype(float).copy()
    for sig in sorted(lig.sig.unique()):
        idx = np.flatnonzero((lig.sig == sig).to_numpy())
        kp.iloc[idx] = lig.k.to_numpy(float)[idx][rng.permutation(len(idx))]
    return 1.0 / lr.ligand.map(kp).to_numpy(float)


# ------------------------------------------------------------------ run
def cases_cmd(args):
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    cs = case_list(args.group, args.n_perm, args.smoke)
    write_json(out, dict(created_utc=now(), group=args.group, smoke=args.smoke, setting=SETTING, cases=cs))
    print(f'{len(cs)} cases -> {out}')


def run(args):
    import plans
    import stage2
    import stage2_s as ss
    cases = {c['name']: c for c in json.loads(Path(args.cases).read_text())['cases']}
    todo = [cases[n] for n in args.case]
    prep, cfg, x, spatial, lr, ligands, receptors, a, b, edges = ss.load_input(args.input)
    ev = ss.Evaluation(args.input, args.genes, args.db)
    n = len(x)
    st = dict(SETTING)
    nitermax = args.nitermax or st['nitermax']
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    row, col, c0, d, p = stage2.build_sparse_cost(lr, ligands, receptors, a, b, n, edges, ss.R0_UM)
    for case in todo:
        target = out/case['name']
        if (target/'case.json').exists():
            continue                                             # finished earlier (resumable)
        target.mkdir(exist_ok=True)
        s = effective(lr, case)
        c = c0 + 1.0 * (-np.log(s))[p]                           # beta = 1 (stage2_s.py: c0 + beta * (-log S)[p])
        start = time.time()
        error = ''
        try:
            T, info = ss.solve(row, col, c, a, b, st, nitermax, 'cpu')
        except ValueError as e:                                  # solver checks failed: not converged
            T, info, error = None, {}, str(e)
        seconds = time.time() - start
        rec = dict(case=case, dataset=args.dataset, input=str(Path(args.input).resolve()), setting=st,
                   nitermax=nitermax, cutoff_um=cfg['diffusion_cutoff_um'], entries=int(len(c)),
                   seconds=round(seconds, 1), error=error, niter=info.get('niter'), cap_reached=info.get('cap_reached'),
                   checks={k: v for k, v in info.items() if k.startswith(('mass', 'kkt', 'max', 'row', 'shape'))},
                   total_transport=float(T.sum()) if T is not None else None,
                   s_eff=dict(min=float(s.min()), max=float(s.max()), mean_log=float(np.mean(np.log(s))),
                              n_pairs=int(len(s))))
        if T is not None:
            plan = dict(sparse=True, ligands=np.asarray(ligands, str), receptors=np.asarray(receptors, str),
                        row=row, col=col, T=T)
            _, per_receptor = plans.received_signal(plan, lr, n)
            ev.metrics(per_receptor).to_csv(target/'metrics.csv', index=False)
        write_json(target/'case.json', rec)
        print(f'{now()} {args.dataset}/{case["name"]}: {len(c):,} entries, {seconds:.0f}s, {info.get("niter")} it'
              + (f' ERROR {error}' if error else ''), flush=True)


# ------------------------------------------------------------------ gate
def metric_column(folder, top_tf=TOP_TF):
    m = pd.read_csv(Path(folder)/'metrics.csv')
    return m[m.top_tf.astype(str) == str(top_tf)].set_index('receptor').partial_spearman


def gate(args):
    """Every receptor of the committed table (non-missing in --column) must be defined here with |diff| <= 1e-12."""
    ours = metric_column(Path(args.runs)/args.case)
    theirs = pd.read_csv(args.reference, index_col=0)[args.column].dropna()
    missing = sorted(set(theirs.index) - set(ours.dropna().index))
    common = theirs.index.intersection(ours.dropna().index)
    diff = float((ours[common] - theirs[common]).abs().max()) if len(common) else None
    passed = bool(not missing and len(common) and diff <= GATE_TOL)
    write_json(args.output, dict(created_utc=now(), runs=args.runs, case=args.case, reference=args.reference,
                                 column=args.column, receptors=int(len(theirs)), missing_here=missing,
                                 max_abs_diff=diff, tolerance=GATE_TOL, passed=passed))
    print(f'gate {args.runs}/{args.case} vs {Path(args.reference).name}[{args.column}]: {len(common)} receptors, '
          f'max |diff| {diff}, missing {len(missing)}', 'passed' if passed else 'FAILED')
    check(passed, 'gate failed; stop')


# ------------------------------------------------------------------ summary
def dataset_table(folder, conditions, top_tf=TOP_TF):
    """Receptor x condition table (all listed conditions that ran without error), per-condition status, failed list."""
    folder = Path(folder)
    cols, status = {}, {}
    for name in conditions:
        rec_path = folder/name/'case.json'
        if not rec_path.exists():
            status[name] = dict(error='not run')
            continue
        rec = json.loads(rec_path.read_text())
        status[name] = {k: rec.get(k) for k in ('error', 'niter', 'cap_reached', 'entries', 'seconds', 'total_transport')}
        if not rec.get('error') and (folder/name/'metrics.csv').exists():
            cols[name] = metric_column(folder/name, top_tf)
        elif not rec.get('error'):
            status[name]['error'] = 'metrics.csv missing'
    failed = [c for c in conditions if c not in cols]
    return pd.DataFrame(cols), status, failed


def permutation_test(tables, seeds, a='uniform'):
    """Plan 4.3 (H3), the rule of stage2_ppi_03 D1: per dataset z = (M_a - mean M_perm) / sd M_perm on its common
    receptors; Z_obs = sum of z; Z_k the same sum for permutation k; p = (1 + #{Z_k >= Z_obs}) / (1 + N)."""
    names = [f'perm_{k:03d}' for k in seeds]
    z_obs, z_k, per = 0.0, np.zeros(len(names)), {}
    for key, t in tables.items():
        m_perm = np.array([t[n].mean() for n in names])
        mu, sd = float(m_perm.mean()), float(m_perm.std(ddof=1))
        m_a = float(t[a].mean())
        if not sd > 0:
            per[key] = dict(M=m_a, perm_mean=mu, perm_sd=sd, z=None, note='permutations identical; left out')
            continue
        z = (m_a - mu) / sd
        z_obs += z
        z_k += (m_perm - mu) / sd
        per[key] = dict(M=m_a, perm_mean=mu, perm_sd=sd, z=z,
                        p=float((1 + (m_perm >= m_a).sum()) / (1 + len(names))))
    used = [k for k, v in per.items() if v['z'] is not None]
    p = float((1 + (z_k >= z_obs).sum()) / (1 + len(names))) if used else None
    return dict(Z_obs=z_obs if used else None, n_perm=len(names), datasets=used, p=p,
                label=None if p is None else ('k_matters' if p <= ALPHA else 'not_shown'), per_dataset=per)


def transport_ratios(status, base='no_ppi'):
    t0 = (status.get(base) or {}).get('total_transport')
    return {c: (v.get('total_transport') / t0 if t0 and v.get('total_transport') is not None else None)
            for c, v in status.items() if not c.startswith('perm_')}


def summarise(args):
    import plm_ot_multi as pm
    ds = pd.read_csv(args.datasets, dtype=str, keep_default_na=False)
    check(ds.key.is_unique and set(ds.group) <= {'new', 'old'}, 'datasets.csv: unique keys, group new|old')
    runs, out = Path(args.runs), Path(args.output)
    check(not out.exists(), f'{out} exists')
    out.mkdir(parents=True)
    seeds = list(range(1, args.n_perm + 1))
    perm_names = [f'perm_{k:03d}' for k in seeds]
    raw, per, excluded = {}, {}, {}
    for r in ds.itertuples(index=False):
        if not (runs/r.key).is_dir():
            excluded[r.key] = 'not run (data unavailable or preparation failed)'
            continue
        core = CORE_NEW if r.group == 'new' else CORE_OLD
        t, status, failed = dataset_table(runs/r.key, core + (perm_names if r.group == 'new' else []))
        per[r.key] = dict(species=r.species, group=r.group, cluster=r.cluster, preservation=r.preservation,
                          failed=failed, status={k: v for k, v in status.items() if not k.startswith('perm_')},
                          perm_failed=[n for n in failed if n.startswith('perm_')],
                          transport_vs_no_ppi=transport_ratios(status))
        core_failed = [c for c in failed if c in core]
        if core_failed:
            excluded[r.key] = f'failed core conditions {core_failed}'
            continue
        raw[r.key] = t
    # permutation seeds that failed in any new dataset are dropped everywhere (plan 4.3)
    bad = sorted({n for k, v in per.items() if v['group'] == 'new' and k in raw for n in v['perm_failed']})
    good = [k for k in seeds if f'perm_{k:03d}' not in bad]
    tables = {}
    for key, t in raw.items():
        cols = (CORE_NEW + [f'perm_{k:03d}' for k in good]) if per[key]['group'] == 'new' else CORE_OLD
        tt = t[cols].dropna()
        tt.to_csv(out/f'{key}_receptor_partial_spearman.csv')
        per[key]['receptors'] = int(len(tt))
        per[key]['M'] = {c: float(tt[c].mean()) for c in cols if not c.startswith('perm_')} if len(tt) else {}
        if len(tt):
            tables[key] = tt
        else:
            excluded[key] = 'no receptor defined in all conditions'
    clusters = dict(zip(ds.key, ds.cluster))
    new = [k for k in ds.key[ds.group == 'new'] if k in tables]
    n_clusters = len({clusters[k] for k in new})
    undetermined = len(new) < MIN_DATASETS or n_clusters < MIN_CLUSTERS
    res = dict(datasets=new, clusters=n_clusters, undetermined=bool(undetermined), perm_seeds_used=len(good),
               perm_seeds_dropped=bad)
    if len(new) >= 2:
        sub = {k: tables[k] for k in new}
        for name, (a, b) in {**DECISIONS, **DESCRIPTIVE_NEW}.items():
            res[name] = pm.pooled(sub, clusters, a, b)
        res['H3_uniform_vs_permuted_k'] = permutation_test(sub, good)
        sens = {}
        for k in SENS_TOP_TF:   # descriptive: H1 with other TF counts (plan 5.3)
            st = {}
            for key in new:
                t5, _, f5 = dataset_table(runs/key, ['uniform', 'no_ppi'], top_tf=k)
                if not f5 and len(t5.dropna()):
                    st[key] = t5.dropna()
            sens[f'top_tf_{k}'] = pm.pooled(st, clusters, 'uniform', 'no_ppi') if len(st) >= 2 else None
        res['sensitivity_H1'] = sens
    groups = {'old_all': [k for k in ds.key[ds.group == 'old'] if k in tables]}
    for g, keys in [('new_' + s, [k for k in new if per[k]['species'] == s]) for s in ('mouse', 'human')] + \
                   [('new_' + p, [k for k in new if per[k]['preservation'] == p]) for p in ('ffpe', 'fresh_frozen')]:
        groups[g] = keys
    desc = {}
    for g, keys in groups.items():
        if len(keys) < 2:
            continue
        sub = {k: tables[k] for k in keys}
        items = DESCRIPTIVE_OLD if g.startswith('old') else {**DECISIONS, **DESCRIPTIVE_NEW}
        desc[g] = dict(datasets=keys, **{n: pm.pooled(sub, clusters, a, b) for n, (a, b) in items.items()})
    write_json(out/'decisions.json', dict(created_utc=now(), plan='reports/ligand_norm_01/plan.md', top_tf=TOP_TF,
               n_boot=pm.N_BOOT, seed=pm.SEED, excluded=excluded, decision=res, descriptive=desc, per_dataset=per,
               note='decisions = pooled over group "new"; every other grouping is descriptive'))
    rows = [dict(key=k, species=per[k]['species'], group=per[k]['group'], preservation=per[k]['preservation'],
                 receptors=per[k].get('receptors'), **per[k].get('M', {}),
                 **{f'transport_{c}': v for c, v in per[k]['transport_vs_no_ppi'].items()}) for k in per]
    pd.DataFrame(rows).to_csv(out/'M_per_dataset.csv', index=False)
    brief = {n: (round(v['delta'], 4), [round(x, 4) for x in v['ci95']], v['label'],
                 f"{v['datasets_positive']}/{v['datasets']} datasets > 0")
             for n, v in res.items() if isinstance(v, dict) and 'delta' in v}
    h3 = res.get('H3_uniform_vs_permuted_k') or {}
    print(json.dumps(dict(undetermined=bool(undetermined), excluded=excluded, decisions=brief,
                          H3=dict(p=h3.get('p'), label=h3.get('label'), n_perm=h3.get('n_perm'))), indent=1))


def list_cmd(args):
    """Tab-separated rows for the run scripts: key species group input genes db no_s_reference uniform_reference."""
    ds = pd.read_csv(args.datasets, dtype=str, keep_default_na=False)
    if args.group:
        ds = ds[ds.group == args.group]
    if args.available:
        ok = json.loads(Path(args.available).read_text())
        ds = ds[[ok.get(k, {}).get('available', False) for k in ds.key]]
    for r in ds.itertuples(index=False):
        print('\t'.join([r.key, r.species, r.group, r.input, r.genes, r.db, r.no_s_reference or '-',
                         r.uniform_reference or '-']))


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    c = sub.add_parser('cases'); c.add_argument('--group', required=True, choices=['new', 'old'])
    c.add_argument('--output', required=True); c.add_argument('--n-perm', type=int, default=N_PERM)
    c.add_argument('--smoke', action='store_true')
    r = sub.add_parser('run')
    for k in ('dataset', 'input', 'genes', 'db', 'cases', 'output'):
        r.add_argument('--' + k, required=True)
    r.add_argument('--case', nargs='+', required=True); r.add_argument('--nitermax', type=int)
    g = sub.add_parser('gate')
    for k in ('runs', 'case', 'reference', 'column', 'output'):
        g.add_argument('--' + k, required=True)
    m = sub.add_parser('summarise')
    for k in ('datasets', 'runs', 'output'):
        m.add_argument('--' + k, required=True)
    m.add_argument('--n-perm', type=int, default=N_PERM)
    l = sub.add_parser('list'); l.add_argument('--datasets', required=True); l.add_argument('--group')
    l.add_argument('--available')
    return p


if __name__ == '__main__':
    a = parser().parse_args()
    {'cases': cases_cmd, 'run': run, 'gate': gate, 'summarise': summarise, 'list': list_cmd}[a.command](a)
