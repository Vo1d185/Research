"""New S' with the COMMOT paper's data, parameters and both target-gene evaluations
(reports/sprime_paper_01/plan.md).

Data: the three COMMOT-paper datasets that the paper evaluates quantitatively, as prepared for the B line of
expanded Exp2 (stage2_input_xb_{post,breast,seqfish}: the paper's own LR list, preprocessing and cutoff).
Setting: eps 0.1, rho 10, the paper's cutoff (coordinate units 1000), r0 50 um, beta 1.

Evaluations (the paper's own code, Zenodo 7272562, downstream_gene_correlation.zip):
  spot level     cell-level_downstream_gene_correlation.ipynb; per LR pair, Spearman over spots between the
                 received signal and the mean target expression (exp2x.paper_metric, unchanged)
  cluster level  cluster-level_downstream_gene_correlation_comparison.ipynb; LR pairs whose genes are detected
                 in >= 10% of spots; per cluster, mean received signal vs the share of the pair's targets (HVG,
                 duplicates kept) with Wilcoxon p <= 0.05 and score > 0 for that cluster; Spearman across clusters

Subcommands
  prepare-c    cluster labels (Visium: leiden of the paper output; seqFISH+: Giotto cell types of the archive),
               the 10% filter, Wilcoxon DE per cluster (scanpy rank_genes_groups) -> cluster_eval.npz
  cluster-ref  step 0c: cluster metric on the paper's own received signal vs the notebook's printed means
  run-iso      new S' on the B input (isoform entities, uniform pi; GPU) -> signal.npz, spot-level per_lr.csv
  eval-c       cluster metric of one condition: signal.npz (exp2x.py run-b, run-iso), a commot_baseline.py
               folder (COMMOT rerun) or receptor expression (receptor_only)
  regression   spot-level metric of commot_rerun / ours_no_ppi / ours_raw vs the committed B line
  summarise    tables and decisions (plan section 5)

Environments: commot-research (CPU); run-iso and exp2x.py run-b on GPU (inject-gpu). All paths are arguments;
existing outputs are never overwritten.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import time
import zipfile

import numpy as np
import pandas as pd

from research import check

R0_UM = 50.0
SETTING = dict(eps=0.1, rho=10.0, nitermax=50000)     # = exp2x.B_SETTING
CLUSTER_PCT = 0.1                                       # keep_expressed_lr(percentage=0.1)
DE_P = 0.05
# Means printed by cluster-level_downstream_gene_correlation_comparison.ipynb (COMMOT rows; cells 17, 27, 39),
# with the pair counts after the 10% filter (cells 11, 21, 34) and after the target lookup (cells 14, 24, 35)
NOTEBOOK = {'breast': dict(keep10=190, n=119, mean=0.470218874968704),
            'post': dict(keep10=130, n=84, mean=0.464095975247357),
            'seqfish': dict(keep10=597, n=518, mean=0.5778179269088952)}
# Context only (same notebook; other methods, other pair lists for Giotto)
NOTEBOOK_OTHERS = {'breast': dict(cellchat=0.2889707791632577, giotto=0.14561213251301752),
                   'post': dict(cellchat=0.42278288008163206, giotto=0.06055342170483263),
                   'seqfish': dict(cellchat=0.36041517165908477, giotto=-0.009774388403067805)}
REPRO_TOL = 1e-3
SEQFISH_CELLTYPE = ('seqfishplus-mouse-sscortex.zip', 'seqfishplus-mouse-sscortex/data/celltype_annotation.csv',
                    'caf61418d4a1bf13f7fd4d639341f85d151a45c2e43644376ae5add3cd51fa7e')
REGRESSION_MEAN = 5e-5     # spot-level Spearman vs the committed B line: mean |diff| over LR pairs
REGRESSION_MAX = 1e-2      # and max |diff| (plan 6.6: other machine / GPU reruns up to 5.8e-3; conditions >= 0.015)
N_BOOT, BOOT_SEED = 2000, 1
CONDITIONS = ['commot_rerun', 'ours_no_ppi', 'ours_raw', 'ours_sprime']
# plan section 5: (name, a, b, level); 'cluster' = evaluation 2, 'spot' = evaluation 1
DECISIONS = [('C1_sprime_vs_commot', 'ours_sprime', 'commot_rerun', 'cluster'),
             ('C2_sprime_vs_raw', 'ours_sprime', 'ours_raw', 'cluster'),
             ('C3_sprime_vs_no_s', 'ours_sprime', 'ours_no_ppi', 'cluster'),
             ('C4_raw_vs_commot', 'ours_raw', 'commot_rerun', 'cluster'),
             ('C5_raw_vs_no_s', 'ours_raw', 'ours_no_ppi', 'cluster'),
             ('S1_sprime_vs_commot', 'ours_sprime', 'commot_rerun', 'spot'),
             ('S2_sprime_vs_raw', 'ours_sprime', 'ours_raw', 'spot'),
             ('S3_sprime_vs_no_s', 'ours_sprime', 'ours_no_ppi', 'spot')]
DESCRIPTIVE = [('no_s_vs_commot_cluster', 'ours_no_ppi', 'commot_rerun', 'cluster'),
               ('receptor_only_vs_commot_cluster', 'receptor_only', 'commot_rerun', 'cluster'),
               ('raw_vs_commot_spot', 'ours_raw', 'commot_rerun', 'spot'),
               ('raw_vs_no_s_spot', 'ours_raw', 'ours_no_ppi', 'spot'),
               ('no_s_vs_commot_spot', 'ours_no_ppi', 'commot_rerun', 'spot'),
               ('receptor_only_vs_commot_spot', 'receptor_only', 'commot_rerun', 'spot')]
DATASETS = ('post', 'breast', 'seqfish')


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False,
                                     default=lambda x: x.item() if hasattr(x, 'item') else str(x)))


# ------------------------------------------------------------------ cluster-level evaluation (pure functions)
def keep_expressed(lr, detected_fraction, pct=CLUSTER_PCT):
    """keep_expressed_lr: a pair is kept when every gene of its ligand and receptor names ('_'-separated) is
    detected (> 0) in at least pct of the spots. detected_fraction: gene -> fraction of spots with X > 0."""
    return np.array([all(detected_fraction[g] >= pct for g in l.split('_') + r.split('_'))
                     for l, r in zip(lr.ligand, lr.receptor)], bool)


def de_tables(E, genes, labels):
    """scanpy rank_genes_groups(method='wilcoxon', defaults) on the HVG matrix. Wilcoxon depends only on ranks, so the
    expression scale (counts or log1p) does not change p values or scores. Returns clusters (np.sort order), and
    p values and scores as gene x cluster arrays in the order of genes."""
    import anndata
    import scanpy as sc
    genes = pd.Index(genes)
    ad = anndata.AnnData(X=np.asarray(E, np.float32), obs=pd.DataFrame(
        dict(cl=pd.Categorical(np.asarray(labels, str))), index=[str(i) for i in range(len(labels))]),
        var=pd.DataFrame(index=genes))
    sc.tl.rank_genes_groups(ad, 'cl', method='wilcoxon')
    r = ad.uns['rank_genes_groups']
    clusters = np.sort(np.unique(np.asarray(labels, str)))
    pv = np.full((len(genes), len(clusters)), np.nan)
    sco = np.full((len(genes), len(clusters)), np.nan)
    for k, c in enumerate(clusters):
        idx = genes.get_indexer(np.asarray(r['names'][c], str))
        check((idx >= 0).all() and len(set(idx)) == len(genes), f'rank_genes_groups did not rank every gene ({c})')
        pv[idx, k] = np.asarray(r['pvals'][c], float)
        sco[idx, k] = np.asarray(r['scores'][c], float)
    check(np.isfinite(sco).all(), 'missing DE scores')
    return clusters, pv, sco


def cluster_metric(signal, labels, clusters, genes, pvals, scores, items, p_max=DE_P):
    """cluster_tg_ranking_analysis of the notebook. signal: (ligand, receptor) -> per-spot received signal;
    labels: cluster per spot; items: (ligand, receptor, targets) with targets as listed (duplicates kept)."""
    from scipy.stats import spearmanr
    labels = np.asarray(labels, str)
    genes = pd.Index(genes)
    members = [np.flatnonzero(labels == c) for c in clusters]
    active = (pvals <= p_max) & (scores > 0)                       # gene x cluster
    n = len(labels)
    rows = []
    for lig, rec, targets in items:
        sig = signal.get((lig, rec))
        sig = np.zeros(n) if sig is None else np.asarray(sig, float)
        cl_sig = np.array([np.nan_to_num(sig[m].mean()) for m in members])
        pos = genes.get_indexer(list(targets))
        pos = pos[pos >= 0]                                        # targets outside the HVG are not counted
        act = active[pos].sum(axis=0) / len(pos) if len(pos) else np.zeros(len(clusters))
        with np.errstate(all='ignore'):
            c = spearmanr(cl_sig, act)[0] if np.ptp(cl_sig) > 0 and np.ptp(act) > 0 else np.nan
        rows.append(dict(ligand=lig, receptor=rec, n_targets_hvg=int(len(pos)),
                         spearman=0.0 if np.isnan(c) else float(c)))
    return pd.DataFrame(rows, columns=['ligand', 'receptor', 'n_targets_hvg', 'spearman'])


def summary_row(m):
    return dict(n=int(len(m)), mean=float(m.spearman.mean()), median=float(m.spearman.median()))


# ------------------------------------------------------------------ inputs of the cluster evaluation
def load_cluster_eval(folder, inp=None):
    folder = Path(folder)
    meta = json.loads((folder/'cluster_eval.json').read_text())
    check(digest(folder/'cluster_eval.npz') == meta['cluster_eval_sha256'], 'cluster_eval.npz changed')
    if inp is not None:
        check(meta['input_lr_sha256'] == digest(Path(inp)/'lr.csv'), 'cluster_eval was made for another input')
    z = np.load(folder/'cluster_eval.npz', allow_pickle=False)
    return meta, z


def cluster_items(lr, keep, species, zenodo_zip):
    import exp2x
    sub = lr[np.asarray(keep, bool)].reset_index(drop=True)
    return exp2x.paper_items(sub, species, zenodo_zip)


def prepare_c(args):
    import anndata
    import exp2x
    import exp2x_data as xd
    import stage2
    import scanpy as sc
    from scipy import sparse
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    prep, z, lr = exp2x.load_paper_eval(args.input)
    ds = prep['dataset']
    check(prep.get('line') == 'B' and ds in NOTEBOOK, 'prepare-c needs a B-line input (post, breast, seqfish)')
    h5 = xd.paper_output(ds, args.zenodo_dir, args.work)
    check(digest(h5) == prep['paper_output']['sha256'], 'paper output differs from the one used by prepare-b')
    a = anndata.read_h5ad(h5)
    spots = pd.Index(np.asarray(z['spots'], str))
    obs = pd.Index(a.obs_names.astype(str))
    if ds == 'seqfish':
        check(list(obs) == [str(i) for i in range(len(spots))], 'paper seqFISH+ obs are not 0..n-1')
        order = np.arange(len(obs))
        ct = pd.read_csv(io.BytesIO(xd.zip_member(Path(args.zenodo_dir)/SEQFISH_CELLTYPE[0], *SEQFISH_CELLTYPE[1:])),
                         index_col=0)
        check(len(ct) == len(spots) and list(ct.index) == list(range(1, len(spots) + 1)),
              'seqFISH+ cell types are not one row per cell in order')
        labels = ct.iloc[:, 0].astype(str).to_numpy()
        label_source = f'{SEQFISH_CELLTYPE[0]}:{SEQFISH_CELLTYPE[1]} (Giotto cell types, as the notebook)'
    else:
        order = obs.get_indexer(spots)
        check((order >= 0).all() and len(obs) == len(spots), 'paper barcodes differ from the input spots')
        labels = a.obs['leiden'].astype(str).to_numpy()[order]
        label_source = "obs['leiden'] of the paper output (as the notebook)"
    # 10% filter on the paper output's X (the notebook's adata), every gene of the ligand and receptor names
    genes = sorted({g for l, r in zip(lr.ligand, lr.receptor) for g in l.split('_') + r.split('_')})
    vidx = pd.Index(a.var_names.astype(str)).get_indexer(genes)
    check((vidx >= 0).all(), 'LR genes missing from the paper output')
    X = a.X[:, vidx]
    det = np.asarray((X > 0).sum(axis=0)).ravel() if sparse.issparse(X) else (np.asarray(X) > 0).sum(axis=0)
    frac = dict(zip(genes, det / a.shape[0]))
    keep = keep_expressed(lr, frac)
    clusters, pv, sco = de_tables(z['E'], z['genes'], labels)
    out.mkdir(parents=True)
    np.savez_compressed(out/'cluster_eval.npz', labels=np.asarray(labels, str), clusters=clusters,
                        genes=np.asarray(z['genes'], str), pvals=pv, scores=sco, keep10=keep,
                        ligand=lr.ligand.to_numpy(str), receptor=lr.receptor.to_numpy(str), spots=np.asarray(spots, str))
    sizes = pd.Series(labels).value_counts().sort_index()
    write_json(out/'cluster_eval.json', dict(
        created_utc=now(), dataset=ds, species=prep['species'], input=str(Path(args.input).resolve()),
        input_lr_sha256=digest(Path(args.input)/'lr.csv'), paper_output_sha256=digest(h5),
        label_source=label_source, n_spots=int(len(labels)), n_clusters=int(len(clusters)),
        cluster_sizes={str(k): int(v) for k, v in sizes.items()}, n_pairs=int(len(lr)), n_keep10=int(keep.sum()),
        n_hvg=int(len(z['genes'])), de=dict(method="scanpy rank_genes_groups(method='wilcoxon'), defaults",
                                            scanpy=sc.__version__, p_max=DE_P, rule='pval <= 0.05 and score > 0'),
        cluster_eval_sha256=digest(out/'cluster_eval.npz')))
    print(f'{ds}: {len(clusters)} clusters, {int(keep.sum())}/{len(lr)} pairs pass the 10% filter, '
          f'{len(z["genes"])} HVG -> {out}', flush=True)


def metric_for(signal, inp, ce_folder, zenodo_zip):
    import exp2x
    meta, ce = load_cluster_eval(ce_folder, inp)
    lr = pd.read_csv(Path(inp)/'lr.csv', dtype=str)
    check(list(lr.ligand) == list(ce['ligand']) and list(lr.receptor) == list(ce['receptor']), 'LR order differs')
    items = cluster_items(lr, ce['keep10'], meta['species'], zenodo_zip)
    return meta, cluster_metric(signal, ce['labels'], ce['clusters'], ce['genes'], ce['pvals'], ce['scores'], items)


def cluster_ref(args):
    """Step 0c: the cluster metric on the paper's own received signal (paper_eval.npz) vs the notebook."""
    import exp2x
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    _, z, _ = exp2x.load_paper_eval(args.input)
    sig = {(l, r): z['paper_signal'][i] for i, (l, r) in enumerate(zip(z['ligand'], z['receptor']))}
    meta, m = metric_for(sig, args.input, args.cluster_eval, args.zenodo_zip)
    ds = meta['dataset']
    s, nb = summary_row(m), NOTEBOOK[ds]
    checks = dict(keep10=meta['n_keep10'] == nb['keep10'], n=s['n'] == nb['n'],
                  mean=abs(s['mean'] - nb['mean']) <= REPRO_TOL)
    out.mkdir(parents=True)
    m.to_csv(out/'paper_output_cluster_per_lr.csv', index=False)
    ok = all(checks.values())
    write_json(out/'cluster_ref.json', dict(created_utc=now(), dataset=ds, ours=s, keep10=meta['n_keep10'],
               notebook=nb, tolerance=REPRO_TOL, checks=checks, reproduced=ok, mean_abs_diff=abs(s['mean'] - nb['mean'])))
    print(f'{ds} 0c: n={s["n"]} keep10={meta["n_keep10"]} mean={s["mean"]:.6f} (notebook n={nb["n"]} '
          f'keep10={nb["keep10"]} mean={nb["mean"]:.6f}) ' + ('reproduced' if ok else f'NOT reproduced {checks}'), flush=True)
    check(ok, 'step 0c not reproduced; stop')


# ------------------------------------------------------------------ new S' on the B input
def entity_signal(per_row, tab):
    """Sum of the member rows' received signal for every (ligand entity, receptor entity)."""
    out = {}
    for le, re_, lm, rm in zip(tab.ligand_entity, tab.receptor_entity, tab.ligand, tab.receptor):
        out[(le, re_)] = out.get((le, re_), 0) + per_row[(lm, rm)]
    return out


def run_iso(args):
    import exp2x
    import plans
    import sprime_ot as so
    import stage2
    import stage2_ppi as sp
    import stage2_s as ss
    out = Path(args.output)/'ours_sprime'
    if (out/'case.json').exists():
        print(f'{out} done; skipped', flush=True)
        return
    out.mkdir(parents=True, exist_ok=True)
    prep, cfg, x, spatial, lr, ligands, receptors, a0, b0, edges = exp2x.load_input(args.input)   # paper cutoff
    check(cfg.get('line') == 'B' and (lr.type == 'diffusion').all(), 'run-iso needs a prepare-b input')
    _, z, _ = exp2x.load_paper_eval(args.input)
    items = exp2x.paper_items(lr, prep['paper']['species'], args.zenodo_zip)
    iso, _, _ = so.load_isoforms(args.isoforms)
    meta = json.loads((Path(args.combo_scores).parent/'score_report.json').read_text())
    check(meta['combo_scores_sha256'] == digest(args.combo_scores), 'combo scores changed')
    check(meta['canonical_gate']['passed'] or args.smoke, 'canonical gate not passed')
    combos = pd.read_csv(args.combo_scores, keep_default_na=False, na_values=[''],
                         dtype={'ligand_isoform': str, 'receptor_isoform': str, 'keys': str})
    _, subunits, _ = sp.panel([args.input])
    members = so.members_table(sorted(set(lr.ligand) | set(lr.receptor)), subunits, iso)
    weights = so.pi_weights(members, iso, 'uniform')
    tab, xe, entity_of = so.expand(lr, x, members, weights, combos)
    s = so.effective_s(tab, dict(s='sprime'))
    check(np.isfinite(s).all() and (s > 0).all(), 'S must be positive and finite')
    n = len(x)
    lig_m, rec_m = sorted(tab.ligand.unique()), sorted(tab.receptor.unique())
    a, b = xe[lig_m].to_numpy().T.reshape(-1), xe[rec_m].to_numpy().T.reshape(-1)
    lr_case = tab[['ligand', 'receptor', 'type']].reset_index(drop=True)
    row, col, c0, d, p = stage2.build_sparse_cost(lr_case, lig_m, rec_m, a, b, n, edges, R0_UM)
    c = c0 - np.log(s)[p]
    nitermax = args.nitermax or SETTING['nitermax']
    start, error = time.time(), ''
    try:
        T, info = ss.solve(row, col, c, a, b, dict(eps=SETTING['eps'], rho=SETTING['rho']), nitermax, args.device)
    except ValueError as e:
        T, info, error = None, {}, str(e)
    seconds = time.time() - start
    if T is not None:
        plan = dict(sparse=True, ligands=np.asarray(lig_m, str), receptors=np.asarray(rec_m, str), row=row, col=col, T=T)
        per_row, _ = plans.received_signal(plan, lr_case, n)
        per_pair = entity_signal(per_row, tab)
        exp2x.paper_metric(per_pair, z['E'], z['genes'], items).to_csv(out/'per_lr.csv', index=False)
        np.savez_compressed(out/'signal.npz', ligand=lr.ligand.to_numpy(str), receptor=lr.receptor.to_numpy(str),
                            signal=np.vstack([per_pair[(l, r)] for l, r in zip(lr.ligand, lr.receptor)]))
        pd.DataFrame(dict(ligand=tab.ligand_entity, receptor=tab.receptor_entity, ligand_member=tab.ligand,
                          receptor_member=tab.receptor, n_combos=tab.n_combos, s_eff=s,
                          transported=[float(per_row[(l, r)].sum()) for l, r in zip(tab.ligand, tab.receptor)])
                     ).to_csv(out/'row_mass.csv', index=False)
    write_json(out/'case.json', dict(case='ours_sprime', s="new S' (isoform level), uniform pi", beta=1.0,
               dataset=prep['dataset'], device=args.device, eps=SETTING['eps'], rho=SETTING['rho'], nitermax=nitermax,
               cutoff_um=cfg['diffusion_cutoff_um'], r0_um=R0_UM, members=int(len(entity_of)),
               split_entities=int(sum(len(m) > 1 for m in members.values())), rows=int(len(tab)),
               entries=int(len(c)), seconds=round(seconds, 1), error=error, niter=info.get('niter'),
               cap_reached=info.get('cap_reached'),
               checks={k: v for k, v in info.items() if k.startswith(('mass', 'kkt', 'max', 'row', 'shape'))},
               total_transport=float(T.sum()) if T is not None else None, combo_scores_sha256=digest(args.combo_scores),
               s_eff=dict(min=float(s.min()), max=float(s.max()), rows=int(len(s))), smoke=bool(args.smoke)))
    print(f'{now()} {prep["dataset"]}/ours_sprime: {len(tab)} rows, {len(c):,} entries, {seconds:.0f}s, '
          f'{info.get("niter")} it' + (f' ERROR {error}' if error else ''), flush=True)


# ------------------------------------------------------------------ cluster metric of a condition
def signal_from(source, inp):
    """(ligand, receptor) -> per-spot signal from signal.npz, a commot_baseline.py folder, or receptor expression."""
    import plans
    import stage2
    lr = pd.read_csv(Path(inp)/'lr.csv', dtype=str)
    if source == 'receptor_only':
        expr = pd.read_csv(Path(inp)/'expression.csv', index_col=0)
        return {(l, r): expr[r].to_numpy(float) for l, r in zip(lr.ligand, lr.receptor)}
    source = Path(source)
    if source.suffix == '.npz':
        z = np.load(source, allow_pickle=False)
        check(list(z['ligand']) == list(lr.ligand) and list(z['receptor']) == list(lr.receptor), 'signal.npz: LR order')
        return {(l, r): z['signal'][i] for i, (l, r) in enumerate(zip(z['ligand'], z['receptor']))}
    manifest = json.loads((source/'manifest.json').read_text())
    for f in ['expression.csv', 'spatial.csv', 'lr.csv']:
        check(manifest['input_sha256'][f] == stage2.digest(Path(inp)/f), f'{f}: COMMOT run used another input')
    plan = plans.load(source/'case_000.npz')
    used = pd.read_csv(source/'used_lr.csv', dtype=str)
    per_pair, _ = plans.received_signal(plan, used, len(plan['spots']))
    return per_pair


def eval_c(args):
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    meta, m = metric_for(signal_from(args.source, args.input), args.input, args.cluster_eval, args.zenodo_zip)
    out.parent.mkdir(parents=True, exist_ok=True)
    m.to_csv(out, index=False)
    print(f'{meta["dataset"]} cluster metric of {args.source}: {summary_row(m)}', flush=True)


# ------------------------------------------------------------------ gates and summary
def regression(args):
    """Spot-level metric per LR pair of this run vs the committed B line (same pairs; mean and max |diff|)."""
    committed = pd.read_csv(args.committed)
    res = {}
    ok = True
    for cond, path in zip(args.condition, args.table):
        new = pd.read_csv(path).set_index(['ligand', 'receptor']).spearman
        old = committed[committed.condition == cond].set_index(['ligand', 'receptor']).spearman
        same = set(new.index) == set(old.index) and len(old) > 0
        ad = (new - old.reindex(new.index)).abs() if same else None
        diff = float(ad.max()) if same else float('inf')
        mean = float(ad.mean()) if same else float('inf')
        passed = same and diff <= REGRESSION_MAX and mean <= REGRESSION_MEAN
        ok &= passed
        res[cond] = dict(pairs=int(len(new)), same_pairs=same, max_abs_diff=diff, mean_abs_diff=mean, passed=passed)
    write_json(args.output, dict(created_utc=now(), committed=args.committed,
                                 tolerance=dict(mean=REGRESSION_MEAN, max=REGRESSION_MAX), conditions=res, passed=ok))
    print(f'regression {Path(args.committed).name}: ' + ', '.join(f'{k} mean {v["mean_abs_diff"]:.1e} max {v["max_abs_diff"]:.1e}'
                                                                   for k, v in res.items())
          + (' passed' if ok else ' FAILED'), flush=True)
    check(ok, 'regression gate failed; stop')


def label(lo, hi):
    return 'improved' if lo > 0 else 'worse' if hi < 0 else 'uncertain'


def paired(tables, a, b, datasets, seed=BOOT_SEED, n_boot=N_BOOT):
    """Per dataset: mean of per-LR differences (a - b) and a bootstrap interval over LR pairs. Pooled: equal-weight
    mean of the dataset means; interval from resampling LR pairs within every dataset (stratified, same draws)."""
    rng = np.random.default_rng(seed)
    per, diffs = {}, {}
    for ds in datasets:
        ta, tb = tables[ds].get(a), tables[ds].get(b)
        if ta is None or tb is None:
            continue
        d = (ta.set_index(['ligand', 'receptor']).spearman - tb.set_index(['ligand', 'receptor']).spearman)
        check(d.notna().all(), f'{ds}: {a} and {b} cover different LR pairs')
        diffs[ds] = d.to_numpy(float)
    boots = {}
    for ds, d in diffs.items():
        bm = d[rng.integers(len(d), size=(n_boot, len(d)))].mean(axis=1)
        boots[ds] = bm
        lo, hi = (float(v) for v in np.percentile(bm, [2.5, 97.5]))
        per[ds] = dict(delta=float(d.mean()), ci95=[lo, hi], label=label(lo, hi), pairs=int(len(d)),
                       pairs_positive=int((d > 0).sum()), pairs_negative=int((d < 0).sum()))
    pooled = None
    if len(diffs) == len(datasets):
        pm = np.mean([boots[ds] for ds in datasets], axis=0)
        lo, hi = (float(v) for v in np.percentile(pm, [2.5, 97.5]))
        pooled = dict(delta=float(np.mean([diffs[ds].mean() for ds in datasets])), ci95=[lo, hi], label=label(lo, hi),
                      datasets_positive=int(sum(diffs[ds].mean() > 0 for ds in datasets)))
    return dict(per_dataset=per, pooled=pooled if pooled else dict(label='undetermined',
                note='a condition is missing for at least one dataset'))


def load_tables(runs, ds):
    """condition -> per-LR table, for both levels."""
    root = Path(runs)/ds
    spot = {'paper_output': root/'paper_ref'/'paper_output_per_lr.csv',
            'commot_rerun': root/'commot_eval'/'commot_rerun_per_lr.csv',
            'receptor_only': root/'commot_eval'/'receptor_only_per_lr.csv',
            'ours_no_ppi': root/'ours'/'ours_no_ppi'/'per_lr.csv', 'ours_raw': root/'ours'/'ours_raw'/'per_lr.csv',
            'ours_sprime': root/'ours'/'ours_sprime'/'per_lr.csv'}
    clus = {'paper_output': root/'cluster_ref'/'paper_output_cluster_per_lr.csv'}
    clus.update({k: root/'cluster'/f'{k}.csv' for k in ['commot_rerun', 'receptor_only', 'ours_no_ppi', 'ours_raw',
                                                        'ours_sprime']})
    read = lambda d: {k: pd.read_csv(v) for k, v in d.items() if v.exists()}
    return dict(spot=read(spot), cluster=read(clus))


def summarise(args):
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    datasets = list(args.dataset)
    tabs = {ds: load_tables(args.runs, ds) for ds in datasets}
    status = {}
    for ds in datasets:
        status[ds] = {}
        for name in ['ours_no_ppi', 'ours_raw', 'ours_sprime']:
            f = Path(args.runs)/ds/'ours'/name/'case.json'
            if f.exists():
                j = json.loads(f.read_text())
                status[ds][name] = {k: j.get(k) for k in ['error', 'niter', 'cap_reached', 'entries', 'seconds',
                                                         'total_transport', 'rows']}
        f = Path(args.runs)/ds/'commot'/'summary.csv'
        if f.exists():
            row = pd.read_csv(f).iloc[0].to_dict()
            status[ds]['commot_rerun'] = {k: row.get(k) for k in ['niter', 'solves', 'solves_at_cap', 'solve_seconds']}
    metric = {lvl: {ds: {k: summary_row(v) for k, v in tabs[ds][lvl].items()} for ds in datasets}
              for lvl in ('spot', 'cluster')}
    by_level = lambda lvl: {ds: tabs[ds][lvl] for ds in datasets}
    decisions = {name: dict(a=a, b=b, level=lvl, **paired(by_level(lvl), a, b, datasets)) for name, a, b, lvl in DECISIONS}
    descriptive = {name: dict(a=a, b=b, level=lvl, **paired(by_level(lvl), a, b, datasets))
                   for name, a, b, lvl in DESCRIPTIVE}
    out.mkdir(parents=True)
    for lvl in ('spot', 'cluster'):
        rows = []
        for ds in datasets:
            for k, v in metric[lvl][ds].items():
                rows.append(dict(dataset=ds, condition=k, **v))
            if lvl == 'cluster':
                for k, v in NOTEBOOK_OTHERS[ds].items():
                    rows.append(dict(dataset=ds, condition=f'notebook_{k}', n=None, mean=v, median=None))
        pd.DataFrame(rows).to_csv(out/f'{lvl}_level.csv', index=False)
        for ds in datasets:
            if tabs[ds][lvl]:
                pd.concat([t.assign(condition=k) for k, t in tabs[ds][lvl].items()]).to_csv(
                    out/f'{ds}_{lvl}_per_lr.csv', index=False)
    write_json(out/'decisions.json', dict(created_utc=now(), plan='reports/sprime_paper_01/plan.md', datasets=datasets,
               n_boot=N_BOOT, seed=BOOT_SEED, pooled='equal-weight mean of the dataset means; LR pairs resampled within datasets',
               status=status, metric=metric, decisions=decisions, descriptive=descriptive,
               note='decisions C1-C5 (cluster level) and S1-S3 (spot level) are pre-registered; descriptive rows are not'))
    print(json.dumps({k: v['pooled'].get('label') for k, v in decisions.items()}, indent=2))


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    c = sub.add_parser('prepare-c')
    for k in ('input', 'zenodo-dir', 'work', 'output'):
        c.add_argument('--' + k, required=True)
    r = sub.add_parser('cluster-ref')
    for k in ('input', 'cluster-eval', 'zenodo-zip', 'output'):
        r.add_argument('--' + k, required=True)
    i = sub.add_parser('run-iso')
    for k in ('input', 'isoforms', 'combo-scores', 'zenodo-zip', 'output'):
        i.add_argument('--' + k, required=True)
    i.add_argument('--device', default='cpu'); i.add_argument('--nitermax', type=int, default=0, help='smoke only')
    i.add_argument('--smoke', action='store_true', help='canonical gate recorded, not enforced')
    e = sub.add_parser('eval-c')
    for k in ('input', 'cluster-eval', 'zenodo-zip', 'source', 'output'):
        e.add_argument('--' + k, required=True)
    g = sub.add_parser('regression')
    g.add_argument('--committed', required=True); g.add_argument('--condition', nargs='+', required=True)
    g.add_argument('--table', nargs='+', required=True); g.add_argument('--output', required=True)
    s = sub.add_parser('summarise')
    s.add_argument('--runs', required=True); s.add_argument('--output', required=True)
    s.add_argument('--dataset', nargs='+', default=list(DATASETS))
    return p


if __name__ == '__main__':
    a = parser().parse_args()
    if a.command == 'regression':
        check(len(a.condition) == len(a.table), '--condition and --table must have the same length')
    {'prepare-c': prepare_c, 'cluster-ref': cluster_ref, 'run-iso': run_iso, 'eval-c': eval_c,
     'regression': regression, 'summarise': summarise}[a.command](a)
