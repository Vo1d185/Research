"""PPIscreenML as the source of S, with our distance kernel unchanged
(reports/ppiscreen_01/plan.md).

PPIscreenML (Mischley et al., eLife 2026, doi 10.7554/elife.98179) is an XGBoost classifier over seven
features of an AlphaFold2 model of a protein pair: iPAE_1_4 (an AF2 confidence feature) plus avg_IF_atr,
avg_IF_rep, avg_IF_sol, avg_IF_elec (pyRosetta per-interface-residue energies), prop_IF_SS_sheet and
num_charged_AAs_IF. It outputs sigmoid(margin) in (0, 1), i.e. the same type of number as PLM-interact V12,
so the cost stays C = log(1 + d / r0) - log S.

Pipeline (the AlphaFold and pyRosetta steps are external):
  make-fasta  pairs.csv -> ColabFold FASTA files + manifest.csv (sequence SHA256, residue counts)
  [ColabFold] colabfold_batch --amber --num-models 5 ...   (outside this script)
  [their get_classification.py, needs pyRosetta] -> *_features.csv
  score       *_features.csv -> per-model and per-pair S (aggregate = max over the 5 models, their own rule)
  eval-*      the pre-registered screens, before any OT
  to-s        S table for the OT, with the pre-registered floor
  run-gene    gene-level OT on a prepare-b input, cost log(1 + d / r0) - beta * log S
  summarise   pre-registered decisions P1-P3 with a stratified bootstrap

Model code is not copied: the published weights (PPIScreenML_model.model) are loaded as they are and the
feature columns follow the published selection. check-model reproduces the repository's own published
scores from its own feature table before anything else runs.
"""
import argparse
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

# ------------------------------------------------------------------ pre-registered constants
R0_UM = 50.0                      # distance kernel, unchanged
SETTING = dict(eps=0.1, rho=10.0, nitermax=50000)   # as in sprime_paper_01
BETA = 1.0                        # coefficient of -log S in the cost; main analysis
S_FLOOR = 1e-3                    # PPIscreenML returns exactly 0 when a model has no interface
AGGREGATE = 'max'                 # over the 5 ColabFold models, the rule in their get_classification.py
REPRO_TOL = 1e-6                  # check-model gate
PUBLISHED_FEATURES = ['iPAE_1_4', 'avg_IF_atr', 'avg_IF_rep', 'avg_IF_sol', 'avg_IF_elec',
                      'prop_IF_SS_sheet', 'num_charged_AAs_IF']
PUBLISHED_INDEX = [4, 14, 15, 16, 17, 21, 28]      # columns_red_feats in their get_classification.py
N_BOOT, BOOT_SEED = 2000, 2000
DECISIONS = [('P1', 'ours_ppiscreen', 'commot_rerun', 'cluster'),
             ('P2', 'ours_ppiscreen', 'ours_raw', 'cluster'),
             ('P3', 'ours_ppiscreen', 'ours_no_ppi', 'cluster'),
             ('P4', 'ours_ppiscreen', 'commot_rerun', 'spot'),
             ('P5', 'ours_ppiscreen', 'ours_raw', 'spot'),
             ('P6', 'ours_ppiscreen', 'ours_no_ppi', 'spot')]


def check(ok, msg):
    if not ok:
        raise SystemExit(f'ERROR: {msg}')


def now():
    return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def sha_seq(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=1, default=str))


# ------------------------------------------------------------------ the published model
def load_booster(repo):
    """Published weights, loaded as they are. xgboost >= 3.1 refuses the old binary format: pin < 3.1."""
    import xgboost as xgb
    path = Path(repo)/'PPIscreenML'/'PPIScreenML_model.model'
    check(path.exists(), f'{path} not found; clone github.com/victoria-mischley/PPIScreenML')
    bst = xgb.Booster()
    try:
        bst.load_model(str(path))
    except Exception as e:                                   # pragma: no cover - version dependent
        raise SystemExit(f'ERROR: cannot load {path} with xgboost {xgb.__version__}: {e}\n'
                         '       the published weights are the old binary format; use xgboost < 3.1')
    return bst, xgb, digest(path)


def feature_matrix(features):
    """Their selection: columns_red_feats offset by one, i.e. these seven names."""
    missing = [c for c in PUBLISHED_FEATURES if c not in features.columns]
    check(not missing, f'feature table lacks {missing}')
    by_index = [features.columns[i + 1] for i in PUBLISHED_INDEX if i + 1 < features.shape[1]]
    check(by_index == PUBLISHED_FEATURES,
          f'column order changed: published indices give {by_index}, expected {PUBLISHED_FEATURES}')
    return features[PUBLISHED_FEATURES]


def model_scores(bst, xgb, features):
    """sigmoid of the margin, as in their get_scores(). Rows with any NaN feature are dropped by their
    script and the corresponding model is treated as having no interface (score 0)."""
    x = feature_matrix(features)
    keep = x.notna().all(axis=1).to_numpy()
    out = np.zeros(len(features))
    if keep.any():
        margin = bst.predict(xgb.DMatrix(x[keep].to_numpy(float)), output_margin=True)
        out[keep] = 1.0/(1.0 + np.exp(-margin))
    return out, keep


def check_model(args):
    bst, xgb, sha = load_booster(args.repo)
    feats = Path(args.repo)/'test_data'/'test_data_results'/'test_data_results_features.csv'
    pub = Path(args.repo)/'test_data'/'test_data_results'/'test_data_results_classification_results.csv'
    check(feats.exists() and pub.exists(), 'bundled test data not found in the clone')
    f, p = pd.read_csv(feats), pd.read_csv(pub)
    s, keep = model_scores(bst, xgb, f)
    got = pd.DataFrame(dict(File_name=f['File_name'], ours=s))
    m = got.merge(p, on='File_name', how='inner')
    check(len(m) == len(p), f'{len(m)} of {len(p)} published rows matched by File_name')
    worst = float(np.abs(m.ours - m.score).max())
    passed = worst <= REPRO_TOL
    write_json(args.output, dict(created_utc=now(), repo=str(args.repo), model_sha256=sha,
                                 xgboost=xgb.__version__, features=PUBLISHED_FEATURES, rows=int(len(m)),
                                 max_abs_diff=worst, tolerance=REPRO_TOL, passed=passed,
                                 published_score_range=[float(m.score.min()), float(m.score.max())]))
    print(f'check-model: {len(m)} rows, max|diff| = {worst:.2e} '
          f'({"passed" if passed else "FAILED"}), xgboost {xgb.__version__}', flush=True)
    check(passed, 'the published scores were not reproduced; stop')


# ------------------------------------------------------------------ folding jobs
def ecd_cut(seq, tm_peptide):
    """Residues before the transmembrane helix. tm_peptide is taken from the canonical entry; it is
    unchanged between the isoforms we contrast, so an exact search defines the cut."""
    i = seq.find(tm_peptide)
    check(i > 0, 'transmembrane peptide not found; give the full sequence instead of --ecd')
    return seq[:i]


def make_fasta(args):
    pairs = pd.read_csv(args.pairs, keep_default_na=False)
    need = {'pair_id', 'name_a', 'seq_a', 'name_b', 'seq_b'}
    check(need <= set(pairs.columns), f'{args.pairs} needs columns {sorted(need)}')
    check(pairs.pair_id.is_unique, 'pair_id must be unique')
    check(not pairs.pair_id.str.contains('_relaxed_').any(), 'pair_id must not contain "_relaxed_"')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for r in pairs.itertuples():
        a, b = r.seq_a, r.seq_b
        if args.ecd:
            if getattr(r, 'tm_peptide_a', ''):
                a = ecd_cut(a, r.tm_peptide_a)
            if getattr(r, 'tm_peptide_b', ''):
                b = ecd_cut(b, r.tm_peptide_b)
        n = len(a) + len(b)
        skip = n > args.max_residues
        if not skip:
            (out/f'{r.pair_id}.fasta').write_text(f'>{r.pair_id}\n{a}:{b}\n')
        rows.append(dict(pair_id=r.pair_id, name_a=r.name_a, name_b=r.name_b, len_a=len(a), len_b=len(b),
                         residues=n, sha_a=sha_seq(a), sha_b=sha_seq(b), ecd=bool(args.ecd),
                         written=not skip))
    man = pd.DataFrame(rows)
    man.to_csv(out/'manifest.csv', index=False)
    print(f'make-fasta: {int(man.written.sum())} of {len(man)} pairs written to {out}; '
          f'residues median {int(man.residues.median())}, max {int(man.residues.max())}, '
          f'skipped (> {args.max_residues}) {int((~man.written).sum())}', flush=True)


# ------------------------------------------------------------------ scoring
def score(args):
    bst, xgb, sha = load_booster(args.repo)
    feats = pd.concat([pd.read_csv(f) for f in args.features], ignore_index=True)
    check('File_name' in feats.columns, 'feature tables need a File_name column')
    # amendment_03: get_features.py features every *.pdb in its working directory, so an unrelaxed
    # model can reach the table. PPIscreenML is defined on AMBER-relaxed models; drop the rest here
    # rather than relying on the pair_id split to miss them silently.
    name = feats.File_name.astype(str)
    is_relaxed = name.str.contains('_relaxed_') & ~name.str.contains('_unrelaxed_')
    n_excluded = int((~is_relaxed).sum())
    feats = feats[is_relaxed].reset_index(drop=True)
    check(len(feats) > 0, 'no relaxed model in the feature tables')
    s, keep = model_scores(bst, xgb, feats)
    per_model = pd.DataFrame(dict(File_name=feats.File_name, score=s, has_interface=keep))
    per_model['pair_id'] = per_model.File_name.str.split('_relaxed_').str[0]
    agg = per_model.groupby('pair_id').score
    per_pair = pd.DataFrame(dict(score_max=agg.max(), score_mean=agg.mean(), score_median=agg.median(),
                                 n_models=agg.size())).reset_index()
    man = pd.read_csv(args.manifest)
    per_pair = man[['pair_id']].merge(per_pair, on='pair_id', how='left')
    per_pair['n_models'] = per_pair.n_models.fillna(0).astype(int)
    for c in ('score_max', 'score_mean', 'score_median'):
        per_pair[c] = per_pair[c].fillna(0.0)      # no model with an interface -> 0, their own rule
    per_pair['score'] = per_pair[f'score_{AGGREGATE}']
    over = per_pair[per_pair.n_models > 5].pair_id.tolist()
    check(not over, f'more than 5 relaxed models for {over[:5]}; check the staging directory')
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    per_pair.to_csv(out, index=False)
    per_model.to_csv(out.with_name(out.stem + '_per_model.csv'), index=False)
    write_json(out.with_name(out.stem + '_report.json'), dict(
        created_utc=now(), model_sha256=sha, xgboost=xgb.__version__, aggregate=AGGREGATE,
        features=PUBLISHED_FEATURES, manifest=str(args.manifest), manifest_sha256=digest(args.manifest),
        pairs=int(len(per_pair)), models=int(len(per_model)),
        models_excluded_not_relaxed=n_excluded,
        pairs_without_models=int((per_pair.n_models == 0).sum()),
        models_without_interface=int((~per_model.has_interface).sum()),
        score=dict(min=float(per_pair.score.min()), max=float(per_pair.score.max()),
                   median=float(per_pair.score.median()),
                   zeros=int((per_pair.score == 0).sum()))))
    print(f'score: {len(per_pair)} pairs from {len(per_model)} models; '
          f'{int((per_pair.n_models < 5).sum())} pairs with fewer than 5 models, '
          f'{int((per_pair.score == 0).sum())} pairs at exactly 0', flush=True)


# ------------------------------------------------------------------ pre-registered screens
def binom_p(k, n, p=0.5):
    """One-sided P(X >= k), exact, no SciPy."""
    from math import comb
    return float(sum(comb(n, i)*p**i*(1 - p)**(n - i) for i in range(k, n + 1)))


def eval_fgfr(args):
    s = pd.read_csv(args.scores).set_index('pair_id').score
    con = pd.read_csv(args.contrasts)
    need = {'contrast_id', 'pair_binds', 'pair_other'}
    check(need <= set(con.columns), f'{args.contrasts} needs {sorted(need)}')
    missing = sorted(p for p in set(con.pair_binds) | set(con.pair_other) if p not in s.index)
    check(not missing, f'no score for {missing[:5]}')
    d = s.reindex(con.pair_binds).to_numpy() - s.reindex(con.pair_other).to_numpy()
    k, n = int((d > 0).sum()), len(d)
    res = dict(created_utc=now(), contrasts=int(n), correct_order=k, ties=int((d == 0).sum()),
               chance=0.5, binomial_p_one_sided=binom_p(k, n),
               delta=dict(median=float(np.median(d)), median_abs=float(np.median(np.abs(d))),
                          min=float(d.min()), max=float(d.max())),
               per_contrast=[dict(contrast_id=c, s_binds=float(a), s_other=float(b), delta=float(a - b))
                             for c, a, b in zip(con.contrast_id, s.reindex(con.pair_binds),
                                                s.reindex(con.pair_other))],
               gate=dict(min_correct=args.min_correct, min_median_abs_delta=args.min_delta))
    res['passed'] = bool(k >= args.min_correct and res['delta']['median_abs'] >= args.min_delta)
    write_json(args.output, res)
    print(f'eval-fgfr: correct order {k}/{n} (chance {n/2:.0f}), one-sided p = {res["binomial_p_one_sided"]:.3f}, '
          f'median |delta S| = {res["delta"]["median_abs"]:.3f} -> '
          f'{"passed" if res["passed"] else "not passed"}', flush=True)


def eval_rank(args):
    """hit@1 over contrasts: each contrast ranks the isoforms of one gene for one partner."""
    s = pd.read_csv(args.scores).set_index('pair_id').score
    con = pd.read_csv(args.contrasts)
    need = {'contrast_id', 'pair_id', 'is_reference'}
    check(need <= set(con.columns), f'{args.contrasts} needs {sorted(need)}')
    con = con[con.pair_id.isin(s.index)].copy()
    con['score'] = s.reindex(con.pair_id).to_numpy()
    rng = np.random.default_rng(BOOT_SEED)
    hits, chance, ks, rows = [], [], [], []
    for cid, g in con.groupby('contrast_id'):
        if g.is_reference.sum() != 1 or len(g) < 2:
            continue
        top = g.score.max()
        tied = g[g.score == top]
        hit = float(tied.is_reference.sum())/len(tied)       # ties split, no order advantage
        hits.append(hit); chance.append(1.0/len(g)); ks.append(len(g))
        rows.append(dict(contrast_id=cid, k=len(g), hit=hit, top_score=float(top),
                         reference_score=float(g.score[g.is_reference.astype(bool)].iloc[0]),
                         spread=float(g.score.max() - g.score.min())))
    hits, chance = np.array(hits), np.array(chance)
    n = len(hits)
    check(n > 0, 'no usable contrast')
    boot = np.array([hits[rng.integers(0, n, n)].mean() for _ in range(N_BOOT)])
    res = dict(created_utc=now(), contrasts=n, k=dict(median=float(np.median(ks)), min=int(min(ks)),
               max=int(max(ks))), hit_at_1=float(hits.mean()),
               ci95=[float(np.quantile(boot, .025)), float(np.quantile(boot, .975))],
               chance=float(chance.mean()), median_spread=float(np.median([r['spread'] for r in rows])),
               baseline=dict(longest=args.longest_baseline, canonical=args.canonical_baseline),
               gate=dict(min_hit_at_1=args.min_hit), per_contrast=rows)
    res['passed'] = bool(res['ci95'][0] > args.min_hit)
    write_json(args.output, res)
    print(f'eval-rank: {n} contrasts, hit@1 = {res["hit_at_1"]:.3f} '
          f'[{res["ci95"][0]:.3f}, {res["ci95"][1]:.3f}], chance {res["chance"]:.3f}, '
          f'gate > {args.min_hit} -> {"passed" if res["passed"] else "not passed"}', flush=True)


def eval_lr(args):
    """LR pairs against non-LR pairs: AUROC, and the top-5 hit rate of each ligand over its receptor pool."""
    s = pd.read_csv(args.scores).set_index('pair_id').score
    lab = pd.read_csv(args.labels)
    need = {'pair_id', 'ligand', 'label'}
    check(need <= set(lab.columns), f'{args.labels} needs {sorted(need)}')
    lab = lab[lab.pair_id.isin(s.index)].copy()
    lab['score'] = s.reindex(lab.pair_id).to_numpy()
    pos, neg = lab.score[lab.label == 1].to_numpy(), lab.score[lab.label == 0].to_numpy()
    check(len(pos) and len(neg), 'need both labels')
    order = np.argsort(np.concatenate([pos, neg]), kind='mergesort')
    ranks = np.empty(len(order)); ranks[order] = np.arange(1, len(order) + 1)
    vals = np.concatenate([pos, neg])
    for v in np.unique(vals):                                 # average ranks over ties
        m = vals == v
        ranks[m] = ranks[m].mean()
    auroc = float((ranks[:len(pos)].sum() - len(pos)*(len(pos) + 1)/2)/(len(pos)*len(neg)))
    top5 = []
    for lig, g in lab.groupby('ligand'):
        if g.label.sum() == 0 or len(g) < 5:
            continue
        top5.append(float(g.sort_values('score', ascending=False).head(5).label.max()))
    res = dict(created_utc=now(), positives=int(len(pos)), negatives=int(len(neg)), auroc=auroc,
               top5_hit_rate=float(np.mean(top5)) if top5 else None, ligands_ranked=len(top5),
               reference=dict(v12_auroc=args.v12_auroc, v12_top5=args.v12_top5),
               gate=dict(min_auroc=args.v12_auroc, min_top5=args.v12_top5))
    res['passed'] = bool(auroc >= args.v12_auroc and (res['top5_hit_rate'] or 0) >= args.v12_top5)
    write_json(args.output, res)
    print(f'eval-lr: AUROC {auroc:.3f} (V12 {args.v12_auroc}), top-5 hit rate '
          f'{res["top5_hit_rate"]} (V12 {args.v12_top5}) -> '
          f'{"passed" if res["passed"] else "not passed"}', flush=True)


# ------------------------------------------------------------------ S for the OT
def to_s(args):
    """Gene-level S table for the OT. The floor is pre-registered: PPIscreenML returns exactly 0 when no
    model has an interface, and -log 0 is not a cost."""
    sc = pd.read_csv(args.scores)
    pairs = pd.read_csv(args.pairs)
    need = {'pair_id', 'ligand', 'receptor'}
    check(need <= set(pairs.columns), f'{args.pairs} needs {sorted(need)}')
    t = pairs.merge(sc[['pair_id', 'score']], on='pair_id', how='left')
    n_missing = int(t.score.isna().sum())
    med = float(t.score.median()) if t.score.notna().any() else np.nan
    t['imputed'] = t.score.isna()
    t['score'] = t.score.fillna(med)                       # Exp2 rule for pairs without a score
    t['s'] = t.score.clip(lower=args.floor)
    report = dict(created_utc=now(), scores=str(args.scores), scores_sha256=digest(args.scores),
                  floor=args.floor, aggregate=AGGREGATE, pairs=int(len(t)), imputed=n_missing,
                  imputed_with_median=med, floored=int((t.score < args.floor).sum()),
                  s=dict(min=float(t.s.min()), max=float(t.s.max()), median=float(t.s.median())),
                  log_s_sd=float(np.std(np.log(t.s))))
    if args.reference:
        ref = pd.read_csv(args.reference)
        check({'ligand', 'receptor', 's'} <= set(ref.columns), '--reference needs ligand,receptor,s')
        j = t.merge(ref.rename(columns=dict(s='s_ref')), on=['ligand', 'receptor'], how='inner')
        sd_ref = float(np.std(np.log(j.s_ref))) if len(j) else np.nan
        sd_new = float(np.std(np.log(j.s))) if len(j) else np.nan
        report['reference'] = dict(path=str(args.reference), pairs=int(len(j)), log_s_sd_reference=sd_ref,
                                   log_s_sd_new=sd_new,
                                   beta_matching_spread=(sd_ref/sd_new) if sd_new else None,
                                   spearman=float(j.s.corr(j.s_ref, method='spearman')) if len(j) > 2 else None)
    out = Path(args.output)
    t[['ligand', 'receptor', 's', 'score', 'imputed']].to_csv(out, index=False)
    write_json(out.with_name(out.stem + '_report.json'), report)
    print(f'to-s: {len(t)} pairs, {n_missing} imputed, {report["floored"]} floored at {args.floor}, '
          f'sd(log S) = {report["log_s_sd"]:.2f}'
          + (f', reference sd {report["reference"]["log_s_sd_reference"]:.2f}, '
             f'beta matching spread {report["reference"]["beta_matching_spread"]:.2f}'
             if args.reference and report['reference']['pairs'] else ''), flush=True)


# ------------------------------------------------------------------ the OT run (gene level)
def run_gene(args):
    """Same solver and settings as sprime_paper_01, gene level, cost log(1 + d / r0) - beta * log S."""
    import exp2x
    import plans
    import stage2
    import stage2_s as ss
    out = Path(args.output)/args.case
    if (out/'case.json').exists():
        print(f'{out} done; skipped', flush=True)
        return
    out.mkdir(parents=True, exist_ok=True)
    prep, cfg, x, spatial, lr, ligands, receptors, a0, b0, edges = exp2x.load_input(args.input)
    check(cfg.get('line') == 'B' and (lr.type == 'diffusion').all(), 'run-gene needs a prepare-b input')
    _, z, _ = exp2x.load_paper_eval(args.input)
    items = exp2x.paper_items(lr, prep['paper']['species'], args.zenodo_zip)
    tab = pd.read_csv(args.scores).set_index(['ligand', 'receptor']).s
    s = tab.reindex(pd.MultiIndex.from_arrays([lr.ligand, lr.receptor])).to_numpy()
    check(np.isfinite(s).all() and (s > 0).all(), f'{args.scores} must cover every LR pair with S > 0')
    n = len(x)
    lig_m, rec_m = sorted(lr.ligand.unique()), sorted(lr.receptor.unique())
    a, b = x[lig_m].to_numpy().T.reshape(-1), x[rec_m].to_numpy().T.reshape(-1)
    lr_case = lr[['ligand', 'receptor', 'type']].reset_index(drop=True)
    row, col, c0, d, p = stage2.build_sparse_cost(lr_case, lig_m, rec_m, a, b, n, edges, R0_UM)
    c = c0 - args.beta*np.log(s)[p]
    nitermax = args.nitermax or SETTING['nitermax']
    start, error = time.time(), ''
    try:
        T, info = ss.solve(row, col, c, a, b, dict(eps=SETTING['eps'], rho=SETTING['rho']), nitermax, args.device)
    except ValueError as e:
        T, info, error = None, {}, str(e)
    seconds = time.time() - start
    if T is not None:
        plan = dict(sparse=True, ligands=np.asarray(lig_m, str), receptors=np.asarray(rec_m, str),
                    row=row, col=col, T=T)
        per_pair, _ = plans.received_signal(plan, lr_case, n)
        exp2x.paper_metric(per_pair, z['E'], z['genes'], items).to_csv(out/'per_lr.csv', index=False)
        np.savez_compressed(out/'signal.npz', ligand=lr.ligand.to_numpy(str),
                            receptor=lr.receptor.to_numpy(str),
                            signal=np.vstack([per_pair[(l, r)] for l, r in zip(lr.ligand, lr.receptor)]))
    write_json(out/'case.json', dict(case=args.case, score_source='PPIscreenML (gene level)', beta=args.beta,
               floor=S_FLOOR, aggregate=AGGREGATE, dataset=prep['dataset'], device=args.device,
               eps=SETTING['eps'], rho=SETTING['rho'], nitermax=nitermax, r0_um=R0_UM,
               cutoff_um=cfg['diffusion_cutoff_um'], rows=int(len(lr)), entries=int(len(c)),
               seconds=round(seconds, 1), error=error, niter=info.get('niter'),
               cap_reached=info.get('cap_reached'), scores=str(args.scores),
               scores_sha256=digest(args.scores),
               total_transport=float(T.sum()) if T is not None else None,
               s=dict(min=float(s.min()), max=float(s.max()), rows=int(len(s)))))
    print(f'{now()} {prep["dataset"]}/{args.case}: {len(lr)} rows, {len(c):,} entries, {seconds:.0f}s',
          flush=True)


# ------------------------------------------------------------------ decisions
def summary_row(t):
    return dict(n=int(len(t)), mean=float(t.spearman.mean()), median=float(t.spearman.median()))


def paired(tables, a, b, datasets, seed=BOOT_SEED, n_boot=N_BOOT):
    """Per dataset: mean of the per-LR differences (a - b) and a bootstrap interval over LR pairs.
    Pooled: equal-weight mean of the dataset means, LR pairs resampled within every dataset."""
    rng = np.random.default_rng(seed)
    per, diffs = {}, {}
    for ds in datasets:
        ta, tb = tables[ds].get(a), tables[ds].get(b)
        if ta is None or tb is None:
            continue
        d = (ta.set_index(['ligand', 'receptor']).spearman - tb.set_index(['ligand', 'receptor']).spearman)
        check(d.notna().all(), f'{ds}: {a} and {b} cover different LR pairs')
        diffs[ds] = d.to_numpy()
        boot = np.array([d.to_numpy()[rng.integers(0, len(d), len(d))].mean() for _ in range(n_boot)])
        per[ds] = dict(n=int(len(d)), mean=float(d.mean()),
                       ci95=[float(np.quantile(boot, .025)), float(np.quantile(boot, .975))])
    if not diffs:
        return dict(per_dataset={}, pooled={})
    rng = np.random.default_rng(seed)
    boot = np.array([np.mean([diffs[ds][rng.integers(0, len(diffs[ds]), len(diffs[ds]))].mean()
                              for ds in diffs]) for _ in range(n_boot)])
    lo, hi = float(np.quantile(boot, .025)), float(np.quantile(boot, .975))
    return dict(per_dataset=per, pooled=dict(mean=float(np.mean([diffs[ds].mean() for ds in diffs])),
                ci95=[lo, hi], label='improved' if lo > 0 else 'worse' if hi < 0 else 'uncertain',
                datasets=list(diffs)))


def load_tables(runs, ds, conditions):
    root = Path(runs)/ds
    spot = {k: root/'ours'/k/'per_lr.csv' for k in conditions}
    spot['commot_rerun'] = root/'commot_eval'/'commot_rerun_per_lr.csv'
    clus = {k: root/'cluster'/f'{k}.csv' for k in list(conditions) + ['commot_rerun']}
    read = lambda d: {k: pd.read_csv(v) for k, v in d.items() if v.exists()}
    return dict(spot=read(spot), cluster=read(clus))


def summarise(args):
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    datasets, conds = list(args.dataset), list(args.condition)
    tabs = {ds: load_tables(args.runs, ds, conds) for ds in datasets}
    metric = {lvl: {ds: {k: summary_row(v) for k, v in tabs[ds][lvl].items()} for ds in datasets}
              for lvl in ('spot', 'cluster')}
    by_level = lambda lvl: {ds: tabs[ds][lvl] for ds in datasets}
    decisions = {name: dict(a=a, b=b, level=lvl, **paired(by_level(lvl), a, b, datasets))
                 for name, a, b, lvl in DECISIONS}
    out.mkdir(parents=True)
    for lvl in ('spot', 'cluster'):
        rows = [dict(dataset=ds, condition=k, **v) for ds in datasets for k, v in metric[lvl][ds].items()]
        pd.DataFrame(rows).to_csv(out/f'{lvl}_level.csv', index=False)
    write_json(out/'decisions.json', dict(created_utc=now(), plan='reports/ppiscreen_01/plan.md',
               datasets=datasets, conditions=conds, n_boot=N_BOOT, seed=BOOT_SEED, metric=metric,
               decisions=decisions,
               note='P1-P6 are pre-registered; they are read only if the screens in section 4 passed'))
    print(json.dumps({k: v['pooled'].get('label') for k, v in decisions.items()}), flush=True)


# ------------------------------------------------------------------ CLI
def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)

    c = sub.add_parser('check-model')
    c.add_argument('--repo', required=True); c.add_argument('--output', required=True)

    m = sub.add_parser('make-fasta')
    m.add_argument('--pairs', required=True); m.add_argument('--output', required=True)
    m.add_argument('--ecd', action='store_true'); m.add_argument('--max-residues', type=int, default=2000)

    s = sub.add_parser('score')
    s.add_argument('--features', nargs='+', required=True); s.add_argument('--repo', required=True)
    s.add_argument('--manifest', required=True); s.add_argument('--output', required=True)

    f = sub.add_parser('eval-fgfr')
    for k in ('scores', 'contrasts', 'output'):
        f.add_argument('--' + k, required=True)
    f.add_argument('--min-correct', type=int, default=8); f.add_argument('--min-delta', type=float, default=0.10)

    r = sub.add_parser('eval-rank')
    for k in ('scores', 'contrasts', 'output'):
        r.add_argument('--' + k, required=True)
    r.add_argument('--min-hit', type=float, default=0.384)
    r.add_argument('--longest-baseline', type=float, default=0.384)
    r.add_argument('--canonical-baseline', type=float, default=0.336)

    l = sub.add_parser('eval-lr')
    for k in ('scores', 'labels', 'output'):
        l.add_argument('--' + k, required=True)
    l.add_argument('--v12-auroc', type=float, default=0.825); l.add_argument('--v12-top5', type=float, default=0.463)

    t = sub.add_parser('to-s')
    for k in ('scores', 'pairs', 'output'):
        t.add_argument('--' + k, required=True)
    t.add_argument('--floor', type=float, default=S_FLOOR); t.add_argument('--reference', default='')

    g = sub.add_parser('run-gene')
    for k in ('input', 'scores', 'zenodo-zip', 'output'):
        g.add_argument('--' + k, required=True)
    g.add_argument('--case', default='ours_ppiscreen'); g.add_argument('--beta', type=float, default=BETA)
    g.add_argument('--device', default='cpu'); g.add_argument('--nitermax', type=int, default=0)

    u = sub.add_parser('summarise')
    u.add_argument('--runs', required=True); u.add_argument('--output', required=True)
    u.add_argument('--dataset', nargs='+', required=True)
    u.add_argument('--condition', nargs='+',
                   default=['ours_ppiscreen', 'ours_raw', 'ours_no_ppi'])
    return p


if __name__ == '__main__':
    a = parser().parse_args()
    {'check-model': check_model, 'make-fasta': make_fasta, 'score': score, 'eval-fgfr': eval_fgfr,
     'eval-rank': eval_rank, 'eval-lr': eval_lr, 'to-s': to_s, 'run-gene': run_gene,
     'summarise': summarise}[a.command](a)
