"""Tests of sprime_paper.py (reports/sprime_paper_01/plan.md). Environment: commot-research.
  python -m unittest test_sprime_paper
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

import numpy as np
import pandas as pd

import sprime_paper as sp


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def notebook_cluster_metric(signal, labels, genes, pvals, scores, items):
    """Literal transcription of cluster_tg_ranking_analysis (cluster-level notebook, cell 5), on arrays."""
    from scipy.stats import spearmanr
    clusters = np.sort(list(set(labels)))
    cells = np.asarray(labels)
    # the notebook reads names/pvals/scores per cluster in rank order; any fixed order gives the same lookups
    names = {c: list(genes) for c in clusters}
    pmat, smat = pvals, scores
    c_list = []
    nlr = len(items)
    all_signal = np.empty([nlr, len(clusters)])
    all_target = np.empty([nlr, len(clusters)])
    for k, cl in enumerate(clusters):
        idx = np.where(cells == cl)[0]
        for i, (lig, rec, targets) in enumerate(items):
            all_signal[i, k] = np.nan_to_num(signal[(lig, rec)][idx].mean())
            ntg, act = 0, 0.0
            for g in targets:
                if g not in names[cl]:
                    continue
                j = names[cl].index(g)
                ntg += 1
                if pmat[j, k] <= 5e-2 and smat[j, k] > 0:
                    act += 1
            with np.errstate(all='ignore'):
                all_target[i, k] = np.nan_to_num(np.float64(act) / ntg)
    for i in range(nlr):
        with np.errstate(all='ignore'):
            c = spearmanr(all_signal[i], all_target[i])[0]
        c_list.append(float(np.nan_to_num(c)))
    return c_list


class TestClusterMetric(unittest.TestCase):
    def test_matches_notebook(self):
        rng = np.random.default_rng(5)
        n, genes = 60, [f'G{i}' for i in range(20)]
        labels = np.array([f'{k}' for k in rng.integers(0, 6, n)])
        clusters = np.sort(np.unique(labels))
        pv = rng.uniform(0, 0.12, (len(genes), len(clusters)))
        sc = rng.normal(size=(len(genes), len(clusters)))
        sig = {('L1', 'R1'): rng.random(n), ('L2', 'R2_R3'): rng.random(n) * (rng.random(n) > 0.5),
               ('L3', 'R1'): np.zeros(n), ('L4', 'R4'): rng.random(n)}
        items = [('L1', 'R1', ['G1', 'G2', 'G2', 'G19', 'NOT_HVG']),       # duplicate and non-HVG target
                 ('L2', 'R2_R3', ['G3', 'G4', 'G5']),
                 ('L3', 'R1', ['G1', 'G2']),                                # zero signal -> 0
                 ('L4', 'R4', ['NOT_HVG'])]                                 # no HVG target -> 0
        ours = sp.cluster_metric(sig, labels, clusters, genes, pv, sc, items)
        ref = notebook_cluster_metric(sig, labels, genes, pv, sc, items)
        self.assertTrue(np.allclose(ours.spearman.to_numpy(), ref, atol=1e-12))
        self.assertEqual(ours.n_targets_hvg.tolist(), [4, 3, 2, 0])
        self.assertEqual(ours.spearman.iloc[2], 0.0)
        self.assertEqual(ours.spearman.iloc[3], 0.0)

    def test_keep_expressed(self):
        lr = pd.DataFrame(dict(ligand=['A', 'A_B', 'C'], receptor=['X', 'X', 'Y_Z']))
        frac = dict(A=0.5, B=0.1, C=0.3, X=0.2, Y=0.099, Z=0.9)
        self.assertEqual(sp.keep_expressed(lr, frac).tolist(), [True, True, False])  # exactly 10% kept; 9.9% dropped

    def test_de_scale_invariant(self):
        rng = np.random.default_rng(1)
        counts = rng.poisson(2.0, (80, 15)).astype(float)
        labels = np.array([str(k) for k in rng.integers(0, 4, 80)])
        genes = [f'g{i}' for i in range(15)]
        c1, p1, s1 = sp.de_tables(counts, genes, labels)
        c2, p2, s2 = sp.de_tables(np.log1p(counts), genes, labels)
        self.assertEqual(list(c1), list(c2))
        self.assertTrue(np.allclose(p1, p2) and np.allclose(s1, s2))


class TestPaired(unittest.TestCase):
    def tables(self, shift):
        mk = lambda v: pd.DataFrame(dict(ligand=list('abcd'), receptor=list('wxyz'), spearman=v))
        return {'x': mk([0.1, 0.2, 0.3, 0.4]), 'y': mk(np.array([0.1, 0.2, 0.3, 0.4]) + shift)}

    def test_pooled_and_labels(self):
        t = {'d1': self.tables(0.1), 'd2': self.tables(0.3), 'd3': self.tables(0.2)}
        r = sp.paired(t, 'y', 'x', ['d1', 'd2', 'd3'])
        self.assertAlmostEqual(r['pooled']['delta'], 0.2)                  # equal-weight mean of dataset means
        self.assertEqual(r['pooled']['label'], 'improved')
        self.assertEqual(r['per_dataset']['d2']['label'], 'improved')
        r = sp.paired(t, 'x', 'y', ['d1', 'd2', 'd3'])
        self.assertEqual(r['pooled']['label'], 'worse')
        del t['d3']['y']
        self.assertEqual(sp.paired(t, 'y', 'x', ['d1', 'd2', 'd3'])['pooled']['label'], 'undetermined')

    def test_decision_names(self):
        conds = set(sp.CONDITIONS) | {'receptor_only'}
        for name, a, b, lvl in sp.DECISIONS + sp.DESCRIPTIVE:
            self.assertIn(a, conds); self.assertIn(b, conds); self.assertIn(lvl, ('spot', 'cluster'))
        self.assertEqual(len({d[0] for d in sp.DECISIONS}), 8)

    def test_regression_gate(self):
        tmp = Path(tempfile.mkdtemp())
        base = pd.DataFrame(dict(ligand=['a', 'b'], receptor=['x', 'y'], spearman=[0.2, 0.3]))
        pd.concat([base.assign(condition='ours_no_ppi'), base.assign(condition='commot_rerun')]).to_csv(tmp/'c.csv', index=False)
        base.assign(spearman=[0.20004, 0.3]).to_csv(tmp/'new.csv', index=False)     # mean 2e-5, max 4e-5
        sp.regression(argparse.Namespace(committed=str(tmp/'c.csv'), condition=['ours_no_ppi'], table=[str(tmp/'new.csv')],
                                         output=str(tmp/'g.json')))
        self.assertTrue(json.loads((tmp/'g.json').read_text())['passed'])
        base.assign(spearman=[0.2003, 0.3]).to_csv(tmp/'bad.csv', index=False)      # mean 1.5e-4 > 5e-5
        with self.assertRaises(Exception):
            sp.regression(argparse.Namespace(committed=str(tmp/'c.csv'), condition=['ours_no_ppi'],
                                             table=[str(tmp/'bad.csv')], output=str(tmp/'g2.json')))


def toy_b(tmp):
    """B-line style toy input (16 spots, 5 diffusion pairs) with paper_eval.npz, scores and a mini Zenodo zip."""
    import test_stage2_s as ts
    tmp = Path(tmp)
    inp = ts.toy(tmp)
    lr = pd.read_csv(inp/'lr.csv').assign(type='diffusion')
    lr.to_csv(inp/'lr.csv', index=False)
    (inp/'config.json').write_text(json.dumps(dict(eps=0.1, rho=10.0, diffusion_cutoff_um=200.0, nitermax=5000,
                                                   stopthr=1e-9, line='B', contact_rule='none')))
    spots = pd.read_csv(inp/'spatial.csv', index_col=0).index
    rng = np.random.default_rng(2)
    genes = [f'G{i}' for i in range(1, 13)]
    cl = np.arange(len(spots)) % 4                                   # clusters c0..c3 of the end-to-end test
    E = rng.random((len(spots), 12)) + np.outer(cl, np.r_[np.arange(6), -np.arange(6)]) * 2.0
    np.savez_compressed(inp/'paper_eval.npz', E=E.astype(np.float32), genes=np.asarray(genes, str),
                        spots=np.asarray(spots, str), paper_signal=rng.random((5, len(spots))),
                        ligand=lr.ligand.to_numpy(str), receptor=lr.receptor.to_numpy(str))
    files = ['expression.csv', 'spatial.csv', 'lr.csv', 'entities.csv', 'config.json']
    prep = dict(status='complete', neighbour_spacing_um=100.0, dataset='seqfish', line='B', species='mouse',
                paper=dict(species='mouse'), paper_eval=dict(sha256=sha(inp/'paper_eval.npz')),
                prepared_sha256={f: sha(inp/f) for f in files})
    (inp/'preparation.json').write_text(json.dumps(prep))
    designs = pd.read_csv(tmp/'designs.csv').assign(type='diffusion')
    designs.to_csv(tmp/'designs.csv', index=False)
    (tmp/'designs.csv.json').write_text(json.dumps(dict(input_sha256={'lr.csv': sha(inp/'lr.csv')})))
    ppi = pd.read_csv(tmp/'ppi.csv').assign(type='diffusion')
    ppi.to_csv(tmp/'ppi.csv', index=False)
    base = 'downstream_gene_correlation/scseqcomm/data/'
    tg = 'TF_TG_TRRUSTv2_RegNetwork_High_mouse'
    with zipfile.ZipFile(tmp/'dgc.zip', 'w') as z:
        z.writestr(f'{base}TF_PPR_REACTOME_mouse.csv', pd.DataFrame(dict(receptor=['X', 'Y', 'Z', 'X'], tf=['T1', 'T2', 'T3', 'T2'],
                   tf_PPR=[0.1, 0.01, 1e-6, 0.2])).to_csv())
        z.writestr(f'{base}TF_list-{tg}.txt', pd.DataFrame(dict(x=['T1', 'T2'])).to_csv(index=False))
        z.writestr(f'{base}{tg}/T1.csv', pd.DataFrame(dict(x=['G1', 'G2', 'G3'])).to_csv(index=False))
        z.writestr(f'{base}{tg}/T2.csv', pd.DataFrame(dict(x=['G3', 'G4', 'G5', 'G6'])).to_csv(index=False))
    pm = pd.read_csv(tmp/'pmap.csv').assign(lr_symbol=['A', 'X', 'Y', 'C', 'Z'])
    pm.to_csv(tmp/'pmap_sym.csv', index=False)
    return inp


def single_isoform_folder(folder, genes):
    folder = Path(folder); folder.mkdir()
    iso = pd.DataFrame(dict(gene=genes, accession=[f'P{g}' for g in genes], isoform_id=[f'P{g}' for g in genes],
                            is_canonical=True, isoform_name='', status='no_alternative_products', length=10))
    iso.to_csv(folder/'isoforms.csv', index=False)
    (folder/'sequences.fasta').write_text(''.join(f'>{i}\nMK\n' for i in iso.isoform_id))
    (folder/'fetch.json').write_text(json.dumps(dict(status='complete', uniprot_release='toy',
        isoforms_csv_sha256=sha(folder/'isoforms.csv'), sequences_fasta_sha256=sha(folder/'sequences.fasta'))))
    return iso


def combo_folder(folder, inp, iso_folder, seed):
    import sprime_ot as so
    import stage2_ppi as stp
    iso, _, _ = so.load_isoforms(iso_folder)
    lr, subunits, _ = stp.panel([inp])
    canon = dict(zip(iso[iso.is_canonical].gene, iso[iso.is_canonical].isoform_id))
    members = so.members_table(sorted(set(lr.ligand) | set(lr.receptor)), subunits, iso)
    combos = so.combo_table(lr, members, subunits, canon)
    keys = sorted({k for s in combos['keys'] if s for k in s.split(';')})
    cs = so.combo_scores(combos, pd.Series(np.random.default_rng(seed).uniform(0.05, 0.95, len(keys)), index=keys))
    folder = Path(folder); folder.mkdir()
    cs.to_csv(folder/'combo_scores.csv', index=False)
    (folder/'score_report.json').write_text(json.dumps(dict(combo_scores_sha256=sha(folder/'combo_scores.csv'),
                                                            canonical_gate=dict(passed=True))))
    return folder/'combo_scores.csv'


class TestEndToEnd(unittest.TestCase):
    def test_pipeline(self):
        import exp2x
        import test_sprime_ot as tso
        tmp = Path(tempfile.mkdtemp())
        inp = toy_b(tmp)
        zipf = str(tmp/'dgc.zip')
        common = dict(input=str(inp), designs=str(tmp/'designs.csv'), ppi_scores=str(tmp/'ppi.csv'),
                      protein_map=str(tmp/'pmap_sym.csv'), zenodo_zip=zipf, device='cpu', nitermax=0)
        exp2x.run_b(argparse.Namespace(**common, output=str(tmp/'runs'), case=['ours_no_ppi']))
        # 1. every entity has one isoform -> S' = 1 everywhere -> identical to exp2x run-b ours_no_ppi
        single_isoform_folder(tmp/'iso1', ['A', 'B', 'C', 'X', 'Y', 'Z'])
        c1 = combo_folder(tmp/'sc1', inp, tmp/'iso1', 0)
        sp.run_iso(argparse.Namespace(input=str(inp), isoforms=str(tmp/'iso1'), combo_scores=str(c1), zenodo_zip=zipf,
                                      output=str(tmp/'one'), device='cpu', nitermax=0, smoke=False))
        a = np.load(tmp/'runs'/'ours_no_ppi'/'signal.npz')['signal']
        b = np.load(tmp/'one'/'ours_sprime'/'signal.npz')['signal']
        self.assertLess(float(np.abs(a - b).max()), 1e-12)
        pa = pd.read_csv(tmp/'runs'/'ours_no_ppi'/'per_lr.csv'); pb = pd.read_csv(tmp/'one'/'ours_sprime'/'per_lr.csv')
        self.assertTrue(np.allclose(pa.spearman, pb.spearman, atol=1e-12))
        # 2. isoforms: A 2, X 3 -> 6 + 2 + 3 + 1 + 1 rows; signal sums to the member transport
        tso.toy_isoform_folder(tmp/'iso')
        c2 = combo_folder(tmp/'sc2', inp, tmp/'iso', 3)
        sp.run_iso(argparse.Namespace(input=str(inp), isoforms=str(tmp/'iso'), combo_scores=str(c2), zenodo_zip=zipf,
                                      output=str(tmp/'iso_run'), device='cpu', nitermax=0, smoke=False))
        rec = json.loads((tmp/'iso_run'/'ours_sprime'/'case.json').read_text())
        self.assertEqual(rec['error'], ''); self.assertEqual(rec['rows'], 13)
        z = np.load(tmp/'iso_run'/'ours_sprime'/'signal.npz')
        self.assertAlmostEqual(float(z['signal'].sum()), rec['total_transport'], places=8)
        mass = pd.read_csv(tmp/'iso_run'/'ours_sprime'/'row_mass.csv')
        for _, g in mass.groupby(['ligand', 'receptor']):
            self.assertAlmostEqual(g.s_eff.sum(), 1.0)
        # 3. cluster metric of a signal file and of receptor expression, with a hand-made cluster_eval folder
        lr = pd.read_csv(inp/'lr.csv', dtype=str)
        pe = np.load(inp/'paper_eval.npz')
        labels = np.array(['c0', 'c1', 'c2', 'c3'] * 4)
        clusters, pv, sco = sp.de_tables(pe['E'], pe['genes'], labels)
        ce = tmp/'ce'; ce.mkdir()
        np.savez_compressed(ce/'cluster_eval.npz', labels=labels, clusters=clusters, genes=pe['genes'], pvals=pv, scores=sco,
                            keep10=np.ones(len(lr), bool), ligand=lr.ligand.to_numpy(str), receptor=lr.receptor.to_numpy(str),
                            spots=pe['spots'])
        (ce/'cluster_eval.json').write_text(json.dumps(dict(dataset='seqfish', species='mouse', n_keep10=5,
            input_lr_sha256=sha(inp/'lr.csv'), cluster_eval_sha256=sha(ce/'cluster_eval.npz'))))
        for src, name in [(str(tmp/'iso_run'/'ours_sprime'/'signal.npz'), 'ours_sprime'), ('receptor_only', 'receptor_only')]:
            sp.eval_c(argparse.Namespace(input=str(inp), cluster_eval=str(ce), zenodo_zip=zipf, source=src,
                                         output=str(tmp/'cl'/f'{name}.csv')))
            m = pd.read_csv(tmp/'cl'/f'{name}.csv')
            self.assertEqual(len(m), 4)        # Z: only TF T3 below the PPR threshold -> skipped (paper rule)
            self.assertTrue(m.spearman.between(-1, 1).all())
            self.assertTrue((m.spearman != 0).any())     # DE gives active targets in some clusters
        self.assertTrue((active_any := ((pv <= 0.05) & (sco > 0)).any()))


class TestSummarise(unittest.TestCase):
    def test_summary_files(self):
        tmp = Path(tempfile.mkdtemp())
        rng = np.random.default_rng(0)
        for ds in sp.DATASETS:
            base = pd.DataFrame(dict(ligand=[f'L{i}' for i in range(10)], receptor=[f'R{i}' for i in range(10)]))
            r = tmp/ds
            vals = {c: rng.random(10) for c in sp.CONDITIONS + ['receptor_only', 'paper_output']}
            spot = {'paper_output': r/'paper_ref'/'paper_output_per_lr.csv', 'commot_rerun': r/'commot_eval'/'commot_rerun_per_lr.csv',
                    'receptor_only': r/'commot_eval'/'receptor_only_per_lr.csv', 'ours_no_ppi': r/'ours'/'ours_no_ppi'/'per_lr.csv',
                    'ours_raw': r/'ours'/'ours_raw'/'per_lr.csv', 'ours_sprime': r/'ours'/'ours_sprime'/'per_lr.csv'}
            for k, f in spot.items():
                f.parent.mkdir(parents=True, exist_ok=True); base.assign(spearman=vals[k]).to_csv(f, index=False)
            (r/'cluster').mkdir(); (r/'cluster_ref').mkdir()
            for k in ['commot_rerun', 'receptor_only', 'ours_no_ppi', 'ours_raw', 'ours_sprime']:
                base.assign(spearman=vals[k] * 0.5).to_csv(r/'cluster'/f'{k}.csv', index=False)
            base.assign(spearman=vals['paper_output']).to_csv(r/'cluster_ref'/'paper_output_cluster_per_lr.csv', index=False)
            for k in ['ours_no_ppi', 'ours_raw', 'ours_sprime']:
                (r/'ours'/k/'case.json').write_text(json.dumps(dict(error='', niter=30, cap_reached=False)))
        sp.summarise(argparse.Namespace(runs=str(tmp), output=str(tmp/'summary'), dataset=list(sp.DATASETS)))
        d = json.loads((tmp/'summary'/'decisions.json').read_text())
        self.assertEqual(set(d['decisions']), {x[0] for x in sp.DECISIONS})
        self.assertTrue(all(v['pooled']['label'] in ('improved', 'worse', 'uncertain') for v in d['decisions'].values()))
        lvl = pd.read_csv(tmp/'summary'/'cluster_level.csv')
        self.assertIn('notebook_cellchat', set(lvl.condition))


if __name__ == '__main__':
    unittest.main()
