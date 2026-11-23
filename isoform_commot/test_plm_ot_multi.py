"""Unit tests for multi_data.py and plm_ot_multi.py (synthetic data only). Environment: commot-research.

    python -m unittest test_plm_ot_multi
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest

import numpy as np
import pandas as pd
from scipy import sparse

import multi_data as md
import plm_ot_multi as pm

sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fake_visium(folder, sample='V1_Toy', header=False):
    """Space Ranger-like files: 3 genes + 1 antibody feature, 6 spots on a hexagonal grid (one outside tissue)."""
    import h5py
    folder = Path(folder); folder.mkdir()
    rng = np.random.default_rng(0)
    counts = rng.integers(0, 5, size=(4, 6)).astype(np.int32); counts[:, 2] += 1
    M = sparse.csc_matrix(counts)
    with h5py.File(folder/f'{sample}_filtered_feature_bc_matrix.h5', 'w') as f:
        g = f.create_group('matrix')
        g['data'], g['indices'], g['indptr'], g['shape'] = M.data, M.indices, M.indptr, np.array(M.shape)
        g['barcodes'] = np.array([f'B{i}' for i in range(6)], dtype='S')
        ft = g.create_group('features')
        ft['name'] = np.array(['GeneA', 'GeneB', 'GeneA', 'CD3'], dtype='S')
        ft['feature_type'] = np.array(['Gene Expression'] * 3 + ['Antibody Capture'], dtype='S')
    grid = [(0, 0), (0, 2), (1, 1), (1, 3), (2, 0), (2, 2), (3, 1)]          # 7 positions, B6 outside tissue
    pos = pd.DataFrame(dict(barcode=[f'B{i}' for i in range(7)], in_tissue=[1] * 6 + [0],
                            array_row=[r for r, _ in grid], array_col=[c for _, c in grid],
                            pxl_row=[r * 86.6025 for r, _ in grid], pxl_col=[c * 50.0 for _, c in grid]))
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode='w:gz') as tar:
        name = 'spatial/tissue_positions.csv' if header else 'spatial/tissue_positions_list.csv'
        data = pos.to_csv(index=False, header=header).encode()
        ti = tarfile.TarInfo(name); ti.size = len(data); tar.addfile(ti, io.BytesIO(data))
        sf = json.dumps(dict(spot_diameter_fullres=65.0)).encode()
        ti = tarfile.TarInfo('spatial/scalefactors_json.json'); ti.size = len(sf); tar.addfile(ti, io.BytesIO(sf))
    (folder/f'{sample}_spatial.tar.gz').write_bytes(buf.getvalue())
    files = {s: sha(folder/f'{sample}_{s}') for s in md.SUFFIXES}
    (folder/'source.json').write_text(json.dumps(dict(sample=sample, version='1.1.0', files=files)))
    return counts


class Visium(unittest.TestCase):
    def test_read(self):
        for header in (False, True):
            tmp = Path(tempfile.mkdtemp())
            counts = fake_visium(tmp/'v', header=header)
            d = md.read_visium(tmp/'v')
            self.assertEqual(list(d['var']), ['GeneA', 'GeneB', 'GeneA-1'])        # antibody removed, names unique
            keep = counts[:3].sum(axis=0) > 0
            np.testing.assert_array_equal(d['X'].toarray(), counts[:3].T[keep])
            self.assertAlmostEqual(d['spacing_um'], 100.0, places=3)
            self.assertEqual(d['dropped_zero_count_spots'], int((~keep).sum()))

    def test_changed_file_is_refused(self):
        tmp = Path(tempfile.mkdtemp())
        fake_visium(tmp/'v')
        p = tmp/'v'/'V1_Toy_spatial.tar.gz'
        p.write_bytes(p.read_bytes() + b'x')
        with self.assertRaises(Exception):
            md.read_visium(tmp/'v')

    def test_register(self):
        tmp = Path(tempfile.mkdtemp())
        sample = md.VISIUM['h_heart'][0]
        fake_visium(tmp/'v', sample=sample)
        (tmp/'v'/'source.json').unlink()
        a = argparse.Namespace(key='h_heart', folder=str(tmp/'v'), method='curl (test)')
        md.register_visium(a)                                   # first time: records SHA256
        src = json.loads((tmp/'v'/'source.json').read_text())
        self.assertEqual(src['sample'], sample)
        self.assertEqual(src['method'], 'curl (test)')
        md.register_visium(a)                                   # again: verified, unchanged
        d = md.read_visium(tmp/'v')
        self.assertEqual(d['sample'], sample)
        p = tmp/'v'/f'{sample}_spatial.tar.gz'
        p.write_bytes(p.read_bytes() + b'x')
        with self.assertRaises(Exception):
            md.register_visium(a)                               # changed after registration

    def test_register_rejects_error_page(self):
        tmp = Path(tempfile.mkdtemp())
        sample = md.VISIUM['m_kidney'][0]
        fake_visium(tmp/'v', sample=sample)
        (tmp/'v'/'source.json').unlink()
        (tmp/'v'/f'{sample}_filtered_feature_bc_matrix.h5').write_text('<html>error code: 1010</html>')
        with self.assertRaises(Exception):
            md.register_visium(argparse.Namespace(key='m_kidney', folder=str(tmp/'v'), method='curl'))
        self.assertFalse((tmp/'v'/'source.json').exists())

    def test_urls(self):
        u = md.visium_urls('h_cereb')
        self.assertEqual([s for s, _, _ in u], list(md.SUFFIXES))
        self.assertTrue(all(url.startswith('https://cf.10xgenomics.com/samples/spatial-exp/1.2.0/Parent_Visium_Human_Cerebellum/')
                            for _, url, _ in u))

    def test_registry(self):
        self.assertEqual(len(md.VISIUM), 17)
        self.assertEqual({v[2] for v in md.VISIUM.values()}, {'mouse', 'human'})
        self.assertTrue(all(v[1] == ('1.1.0' if v[0].startswith('V1_') else '1.2.0') for v in md.VISIUM.values()))


class SlideSeq(unittest.TestCase):
    def test_count_recovery(self):
        rng = np.random.default_rng(1)
        C = sparse.random(50, 30, density=0.2, random_state=2, data_rvs=lambda n: rng.integers(1, 40, n)).tocsr()
        C = C[np.asarray(C.sum(1)).ravel() > 0]
        tot = np.asarray(C.sum(1)).ravel()
        L = sparse.diags(md.SLIDESEQ_TARGET_SUM / tot) @ C
        L = sparse.csr_matrix(L); L.data = np.log1p(L.data).astype(np.float32)
        R, dev = md.slideseq_counts(L, tot)
        np.testing.assert_array_equal(R.toarray(), C.toarray())
        self.assertLess(dev, 0.01)


def fake_runs(root, key, shift, seed):
    rng = np.random.default_rng(seed)
    base = rng.normal(0.1, 0.1, 30)
    vals = dict(commot=base - 0.01, no_s=base, raw_s=base + shift + rng.normal(0, 0.002, 30),
                new_sprime=base + 2 * shift + rng.normal(0, 0.002, 30))
    for cond, name in pm.CONDITIONS.items():
        f = Path(root)/key/name; f.mkdir(parents=True)
        pd.DataFrame(dict(receptor=[f'R{i}' for i in range(30)] * 2, top_tf=[10] * 30 + [5] * 30,
                          partial_spearman=np.r_[vals[cond], vals[cond]])).to_csv(f/'metrics.csv', index=False)
        (f/'case.json').write_text(json.dumps(dict(error='', niter=100, cap_reached=False)))
    return vals


class CommotSparse(unittest.TestCase):
    """commot_baseline.py --sparse-distance must give the same COMMOT plan as the dense distance matrix."""

    def test_same_plan(self):
        import commot_baseline as cb
        import test_stage2_s as ts
        tmp = Path(tempfile.mkdtemp()); inp = ts.toy(tmp, cutoff=120.0)
        cfg = json.loads((inp/'config.json').read_text())
        cfg.update(coordinate_unit='micrometer', expression_state='processed', expression_level='gene')
        (inp/'config.json').write_text(json.dumps(cfg))
        kw = dict(eps=0.2, rho=1.0, weights=(1, 0, 0, 0), nitermax=3000, dis_thr_um=[120.0], stopthr=1e-11)
        cb.run(inp, tmp/'dense', **kw)
        cb.run(inp, tmp/'sparse', sparse_distance=True, **kw)
        a, b = np.load(tmp/'dense'/'case_000.npz'), np.load(tmp/'sparse'/'case_000.npz')
        for k in ('row', 'col'):
            np.testing.assert_array_equal(a[k], b[k])
        np.testing.assert_allclose(a['T'], b['T'], rtol=0, atol=1e-14)
        np.testing.assert_allclose(a['C'], b['C'], rtol=0, atol=1e-12)
        sa, sb = pd.read_csv(tmp/'dense'/'summary.csv'), pd.read_csv(tmp/'sparse'/'summary.csv')
        self.assertEqual(sa.niter.iloc[0], sb.niter.iloc[0])
        self.assertAlmostEqual(sa.cost_scale.iloc[0], sb.cost_scale.iloc[0], places=12)


class Summary(unittest.TestCase):
    def test_pooled_and_summary(self):
        tmp = Path(tempfile.mkdtemp())
        rows = []
        for i, (key, group, cluster) in enumerate([('a', 'seen', 'c1'), ('b', 'new', 'c2'), ('c', 'new', 'c2'),
                                                  ('d', 'new', 'c3'), ('e', 'new', 'c4')]):
            fake_runs(tmp/'runs', key, 0.01, i)
            rows.append(dict(key=key, species='mouse' if i % 2 else 'human', group=group, cluster=cluster, source='',
                             input='', genes='', db='', reference='', reference_column='', old_designs=''))
        pd.DataFrame(rows).to_csv(tmp/'datasets.csv', index=False)
        (tmp/'runs'/'e'/'iso_sprime'/'case.json').write_text(json.dumps(dict(error='diverged')))   # one failure
        pm.summarise(argparse.Namespace(datasets=str(tmp/'datasets.csv'), runs=str(tmp/'runs'), output=str(tmp/'out')))
        dec = json.loads((tmp/'out'/'decisions.json').read_text())
        self.assertIn('e', dec['excluded'])
        new = dec['pooled']['decision_new']
        self.assertEqual(new['datasets'], ['b', 'c', 'd'])
        self.assertEqual(new['D1_raw_s_vs_no_s']['label'], 'improved')
        self.assertEqual(new['D1_raw_s_vs_no_s']['clusters'], 2)
        self.assertAlmostEqual(new['no_s_vs_commot']['delta'], 0.01, places=10)
        self.assertEqual(new['D3_new_sprime_vs_raw_s']['datasets_positive'], 3)
        self.assertFalse(dec['undetermined'])

    def test_gates(self):
        tmp = Path(tempfile.mkdtemp())
        vals = fake_runs(tmp/'runs', 'a', 0.0, 0)
        ref = pd.DataFrame(dict(no_ppi=vals['no_s']), index=pd.Index([f'R{i}' for i in range(30)], name='receptor'))
        ref.to_csv(tmp/'ref.csv')
        pm.gate(argparse.Namespace(runs=str(tmp/'runs'/'a'), reference=str(tmp/'ref.csv'), column='no_ppi',
                                   output=str(tmp/'g.json')))
        ref.iloc[0, 0] += 1e-9; ref.to_csv(tmp/'ref2.csv')
        with self.assertRaises(Exception):
            pm.gate(argparse.Namespace(runs=str(tmp/'runs'/'a'), reference=str(tmp/'ref2.csv'), column='no_ppi',
                                       output=str(tmp/'g2.json')))
        d = pd.DataFrame(dict(ligand=['L1', 'L2'], receptor=['R1', 'R2'], s_raw=[0.5, np.nan]))
        d.to_csv(tmp/'old.csv', index=False)
        d.assign(s_raw=[0.50002, np.nan]).to_csv(tmp/'new.csv', index=False)
        pm.score_gate(argparse.Namespace(new_designs=str(tmp/'new.csv'), old_designs=str(tmp/'old.csv'), output=str(tmp/'s.json')))
        d.assign(s_raw=[0.6, np.nan]).to_csv(tmp/'bad.csv', index=False)
        with self.assertRaises(Exception):
            pm.score_gate(argparse.Namespace(new_designs=str(tmp/'bad.csv'), old_designs=str(tmp/'old.csv'), output=str(tmp/'s2.json')))

    def test_score_gate_exempt(self):
        tmp = Path(tempfile.mkdtemp())
        old = pd.DataFrame(dict(ligand=['L1', 'L2', 'L3'], receptor=['R1', 'R2', 'R3'], s_raw=[0.5, 0.9, np.nan]))
        old.to_csv(tmp/'old.csv', index=False)
        old.assign(s_raw=[0.5, np.nan, np.nan]).to_csv(tmp/'new.csv', index=False)
        ex = pd.DataFrame(dict(key=['a', 'b'], ligand=['L2', 'L1'], receptor=['R2', 'R1'], gene=['R2', 'L1'],
                               old_accession=['P1', 'P2'], reason=['synonym rejected', 'other dataset']))
        ex.to_csv(tmp/'ex.csv', index=False)
        ns = lambda new, key, out: argparse.Namespace(new_designs=str(tmp/new), old_designs=str(tmp/'old.csv'),
                                                      output=str(tmp/out), exempt=str(tmp/'ex.csv'), key=key)
        with self.assertRaises(Exception):          # without the list the change fails
            pm.score_gate(argparse.Namespace(new_designs=str(tmp/'new.csv'), old_designs=str(tmp/'old.csv'),
                                             output=str(tmp/'s0.json')))
        pm.score_gate(ns('new.csv', 'a', 's1.json'))                     # recorded change: passes
        r = json.loads((tmp/'s1.json').read_text())
        self.assertTrue(r['passed']); self.assertEqual(r['pairs'], 2); self.assertEqual(r['exempt'][0]['s_raw_old'], 0.9)
        with self.assertRaises(Exception):          # exemption of another dataset does not apply
            pm.score_gate(ns('new.csv', 'b', 's2.json'))
        old.assign(s_raw=[0.5, 0.9, np.nan]).to_csv(tmp/'same.csv', index=False)
        with self.assertRaises(Exception):          # listed pair that did not change: not as recorded
            pm.score_gate(ns('same.csv', 'a', 's3.json'))
        old.assign(s_raw=[0.6, np.nan, np.nan]).to_csv(tmp/'bad.csv', index=False)
        with self.assertRaises(Exception):          # any other difference still fails
            pm.score_gate(ns('bad.csv', 'a', 's4.json'))

    def test_exempt_file(self):
        ex = pd.read_csv(Path(__file__).parent/'reports'/'plm_ot_multi_01'/'score_gate_exempt.csv', dtype=str)
        self.assertEqual(sorted(zip(ex.key, ex.ligand, ex.receptor)),
                         [('ant', 'Klk6', 'F2r'), ('post', 'Klk6', 'F2r'), ('seqfish', 'Cd96', 'Pvr')])

    def test_registry_file(self):
        ds = pm.load_datasets(Path(__file__).parent/'reports'/'plm_ot_multi_01'/'datasets.csv')
        self.assertEqual(len(ds), 22)
        self.assertEqual(int((ds.group == 'new').sum()), 18)
        self.assertEqual(set(ds.key[ds.group == 'new']) - {'slideseq'}, set(md.VISIUM))
        self.assertTrue((ds.reference[ds.group == 'seen'] != '').all())


if __name__ == '__main__':
    unittest.main()
