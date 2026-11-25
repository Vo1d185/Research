"""Unit tests for sprime_ot.py (synthetic data only; no network, no model). Environment: commot-research.

    python -m unittest test_sprime_ot
"""
import unittest

import numpy as np
import pandas as pd

import sprime_ot as so


def entry(acc, seq, isoforms=None):
    e = dict(primaryAccession=acc, sequence=dict(value=seq), comments=[])
    if isoforms:
        e['comments'].append(dict(commentType='ALTERNATIVE PRODUCTS', isoforms=[
            dict(name=dict(value=n), isoformIds=[i], isoformSequenceStatus=s) for i, n, s in isoforms]))
    return e


def toy_isoforms():
    # gene L: 2 isoforms; gene R: 1 (no ALTERNATIVE PRODUCTS); gene X: 3 isoforms; gene Y: 1
    rows = so.isoform_rows('L', 'PL', entry('PL', 'MAAA', [('PL-1', '1', 'Displayed'), ('PL-2', '2', 'Described')]),
                           lambda i: 'MAAAKK')
    rows += so.isoform_rows('R', 'PR', entry('PR', 'MRRR'), None)
    rows += so.isoform_rows('X', 'PX', entry('PX', 'MXX', [('PX-1', 'a', 'Displayed'), ('PX-2', 'b', 'Described'),
                                                           ('PX-3', 'c', 'Described')]), lambda i: 'MXX' + i[-1])
    rows += so.isoform_rows('Y', 'PY', entry('PY', 'MYY'), None)
    return pd.DataFrame(rows)


class TestIsoforms(unittest.TestCase):
    def test_rows(self):
        e = entry('P1', 'MKV', [('P1-1', 'A', 'Displayed'), ('P1-2', 'B', 'Described'), ('P1-3', 'C', 'External'),
                                ('P1-4', 'D', 'Not described')])
        rows = so.isoform_rows('G', 'P1', e, lambda i: 'MKVQ')
        self.assertEqual([r['isoform_id'] for r in rows], ['P1-1', 'P1-2'])
        self.assertEqual(rows[0]['sequence'], 'MKV')        # canonical = entry sequence
        self.assertTrue(rows[0]['is_canonical'] and not rows[1]['is_canonical'])
        one = so.isoform_rows('H', 'P2', entry('P2', 'MQ'), None)
        self.assertEqual(len(one), 1)
        self.assertEqual(one[0]['isoform_id'], 'P2')

    def test_isoform_with_two_ids(self):
        e = dict(primaryAccession='P13595', sequence=dict(value='MK'), comments=[dict(
            commentType='ALTERNATIVE PRODUCTS', isoforms=[
                dict(name=dict(value='1'), isoformIds=['P13595-1'], isoformSequenceStatus='Displayed'),
                dict(name=dict(value='3'), isoformIds=['P13594-1', 'P13595-3'], isoformSequenceStatus='Described')])])
        self.assertEqual([i for i, _, _ in so.alt_products(e)], ['P13595-1', 'P13595-3'])

    def test_parse_fasta(self):
        self.assertEqual(so.parse_fasta('>sp|P1-2|X\nMKV\nQQ\n', 'P1-2'), 'MKVQQ')
        with self.assertRaises(Exception):
            so.parse_fasta('>sp|P1-3|X\nMKV\n', 'P1-2')


class TestFetchRetry(unittest.TestCase):
    """sprime_paper_01 amendment_01: network failures are retried; other HTTP errors are not."""

    class Resp:
        def __init__(self, text):
            self.text, self.headers = text, {'X-UniProt-Release': '2026_04'}
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False
        def read(self):
            return self.text.encode()

    def opener(self, failures):
        calls = []
        def op(url):
            calls.append(url)
            if len(calls) <= len(failures):
                raise failures[len(calls) - 1]
            return self.Resp('ok')
        return op, calls

    def test_retries(self):
        import http.client
        import socket
        from urllib.error import HTTPError, URLError
        waits = []
        fails = [http.client.RemoteDisconnected('closed'), TimeoutError(), socket.timeout(), URLError('reset'),
                 ConnectionResetError(), HTTPError('u', 503, 'busy', {}, None)]
        op, calls = self.opener(fails[:5])
        self.assertEqual(so.get_text('u', opener=op, wait=waits.append), ('ok', '2026_04'))
        self.assertEqual(len(calls), 6); self.assertEqual(waits, [0, 1, 2, 3, 4])
        op, calls = self.opener(fails)                                   # 6 failures = all attempts used
        with self.assertRaises(HTTPError):
            so.get_text('u', opener=op, wait=lambda k: None)
        op, calls = self.opener([HTTPError('u', 404, 'missing', {}, None)])
        with self.assertRaises(HTTPError):                               # not retried
            so.get_text('u', opener=op, wait=lambda k: None)
        self.assertEqual(len(calls), 1)


class TestCombos(unittest.TestCase):
    def setUp(self):
        self.iso = toy_isoforms()
        self.subunits = {'L': ['L'], 'R': ['R'], 'X': ['X'], 'C': ['R', 'Y'], 'D': ['R', 'Z']}
        self.canon = dict(zip(self.iso[self.iso.is_canonical].gene, self.iso[self.iso.is_canonical].isoform_id))
        self.lr = pd.DataFrame(dict(ligand=['L', 'L', 'X', 'L'], receptor=['R', 'C', 'X', 'D'],
                                    type=['diffusion', 'contact', 'contact', 'diffusion']))
        self.members = so.members_table(['L', 'R', 'X', 'C', 'D'], self.subunits, self.iso)

    def test_members(self):
        self.assertEqual([m for m, _ in self.members['L']], ['L|PL-1', 'L|PL-2'])
        self.assertEqual(self.members['R'], [('R', None)])     # one isoform: not split, name kept
        self.assertEqual(self.members['C'], [('C', None)])     # complexes are never split
        self.assertEqual(len(self.members['X']), 3)

    def test_combo_table(self):
        c = so.combo_table(self.lr, self.members, self.subunits, self.canon)
        self.assertEqual(len(c), 2 + 2 + 9 + 2)
        lc = c[(c.ligand == 'L') & (c.receptor == 'C')]
        self.assertEqual(lc['keys'].iloc[0], 'PL-1__PR;PL-1__PY')   # complex: canonical id of every subunit
        xx = c[(c.ligand == 'X') & (c.receptor == 'X')]
        same = xx[xx.ligand_isoform == xx.receptor_isoform]
        self.assertTrue((same['keys'] == [f'{i}__{i}' for i in same.ligand_isoform]).all())   # homophilic: (a, a)
        ld = c[(c.ligand == 'L') & (c.receptor == 'D')]
        self.assertFalse(ld.complete.any())                     # subunit Z has no UniProt entry
        self.assertTrue((c.groupby(['ligand', 'receptor']).n_combos.first().to_dict() ==
                         {('L', 'C'): 2, ('L', 'D'): 2, ('L', 'R'): 2, ('X', 'X'): 9}))

    def test_scores_and_sprime(self):
        c = so.combo_table(self.lr, self.members, self.subunits, self.canon)
        keys = sorted({k for s in c['keys'] if s for k in s.split(';')})
        seq = pd.Series(np.linspace(0.1, 0.9, len(keys)), index=keys)
        cs = so.combo_scores(c, seq)
        lc = cs[(cs.ligand == 'L') & (cs.receptor == 'C')]
        self.assertAlmostEqual(lc.s_raw.iloc[0], max(seq['PL-1__PR'], seq['PL-1__PY']))
        for (l, r), g in cs.groupby(['ligand', 'receptor']):
            if g.s_raw.notna().all():
                self.assertAlmostEqual(g.s_prime.sum(), 1.0)
            else:
                self.assertTrue(g.s_prime.isna().all())

    def test_effective_s(self):
        t = pd.DataFrame(dict(type=['diffusion', 'diffusion', 'contact', 'contact'], n_combos=[2, 2, 2, 2],
                              s_raw=[0.2, np.nan, 0.6, 0.4], s_prime=[np.nan, np.nan, 0.6, 0.4]))
        np.testing.assert_allclose(so.effective_s(t, dict(s='one')), 1.0)
        np.testing.assert_allclose(so.effective_s(t, dict(s='count')), 0.5)
        np.testing.assert_allclose(so.effective_s(t, dict(s='sprime')), [0.5, 0.5, 0.6, 0.4])
        np.testing.assert_allclose(so.effective_s(t, dict(s='raw_iso')), [0.2, 0.2, 0.6, 0.4])


class TestExpand(unittest.TestCase):
    def setUp(self):
        self.iso = toy_isoforms()
        self.subunits = {'L': ['L'], 'R': ['R'], 'X': ['X']}
        self.canon = dict(zip(self.iso[self.iso.is_canonical].gene, self.iso[self.iso.is_canonical].isoform_id))
        self.lr = pd.DataFrame(dict(ligand=['L', 'X'], receptor=['R', 'R'], type=['diffusion', 'contact']))
        rng = np.random.default_rng(0)
        self.n = 5
        self.x = pd.DataFrame(rng.uniform(0.1, 2, (self.n, 3)), columns=['L', 'R', 'X'])
        s = np.repeat(np.arange(self.n), self.n); t = np.tile(np.arange(self.n), self.n)
        d = np.abs(s - t) * 40.0
        self.edges = dict(diffusion=(s, t, d), contact=(s[d <= 40], t[d <= 40], d[d <= 40]))

    def build(self, split, pi='uniform', s_spec='one'):
        import stage2
        if split:
            members = so.members_table(['L', 'R', 'X'], self.subunits, self.iso)
            combos = so.combo_table(self.lr, members, self.subunits, self.canon)
            combos['s_raw'], combos['s_prime'] = 0.5, np.nan
        else:
            members = {e: [(e, None)] for e in ['L', 'R', 'X']}
            combos = so.collapse_combos(self.lr, pd.DataFrame(dict(s_raw=[0.3, 0.7])))
        w = so.pi_weights(members, self.iso, pi)
        tab, xe, entity_of = so.expand(self.lr, self.x, members, w, combos)
        lig, rec = sorted(tab.ligand.unique()), sorted(tab.receptor.unique())
        a, b = xe[lig].to_numpy().T.reshape(-1), xe[rec].to_numpy().T.reshape(-1)
        lr_case = tab[['ligand', 'receptor', 'type']].reset_index(drop=True)
        return stage2.build_sparse_cost(lr_case, lig, rec, a, b, self.n, self.edges, so.R0_UM), a, b, tab, xe, entity_of

    def test_collapse_is_identity(self):
        import stage2
        (row, col, c, d, p), a, b, tab, _, _ = self.build(False)
        lig, rec = sorted(self.lr.ligand.unique()), sorted(self.lr.receptor.unique())
        a0, b0 = self.x[lig].to_numpy().T.reshape(-1), self.x[rec].to_numpy().T.reshape(-1)
        ref = stage2.build_sparse_cost(self.lr, lig, rec, a0, b0, self.n, self.edges, so.R0_UM)
        for ours, theirs in zip((row, col, c, d, p), ref):
            np.testing.assert_array_equal(ours, theirs)
        np.testing.assert_array_equal(a, a0); np.testing.assert_array_equal(b, b0)
        np.testing.assert_allclose(so.effective_s(tab, dict(s='raw_gene')), [0.3, 0.7])

    def test_split_keeps_gene_budget(self):
        for pi in ('uniform', 'canon50'):
            _, _, _, tab, xe, entity_of = self.build(True, pi)
            for e in ['L', 'X']:
                cols = [m for m, g in entity_of.items() if g == e]
                self.assertGreater(len(cols), 1)
                np.testing.assert_allclose(xe[cols].sum(axis=1), self.x[e])
            self.assertEqual(len(tab), 2 + 3)
        _, _, _, _, xe, entity_of = self.build(True, 'canon50')
        np.testing.assert_allclose(xe['X|PX-1'], 0.5 * self.x['X'])
        np.testing.assert_allclose(xe['X|PX-2'], 0.25 * self.x['X'])

    def test_aggregate(self):
        agg = so.aggregate({'R': np.ones(3), 'X|a': np.ones(3), 'X|b': 2 * np.ones(3)}, {'R': 'R', 'X|a': 'X', 'X|b': 'X'})
        np.testing.assert_allclose(agg['X'], 3.0); np.testing.assert_allclose(agg['R'], 1.0)

    def test_collapse_solve_identical(self):
        from research import solve_sparse
        import stage2
        (row, col, c, d, p), a, b, _, _, _ = self.build(False)
        lig, rec = sorted(self.lr.ligand.unique()), sorted(self.lr.receptor.unique())
        a0, b0 = self.x[lig].to_numpy().T.reshape(-1), self.x[rec].to_numpy().T.reshape(-1)
        r0 = stage2.build_sparse_cost(self.lr, lig, rec, a0, b0, self.n, self.edges, so.R0_UM)
        T1, _ = solve_sparse(row, col, c, a, b, 0.2, 1.0, 2000, 1e-11)
        T2, _ = solve_sparse(r0[0], r0[1], r0[2], a0, b0, 0.2, 1.0, 2000, 1e-11)
        np.testing.assert_array_equal(T1, T2)


def toy_isoform_folder(folder):
    """A has 2 isoforms, X has 3 (canonical X-2), every other toy entity one; fetch.json with checksums."""
    import hashlib
    import json
    from pathlib import Path
    folder = Path(folder); folder.mkdir()
    rows = [('A', 'PA', 'PA-1', True), ('A', 'PA', 'PA-2', False), ('B', 'PB', 'PB', True), ('C', 'PC', 'PC', True),
            ('X', 'PX', 'PX-1', False), ('X', 'PX', 'PX-2', True), ('X', 'PX', 'PX-3', False), ('Y', 'PY', 'PY', True),
            ('Z', 'PZ', 'PZ', True)]
    iso = pd.DataFrame(rows, columns=['gene', 'accession', 'isoform_id', 'is_canonical'])
    iso['isoform_name'], iso['status'], iso['length'] = '', 'Described', 10
    iso.to_csv(folder/'isoforms.csv', index=False)
    (folder/'sequences.fasta').write_text(''.join(f'>{i}\nMK{i}\n' for i in iso.isoform_id))
    d = lambda f: hashlib.sha256((folder/f).read_bytes()).hexdigest()
    (folder/'fetch.json').write_text(json.dumps(dict(status='complete', uniprot_release='toy',
        isoforms_csv_sha256=d('isoforms.csv'), sequences_fasta_sha256=d('sequences.fasta'))))
    return iso


class TestEndToEnd(unittest.TestCase):
    """Toy slice of test_stage2_s: collapse cases reproduce exp2x (Exp2 code) exactly; isoform cases run; summary."""

    def test_pipeline(self):
        import argparse
        import json
        import tempfile
        from pathlib import Path
        import exp2x as ex
        import stage2_ppi as sp
        import test_stage2_s as ts
        tmp = Path(tempfile.mkdtemp()); inp = ts.toy(tmp)
        pm = pd.read_csv(tmp/'pmap.csv').assign(lr_symbol=['A', 'X', 'Y', 'C', 'Z'])
        pm.to_csv(tmp/'pmap_sym.csv', index=False)
        # Exp2-style reference from exp2x.run (no_ppi, raw with beta 1)
        ex.cases_cmd(argparse.Namespace(dataset='toy', output=str(tmp/'ex_cases.json'), smoke=True))
        a = ts.run_args(tmp, inp, tmp/'ex_cases.json', ['no_ppi', 'raw'], tmp/'ex_out')
        a.protein_map, a.dataset = str(tmp/'pmap_sym.csv'), 'toy'
        ex.run(a)
        ref = pd.DataFrame({n: pd.read_csv(tmp/'ex_out'/n/'metrics.csv').query('top_tf == 10').set_index('receptor')
                            .partial_spearman for n in ['no_ppi', 'raw']})
        ref.to_csv(tmp/'ref.csv')
        # isoforms, combinations, fake V12 scores
        iso = toy_isoform_folder(tmp/'iso')
        lr, subunits, _ = sp.panel([inp])
        canon = dict(zip(iso[iso.is_canonical].gene, iso[iso.is_canonical].isoform_id))
        members = so.members_table(sorted(set(lr.ligand) | set(lr.receptor)), subunits, iso)
        combos = so.combo_table(lr, members, subunits, canon)
        keys = sorted({k for s in combos['keys'] if s for k in s.split(';')})
        cs = so.combo_scores(combos, pd.Series(np.random.default_rng(3).uniform(0.05, 0.95, len(keys)), index=keys))
        sc = tmp/'scores'; sc.mkdir(); cs.to_csv(sc/'combo_scores.csv', index=False)
        (sc/'score_report.json').write_text(json.dumps(dict(combo_scores_sha256=so.digest(sc/'combo_scores.csv'),
                                                            canonical_gate=dict(passed=True))))
        so.cases_cmd(argparse.Namespace(output=str(tmp/'run'/'cases.json')))
        names = [c['name'] for c in so.case_list()]
        r = argparse.Namespace(input=str(inp), genes=str(tmp/'genes'), db=str(tmp/'db'), designs=str(tmp/'designs.csv'),
                               ppi_scores=str(tmp/'ppi.csv'), protein_map=str(tmp/'pmap_sym.csv'), isoforms=str(tmp/'iso'),
                               combo_scores=str(sc/'combo_scores.csv'), cases=str(tmp/'run'/'cases.json'), output=str(tmp/'run'),
                               dataset='toy', case=names, device='cpu', nitermax=0)
        so.run(r)
        recs = {n: json.loads((tmp/'run'/n/'case.json').read_text()) for n in names}
        self.assertTrue(all(not v['error'] for v in recs.values()))
        self.assertEqual(recs['collapse_raw']['rows'], 5)
        # A-X 2x3, A-Y 2x1, B-X 1x3, C-Y 1, C-Z 1
        self.assertEqual(recs['iso_sprime']['rows'], 6 + 2 + 3 + 1 + 1)
        so.gate(argparse.Namespace(runs=str(tmp/'run'), reference=str(tmp/'ref.csv'), output=str(tmp/'gate.json')))
        self.assertTrue(json.loads((tmp/'gate.json').read_text())['passed'])
        m = pd.read_csv(tmp/'run'/'iso_sprime'/'row_mass.csv')
        for _, g in m.groupby(['ligand', 'receptor']):
            self.assertAlmostEqual(g.s_eff.sum(), 1.0)          # S' (or the 1/n fill) sums to 1 within a pair
        so.summarise(argparse.Namespace(runs_post=str(tmp/'run'), runs_ant=str(tmp/'run'), reference_post=str(tmp/'ref.csv'),
                                        reference_ant=str(tmp/'ref.csv'), output=str(tmp/'summary')))
        dec = json.loads((tmp/'summary'/'decisions.json').read_text())
        self.assertEqual(set(dec['per_slice']['post']['decisions']), set(so.DECISIONS))
        self.assertIn('conclusion', dec['per_slice']['post'])


class TestDecisions(unittest.TestCase):
    def test_conclusion(self):
        self.assertIn('does not improve', so.conclusion('uncertain', 'improved', 'improved'))
        self.assertIn('add to the isoform-count', so.conclusion('improved', 'improved', 'improved'))
        self.assertIn('count term 1/n alone', so.conclusion('improved', 'improved', 'worse'))
        self.assertIn('through the isoform-count term', so.conclusion('improved', 'improved', 'uncertain'))
        self.assertIn('budget division', so.conclusion('improved', 'uncertain', 'uncertain'))

    def test_paired(self):
        w = pd.DataFrame(dict(a=[0.3, 0.2, 0.4, 0.5], b=[0.1, 0.1, 0.2, 0.3]))
        r = so.paired(w, 'a', 'b')
        self.assertEqual(r['label'], 'improved')
        self.assertAlmostEqual(r['delta'], 0.175)

    def test_cases(self):
        names = [c['name'] for c in so.case_list()]
        self.assertEqual(names, ['collapse_no_ppi', 'collapse_raw', 'iso_one', 'iso_count', 'iso_sprime', 'iso_raw',
                                 'iso_sprime_canon50'])
        self.assertTrue(all(c['beta'] == 1.0 for c in so.case_list()))
        for a, b in list(so.DECISIONS.values()) + list(so.DESCRIPTIVE.values()):
            self.assertTrue(a in names + ['no_ppi', 'raw'] and b in names + ['no_ppi', 'raw'])


if __name__ == '__main__':
    unittest.main()
