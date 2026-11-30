"""ligand_norm.py (reports/ligand_norm_01/plan.md): S rules, equality with stage2_s.py, gate, H3 test, summary."""
import argparse
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

import ligand_norm as ln
import stage2_s as ss
from test_stage2_s import run_args, toy


class Effective(unittest.TestCase):
    def setUp(self):
        # A: 2 receptors, B: 1, C: 2 (contact); A, B diffusion
        self.lr = pd.DataFrame(dict(ligand=['A', 'A', 'B', 'C', 'C'], receptor=['X', 'Y', 'X', 'Y', 'Z'],
                                    type=['diffusion', 'diffusion', 'diffusion', 'contact', 'contact']))

    def test_none_uniform_const(self):
        np.testing.assert_array_equal(ln.effective(self.lr, dict(s='no_ppi', perm=0)), np.ones(5))
        np.testing.assert_allclose(ln.effective(self.lr, dict(s='uniform', perm=0)), [0.5, 0.5, 1, 0.5, 0.5])
        c = ln.effective(self.lr, dict(s='const', perm=0))
        self.assertEqual(len(set(c)), 1)
        self.assertAlmostEqual(np.log(c[0]), np.mean(np.log([0.5, 0.5, 1, 0.5, 0.5])))   # same mean cost shift

    def test_uniform_equals_stage2_s(self):
        spec = dict(s='uniform', perm=0, override=None, panel='all')
        pairs = self.lr.assign(s_raw=0.5, tokens=10.0, homophilic=False)
        s_ss, _ = ss.effective(pairs, spec)
        np.testing.assert_array_equal(ln.effective(self.lr, spec), s_ss)

    def test_perm_keeps_ligand_values_within_type(self):
        lr = pd.concat([self.lr, pd.DataFrame(dict(ligand=['D'] * 3, receptor=['X', 'Y', 'Z'], type='diffusion'))],
                       ignore_index=True)
        k_true = lr.groupby('ligand').receptor.size()
        seen = set()
        for seed in range(1, 30):
            s = ln.effective(lr, dict(s='perm', perm=seed))
            per_lig = pd.Series(1 / s).groupby(lr.ligand).agg(['min', 'max'])
            self.assertTrue((per_lig['min'] == per_lig['max']).all())         # one value per ligand
            kp = per_lig['min']
            self.assertEqual(sorted(kp[['A', 'B', 'D']]), sorted(k_true[['A', 'B', 'D']]))   # diffusion ligands
            self.assertEqual(kp['C'], k_true['C'])                                           # alone in its type
            seen.add(tuple(kp))
            np.testing.assert_array_equal(s, ln.effective(lr, dict(s='perm', perm=seed)))   # deterministic
        self.assertGreater(len(seen), 1)

    def test_case_list(self):
        self.assertEqual([c['name'] for c in ln.case_list('old')], ['no_ppi', 'uniform', 'const'])
        new = ln.case_list('new')
        self.assertEqual(len(new), 3 + ln.N_PERM)
        self.assertEqual(new[-1]['name'], f'perm_{ln.N_PERM:03d}')


class EndToEnd(unittest.TestCase):
    def test_run_equals_stage2_s_and_gate(self):
        tmp = Path(tempfile.mkdtemp())
        inp = toy(tmp)
        cases = tmp/'cases.json'
        ln.cases_cmd(argparse.Namespace(group='new', output=str(cases), n_perm=3, smoke=False))
        ours = tmp/'ours'
        ln.run(argparse.Namespace(dataset='toy', input=str(inp), genes=str(tmp/'genes'), db=str(tmp/'db'),
                                  cases=str(cases), output=str(ours), case=['no_ppi', 'uniform', 'const', 'perm_001'],
                                  nitermax=None))
        # the same two conditions through stage2_s.py (beta 1 for uniform, as in stage2_ppi_03)
        spec = lambda n, s, b: dict(name=n, s=s, beta=b, perm=0, override=None, panel='all', nitermax=50000, keep=False,
                                    group='core')
        sc = tmp/'ss_cases.json'
        sc.write_text(json.dumps(dict(cases=[spec('no_ppi', 'none', 0.0), spec('uniform', 'uniform', 1.0)])))
        ss.run(run_args(tmp, inp, sc, ['no_ppi', 'uniform'], tmp/'theirs'))
        for name in ['no_ppi', 'uniform']:
            a = ln.metric_column(ours/name)
            b = ln.metric_column(tmp/'theirs'/name)
            self.assertEqual(list(a.index), list(b.index))
            self.assertLessEqual(float((a - b).abs().max()), 1e-12)
        rec = {n: json.loads((ours/n/'case.json').read_text()) for n in ['no_ppi', 'uniform', 'const']}
        self.assertFalse(any(r['error'] for r in rec.values()))
        self.assertLess(rec['uniform']['total_transport'], rec['no_ppi']['total_transport'])
        # gate: committed-table format (receptor index, condition columns)
        ref = pd.DataFrame(dict(no_s=ln.metric_column(ours/'no_ppi'))).rename_axis('receptor')
        ref.to_csv(tmp/'ref.csv')
        ln.gate(argparse.Namespace(runs=str(ours), case='no_ppi', reference=str(tmp/'ref.csv'), column='no_s',
                                   output=str(tmp/'gate.json')))
        self.assertTrue(json.loads((tmp/'gate.json').read_text())['passed'])
        (ref + 1e-9).to_csv(tmp/'ref_bad.csv')
        with self.assertRaises(Exception):
            ln.gate(argparse.Namespace(runs=str(ours), case='no_ppi', reference=str(tmp/'ref_bad.csv'), column='no_s',
                                       output=str(tmp/'gate_bad.json')))
        # resumable: a finished case is not solved again
        before = (ours/'uniform'/'case.json').read_text()
        ln.run(argparse.Namespace(dataset='toy', input=str(inp), genes=str(tmp/'genes'), db=str(tmp/'db'),
                                  cases=str(cases), output=str(ours), case=['uniform'], nitermax=None))
        self.assertEqual(before, (ours/'uniform'/'case.json').read_text())


def fake_dataset(folder, rng, receptors, shift, n_perm, commot=True, fail=()):
    folder.mkdir(parents=True)
    base = rng.normal(0.05, 0.05, len(receptors))
    vals = {'no_ppi': base, 'uniform': base + shift + rng.normal(0, 0.002, len(receptors)),
            'const': base + rng.normal(0, 0.002, len(receptors))}
    if commot:
        vals['ref_commot'] = base - 0.005
    for k in range(1, n_perm + 1):
        vals[f'perm_{k:03d}'] = base + rng.normal(0, 0.002, len(receptors))
    for name, v in vals.items():
        (folder/name).mkdir()
        err = 'boom' if name in fail else ''
        (folder/name/'case.json').write_text(json.dumps(dict(error=err, niter=30, cap_reached=False, entries=10,
                                                             seconds=1.0, total_transport=1.0)))
        if not err:
            rows = [dict(receptor=r, top_tf=t, partial_spearman=x) for r, x in zip(receptors, v) for t in (10, 5, 20)]
            pd.DataFrame(rows).to_csv(folder/name/'metrics.csv', index=False)


class Summary(unittest.TestCase):
    def make(self, n_new, shift, fail_key=None):
        tmp = Path(tempfile.mkdtemp())
        rng = np.random.default_rng(3)
        rows = []
        for i in range(n_new):
            key = f'n{i}'
            fake_dataset(tmp/'runs'/key, rng, [f'R{j}' for j in range(40)], shift, 5,
                         fail=('perm_002',) if key == fail_key else ())
            rows.append(dict(key=key, species='mouse' if i % 2 else 'human', group='new', cluster=f'c{i}',
                             preservation='ffpe' if i % 3 else 'fresh_frozen', input='-', genes='-', db='-',
                             no_s_reference='', uniform_reference=''))
        for i in range(3):
            key = f'o{i}'
            fake_dataset(tmp/'runs'/key, rng, [f'R{j}' for j in range(30)], shift, 0, commot=False)
            rows.append(dict(key=key, species='mouse', group='old', cluster=f'oc{i}', preservation='fresh_frozen',
                             input='-', genes='-', db='-', no_s_reference='', uniform_reference=''))
        rows.append(dict(key='missing', species='human', group='new', cluster='cx', preservation='ffpe', input='-',
                         genes='-', db='-', no_s_reference='', uniform_reference=''))
        pd.DataFrame(rows).to_csv(tmp/'datasets.csv', index=False)
        ln.summarise(argparse.Namespace(datasets=str(tmp/'datasets.csv'), runs=str(tmp/'runs'),
                                        output=str(tmp/'out'), n_perm=5))
        return json.loads((tmp/'out'/'decisions.json').read_text())

    def test_decisions(self):
        d = self.make(9, 0.01, fail_key='n3')
        dec = d['decision']
        self.assertFalse(dec['undetermined'])
        self.assertEqual(dec['H1_uniform_vs_no_ppi']['label'], 'improved')
        self.assertEqual(dec['H4_uniform_vs_commot']['label'], 'improved')
        self.assertEqual(dec['H3_uniform_vs_permuted_k']['n_perm'], 4)              # perm_002 failed in n3: dropped
        self.assertEqual(dec['perm_seeds_dropped'], ['perm_002'])
        self.assertLessEqual(dec['H3_uniform_vs_permuted_k']['p'], 0.2 + 1e-12)     # 1/(1+4) is the minimum
        self.assertIn('missing', d['excluded'])
        self.assertIn('old_all', d['descriptive'])
        self.assertNotIn('H4_uniform_vs_commot', d['descriptive']['old_all'])

    def test_undetermined(self):
        d = self.make(7, 0.0)
        self.assertTrue(d['decision']['undetermined'])


class PermutationTest(unittest.TestCase):
    def test_p_value(self):
        rng = np.random.default_rng(0)
        tables = {}
        for key in 'abc':
            t = pd.DataFrame({f'perm_{k:03d}': rng.normal(0, 0.01, 50) for k in range(1, 20)})
            t['uniform'] = rng.normal(0.02, 0.01, 50)
            tables[key] = t
        r = ln.permutation_test(tables, range(1, 20))
        self.assertAlmostEqual(r['p'], 1 / 20)
        self.assertEqual(r['label'], 'k_matters')
        tables = {k: t.assign(uniform=t['perm_001']) for k, t in tables.items()}
        self.assertGreater(ln.permutation_test(tables, range(1, 20))['p'], 0.05)


class Registry(unittest.TestCase):
    def test_new_samples(self):
        import multi_data as md
        here = Path(__file__).parent
        ds = pd.read_csv(here/'reports'/'ligand_norm_01'/'datasets.csv', dtype=str, keep_default_na=False)
        new = ds[ds.group == 'new']
        self.assertEqual(set(new.key), set(md.VISIUM_LNORM))
        self.assertFalse(set(md.VISIUM_LNORM) & set(md.VISIUM))
        old_ids = {v[0] for v in md.VISIUM.values()}
        for r in new.itertuples(index=False):
            sample, version, species, cluster = md.VISIUM_LNORM[r.key]
            self.assertNotIn(sample, old_ids)                     # never used before
            self.assertEqual((version, species, cluster), ('1.3.0', r.species, r.cluster))
            self.assertEqual(r.preservation, 'ffpe' if 'FFPE' in sample else 'fresh_frozen')
            self.assertEqual((r.input, r.genes), (f'stage2_input_n_{r.key}', f'stage2_genes_n_{r.key}'))
        old = pd.read_csv(here/'reports'/'plm_ot_multi_01'/'datasets.csv', dtype=str, keep_default_na=False)
        self.assertEqual(set(ds.key[ds.group == 'old']), set(old.key))
        self.assertEqual(set(ds.uniform_reference[ds.uniform_reference != '']),
                         {f'reports/stage2_ppi_03/summary/a_line/{k}_receptor_partial_spearman.csv'
                          for k in ('post', 'ant', 'breast', 'seqfish')})


if __name__ == '__main__':
    unittest.main()
