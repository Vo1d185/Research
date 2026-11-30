"""sprime_new.py (reports/sprime_new_01/plan.md): registry, score gate, regression gate, summary."""
import argparse
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

import sprime_new as sn

HERE = Path(__file__).parent


class Registry(unittest.TestCase):
    def test_new_samples(self):
        import multi_data as md
        ds = pd.read_csv(HERE/'reports'/'sprime_new_01'/'datasets.csv', dtype=str, keep_default_na=False)
        self.assertEqual(list(ds.key), list(md.VISIUM_NEW))
        self.assertEqual(set(ds.group), {'new'})
        self.assertFalse(set(md.VISIUM_NEW) & set(md.VISIUM))
        old_ids = {v[0] for v in md.VISIUM.values()}
        for r in ds.itertuples(index=False):
            sample, version, species, cluster = md.VISIUM_NEW[r.key]
            self.assertNotIn(sample, old_ids)                         # never used before
            self.assertEqual((version, species, cluster), ('1.3.0', r.species, r.cluster))
            self.assertEqual(r.preservation, 'ffpe' if 'FFPE' in sample else 'fresh_frozen')
            self.assertEqual((r.input, r.genes), (f'stage2_input_n_{r.key}', f'stage2_genes_n_{r.key}'))
            self.assertEqual(r.db, 'data/scseqcomm' if species == 'mouse' else 'data/scseqcomm_human')
        self.assertGreaterEqual(ds.cluster.nunique(), sn.MIN_CLUSTERS)
        self.assertTrue(ds.sha256_h5.str.fullmatch('[0-9a-f]{64}').all() and ds.sha256_spatial.str.fullmatch('[0-9a-f]{64}').all())
        self.assertEqual(sorted(md.SAMPLES), sorted({**md.VISIUM, **md.VISIUM_NEW}))


class SeqGate(unittest.TestCase):
    def files(self, tmp, new_ab, changed=False, extra_old=False):
        tmp = Path(tmp)
        old = pd.DataFrame(dict(key=['P1__Q1', 'P1__Q2', 'P2__Q1'] + (['P9__Q9'] * extra_old),
                                AB=[0.5, 0.2, 0.9] + ([0.1] * extra_old), BA=[0.4, 0.3, 0.8] + ([0.1] * extra_old)))
        new = pd.DataFrame(dict(key=['P1__Q1', 'P1__Q2', 'P2__Q1', 'P3__Q1'], AB=[new_ab, 0.2, 0.9, 0.7],
                                BA=[0.4, 0.3, 0.8, 0.6]))
        seq = lambda d: pd.DataFrame(dict(accession=list(d), sequence_sha256=list(d.values())))
        base = dict(P1='a', P2='b', Q1='c', Q2='d', P3='e', P9='z', Q9='y')
        seq(base).to_csv(tmp/'old_seq.csv', index=False)
        seq({**base, 'P2': 'B'} if changed else base).to_csv(tmp/'new_seq.csv', index=False)
        old.to_csv(tmp/'old.csv', index=False); new.to_csv(tmp/'new.csv', index=False)
        return argparse.Namespace(new_scores=str(tmp/'new.csv'), new_seqs=str(tmp/'new_seq.csv'),
                                  old_scores=str(tmp/'old.csv'), old_seqs=str(tmp/'old_seq.csv'), id_column='accession',
                                  output=str(tmp/'gate.json'), record_only=False)

    def test_compare(self):
        tmp = tempfile.mkdtemp()
        a = self.files(tmp, 0.5 + 5e-5, changed=True)
        r = sn.compare_scores(pd.read_csv(a.new_scores), pd.read_csv(a.old_scores),
                              sn.sequence_sha(a.new_seqs, 'accession'), sn.sequence_sha(a.old_seqs, 'accession'))
        self.assertEqual((r['common_keys'], r['compared'], r['skipped_sequence_changed']), (3, 2, 1))
        self.assertAlmostEqual(r['max_abs_diff'], 5e-5)

    def test_gate_fails_on_difference_and_on_too_few(self):
        tmp = tempfile.mkdtemp()
        a = self.files(tmp, 0.6)
        with self.assertRaises(Exception):
            sn.seq_gate(a)
        self.assertFalse(json.loads(Path(a.output).read_text())['passed'])
        a = self.files(tempfile.mkdtemp(), 0.5)                       # identical, but only 3 < MIN_COMPARED pairs
        with self.assertRaises(Exception):
            sn.seq_gate(a)
        a.record_only = True
        a.output = str(Path(a.output).with_name('gate2.json'))
        sn.seq_gate(a)                                               # smoke: recorded, not enforced
        self.assertFalse(json.loads(Path(a.output).read_text())['enforced'])

    def test_gate_passes(self):
        tmp = Path(tempfile.mkdtemp())
        keys = [f'P{i}__Q{i}' for i in range(30)]
        d = pd.DataFrame(dict(key=keys, AB=np.linspace(0, 1, 30), BA=np.linspace(1, 0, 30)))
        d.to_csv(tmp/'old.csv', index=False); (d.assign(AB=d.AB + 1e-6)).to_csv(tmp/'new.csv', index=False)
        ids = [k for key in keys for k in key.split('__')]
        pd.DataFrame(dict(accession=ids, sequence_sha256=ids)).to_csv(tmp/'seq.csv', index=False)
        sn.seq_gate(argparse.Namespace(new_scores=str(tmp/'new.csv'), new_seqs=str(tmp/'seq.csv'),
                                       old_scores=str(tmp/'old.csv'), old_seqs=str(tmp/'seq.csv'), id_column='accession',
                                       output=str(tmp/'g.json'), record_only=False))
        self.assertTrue(json.loads((tmp/'g.json').read_text())['passed'])


def write_case(folder, receptors, values, error=''):
    folder.mkdir(parents=True)
    (folder/'case.json').write_text(json.dumps(dict(error=error, device='cuda', niter=30, cap_reached=False, entries=10,
                                                    rows=5, seconds=1.0, total_transport=float(np.sum(values) + 10))))
    if not error:
        pd.DataFrame([dict(receptor=r, top_tf=t, partial_spearman=v) for r, v in zip(receptors, values)
                      for t in (10, 5, 20)]).to_csv(folder/'metrics.csv', index=False)


class UniprotGate(unittest.TestCase):
    def folder(self, tmp, pm_accessions, iso_accessions, fetched_from_same=True):
        tmp = Path(tmp)
        pd.DataFrame(dict(lr_symbol=[f'G{i}' for i in range(len(pm_accessions))], accession=pm_accessions)
                     ).to_csv(tmp/'protein_map.csv', index=False)
        f = tmp/'fetch'; f.mkdir()
        pd.DataFrame(dict(gene='g', accession=iso_accessions, isoform_id=iso_accessions)).to_csv(f/'isoforms.csv', index=False)
        other = tmp/'other_map.csv'; other.write_text('lr_symbol,accession\nX,P9\n')
        (f/'fetch.json').write_text(json.dumps(dict(
            status='complete', protein_map=str(tmp/'protein_map.csv'),
            protein_map_sha256=sn.file_sha256(tmp/'protein_map.csv' if fetched_from_same else other),
            isoforms_csv_sha256=sn.file_sha256(f/'isoforms.csv'))))
        return argparse.Namespace(protein_map=str(tmp/'protein_map.csv'), fetch_dir=str(f), output=str(tmp/'g.json'))

    def test_pass(self):
        sn.uniprot_gate(self.folder(tempfile.mkdtemp(), ['P1', 'P2', None], ['P1', 'P1', 'P2']))

    def test_stale_cache_fails(self):
        a = self.folder(tempfile.mkdtemp(), ['P1', 'P2', 'P3'], ['P1', 'P2'], fetched_from_same=False)
        with self.assertRaises(Exception):
            sn.uniprot_gate(a)
        r = json.loads(Path(a.output).read_text())
        self.assertEqual((r['missing'], r['same_protein_map'], r['passed']), (1, False, False))

    def test_missing_accession_fails_even_with_same_map(self):
        with self.assertRaises(Exception):
            sn.uniprot_gate(self.folder(tempfile.mkdtemp(), ['P1', 'P2'], ['P1']))

    def test_incomplete_folder(self):
        tmp = Path(tempfile.mkdtemp()); (tmp/'f').mkdir()
        self.assertFalse(sn.uniprot_check(tmp/'nothing.csv', tmp/'f')['passed'])

class RegressionGate(unittest.TestCase):
    def test_tolerance(self):
        tmp = Path(tempfile.mkdtemp())
        rec = [f'R{i}' for i in range(5)]
        write_case(tmp/'runs'/'collapse_no_ppi', rec, np.arange(5) / 10)
        pd.DataFrame(dict(no_s=np.arange(5) / 10 + 1e-8), index=pd.Index(rec, name='receptor')).to_csv(tmp/'ref.csv')
        ns = lambda tol, out: argparse.Namespace(runs=str(tmp/'runs'), case='collapse_no_ppi', reference=str(tmp/'ref.csv'),
                                                 column='no_s', output=str(tmp/out), tol=tol)
        sn.gate(ns(1e-6, 'a.json'))
        with self.assertRaises(Exception):
            sn.gate(ns(1e-12, 'b.json'))


class Summary(unittest.TestCase):
    def make(self, n, shift, fail=None):
        tmp = Path(tempfile.mkdtemp())
        rng = np.random.default_rng(5)
        rows = []
        for i in range(n):
            key = f'd{i}'
            rec = [f'R{j}' for j in range(40)]
            base = rng.normal(0.05, 0.03, 40)
            write_case(tmp/'runs'/key/'ref_commot', rec, base - 0.004)
            write_case(tmp/'runs'/key/'collapse_no_ppi', rec, base)
            write_case(tmp/'runs'/key/'iso_sprime', rec, base + shift + rng.normal(0, 0.001, 40),
                       error='boom' if key == fail else '')
            rows.append(dict(key=key, species='mouse' if i % 2 else 'human', group='new', cluster=f'c{i}',
                             preservation='ffpe' if i % 3 else 'fresh_frozen', source='-', input='-', genes='-', db='-'))
        rows.append(dict(key='gone', species='human', group='new', cluster='cg', preservation='ffpe', source='-',
                         input='-', genes='-', db='-'))
        pd.DataFrame(rows).to_csv(tmp/'datasets.csv', index=False)
        prev = tmp/'prev'; prev.mkdir()
        pd.DataFrame([dict(key='p1', group='new', cluster='pc1'), dict(key='p2', group='new', cluster='pc2'),
                      dict(key='s1', group='seen', cluster='sc')]).to_csv(prev/'datasets.csv', index=False)
        for k in ('p1', 'p2'):
            pd.DataFrame(dict(commot=[0.01, 0.02], no_s=[0.02, 0.03], raw_s=[0, 0], new_sprime=[0.03, 0.04]),
                         index=pd.Index(['R1', 'R2'], name='receptor')).to_csv(prev/f'{k}_receptor_partial_spearman.csv')
        sn.summarise(argparse.Namespace(datasets=str(tmp/'datasets.csv'), runs=str(tmp/'runs'), output=str(tmp/'out'),
                                        previous_datasets=str(prev/'datasets.csv'), previous_summary=str(prev)))
        return json.loads((tmp/'out'/'decisions.json').read_text())

    def test_decisions(self):
        d = self.make(10, 0.01, fail='d4')
        dec = d['decision']
        self.assertFalse(dec['undetermined'])
        self.assertEqual(dec['D1_sprime_vs_commot']['label'], 'improved')
        self.assertEqual(dec['D2_sprime_vs_no_s']['label'], 'improved')
        self.assertEqual(dec['D3_no_s_vs_commot']['label'], 'improved')
        self.assertEqual(dec['D2_sprime_vs_no_s']['datasets'], 9)
        self.assertIn('d4', d['excluded']); self.assertIn('gone', d['excluded'])
        both = d['descriptive']['this_plus_plm_ot_multi_01']
        self.assertEqual(len(both['datasets']), 11)                     # 9 here + the 2 'new' of plm_ot_multi_01
        self.assertIn('top_tf_5', d['descriptive'])
        self.assertAlmostEqual(d['per_dataset']['d0']['transport_vs_no_s']['no_s'], 1.0)

    def test_undetermined(self):
        self.assertTrue(self.make(7, 0.0)['decision']['undetermined'])


if __name__ == '__main__':
    unittest.main()
