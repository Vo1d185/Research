"""Tests for ppiscreen.py. The only external input is a clone of the PPIscreenML repository
(--repo, env PPISCREENML_REPO); everything else is built in the temporary directory.

    python -m pytest test_ppiscreen.py -q            # skips the two tests that need the clone
    PPISCREENML_REPO=~/repos/PPIScreenML python -m pytest test_ppiscreen.py -q
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import ppiscreen as P

REPO = os.environ.get('PPISCREENML_REPO', '')
needs_repo = pytest.mark.skipif(not REPO or not Path(REPO).exists(),
                                reason='set PPISCREENML_REPO to a clone of the PPIscreenML repository')


def run(tmp_path, *args):
    cmd = [sys.executable, str(Path(__file__).with_name('ppiscreen.py'))] + [str(a) for a in args]
    return subprocess.run(cmd, capture_output=True, text=True, cwd=tmp_path)


# ------------------------------------------------------------------ the published model
@needs_repo
def test_check_model_reproduces_published_scores(tmp_path):
    out = tmp_path/'check.json'
    r = run(tmp_path, 'check-model', '--repo', REPO, '--output', out)
    assert r.returncode == 0, r.stderr
    j = json.loads(out.read_text())
    assert j['passed'] and j['max_abs_diff'] <= P.REPRO_TOL
    assert j['features'] == P.PUBLISHED_FEATURES and j['rows'] > 0


@needs_repo
def test_published_index_matches_published_names(tmp_path):
    f = pd.read_csv(Path(REPO)/'test_data'/'test_data_results'/'test_data_results_features.csv')
    assert [f.columns[i + 1] for i in P.PUBLISHED_INDEX] == P.PUBLISHED_FEATURES


def test_feature_matrix_rejects_reordered_columns():
    cols = ['File_name'] + [f'c{i}' for i in range(40)]
    df = pd.DataFrame([[0]*len(cols)], columns=cols)
    for i, name in zip(P.PUBLISHED_INDEX, P.PUBLISHED_FEATURES):
        df = df.rename(columns={f'c{i + 3}': name})       # names present, wrong positions
    with pytest.raises(SystemExit):
        P.feature_matrix(df)


# ------------------------------------------------------------------ folding jobs
def test_ecd_cut_uses_the_transmembrane_peptide():
    seq = 'A'*30 + 'IAIYCIGVFLIACMVVTVILC' + 'K'*40
    assert P.ecd_cut(seq, 'IAIYCIGVFLIACMVVTVILC') == 'A'*30
    with pytest.raises(SystemExit):
        P.ecd_cut(seq, 'WWWWWW')


def test_make_fasta_writes_pairs_and_manifest(tmp_path):
    pairs = pd.DataFrame([dict(pair_id='p1', name_a='L', seq_a='AAAA', name_b='R', seq_b='CCCC'),
                          dict(pair_id='p2', name_a='L', seq_a='A'*10, name_b='R', seq_b='C'*10)])
    pairs.to_csv(tmp_path/'pairs.csv', index=False)
    r = run(tmp_path, 'make-fasta', '--pairs', tmp_path/'pairs.csv', '--output', tmp_path/'jobs',
            '--max-residues', 12)
    assert r.returncode == 0, r.stderr
    assert (tmp_path/'jobs'/'p1.fasta').read_text() == '>p1\nAAAA:CCCC\n'
    assert not (tmp_path/'jobs'/'p2.fasta').exists()          # 20 residues, over the limit
    man = pd.read_csv(tmp_path/'jobs'/'manifest.csv').set_index('pair_id')
    assert man.loc['p1', 'residues'] == 8 and bool(man.loc['p1', 'written'])
    assert not bool(man.loc['p2', 'written'])
    assert man.loc['p1', 'sha_a'] == P.sha_seq('AAAA')


def test_make_fasta_rejects_duplicate_ids(tmp_path):
    pd.DataFrame([dict(pair_id='p', name_a='a', seq_a='A', name_b='b', seq_b='C')]*2).to_csv(
        tmp_path/'d.csv', index=False)
    r = run(tmp_path, 'make-fasta', '--pairs', tmp_path/'d.csv', '--output', tmp_path/'j')
    assert r.returncode != 0 and 'unique' in r.stdout + r.stderr


def test_make_fasta_ecd_cuts_both_chains(tmp_path):
    tm = 'IAIYCIGVFLIACMVVTVILC'
    pd.DataFrame([dict(pair_id='p', name_a='L', seq_a='AAAA', name_b='R', seq_b='C'*5 + tm + 'K'*5,
                       tm_peptide_a='', tm_peptide_b=tm)]).to_csv(tmp_path/'p.csv', index=False)
    r = run(tmp_path, 'make-fasta', '--pairs', tmp_path/'p.csv', '--output', tmp_path/'j', '--ecd')
    assert r.returncode == 0, r.stderr
    assert (tmp_path/'j'/'p.fasta').read_text() == '>p\nAAAA:CCCCC\n'


# ------------------------------------------------------------------ scoring
class FakeBooster:
    def predict(self, dmat, output_margin=True):
        return np.asarray(dmat.values)[:, 0]              # margin = first feature


class FakeXGB:
    __version__ = 'fake'

    class DMatrix:
        def __init__(self, values):
            self.values = values


def features_frame(names, first_feature, nan_rows=()):
    cols = ['File_name'] + [f'c{i}' for i in range(60)]
    df = pd.DataFrame(0.0, index=range(len(names)), columns=cols)
    df['File_name'] = names
    for i, name in zip(P.PUBLISHED_INDEX, P.PUBLISHED_FEATURES):
        df = df.rename(columns={cols[i + 1]: name})
    df[P.PUBLISHED_FEATURES[0]] = first_feature
    for r in nan_rows:
        df.loc[r, P.PUBLISHED_FEATURES[1]] = np.nan
    return df


def test_model_scores_sets_rows_without_interface_to_zero():
    df = features_frame(['a_relaxed_rank_001', 'b_relaxed_rank_001'], [10.0, 10.0], nan_rows=[1])
    s, keep = P.model_scores(FakeBooster(), FakeXGB, df)
    assert keep.tolist() == [True, False]
    assert s[0] == pytest.approx(1/(1 + np.exp(-10.0))) and s[1] == 0.0


def test_score_aggregates_max_over_models_and_fills_missing_pairs(tmp_path, monkeypatch):
    names = [f'p1_relaxed_rank_00{i}_x' for i in (1, 2, 3)] + ['p2_relaxed_rank_001_x']
    df = features_frame(names, [0.0, 3.0, -3.0, 0.0])
    df.to_csv(tmp_path/'feat.csv', index=False)
    pd.DataFrame(dict(pair_id=['p1', 'p2', 'p3'])).to_csv(tmp_path/'manifest.csv', index=False)
    monkeypatch.setattr(P, 'load_booster', lambda repo: (FakeBooster(), FakeXGB, 'sha'))
    monkeypatch.setattr(P, 'digest', lambda p: 'sha')
    args = argparse_ns(features=[tmp_path/'feat.csv'], repo='unused', manifest=tmp_path/'manifest.csv',
                       output=tmp_path/'scores.csv')
    P.score(args)
    out = pd.read_csv(tmp_path/'scores.csv').set_index('pair_id')
    assert out.loc['p1', 'score'] == pytest.approx(1/(1 + np.exp(-3.0)))     # max of the three models
    assert out.loc['p1', 'n_models'] == 3 and out.loc['p2', 'n_models'] == 1
    assert out.loc['p3', 'score'] == 0.0 and out.loc['p3', 'n_models'] == 0  # no model at all
    rep = json.loads((tmp_path/'scores_report.json').read_text())
    assert rep['aggregate'] == 'max' and rep['pairs_without_models'] == 1


def test_score_excludes_unrelaxed_models(tmp_path, monkeypatch):
    names = ['p1_relaxed_rank_001_x', 'p1_unrelaxed_rank_001_x', 'p1_unrelaxed_rank_002_x']
    df = features_frame(names, [0.0, 9.0, 9.0])        # the unrelaxed models would score far higher
    df.to_csv(tmp_path/'feat.csv', index=False)
    pd.DataFrame(dict(pair_id=['p1'])).to_csv(tmp_path/'manifest.csv', index=False)
    monkeypatch.setattr(P, 'load_booster', lambda repo: (FakeBooster(), FakeXGB, 'sha'))
    monkeypatch.setattr(P, 'digest', lambda p: 'sha')
    P.score(argparse_ns(features=[tmp_path/'feat.csv'], repo='unused',
                        manifest=tmp_path/'manifest.csv', output=tmp_path/'scores.csv'))
    out = pd.read_csv(tmp_path/'scores.csv').set_index('pair_id')
    assert out.loc['p1', 'n_models'] == 1
    assert out.loc['p1', 'score'] == pytest.approx(0.5)          # sigmoid(0), the relaxed model
    rep = json.loads((tmp_path/'scores_report.json').read_text())
    assert rep['models_excluded_not_relaxed'] == 2


def test_score_rejects_more_than_five_models_per_pair(tmp_path, monkeypatch):
    names = [f'p1_relaxed_rank_00{i}_x' for i in range(1, 7)]
    features_frame(names, [0.0]*6).to_csv(tmp_path/'feat.csv', index=False)
    pd.DataFrame(dict(pair_id=['p1'])).to_csv(tmp_path/'manifest.csv', index=False)
    monkeypatch.setattr(P, 'load_booster', lambda repo: (FakeBooster(), FakeXGB, 'sha'))
    monkeypatch.setattr(P, 'digest', lambda p: 'sha')
    with pytest.raises(SystemExit):
        P.score(argparse_ns(features=[tmp_path/'feat.csv'], repo='unused',
                            manifest=tmp_path/'manifest.csv', output=tmp_path/'scores.csv'))


def argparse_ns(**kw):
    import types
    return types.SimpleNamespace(**kw)


# ------------------------------------------------------------------ screens
def test_binom_p():
    assert P.binom_p(10, 10) == pytest.approx(0.5**10)
    assert P.binom_p(0, 10) == pytest.approx(1.0)
    assert P.binom_p(8, 10) == pytest.approx(56*0.5**10)


def test_eval_fgfr_gate(tmp_path):
    n = 10
    sc = pd.DataFrame(dict(pair_id=[f'b{i}' for i in range(n)] + [f'o{i}' for i in range(n)],
                           score=[0.9]*n + [0.2]*n))
    sc.to_csv(tmp_path/'s.csv', index=False)
    pd.DataFrame(dict(contrast_id=range(n), pair_binds=[f'b{i}' for i in range(n)],
                      pair_other=[f'o{i}' for i in range(n)])).to_csv(tmp_path/'c.csv', index=False)
    r = run(tmp_path, 'eval-fgfr', '--scores', tmp_path/'s.csv', '--contrasts', tmp_path/'c.csv',
            '--output', tmp_path/'o.json')
    assert r.returncode == 0, r.stderr
    j = json.loads((tmp_path/'o.json').read_text())
    assert j['correct_order'] == 10 and j['passed'] and j['delta']['median_abs'] == pytest.approx(0.7)


def test_eval_fgfr_fails_when_separation_is_tiny(tmp_path):
    n = 10
    pd.DataFrame(dict(pair_id=[f'b{i}' for i in range(n)] + [f'o{i}' for i in range(n)],
                      score=[0.9]*n + [0.899]*n)).to_csv(tmp_path/'s.csv', index=False)
    pd.DataFrame(dict(contrast_id=range(n), pair_binds=[f'b{i}' for i in range(n)],
                      pair_other=[f'o{i}' for i in range(n)])).to_csv(tmp_path/'c.csv', index=False)
    run(tmp_path, 'eval-fgfr', '--scores', tmp_path/'s.csv', '--contrasts', tmp_path/'c.csv',
        '--output', tmp_path/'o.json')
    j = json.loads((tmp_path/'o.json').read_text())
    assert j['correct_order'] == 10 and not j['passed']        # ordering right, separation useless


def test_eval_rank_splits_ties(tmp_path):
    rows = [dict(contrast_id='c1', pair_id='a', is_reference=1),
            dict(contrast_id='c1', pair_id='b', is_reference=0),
            dict(contrast_id='c2', pair_id='c', is_reference=1),
            dict(contrast_id='c2', pair_id='d', is_reference=0)]
    pd.DataFrame(rows).to_csv(tmp_path/'c.csv', index=False)
    pd.DataFrame(dict(pair_id=['a', 'b', 'c', 'd'], score=[0.5, 0.5, 0.9, 0.1])).to_csv(
        tmp_path/'s.csv', index=False)
    run(tmp_path, 'eval-rank', '--scores', tmp_path/'s.csv', '--contrasts', tmp_path/'c.csv',
        '--output', tmp_path/'o.json')
    j = json.loads((tmp_path/'o.json').read_text())
    assert j['contrasts'] == 2 and j['hit_at_1'] == pytest.approx(0.75)   # 0.5 for the tie, 1 for c2


def test_eval_lr_auroc_matches_hand_value(tmp_path):
    pd.DataFrame(dict(pair_id=list('abcd'), score=[0.9, 0.8, 0.7, 0.6])).to_csv(tmp_path/'s.csv', index=False)
    pd.DataFrame(dict(pair_id=list('abcd'), ligand=['L']*4, label=[1, 0, 1, 0])).to_csv(
        tmp_path/'l.csv', index=False)
    run(tmp_path, 'eval-lr', '--scores', tmp_path/'s.csv', '--labels', tmp_path/'l.csv',
        '--output', tmp_path/'o.json')
    j = json.loads((tmp_path/'o.json').read_text())
    assert j['auroc'] == pytest.approx(0.75)


# ------------------------------------------------------------------ S for the OT
def test_to_s_floors_zero_and_imputes(tmp_path):
    pd.DataFrame(dict(pair_id=['p1', 'p2'], score=[0.0, 0.8])).to_csv(tmp_path/'s.csv', index=False)
    pd.DataFrame(dict(pair_id=['p1', 'p2', 'p3'], ligand=['A', 'B', 'C'],
                      receptor=['X', 'Y', 'Z'])).to_csv(tmp_path/'p.csv', index=False)
    r = run(tmp_path, 'to-s', '--scores', tmp_path/'s.csv', '--pairs', tmp_path/'p.csv',
            '--output', tmp_path/'S.csv')
    assert r.returncode == 0, r.stderr
    s = pd.read_csv(tmp_path/'S.csv').set_index('ligand').s
    assert s['A'] == pytest.approx(P.S_FLOOR) and s['B'] == pytest.approx(0.8)
    assert s['C'] == pytest.approx(0.4)                      # median of the scored pairs
    rep = json.loads((tmp_path/'S_report.json').read_text())
    assert rep['floored'] == 1 and rep['imputed'] == 1 and np.isfinite(rep['log_s_sd'])


def test_to_s_reports_beta_that_matches_the_reference_spread(tmp_path):
    pd.DataFrame(dict(pair_id=['p1', 'p2'], score=[0.01, 1.0])).to_csv(tmp_path/'s.csv', index=False)
    pd.DataFrame(dict(pair_id=['p1', 'p2'], ligand=['A', 'B'], receptor=['X', 'Y'])).to_csv(
        tmp_path/'p.csv', index=False)
    pd.DataFrame(dict(ligand=['A', 'B'], receptor=['X', 'Y'], s=[0.9, 1.0])).to_csv(
        tmp_path/'ref.csv', index=False)
    run(tmp_path, 'to-s', '--scores', tmp_path/'s.csv', '--pairs', tmp_path/'p.csv',
        '--reference', tmp_path/'ref.csv', '--output', tmp_path/'S.csv')
    rep = json.loads((tmp_path/'S_report.json').read_text())['reference']
    assert rep['pairs'] == 2
    expect = rep['log_s_sd_reference']/rep['log_s_sd_new']
    assert rep['beta_matching_spread'] == pytest.approx(expect) and rep['beta_matching_spread'] < 1


# ------------------------------------------------------------------ decisions
def per_lr(seed, shift):
    rng = np.random.default_rng(seed)
    n = 60
    return pd.DataFrame(dict(ligand=[f'L{i}' for i in range(n)], receptor=[f'R{i}' for i in range(n)],
                             spearman=rng.normal(0.2, 0.05, n) + shift))


def test_paired_labels_improved_worse_uncertain():
    a, b = per_lr(1, 0.10), per_lr(1, 0.0)
    tables = {'d1': {'x': a, 'y': b}}
    assert P.paired(tables, 'x', 'y', ['d1'])['pooled']['label'] == 'improved'
    assert P.paired(tables, 'y', 'x', ['d1'])['pooled']['label'] == 'worse'
    assert P.paired({'d1': {'x': a, 'y': a}}, 'x', 'y', ['d1'])['pooled']['label'] == 'uncertain'


def test_paired_rejects_different_pair_sets():
    a = per_lr(1, 0.1)
    b = per_lr(1, 0.0).iloc[:-5]
    with pytest.raises(SystemExit):
        P.paired({'d1': {'x': a, 'y': b}}, 'x', 'y', ['d1'])


def test_summarise_writes_decisions(tmp_path):
    for cond, shift in [('ours_ppiscreen', 0.10), ('ours_raw', 0.0), ('ours_no_ppi', 0.0)]:
        for lvl, sub in [('spot', Path('ours')/cond/'per_lr.csv'), ('cluster', Path('cluster')/f'{cond}.csv')]:
            p = tmp_path/'runs'/'post'/sub
            p.parent.mkdir(parents=True, exist_ok=True)
            per_lr(1, shift).to_csv(p, index=False)
    for sub in [Path('commot_eval')/'commot_rerun_per_lr.csv', Path('cluster')/'commot_rerun.csv']:
        p = tmp_path/'runs'/'post'/sub
        p.parent.mkdir(parents=True, exist_ok=True)
        per_lr(1, 0.0).to_csv(p, index=False)
    r = run(tmp_path, 'summarise', '--runs', tmp_path/'runs', '--output', tmp_path/'summary',
            '--dataset', 'post')
    assert r.returncode == 0, r.stderr
    j = json.loads((tmp_path/'summary'/'decisions.json').read_text())
    assert j['decisions']['P1']['pooled']['label'] == 'improved'
    assert j['decisions']['P3']['pooled']['label'] == 'improved'
    assert (tmp_path/'summary'/'cluster_level.csv').exists()
