"""plm_ot_multi_01, exploratory (written after the results were seen): structure of new S' and total transport.

Reads only committed files (scores/, summary/); writes one JSON. Environment: commot-research (numpy, pandas, scipy).
  python reports/plm_ot_multi_01/explore_sprime.py --scores reports/plm_ot_multi_01/scores \
      --summary reports/plm_ot_multi_01/summary --output reports/plm_ot_multi_01/exploratory_sprime.json
Smoke test: python reports/plm_ot_multi_01/explore_sprime.py --selftest
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def sprime_structure(combo, isoforms):
    """Gene pairs with >= 2 combinations and all combinations scored (others fall back to 1/n by plan 2.2)."""
    length = dict(zip(isoforms.isoform_id, isoforms.length))
    canon = dict(zip(isoforms.isoform_id, isoforms.is_canonical.astype(bool)))
    key = ['ligand', 'receptor']
    genes = combo.groupby(key).size()
    m = combo[combo.n_combos >= 2].copy()
    scored = m.groupby(key).s_raw.transform(lambda x: x.notna().all()).astype(bool)
    n_multi, n_fallback = m.groupby(key).ngroups, m[~scored].groupby(key).ngroups
    m = m[scored].copy()
    m['ratio'] = m.s_prime * m.n_combos                      # 1 = exactly the uniform value 1/n
    m['length'] = m.ligand_isoform.map(length).fillna(0) + m.receptor_isoform.map(length).fillna(0)
    m['canonical'] = [all(canon.get(x, True) for x in (a, b) if isinstance(x, str))
                      for a, b in zip(m.ligand_isoform, m.receptor_isoform)]
    rho = []
    for _, g in m.groupby(key):
        if g.length.nunique() > 1 and g.s_prime.nunique() > 1:
            rho.append(spearmanr(g.length, g.s_prime).correlation)
    rho = np.array(rho)
    top = m.loc[m.groupby(key).s_prime.idxmax()].set_index(key)
    longest = m.groupby(key).length.max()
    lsp, lin = np.log(m.s_prime), np.log(1 / m.n_combos)
    q = [0.05, 0.25, 0.5, 0.75, 0.95]
    return dict(
        gene_pairs=int(len(genes)), gene_pairs_single_combination=int((combo.groupby(key).n_combos.first() == 1).sum()),
        gene_pairs_multi=int(n_multi), gene_pairs_multi_fallback_1_over_n=int(n_fallback),
        gene_pairs_multi_scored=int(m.groupby(key).ngroups), combinations_multi_scored=int(len(m)),
        ratio_sprime_times_n_quantiles=dict(zip(map(str, q), np.round(m.ratio.quantile(q).values, 4).tolist())),
        frac_combinations_within_10pct_of_1_over_n=round(float(((m.ratio > 0.9) & (m.ratio < 1.1)).mean()), 4),
        gene_pairs_max_ratio_above_1_5=int((m.groupby(key).ratio.max() > 1.5).sum()),
        var_log_sprime_explained_by_log_1_over_n=round(float(1 - np.var(lsp - lin) / np.var(lsp)), 4),
        within_pair_spearman_length_vs_sprime=dict(pairs=int(len(rho)), median=round(float(np.median(rho)), 4),
                                                    frac_positive=round(float((rho > 0).mean()), 4)),
        top_combination_is_canonical=round(float(top.canonical.mean()), 4),
        top_combination_is_longest=round(float((top.length == longest.reindex(top.index)).mean()), 4),
        median_ratio_canonical=round(float(m[m.canonical].ratio.median()), 4),
        median_ratio_noncanonical=round(float(m[~m.canonical].ratio.median()), 4))


def transport(decisions):
    rows = []
    for k, v in decisions['per_dataset'].items():
        s = v['status']; n0 = s['no_s']['total_transport']
        rows.append(dict(key=k, group=v['group'], **{f'{c}_over_no_s': s[c]['total_transport'] / n0
                                                       for c in ('commot', 'raw_s', 'new_sprime')}))
    t = pd.DataFrame(rows)
    new = t[t.group == 'new']
    return dict(per_dataset=t.round(4).to_dict('records'),
                new_datasets={c: dict(min=round(float(new[c].min()), 4), median=round(float(new[c].median()), 4),
                                      max=round(float(new[c].max()), 4))
                              for c in t.columns if c.endswith('_over_no_s')})


def main(a):
    out = dict(status='exploratory (written after the results of plm_ot_multi_01 were seen)', sprime={})
    for sp in ('mouse', 'human'):
        out['sprime'][sp] = sprime_structure(pd.read_csv(Path(a.scores)/sp/'combo'/'combo_scores.csv'),
                                             pd.read_csv(Path(a.scores)/sp/'isoforms'/'isoforms.csv'))
    out['transport'] = transport(json.loads((Path(a.summary)/'decisions.json').read_text()))
    Path(a.output).write_text(json.dumps(out, indent=1))
    print(json.dumps({sp: {k: v for k, v in out['sprime'][sp].items() if not isinstance(v, dict)} for sp in out['sprime']}))
    print(json.dumps(out['transport']['new_datasets']))


def selftest():
    iso = pd.DataFrame(dict(isoform_id=['A-1', 'A-2', 'B'], length=[300, 100, 400], is_canonical=[True, False, True]))
    combo = pd.DataFrame(dict(ligand=['A', 'A', 'C'], receptor=['B', 'B', 'D'], ligand_isoform=['A-1', 'A-2', None],
                              receptor_isoform=[None, None, None], n_combos=[2, 2, 1], s_raw=[0.9, 0.1, 0.5],
                              s_prime=[0.9, 0.1, 1.0]))
    r = sprime_structure(combo, iso)
    assert r['gene_pairs'] == 2 and r['gene_pairs_multi_scored'] == 1 and r['top_combination_is_canonical'] == 1.0
    assert abs(r['ratio_sprime_times_n_quantiles']['0.5'] - 1.0) < 1e-9
    print('selftest ok')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--scores'); p.add_argument('--summary'); p.add_argument('--output'); p.add_argument('--selftest', action='store_true')
    a = p.parse_args()
    selftest() if a.selftest else main(a)
