"""New S' in the optimal transport (reports/sprime_ot_01/plan.md): isoform-level normalisation of the V12 score,
run on Exp2's two slices with Exp2's protocol.

  S'(i_p, j_q) = S(i_p, j_q) / sum_{p', q'} S(i_p', j_q')      (sum over the isoform combinations of one LR gene pair)

Step 1 (no OT):
  fetch      UniProt entries of the panel genes (Exp2 protein map) + FASTA of every isoform with a sequence
             (status Displayed or Described) -> isoforms.csv, sequences.fasta, fetch.json
  jobs       isoform members per entity, isoform combinations per LR pair, unique sequence pairs -> plm_input.csv
             (both input orders, full length; same format as stage2_ppi.py jobs)
  import     V12 scores -> combo_scores.csv (S per combination = mean of the two orders, max over subunit pairs;
             S' per LR gene pair); canonical gate against Exp2's committed subunit-pair scores
Step 2 (OT, Exp2 setting: eps 0.2, rho 1, r0 50 um, cutoff 363.0757 um, beta 1):
  cases      case list (gates collapse_no_ppi / collapse_raw; iso_one, iso_count, iso_sprime, iso_raw,
             iso_sprime_canon50)
  run        expand entities into isoform members (budget = pi x gene budget), build the cost, solve, sum the
             received signal over the isoforms of each receptor, evaluate with Exp2's evaluator
  gate       collapse cases must equal Exp2's committed receptor tables (|diff| <= 1e-12)
  summarise  decisions E1-E4 per slice, descriptive tables

Environments: commot-research (all subcommands); the scores come from plm_score.py in plminteract.
All paths are arguments; existing outputs are never overwritten.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from research import check

R0_UM = 50.0
A_CUTOFF_UM = 363.0757
SETTING = dict(eps=0.2, rho=1.0, nitermax=50000)
SEP = '|'                          # member name = entity|isoform_id for split entities
SEQ_STATUS = ('Displayed', 'Described')
UA = 'isoform-commot-research/1.0'
CANON_GATE_TOL = 1e-4              # V12 score of canonical x canonical vs Exp2's committed value
REGRESSION_TOL = 1e-12
N_BOOT, BOOT_SEED = 1000, 1
CANON_SHARE = 0.5                  # iso_sprime_canon50: canonical isoform gets 0.5, the others share 0.5


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def sha256_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False, default=str))


def fresh(path):
    path = Path(path)
    check(not path.exists(), f'{path} exists; use a new output path')
    path.mkdir(parents=True)
    return path


# ------------------------------------------------------------------ step 1: UniProt
def alt_products(entry):
    """[(isoform_id, name, status)] of the ALTERNATIVE PRODUCTS comment, in UniProt order. One row per isoform:
    an isoform can carry several ids (e.g. Ncam1 isoform 3 = P13595-3 and P13594-1, a secondary accession);
    the id starting with the entry's own accession is used, otherwise the first one."""
    acc = entry.get('primaryAccession', '')
    out = []
    for c in entry.get('comments', []):
        if c.get('commentType') != 'ALTERNATIVE PRODUCTS':
            continue
        for i in c.get('isoforms', []):
            ids = i.get('isoformIds', [])
            if not ids:
                continue
            own = [x for x in ids if x.startswith(acc + '-')]
            out.append(((own or ids)[0], i.get('name', {}).get('value', ''), i.get('isoformSequenceStatus', '')))
    return out


def isoform_rows(gene, acc, entry, fasta_of):
    """Isoforms with a sequence. No ALTERNATIVE PRODUCTS comment -> one row, the canonical entry (id = accession).
    fasta_of(isoform_id) -> sequence (only called for Described isoforms)."""
    canonical_seq = entry['sequence']['value']
    listed = [(i, n, s) for i, n, s in alt_products(entry) if s in SEQ_STATUS]
    if not listed:
        return [dict(gene=gene, accession=acc, isoform_id=acc, isoform_name='', status='no_alternative_products',
                     is_canonical=True, sequence=canonical_seq)]
    check(sum(s == 'Displayed' for _, _, s in listed) == 1, f'{acc}: expected one Displayed isoform')
    rows = []
    for iso, name, status in listed:
        seq = canonical_seq if status == 'Displayed' else fasta_of(iso)
        rows.append(dict(gene=gene, accession=acc, isoform_id=iso, isoform_name=name, status=status,
                         is_canonical=status == 'Displayed', sequence=seq))
    check(len({r['isoform_id'] for r in rows}) == len(rows), f'{acc}: duplicate isoform ids')
    return rows


def parse_fasta(text, expected_id):
    lines = text.strip().splitlines()
    check(len(lines) >= 2 and lines[0].startswith('>'), f'{expected_id}: not a FASTA record')
    check(sum(l.startswith('>') for l in lines) == 1, f'{expected_id}: several FASTA records')
    check(f'|{expected_id}|' in lines[0], f'{expected_id}: header is {lines[0]}')
    return ''.join(lines[1:]).strip().upper()


RETRY_HTTP = (429, 500, 502, 503, 504)
RETRY_ATTEMPTS = 6                 # waits 5, 10, 20, 40, 80 s between attempts


def get_text(url, attempts=RETRY_ATTEMPTS, wait=lambda k: time.sleep(5 * 2 ** k), opener=None):
    """GET url -> (text, X-UniProt-Release header). Retries with exponential back-off on HTTP 429/5xx and on network
    failures (connection reset or closed without response, timeouts, URLError); other HTTP errors are raised at once.
    sprime_paper_01 amendment_01: network failures were not retried before; successful responses are unchanged."""
    import http.client
    import socket
    from urllib.error import HTTPError, URLError
    from urllib.request import Request, urlopen
    opener = opener or (lambda u: urlopen(Request(u, headers={'User-Agent': UA}), timeout=60))
    network = (URLError, http.client.RemoteDisconnected, http.client.IncompleteRead, ConnectionError, TimeoutError,
               socket.timeout)
    for attempt in range(attempts):
        try:
            with opener(url) as r:
                return r.read().decode(), r.headers.get('X-UniProt-Release')
        except HTTPError as e:
            if e.code not in RETRY_HTTP or attempt == attempts - 1:
                raise
        except network:
            if attempt == attempts - 1:
                raise
        wait(attempt)


def fetch(args):
    out = fresh(args.output)
    raw = out/'raw'
    raw.mkdir()
    pm = pd.read_csv(args.protein_map, dtype=str)
    check(pm.lr_symbol.is_unique, 'protein map: one row per gene expected')
    releases, log = set(), []

    def get(url, name):
        text, release = get_text(url)
        releases.add(release)
        (raw/name).write_text(text)
        log.append(dict(url=url, file=name, sha256=sha256_text(text)))
        time.sleep(args.pause)
        return text
    rows = []
    for r in pm.itertuples(index=False):
        entry = json.loads(get(f'https://rest.uniprot.org/uniprotkb/{r.accession}.json', f'{r.accession}.json'))
        check(entry.get('primaryAccession') == r.accession, f'{r.accession}: entry is {entry.get("primaryAccession")}')
        fasta_of = lambda iso: parse_fasta(get(f'https://rest.uniprot.org/uniprotkb/{iso}.fasta', f'{iso}.fasta'), iso)
        rows += isoform_rows(r.lr_symbol, r.accession, entry, fasta_of)
    iso = pd.DataFrame(rows)
    iso['length'] = iso.sequence.str.len()
    iso['sequence_sha256'] = iso.sequence.map(sha256_text)
    canon = iso[iso.is_canonical].set_index('gene').sequence_sha256
    exp2 = pm.set_index('lr_symbol').sequence_sha256
    changed = sorted(g for g in exp2.index if canon.get(g) != exp2[g])
    check(not changed, f'canonical sequence differs from Exp2 for {changed} (UniProt release changed?); stop')
    check(len(releases) == 1, f'several UniProt releases during the fetch: {releases}')
    seqs = iso.drop_duplicates('isoform_id')
    check(len(seqs) == len(iso), 'one isoform id listed under two genes')
    with open(out/'sequences.fasta', 'w') as f:
        for r in seqs.itertuples(index=False):
            f.write(f'>{r.isoform_id}\n{r.sequence}\n')
    iso.drop(columns='sequence').to_csv(out/'isoforms.csv', index=False)
    n_iso = iso.groupby('gene').size()
    write_json(out/'fetch.json', dict(status='complete', fetched_utc=now(), uniprot_release=releases.pop(),
        user_agent=UA, protein_map=str(Path(args.protein_map).resolve()), protein_map_sha256=digest(args.protein_map),
        genes=int(len(n_iso)), genes_with_2plus=int((n_iso >= 2).sum()), isoforms=int(len(iso)),
        isoforms_csv_sha256=digest(out/'isoforms.csv'), sequences_fasta_sha256=digest(out/'sequences.fasta'),
        files=log))
    print(f'{len(n_iso)} genes, {(n_iso >= 2).sum()} with >= 2 isoforms, {len(iso)} isoforms -> {out}')


def load_isoforms(folder):
    folder = Path(folder)
    meta = json.loads((folder/'fetch.json').read_text())
    check(meta.get('status') == 'complete' and digest(folder/'isoforms.csv') == meta['isoforms_csv_sha256']
          and digest(folder/'sequences.fasta') == meta['sequences_fasta_sha256'], 'isoform fetch incomplete or changed')
    iso = pd.read_csv(folder/'isoforms.csv', dtype={'gene': str, 'isoform_id': str, 'accession': str})
    iso['is_canonical'] = iso.is_canonical.astype(str).str.lower() == 'true'
    seqs, name = {}, None
    for line in (folder/'sequences.fasta').read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].strip()
        else:
            seqs[name] = line.strip()
    return iso, seqs, meta


# ------------------------------------------------------------------ members and combinations
def members_table(entities, subunits, iso):
    """entity -> list of (member name, isoform id or None). An entity is split when it is a single gene with >= 2
    isoforms; split members are named entity|isoform_id. Unsplit entities keep their own name (one member)."""
    n = iso.groupby('gene').size().to_dict()
    out = {}
    for e in entities:
        sub = subunits[e]
        check(SEP not in e, f'entity name contains {SEP!r}: {e}')
        if len(sub) == 1 and n.get(sub[0], 0) >= 2:
            ids = iso[iso.gene == sub[0]].isoform_id.tolist()
            out[e] = [(f'{e}{SEP}{i}', i) for i in ids]
        else:
            out[e] = [(e, None)]
    return out


def sequence_ids(entity, isoform_id, subunits, canon_id):
    """Sequence ids standing for one member: the isoform itself, or the canonical id of every subunit
    (None when a subunit has no UniProt entry)."""
    if isoform_id is not None:
        return [isoform_id]
    return [canon_id.get(g) for g in subunits[entity]]


def subunit_pairs(a_ids, b_ids):
    """stage2_ppi.subunit_pairs on sequence ids: a protein with itself skipped unless nothing else is left."""
    sp = [(a, b) for a in a_ids for b in b_ids if a != b]
    return sp or [(a, a) for a in a_ids if a in b_ids]


def pair_key(a, b):
    return '__'.join(sorted((a, b)))


def combo_table(lr, members, subunits, canon_id):
    """One row per isoform combination of every LR pair, in lr order (ligand members outer, receptor inner)."""
    rows = []
    for r in lr.itertuples(index=False):
        n_comb = len(members[r.ligand]) * len(members[r.receptor])
        for lm, li in members[r.ligand]:
            for rm, ri in members[r.receptor]:
                a = sequence_ids(r.ligand, li, subunits, canon_id)
                b = sequence_ids(r.receptor, ri, subunits, canon_id)
                complete = all(x is not None for x in a + b)
                keys = sorted({pair_key(x, y) for x, y in subunit_pairs(a, b)}) if complete else []
                rows.append(dict(ligand=r.ligand, receptor=r.receptor, type=r.type, ligand_member=lm,
                                 receptor_member=rm, ligand_isoform=li or '', receptor_isoform=ri or '',
                                 n_combos=n_comb, complete=complete and bool(keys), keys=';'.join(keys)))
    return pd.DataFrame(rows)


def jobs(args):
    import stage2_ppi as sp
    lr, subunits, hashes = sp.panel(args.input)
    iso, seqs, meta = load_isoforms(args.isoforms)
    canon_id = dict(zip(iso[iso.is_canonical].gene, iso[iso.is_canonical].isoform_id))
    members = members_table(sorted(set(lr.ligand) | set(lr.receptor)), subunits, iso)
    combos = combo_table(lr, members, subunits, canon_id)
    if args.limit_pairs:
        rng = np.random.default_rng(args.seed)
        multi = lr[[len(members[l]) * len(members[r]) >= 2 for l, r in zip(lr.ligand, lr.receptor)]]
        pick = rng.choice(len(multi), size=min(args.limit_pairs, len(multi)), replace=False)
        keep = set(zip(multi.ligand.iloc[pick], multi.receptor.iloc[pick]))
        combos = combos[[(l, r) in keep for l, r in zip(combos.ligand, combos.receptor)]]
    keys = sorted({k for s in combos['keys'] if s for k in s.split(';')})
    out = fresh(args.output)
    rows = []
    for k in keys:
        a, b = k.split('__')
        for order, (q, t) in zip(sp.ORDERS, ((a, b), (b, a))):
            rows.append(dict(pair_id=f'{k}__{order}', key=k, order=order, query_accession=q, text_accession=t,
                             n_tokens=len(seqs[q]) + len(seqs[t]) + 3, query=seqs[q], text=seqs[t]))
    jb = pd.DataFrame(rows)
    jb.to_csv(out/'jobs.csv', index=False)
    jb[['pair_id', 'query', 'text']].to_csv(out/'plm_input.csv', index=False)
    combos.to_csv(out/'combos.csv', index=False)
    per_pair = combos.groupby(['ligand', 'receptor']).n_combos.first()
    info = dict(created_utc=now(), inputs=hashes, isoforms=str(Path(args.isoforms).resolve()),
                uniprot_release=meta['uniprot_release'], isoforms_csv_sha256=meta['isoforms_csv_sha256'],
                limit_pairs=args.limit_pairs, seed=args.seed, n_pairs=int(len(per_pair)),
                n_pairs_2plus_combos=int((per_pair >= 2).sum()), n_combos=int(len(combos)),
                n_combos_incomplete=int((~combos.complete).sum()),
                split_entities=sorted(e for e, m in members.items() if len(m) > 1),
                n_sequence_pairs=len(keys), n_jobs=len(jb), max_tokens=int(jb.n_tokens.max()) if len(jb) else 0,
                n_jobs_over_official_max_tokens=int((jb.n_tokens > sp.OFFICIAL_MAX_TOKENS).sum()),
                plm_input_sha256=digest(out/'plm_input.csv'), combos_sha256=digest(out/'combos.csv'))
    write_json(out/'jobs.json', info)
    print(json.dumps({k: info[k] for k in ['n_pairs', 'n_pairs_2plus_combos', 'n_combos', 'n_combos_incomplete',
                                           'n_sequence_pairs', 'n_jobs', 'max_tokens']}, indent=2))


def combo_scores(combos, seq_scores):
    """S per combination (max over its sequence-pair keys of the two-order mean) and S' within each LR pair.
    A pair with any unscored combination gets s_prime = NaN for every combination (filled at run time)."""
    c = combos.copy()
    c['s_raw'] = [float(seq_scores.loc[k.split(';')].max()) if ok else np.nan
                  for k, ok in zip(c['keys'].fillna(''), c.complete)]
    g = c.groupby(['ligand', 'receptor'], sort=False)
    total = g.s_raw.transform(lambda s: s.sum() if s.notna().all() else np.nan)
    c['s_prime'] = c.s_raw / total
    return c


def import_scores(args):
    import stage2_ppi as sp
    jd = Path(args.jobs)
    info = json.loads((jd/'jobs.json').read_text())
    check(digest(jd/'plm_input.csv') == info['plm_input_sha256'] and digest(jd/'combos.csv') == info['combos_sha256'],
          'Jobs changed after export')
    meta = json.loads(Path(str(args.scores) + '.meta.json').read_text())
    check(meta.get('status') == 'complete' and meta.get('input_sha256') == info['plm_input_sha256'],
          'Scores were not produced from these jobs')
    check(meta.get('checkpoint_sha256') == sp.EXPECTED_CHECKPOINT_SHA256, 'Checkpoint is not the registered humanV12 file')
    jb = pd.read_csv(jd/'jobs.csv', dtype=str)
    sc = pd.read_csv(args.scores, dtype={'pair_id': str})
    check(sc.pair_id.is_unique and set(sc.pair_id) == set(jb.pair_id), 'Every job must be scored exactly once')
    m = jb.merge(sc[['pair_id', 'score', 'n_tokens']], on='pair_id', suffixes=('', '_model'))
    check((m.n_tokens.astype(int) == m.n_tokens_model.astype(int)).all(), 'Token counts differ (truncated input?)')
    check(m.score.between(0, 1).all(), 'Scores outside [0,1]')
    w = m.pivot(index='key', columns='order', values='score')
    w['score'] = w[list(sp.ORDERS)].mean(axis=1)
    combos = pd.read_csv(jd/'combos.csv', dtype={'keys': str, 'ligand_isoform': str, 'receptor_isoform': str},
                         keep_default_na=False, na_values=[])
    combos['complete'] = combos.complete.astype(str).str.lower() == 'true'
    out = fresh(args.output)
    cs = combo_scores(combos, w.score)
    cs.to_csv(out/'combo_scores.csv', index=False)
    w.reset_index().to_csv(out/'sequence_pair_scores.csv', index=False)
    # canonical gate: keys made only of canonical ids must reproduce Exp2's committed subunit-pair scores
    iso, _, _ = load_isoforms(args.isoforms)
    canon_acc = dict(zip(iso[iso.is_canonical].isoform_id, iso[iso.is_canonical].accession))
    ref = pd.read_csv(args.exp2_subunit_scores).set_index('key').score
    rows = []
    for k, v in w.score.items():
        a, b = k.split('__')
        if a in canon_acc and b in canon_acc:
            rk = pair_key(canon_acc[a], canon_acc[b])
            if rk in ref.index:
                rows.append(dict(key=k, exp2_key=rk, score=float(v), exp2=float(ref[rk]), abs_diff=abs(float(v) - float(ref[rk]))))
    gate = pd.DataFrame(rows)
    passed = bool(len(gate)) and float(gate.abs_diff.max()) <= CANON_GATE_TOL
    gate.to_csv(out/'canonical_gate.csv', index=False)
    per_pair = cs.groupby(['ligand', 'receptor'], sort=False)
    spread = per_pair.s_prime.agg(lambda s: float(s.max() - s.min()) if len(s) > 1 else np.nan).dropna()
    n = per_pair.n_combos.first()
    multi = n[n >= 2].index
    ratio = (per_pair.s_prime.max() * n).reindex(multi).dropna()   # max S' relative to the uniform value 1/n
    report = dict(created_utc=now(), jobs=info, scores_sha256=digest(args.scores),
                  combo_scores_sha256=digest(out/'combo_scores.csv'),
                  model={k: meta.get(k) for k in ['checkpoint_name', 'checkpoint_revision', 'checkpoint_sha256',
                                                  'base_model', 'torch', 'transformers', 'device']},
                  canonical_gate=dict(n_keys=int(len(gate)), max_abs_diff=float(gate.abs_diff.max()) if len(gate) else None,
                                      tolerance=CANON_GATE_TOL, passed=passed),
                  n_pairs=int(len(n)), n_pairs_2plus=int(len(multi)), n_combos=int(len(cs)),
                  n_combos_unscored=int(cs.s_raw.isna().sum()),
                  pairs_2plus_sprime_spread=dict(q05_25_50_75_95=[float(x) for x in spread.quantile([.05, .25, .5, .75, .95])])
                  if len(spread) else None,
                  pairs_2plus_max_sprime_times_n=dict(q05_25_50_75_95=[float(x) for x in ratio.quantile([.05, .25, .5, .75, .95])])
                  if len(ratio) else None,
                  note='max S\' x n = 1 means all combinations of the pair scored the same (S\' = 1/n).')
    write_json(out/'score_report.json', report)
    print(json.dumps({k: report[k] for k in ['canonical_gate', 'n_pairs', 'n_pairs_2plus', 'n_combos',
                                            'n_combos_unscored', 'pairs_2plus_max_sprime_times_n']}, indent=2))
    if args.smoke:
        print('smoke: canonical gate recorded, not enforced', flush=True)
    else:
        check(passed, 'canonical gate failed: canonical scores differ from Exp2; stop')


# ------------------------------------------------------------------ step 2: cases and expansion
def case_list():
    c = lambda name, split, s, pi='uniform', group='decision': dict(name=name, split=split, s=s, pi=pi, beta=1.0,
                                                                     group=group, nitermax=SETTING['nitermax'])
    return [c('collapse_no_ppi', False, 'none', group='gate'), c('collapse_raw', False, 'raw_gene', group='gate'),
            c('iso_one', True, 'one'), c('iso_count', True, 'count'), c('iso_sprime', True, 'sprime'),
            c('iso_raw', True, 'raw_iso', group='descriptive'),
            c('iso_sprime_canon50', True, 'sprime', pi='canon50', group='descriptive')]


def cases_cmd(args):
    out = Path(args.output)
    check(not out.exists(), f'{out} exists')
    out.parent.mkdir(parents=True, exist_ok=True)
    write_json(out, dict(created_utc=now(), setting=SETTING, r0_um=R0_UM, cutoff_um=A_CUTOFF_UM, cases=case_list()))
    print(f'{len(case_list())} cases -> {out}')


def pi_weights(members, iso, scheme):
    """member -> share of its entity's budget. Unsplit: 1. uniform: 1/n. canon50: canonical 0.5, others 0.5/(n-1)."""
    canon = set(iso[iso.is_canonical].isoform_id)
    w = {}
    for e, ms in members.items():
        if len(ms) == 1:
            w[ms[0][0]] = 1.0
            continue
        for m, i in ms:
            if scheme == 'uniform':
                w[m] = 1.0 / len(ms)
            else:
                check(scheme == 'canon50', f'unknown pi scheme {scheme}')
                w[m] = CANON_SHARE if i in canon else (1 - CANON_SHARE) / (len(ms) - 1)
    return w


def effective_s(table, spec):
    """S per row of the expanded LR table (collapse or isoform rows).
    none / one: 1. raw_gene: Exp2's gene-level S (s_raw), unscored -> type median (stage2_s rule).
    count: 1/n_combos. sprime: S'; a pair with any unscored combination -> 1/n_combos.
    raw_iso: S per combination, unscored -> median of scored combinations of the same type."""
    s = spec['s']
    if s in ('none', 'one'):
        return np.ones(len(table))
    if s == 'count':
        return 1.0 / table.n_combos.to_numpy(float)
    if s == 'sprime':
        v = table.s_prime.to_numpy(float)
        return np.where(np.isfinite(v), v, 1.0 / table.n_combos.to_numpy(float))
    check(s in ('raw_gene', 'raw_iso'), f'unknown S {s}')
    v = table.s_raw.to_numpy(float)
    ok = np.isfinite(v)
    med = {t: float(np.median(v[ok & (table.type == t).to_numpy()])) for t in sorted(table.type.unique())}
    return np.where(ok, v, table.type.map(med).to_numpy(float))


def expand(lr, x, members, weights, combos):
    """Expanded LR table (lr order; combinations in combos order), member budgets, member -> entity maps."""
    tab = lr[['ligand', 'receptor', 'type']].merge(
        combos[['ligand', 'receptor', 'ligand_member', 'receptor_member', 'n_combos', 's_raw', 's_prime']],
        on=['ligand', 'receptor'], how='left', sort=False)
    check(tab.ligand_member.notna().all(), 'LR pair without combinations')
    want = sum(len(members[l]) * len(members[r]) for l, r in zip(lr.ligand, lr.receptor))
    check(len(tab) == want, f'combination table has {len(tab)} rows for this panel, expected {want}')
    check(not tab.duplicated(['ligand_member', 'receptor_member']).any(), 'duplicate member pair')
    entity_of = {m: e for e, ms in members.items() for m, _ in ms}
    cols = {}
    for m in sorted(set(tab.ligand_member) | set(tab.receptor_member)):
        cols[m] = x[entity_of[m]].to_numpy(float) * weights[m]
    xe = pd.DataFrame(cols, index=x.index)
    return tab.rename(columns={'ligand': 'ligand_entity', 'receptor': 'receptor_entity',
                               'ligand_member': 'ligand', 'receptor_member': 'receptor'}), xe, entity_of


def aggregate(per_member, entity_of):
    out = {}
    for m, sig in per_member.items():
        e = entity_of[m]
        out[e] = out.get(e, 0) + sig
    return out


def collapse_combos(lr, pairs):
    """Combination table for the gate cases: one row per pair, Exp2 gene-level S."""
    c = lr[['ligand', 'receptor', 'type']].copy()
    c['ligand_member'], c['receptor_member'], c['n_combos'] = c.ligand, c.receptor, 1
    c['s_raw'], c['s_prime'] = pairs.s_raw.to_numpy(float), np.nan
    return c


def run(args):
    import exp2x
    import plans
    import stage2
    import stage2_s as ss
    cases = {c['name']: c for c in json.loads(Path(args.cases).read_text())['cases']}
    prep, cfg, x, spatial, lr, ligands, receptors, a0, b0, edges = exp2x.load_input(args.input, A_CUTOFF_UM)
    pairs = exp2x.scores_for(args, lr)                       # Exp2's gene-level S (designs), lr order
    iso, _, _ = load_isoforms(args.isoforms)
    meta = json.loads((Path(args.combo_scores).parent/'score_report.json').read_text())
    check(meta['combo_scores_sha256'] == digest(args.combo_scores) and meta['canonical_gate']['passed'],
          'combo scores changed or canonical gate not passed')
    combos_all = pd.read_csv(args.combo_scores, keep_default_na=False, na_values=[''],
                             dtype={'ligand_isoform': str, 'receptor_isoform': str, 'keys': str})
    import stage2_ppi as sp
    _, subunits, _ = sp.panel([args.input])
    ev = ss.Evaluation(args.input, args.genes, args.db)
    n = len(x)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    for name in args.case:
        case = cases[name]
        target = out/name
        if (target/'case.json').exists():
            continue
        target.mkdir(exist_ok=True)
        if args.nitermax:
            case = dict(case, nitermax=args.nitermax)   # smoke only
        if case['split']:
            members = members_table(sorted(set(lr.ligand) | set(lr.receptor)), subunits, iso)
            combos = combos_all
        else:
            members = {e: [(e, None)] for e in set(lr.ligand) | set(lr.receptor)}
            combos = collapse_combos(lr, pairs)
        weights = pi_weights(members, iso, case['pi'])
        tab, xe, entity_of = expand(lr, x, members, weights, combos)
        s = effective_s(tab, case)
        check(np.isfinite(s).all() and (s > 0).all(), 'S must be positive and finite')
        lig_m, rec_m = sorted(tab.ligand.unique()), sorted(tab.receptor.unique())
        a, b = xe[lig_m].to_numpy().T.reshape(-1), xe[rec_m].to_numpy().T.reshape(-1)
        lr_case = tab[['ligand', 'receptor', 'type']].reset_index(drop=True)
        row, col, c0, d, p = stage2.build_sparse_cost(lr_case, lig_m, rec_m, a, b, n, edges, R0_UM)
        c = c0 + case['beta'] * (-np.log(s))[p]
        start, error = time.time(), ''
        try:
            T, info = ss.solve(row, col, c, a, b, dict(eps=SETTING['eps'], rho=SETTING['rho']), case['nitermax'], args.device)
        except ValueError as e:
            T, info, error = None, {}, str(e)
        seconds = time.time() - start
        rec = dict(case=case, dataset=args.dataset, device=args.device, input=str(Path(args.input).resolve()),
                   combo_scores_sha256=digest(args.combo_scores), cutoff_um=cfg['diffusion_cutoff_um'],
                   members=int(len(entity_of)), split_entities=int(sum(len(m) > 1 for m in members.values())),
                   rows=int(len(tab)), entries=int(len(c)), seconds=round(seconds, 1), error=error,
                   niter=info.get('niter'), cap_reached=info.get('cap_reached'),
                   checks={k: v for k, v in info.items() if k.startswith(('mass', 'kkt', 'max', 'row', 'shape'))},
                   total_transport=float(T.sum()) if T is not None else None,
                   s_eff=dict(min=float(s.min()), max=float(s.max()), n_rows=int(len(s))))
        if T is not None:
            plan = dict(sparse=True, ligands=np.asarray(lig_m, str), receptors=np.asarray(rec_m, str), row=row, col=col, T=T)
            per_row, per_member = plans.received_signal(plan, lr_case, n)
            per_receptor = aggregate(per_member, entity_of)
            ev.metrics(per_receptor).to_csv(target/'metrics.csv', index=False)
            mass = pd.DataFrame(dict(ligand=tab.ligand_entity, receptor=tab.receptor_entity, type=tab.type,
                                     ligand_member=tab.ligand, receptor_member=tab.receptor, n_combos=tab.n_combos, s_eff=s,
                                     transported=[float(per_row[(l, r)].sum()) for l, r in zip(tab.ligand, tab.receptor)]))
            mass.to_csv(target/'row_mass.csv', index=False)
        write_json(target/'case.json', rec)
        print(f'{now()} {args.dataset}/{name}: {len(tab)} rows, {len(c):,} entries, {seconds:.0f}s, {info.get("niter")} it'
              + (f' ERROR {error}' if error else ''), flush=True)


# ------------------------------------------------------------------ gates and summary
def receptor_column(folder, name, top_tf):
    m = pd.read_csv(Path(folder)/name/'metrics.csv')
    return m[m.top_tf.astype(str) == str(top_tf)].set_index('receptor').partial_spearman


def gate(args):
    import stage2_s as ss
    ref = pd.read_csv(args.reference, index_col=0)
    res = []
    for ours, theirs in [('collapse_no_ppi', 'no_ppi'), ('collapse_raw', 'raw')]:
        o = receptor_column(args.runs, ours, ss.TOP_TF[0]).dropna()
        t = ref[theirs].dropna()
        same = set(o.index) == set(t.index)
        diff = float((o - t.reindex(o.index)).abs().max()) if same else None
        res.append(dict(case=ours, reference=theirs, receptors=int(len(o)), same_receptors=same, max_abs_diff=diff))
    passed = all(r['same_receptors'] and r['max_abs_diff'] <= REGRESSION_TOL for r in res)
    write_json(args.output, dict(created_utc=now(), reference=str(Path(args.reference).resolve()), cases=res,
                                 tolerance=REGRESSION_TOL, passed=passed))
    print(json.dumps(res), 'passed' if passed else 'FAILED')
    check(passed, 'regression gate failed: the collapse cases do not reproduce Exp2; stop')


def paired(wide, a, b):
    """Mean over receptors of (a - b), receptor bootstrap (1000, seed 1)."""
    d = (wide[a] - wide[b]).dropna().to_numpy()
    rng = np.random.default_rng(BOOT_SEED)
    boots = d[rng.integers(len(d), size=(N_BOOT, len(d)))].mean(1)
    lo, hi = (float(v) for v in np.percentile(boots, [2.5, 97.5]))
    return dict(delta=float(d.mean()), ci95=[lo, hi], receptors=int(len(d)),
                label='improved' if lo > 0 else 'worse' if hi < 0 else 'uncertain')


DECISIONS = {'E1_sprime_vs_no_s': ('iso_sprime', 'no_ppi'), 'E2_sprime_vs_raw_s': ('iso_sprime', 'raw'),
             'E3_sprime_vs_split_only': ('iso_sprime', 'iso_one'), 'E4_sprime_vs_count': ('iso_sprime', 'iso_count')}
DESCRIPTIVE = {'split_only_vs_no_s': ('iso_one', 'no_ppi'), 'count_vs_split_only': ('iso_count', 'iso_one'),
               'raw_iso_vs_raw_gene': ('iso_raw', 'raw'), 'canon50_vs_uniform_pi': ('iso_sprime_canon50', 'iso_sprime'),
               'canon50_vs_no_s': ('iso_sprime_canon50', 'no_ppi')}


def conclusion(e1, e3, e4):
    if e1 != 'improved':
        return 'new S\' does not improve on no S under this evaluation'
    if e4 == 'improved':
        return 'new S\' improves on no S, and V12\'s isoform score differences add to the isoform-count term'
    if e4 == 'worse':
        return 'new S\' improves on no S, but V12\'s isoform score differences do worse than the count term 1/n alone'
    if e3 == 'improved':
        return 'new S\' improves on no S through the isoform-count term 1/n, not through V12\'s isoform score differences'
    return 'new S\' improves on no S, but not beyond splitting the entities (budget division)'


def mass_vs_count(folder):
    """Per LR pair: transported mass summed over its combinations; Spearman of log n_combos with the
    change iso_sprime - iso_one (pairs with >= 2 combinations)."""
    from scipy.stats import spearmanr
    rm = {c: pd.read_csv(Path(folder)/c/'row_mass.csv').groupby(['ligand', 'receptor']).agg(
        transported=('transported', 'sum'), n_combos=('n_combos', 'first')) for c in ('iso_one', 'iso_sprime')}
    j = rm['iso_one'].join(rm['iso_sprime'], lsuffix='_one', rsuffix='_sprime')
    j = j[j.n_combos_one >= 2]
    rho = spearmanr(np.log(j.n_combos_one), j.transported_sprime - j.transported_one)
    return dict(pairs=int(len(j)), spearman_log_n_vs_change=float(rho.statistic), p=float(rho.pvalue),
                total_one=float(j.transported_one.sum()), total_sprime=float(j.transported_sprime.sum()))


def summarise(args):
    import stage2_s as ss
    out = fresh(args.output)
    result = {}
    for ds, folder, ref in [('post', args.runs_post, args.reference_post), ('ant', args.runs_ant, args.reference_ant)]:
        cases = json.loads((Path(folder)/'cases.json').read_text())['cases']
        info = {c['name']: json.loads((Path(folder)/c['name']/'case.json').read_text()) for c in cases}
        failed = [k for k, v in info.items() if v['error']]
        reference = pd.read_csv(ref, index_col=0)[['no_ppi', 'raw']]
        cols = {c['name']: receptor_column(folder, c['name'], ss.TOP_TF[0]) for c in cases if not info[c['name']]['error']}
        wide = pd.concat([reference, pd.DataFrame(cols)], axis=1)
        need = ['no_ppi', 'raw'] + [c['name'] for c in cases if c['group'] != 'gate']
        common = wide[[k for k in need if k in wide]].dropna()
        wide.to_csv(out/f'{ds}_receptor_partial_spearman.csv')
        core_failed = [k for k in ('iso_one', 'iso_count', 'iso_sprime') if k in failed]
        res = dict(receptors_common=int(len(common)), failed_cases=failed, undetermined=bool(core_failed),
                   M={k: float(common[k].mean()) for k in common},
                   cases={k: {f: v.get(f) for f in ('rows', 'entries', 'members', 'split_entities', 'niter', 'cap_reached',
                                                     'seconds', 'total_transport')} for k, v in info.items()})
        res['decisions'] = {k: paired(common, a, b) for k, (a, b) in DECISIONS.items() if a in common and b in common}
        res['descriptive'] = {k: paired(common, a, b) for k, (a, b) in DESCRIPTIVE.items() if a in common and b in common}
        for k in ss.TOP_TF[1:]:   # other target sets: only cases run here (Exp2's tables are top 10 only)
            alt = pd.DataFrame({c: receptor_column(folder, c, k) for c in cols}).dropna()
            res[f'top_tf_{k}'] = {n_: paired(alt, a, b) for n_, (a, b) in
                                  {'sprime_vs_split_only': ('iso_sprime', 'iso_one'),
                                   'sprime_vs_count': ('iso_sprime', 'iso_count'),
                                   'collapse_raw_vs_collapse_no_ppi': ('collapse_raw', 'collapse_no_ppi'),
                                   'sprime_vs_collapse_no_ppi': ('iso_sprime', 'collapse_no_ppi')}.items()
                                  if a in alt and b in alt}
        if not res['undetermined']:
            lab = {k: v['label'] for k, v in res['decisions'].items()}
            res['conclusion'] = conclusion(lab['E1_sprime_vs_no_s'], lab['E3_sprime_vs_split_only'], lab['E4_sprime_vs_count'])
            res['mass_vs_count'] = mass_vs_count(folder)
        result[ds] = res
    p, a = result['post'], result['ant']
    confirm = {k: (p['decisions'].get(k, {}).get('label'), a['decisions'].get(k, {}).get('label')) for k in DECISIONS}
    write_json(out/'decisions.json', dict(created_utc=now(), plan='reports/sprime_ot_01/plan.md', n_boot=N_BOOT,
               boot_seed=BOOT_SEED, deciding='post', confirming='ant', per_slice=result,
               confirmed={k: dict(post=v[0], ant=v[1], confirmed=v[0] == v[1]) for k, v in confirm.items()}))
    print(json.dumps({ds: dict(M=r['M'], decisions={k: (round(v['delta'], 4), [round(x, 4) for x in v['ci95']], v['label'])
                                                    for k, v in r['decisions'].items()}, conclusion=r.get('conclusion'))
                      for ds, r in result.items()}, indent=1))


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    f = sub.add_parser('fetch'); f.add_argument('--protein-map', required=True); f.add_argument('--output', required=True)
    f.add_argument('--pause', type=float, default=0.1, help='seconds between UniProt requests')
    j = sub.add_parser('jobs'); j.add_argument('--input', nargs='+', required=True); j.add_argument('--isoforms', required=True)
    j.add_argument('--output', required=True); j.add_argument('--limit-pairs', type=int, default=0)
    j.add_argument('--seed', type=int, default=0)
    i = sub.add_parser('import')
    for k in ('jobs', 'scores', 'isoforms', 'exp2-subunit-scores', 'output'):
        i.add_argument('--' + k, required=True)
    i.add_argument('--smoke', action='store_true', help='record the canonical gate without enforcing it')
    c = sub.add_parser('cases'); c.add_argument('--output', required=True)
    r = sub.add_parser('run')
    for k in ('input', 'genes', 'db', 'designs', 'ppi-scores', 'protein-map', 'isoforms', 'combo-scores', 'cases',
              'output', 'dataset'):
        r.add_argument('--' + k, required=True)
    r.add_argument('--case', nargs='+', required=True); r.add_argument('--device', default='cpu')
    r.add_argument('--nitermax', type=int, default=0, help='smoke only; default = case value (50000)')
    g = sub.add_parser('gate')
    for k in ('runs', 'reference', 'output'):
        g.add_argument('--' + k, required=True)
    s = sub.add_parser('summarise')
    for k in ('runs-post', 'runs-ant', 'reference-post', 'reference-ant', 'output'):
        s.add_argument('--' + k, required=True)
    return p


if __name__ == '__main__':
    a = parser().parse_args()
    dict(fetch=fetch, jobs=jobs, **{'import': import_scores}, cases=cases_cmd, run=run, gate=gate,
         summarise=summarise)[a.command](a)
