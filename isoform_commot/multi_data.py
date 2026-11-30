"""PLM in the OT on many datasets (reports/plm_ot_multi_01/plan.md): data for the datasets that Exp2 and expanded
Exp2 did not prepare. No OT, no S.

  urls             the two 10x URLs of a sample (the run script downloads them with curl; amendment_01)
  register-visium  register the two downloaded files: format checks, SHA256 into source.json (first time) or
                   verified against it; files are never modified
  fetch-visium     (not used by the run scripts; amendment_01) 10x public Visium sample (Space Ranger 1.1.0 / 1.2.0): filtered_feature_bc_matrix.h5 +
                   spatial.tar.gz -> data folder; SHA256 recorded at the first download (source.json) and verified
                   afterwards; an existing file is never replaced
  prepare-visium   Stage 2 input + full-transcriptome gene export for one sample (rules of exp2x_data.py prepare-a:
                   normalize_total + log1p, COMMOT filter >= 5 % of spots, hexagonal contact, CellChatDB v2 of the
                   sample's species)
  prepare-slideseq the same for the COMMOT-paper Slide-seqV2 mouse hippocampus (Zenodo 7272562,
                   slideseqv2-mouse-hippocampus.zip): counts recovered from adata.raw, coordinates x 0.65 um,
                   contact = cells within 2 x the median nearest-neighbour distance (rule used for seqFISH+)

Environment: commot-research. All paths are arguments; existing outputs are never overwritten.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import tarfile
import zipfile

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

from research import check

URL = 'https://cf.10xgenomics.com/samples/spatial-exp/{version}/{sample}/{sample}_{suffix}'
SUFFIXES = ('filtered_feature_bc_matrix.h5', 'spatial.tar.gz')
# key: (10x sample id, Space Ranger version of the public files, species, cluster). Cluster = tissue block: serial
# sections of one block share a cluster (plan section 5: the bootstrap resamples clusters).
VISIUM = {
    'm_post2': ('V1_Mouse_Brain_Sagittal_Posterior_Section_2', '1.1.0', 'mouse', 'mouse_sagittal_posterior'),
    'm_ant2': ('V1_Mouse_Brain_Sagittal_Anterior_Section_2', '1.1.0', 'mouse', 'mouse_sagittal_anterior'),
    'm_brain': ('V1_Adult_Mouse_Brain', '1.1.0', 'mouse', 'mouse_coronal_a'),
    'm_cor1': ('V1_Adult_Mouse_Brain_Coronal_Section_1', '1.1.0', 'mouse', 'mouse_coronal_b'),
    'm_cor2': ('V1_Adult_Mouse_Brain_Coronal_Section_2', '1.1.0', 'mouse', 'mouse_coronal_b'),
    'm_kidney': ('V1_Mouse_Kidney', '1.1.0', 'mouse', 'mouse_kidney'),
    'h_breast2': ('V1_Breast_Cancer_Block_A_Section_2', '1.1.0', 'human', 'human_breast_block_a'),
    'h_heart': ('V1_Human_Heart', '1.1.0', 'human', 'human_heart'),
    'h_lymph': ('V1_Human_Lymph_Node', '1.1.0', 'human', 'human_lymph_node'),
    'h_brain1': ('V1_Human_Brain_Section_1', '1.1.0', 'human', 'human_brain'),
    'h_brain2': ('V1_Human_Brain_Section_2', '1.1.0', 'human', 'human_brain'),
    'h_cereb': ('Parent_Visium_Human_Cerebellum', '1.2.0', 'human', 'human_cerebellum'),
    'h_spinal': ('Parent_Visium_Human_SpinalCord', '1.2.0', 'human', 'human_spinal_cord'),
    'h_gbm': ('Parent_Visium_Human_Glioblastoma', '1.2.0', 'human', 'human_glioblastoma'),
    'h_breast': ('Parent_Visium_Human_BreastCancer', '1.2.0', 'human', 'human_breast_parent'),
    'h_ovarian': ('Parent_Visium_Human_OvarianCancer', '1.2.0', 'human', 'human_ovarian'),
    'h_crc': ('Parent_Visium_Human_ColorectalCancer', '1.2.0', 'human', 'human_colorectal'),
}
VISIUM_LNORM = {
    # reports/ligand_norm_01/plan.md: 10x public Visium, Space Ranger 1.3.0, not used in any earlier experiment.
    # Sample ids listed from memory (10x could not be reached when writing the plan); a sample whose download fails
    # is excluded before any OT (plan 1.2). IF-stained sections share the cluster of their H&E counterpart
    # (conservative: they may come from the same block).
    'hf_breast': ('Visium_FFPE_Human_Breast_Cancer', '1.3.0', 'human', 'human_ffpe_breast'),
    'hf_prostate': ('Visium_FFPE_Human_Prostate_Cancer', '1.3.0', 'human', 'human_ffpe_prostate_cancer'),
    'hf_prostate_if': ('Visium_FFPE_Human_Prostate_IF', '1.3.0', 'human', 'human_ffpe_prostate_cancer'),
    'hf_prostate_normal': ('Visium_FFPE_Human_Normal_Prostate', '1.3.0', 'human', 'human_ffpe_prostate_normal'),
    'hf_prostate_acinar': ('Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma', '1.3.0', 'human', 'human_ffpe_prostate_acinar'),
    'hf_ovarian': ('Visium_FFPE_Human_Ovarian_Cancer', '1.3.0', 'human', 'human_ffpe_ovarian'),
    'hf_cervical': ('Visium_FFPE_Human_Cervical_Cancer', '1.3.0', 'human', 'human_ffpe_cervical'),
    'hf_intestinal': ('Visium_FFPE_Human_Intestinal_Cancer', '1.3.0', 'human', 'human_ffpe_intestinal'),
    'h_breast3': ('Visium_Human_Breast_Cancer', '1.3.0', 'human', 'human_ff_breast_130'),
    'mf_brain': ('Visium_FFPE_Mouse_Brain', '1.3.0', 'mouse', 'mouse_ffpe_brain'),
    'mf_brain_if': ('Visium_FFPE_Mouse_Brain_IF', '1.3.0', 'mouse', 'mouse_ffpe_brain'),
    'mf_kidney': ('Visium_FFPE_Mouse_Kidney', '1.3.0', 'mouse', 'mouse_ffpe_kidney'),
    'm_olfactory': ('Visium_Mouse_Olfactory_Bulb', '1.3.0', 'mouse', 'mouse_olfactory_bulb'),
}
SAMPLES = {**VISIUM, **VISIUM_LNORM}   # every 10x sample the commands below accept
SLIDESEQ_ZIP = 'slideseqv2-mouse-hippocampus.zip'
SLIDESEQ_MD5 = 'e8ae8c56b7cf4ba3fe127dde72bb239a'          # Zenodo record 7272562 (checked 2026-11-22)
SLIDESEQ_MEMBER = 'slideseqv2-mouse-hippocampus/data/adata.h5ad'
SLIDESEQ_UM_PER_UNIT = 0.65    # inferred (plan 1.3): median NN 15.7 units ~ 10.2 um bead; extent ~4,900 units ~ 3.2 mm puck
SLIDESEQ_TARGET_SUM = 432.0    # adata.raw = log1p(normalize_total(target_sum=432)); counts = expm1(raw) x total / 432
SLIDESEQ_MAX_ROUND = 0.5       # recovered counts must be within 0.5 of an integer
SLIDESEQ_NN_UM = (8.0, 13.0)   # consistency check of the scale: median nearest-neighbour distance in um
CONTACT_NN_MULTIPLE = 2.0


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False, default=str))


# ------------------------------------------------------------------ Visium download and reader
def fetch_visium(args):
    from stage1 import download
    sample, version, species, cluster = SAMPLES[args.key]
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    src = out/'source.json'
    known = json.loads(src.read_text())['files'] if src.exists() else {}
    files = {}
    for suffix in SUFFIXES:
        url = URL.format(version=version, sample=sample, suffix=suffix)
        target = out/f'{sample}_{suffix}'
        download(url, target, expected=known.get(suffix), hdf5=suffix.endswith('.h5'))
        files[suffix] = digest(target)
        check(known.get(suffix, files[suffix]) == files[suffix], f'{target} differs from source.json')
    if not src.exists():
        write_json(src, dict(key=args.key, sample=sample, version=version, species=species, cluster=cluster,
                             retrieved_utc=now(), files=files,
                             sha256_source='calculated locally at the first download, not published by 10x'))
    print(f'{args.key}: {sample} -> {out}')


def visium_urls(key):
    sample, version, _, _ = SAMPLES[key]
    return [(sfx, URL.format(version=version, sample=sample, suffix=sfx), f'{sample}_{sfx}') for sfx in SUFFIXES]


def urls_cmd(args):
    for sfx, url, name in visium_urls(args.key):
        print(f'{sfx}\t{url}\t{name}')


def check_visium_files(folder, sample):
    """The two files must be what Space Ranger publishes: an HDF5 matrix and a spatial archive with positions and
    scale factors (guards against an HTML error page saved under the file name)."""
    h5 = Path(folder)/f'{sample}_filtered_feature_bc_matrix.h5'
    tgz = Path(folder)/f'{sample}_spatial.tar.gz'
    check(h5.is_file() and tgz.is_file(), f'{folder}: both files of {sample} are needed')
    with open(h5, 'rb') as f:
        check(f.read(8) == b'\x89HDF\r\n\x1a\n', f'{h5} is not an HDF5 file')
    with tarfile.open(tgz) as tar:
        names = set(tar.getnames())
    check('spatial/scalefactors_json.json' in names and
          bool({'spatial/tissue_positions_list.csv', 'spatial/tissue_positions.csv'} & names),
          f'{tgz} lacks tissue positions or scale factors')


def register_visium(args):
    """Register files downloaded outside Python (plm_ot_multi_01 amendment_01: the 10x server refuses Python's
    HTTP client, so the run script downloads with curl). First registration records SHA256 in source.json; later
    calls verify them. Files are never modified."""
    sample, version, species, cluster = SAMPLES[args.key]
    out = Path(args.folder)
    check_visium_files(out, sample)
    files = {sfx: digest(out/name) for sfx, _, name in visium_urls(args.key)}
    src = out/'source.json'
    if src.exists():
        known = json.loads(src.read_text())['files']
        check(known == files, f'{out}: files differ from source.json')
    else:
        write_json(src, dict(key=args.key, sample=sample, version=version, species=species, cluster=cluster,
                             registered_utc=now(), files=files, method=args.method,
                             urls={sfx: url for sfx, url, _ in visium_urls(args.key)},
                             sha256_source='calculated locally at registration, not published by 10x'))
    print(f'{args.key}: {sample} registered ({", ".join(f"{k} {v[:12]}" for k, v in files.items())})')


def read_positions(tar):
    """Space Ranger 1.x: spatial/tissue_positions_list.csv (no header); 2.x: tissue_positions.csv (header)."""
    names = tar.getnames()
    cols = ['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row', 'pxl_col']
    if 'spatial/tissue_positions_list.csv' in names:
        pos = pd.read_csv(io.BytesIO(tar.extractfile('spatial/tissue_positions_list.csv').read()), header=None, names=cols)
    else:
        check('spatial/tissue_positions.csv' in names, 'no tissue positions file in spatial.tar.gz')
        pos = pd.read_csv(io.BytesIO(tar.extractfile('spatial/tissue_positions.csv').read()))
        pos.columns = cols
    return pos


def read_visium(folder):
    """Counts (spots x features, CSR float64), unique var names, ids, micrometre positions, array indices."""
    import h5py
    import stage2
    from anndata.utils import make_index_unique
    folder = Path(folder)
    meta = json.loads((folder/'source.json').read_text())
    sample = meta['sample']
    paths = {s: folder/f'{sample}_{s}' for s in SUFFIXES}
    for s, sha in meta['files'].items():
        check(paths[s].is_file() and digest(paths[s]) == sha, f'{paths[s]} missing or changed since registration (source.json)')
    with h5py.File(paths['filtered_feature_bc_matrix.h5'], 'r') as f:
        g = f['matrix']
        M = sparse.csc_matrix((g['data'][:], g['indices'][:], g['indptr'][:]), shape=tuple(g['shape'][:]))
        names = [x.decode() for x in g['features']['name'][:]]
        kinds = [x.decode() for x in g['features']['feature_type'][:]] if 'feature_type' in g['features'] else None
        barcodes = [x.decode() for x in g['barcodes'][:]]
    if kinds is not None:
        keep = np.array([k == 'Gene Expression' for k in kinds])
        M, names = M[keep], [n for n, k in zip(names, keep) if k]
    with tarfile.open(paths['spatial.tar.gz']) as tar:
        pos = read_positions(tar)
        scalefactors = json.loads(tar.extractfile('spatial/scalefactors_json.json').read())
    pos = pos.set_index('barcode')
    check(pd.Index(barcodes).isin(pos.index).all(), 'Barcodes missing from tissue positions')
    pos = pos.loc[barcodes]
    check((pos.in_tissue == 1).all(), 'Filtered matrix contains spots outside tissue')
    X = M.T.tocsr().astype(np.float64)
    counts = np.asarray(X.sum(axis=1)).ravel()
    keep = counts > 0                                  # spots without any count cannot be normalised
    xy, um_per_px, pitch = stage2.micrometres(pos[keep], scalefactors)
    var = pd.Index(make_index_unique(pd.Index(names)))
    return dict(X=X[keep], var=var, ids=pd.Index(np.asarray(barcodes)[keep].astype(str)), xy=xy,
                um_per_unit=um_per_px, spacing_um=pitch, array=pos[keep][['array_row', 'array_col']].to_numpy(),
                sample=sample, unit='full-resolution pixel', n_duplicated=int(pd.Index(names).duplicated().sum()),
                dropped_zero_count_spots=int((~keep).sum()),
                source=dict(folder=str(folder.resolve()), files=meta['files'], version=meta['version']))


# ------------------------------------------------------------------ Slide-seqV2
def slideseq_counts(raw_log, total_counts):
    """adata.raw = log1p(x / total x 432): counts = expm1(raw) x total / 432, rounded; max rounding returned."""
    R = sparse.csr_matrix(raw_log, dtype=np.float64)
    scale = np.asarray(total_counts, float) / SLIDESEQ_TARGET_SUM
    C = sparse.diags(scale) @ R.expm1()
    C = sparse.csr_matrix(C)
    dev = float(np.abs(C.data - np.round(C.data)).max()) if C.nnz else 0.0
    C.data = np.round(C.data)
    C.eliminate_zeros()
    return C, dev


def read_slideseq(zenodo_dir):
    import anndata
    from anndata.utils import make_index_unique
    z = Path(zenodo_dir)/SLIDESEQ_ZIP
    check(z.is_file() and md5(z) == SLIDESEQ_MD5, f'{z} missing or changed (Zenodo MD5 {SLIDESEQ_MD5})')
    with zipfile.ZipFile(z) as zf:
        a = anndata.read_h5ad(io.BytesIO(zf.read(SLIDESEQ_MEMBER)))
    check(a.raw is not None, 'Slide-seqV2 adata has no raw')
    C, dev = slideseq_counts(a.raw.X, a.obs.total_counts.to_numpy())
    check(dev <= SLIDESEQ_MAX_ROUND, f'recovered counts are not integers (max deviation {dev})')
    xy = np.asarray(a.obsm['spatial'], float) * SLIDESEQ_UM_PER_UNIT
    nn = cKDTree(xy).query(xy, k=2)[0][:, 1]
    check((nn > 0).all(), 'Coincident beads')
    med = float(np.median(nn))
    check(SLIDESEQ_NN_UM[0] <= med <= SLIDESEQ_NN_UM[1], f'median bead spacing {med:.2f} um outside {SLIDESEQ_NN_UM}')
    keep = np.asarray(C.sum(axis=1)).ravel() > 0
    var = pd.Index(make_index_unique(pd.Index(a.raw.var_names.astype(str))))
    return dict(X=C[keep].astype(np.float64), var=var, ids=pd.Index(a.obs_names.astype(str)[keep]), xy=xy[keep],
                um_per_unit=SLIDESEQ_UM_PER_UNIT, spacing_um=med, array=None,
                sample='Slide-seqV2 mouse hippocampus (Stickels et al. 2021, Puck_200115_08; COMMOT Zenodo copy)',
                unit='pixel (0.65 um, inferred)', n_duplicated=int(pd.Index(a.raw.var_names).duplicated().sum()),
                dropped_zero_count_spots=int((~keep).sum()), count_recovery_max_rounding=dev,
                extent_um=[float(v) for v in (xy.max(0) - xy.min(0))],
                source=dict(archive=str(z.resolve()), archive_md5=SLIDESEQ_MD5, member=SLIDESEQ_MEMBER))


# ------------------------------------------------------------------ shared preparation (exp2x_data.prepare_a rules)
def prepare(d, dataset, species, cellchat, min_cell_pct, output, genes_output, extra=None,
            plan='reports/plm_ot_multi_01/plan.md'):
    import stage2
    from exp2x_data import A_CONFIG, cellchat_pairs, distance_pairs, entity_expression, gene_export
    out = Path(output)
    check(not out.exists() and not Path(genes_output).exists(), 'Output exists')
    Y, target = stage2.normalize_log1p(d['X'])
    frac = np.asarray((d['X'] > 0).sum(axis=0)).ravel() / d['X'].shape[0]
    pairs, subunits, cmeta = cellchat_pairs(cellchat)
    check(cmeta['species'] == species, f'{dataset} needs the {species} CellChatDB, got {cmeta["species"]}')
    audit = stage2.commot_filter(pairs, subunits, d['var'], frac, min_cell_pct)
    selected = audit[audit.reason == 'selected'].copy()
    check(len(selected) and set(selected.type) == {'diffusion', 'contact'}, 'Both LR types must remain')
    selected = selected.sort_values(['type', 'ligand', 'receptor']).reset_index(drop=True)
    entities = sorted(set(selected.ligand) | set(selected.receptor))
    expr = entity_expression(Y, d['var'], entities, subunits)
    expr.index = d['ids']
    spatial = pd.DataFrame(dict(x=d['xy'][:, 0], y=d['xy'][:, 1]), index=d['ids'])
    if d['array'] is not None:
        spatial['array_row'], spatial['array_col'] = d['array'][:, 0], d['array'][:, 1]
        contact = dict(contact_rule='hex', contact='self + hexagonal neighbours (array_row/array_col)')
    else:
        cut = CONTACT_NN_MULTIPLE * d['spacing_um']
        contact = dict(contact_rule='distance', contact_cutoff_um=cut,
                       contact=f'self + cells within {CONTACT_NN_MULTIPLE:g} x median nearest-neighbour distance '
                               f'({d["spacing_um"]:.3f} um) = {cut:.3f} um')
    out.mkdir(parents=True)
    expr.to_csv(out/'expression.csv', index_label='spot')
    spatial.to_csv(out/'spatial.csv', index_label='spot')
    selected[['ligand', 'receptor', 'type', 'annotation', 'pathway_name', 'interaction_name']].to_csv(out/'lr.csv', index=False)
    pd.DataFrame(dict(entity=entities, subunits=[';'.join(subunits[e]) for e in entities])).to_csv(out/'entities.csv', index=False)
    audit.drop(columns=['ligand_complex', 'receptor_complex'], errors='ignore')[
        ['ligand', 'receptor', 'type', 'pathway_name', 'reason', 'min_subunit_fraction']].to_csv(out/'filter_audit.csv', index=False)
    cfg = dict(A_CONFIG, min_cell_pct=min_cell_pct, coordinate_unit='micrometer',
               expression_level='gene; complexes = subunit minimum', expression_state='processed', allow_self=True,
               dataset=dataset, species=species, line='A', plan=plan, **contact)
    write_json(out/'config.json', cfg)
    n_contact = None
    if contact['contact_rule'] == 'distance':
        s, _ = distance_pairs(d['xy'], contact['contact_cutoff_um'])
        n_contact = np.bincount(s, minlength=len(d['ids']))
    files = ['expression.csv', 'spatial.csv', 'lr.csv', 'entities.csv', 'config.json']
    write_json(out/'preparation.json', dict(status='complete', created_utc=now(), dataset=dataset, line='A',
        sample=d['sample'], species=species, source=d['source'], cellchat=dict(species=cmeta['species'],
        commit=cmeta['commit'], raw_sha256=cmeta['raw_sha256']),
        normalization=f'normalize_total (target = median total count = {target:g}) then log1p',
        filter=f'COMMOT filter_lr_database rule: each subunit detected in >= {min_cell_pct:g} of all {d["X"].shape[0]} spots/cells',
        coordinate_unit=d['unit'], um_per_unit=d['um_per_unit'], neighbour_spacing_um=d['spacing_um'],
        contact_neighbours_per_cell=None if n_contact is None else dict(
            median=float(np.median(n_contact)), min=int(n_contact.min()), max=int(n_contact.max()),
            zero=int((n_contact == 0).sum())),
        spots=len(d['ids']), genes=len(d['var']), duplicated_features=d['n_duplicated'],
        dropped_zero_count_spots=d.get('dropped_zero_count_spots', 0),
        pairs_selected={k: int(v) for k, v in selected.type.value_counts().items()},
        ligands=int(selected.ligand.nunique()), receptors=int(selected.receptor.nunique()),
        filter_counts={f'{t}/{r}': int(c) for (t, r), c in audit.groupby(['type', 'reason']).size().items()},
        prepared_sha256={f: digest(out/f) for f in files}, **(extra or {})))
    gene_export(genes_output, d['X'], d['var'], d['ids'], out)
    print(f'{dataset}: {len(d["ids"])} spots, {len(selected)} pairs {dict(selected.type.value_counts())} -> {out}; '
          f'genes -> {genes_output}', flush=True)


def prepare_visium(args):
    sample, version, species, cluster = SAMPLES[args.key]
    d = read_visium(args.data)
    check(d['sample'] == sample, f'{args.data} holds {d["sample"]}, not {sample}')
    prepare(d, args.key, species, args.cellchat, args.min_cell_pct, args.output, args.genes_output,
            extra=dict(cluster=cluster, space_ranger_version=version), plan=args.plan)


def prepare_slideseq(args):
    d = read_slideseq(args.zenodo_dir)
    prepare(d, 'slideseq', 'mouse', args.cellchat, args.min_cell_pct, args.output, args.genes_output,
            extra=dict(cluster='mouse_hippocampus_slideseq', count_recovery_max_rounding=d['count_recovery_max_rounding'],
                       extent_um=d['extent_um'], scale_note='0.65 um per coordinate unit, inferred (plan 1.3)'))


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    f = sub.add_parser('fetch-visium'); f.add_argument('--key', choices=list(SAMPLES), required=True)
    f.add_argument('--output', required=True)
    u = sub.add_parser('urls'); u.add_argument('--key', choices=list(SAMPLES), required=True)
    r = sub.add_parser('register-visium'); r.add_argument('--key', choices=list(SAMPLES), required=True)
    r.add_argument('--folder', required=True); r.add_argument('--method', default='curl (curl default User-Agent)')
    v = sub.add_parser('prepare-visium'); v.add_argument('--key', choices=list(SAMPLES), required=True)
    for k in ('data', 'cellchat', 'output', 'genes-output'):
        v.add_argument('--' + k, required=True)
    v.add_argument('--min-cell-pct', type=float, default=0.05)
    v.add_argument('--plan', default='reports/plm_ot_multi_01/plan.md', help='plan recorded in config.json')
    s = sub.add_parser('prepare-slideseq')
    for k in ('zenodo-dir', 'cellchat', 'output', 'genes-output'):
        s.add_argument('--' + k, required=True)
    s.add_argument('--min-cell-pct', type=float, default=0.05)
    return p


if __name__ == '__main__':
    a = parser().parse_args()
    {'fetch-visium': fetch_visium, 'urls': urls_cmd, 'register-visium': register_visium,
     'prepare-visium': prepare_visium, 'prepare-slideseq': prepare_slideseq}[a.command](a)
