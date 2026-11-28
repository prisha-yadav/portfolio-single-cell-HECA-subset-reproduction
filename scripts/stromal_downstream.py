"""Read-only mesenchymal handoff and clinical metadata audit; no model fitting."""
from pathlib import Path
import ast
import json
import sys
from importlib.metadata import version

from scripts.windows_runtime import configure_conda_dlls
configure_conda_dlls()

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

FIELDS = ['Stage', 'dataset', 'Group', 'Hormonal treatment', 'Biopsy_type']
UNIT = ['dataset', 'donor', 'sample']
STROMAL = {'eStromal', 'eStromal_cycling', 'eStromal_MMPs', 'dStromal',
           'dStromal_early', 'dStromal_mid', 'dStromal_late'}
MURAL = {'ePV-2 (MMP11+)', 'ePV-1a (STEAP4+)', 'mPV', 'uSMCs'}
NATURAL_STAGES = {'Menstrual', 'Proliferative', 'Proliferative Early',
                  'Proliferative Late', 'Secretory', 'Secretory Early',
                  'Secretory Early-Mid', 'Secretory Mid', 'Secretory Late'}


def clean(s):
    """Normalize placeholders in derived tables only; leave source obs untouched."""
    return s.astype('string').str.strip().mask(
        s.astype('string').str.strip().str.lower().isin(
            ['', '-', 'nan', 'none', 'unknown', 'na', 'n/a']), pd.NA)


def load_handoff(root=Path('.')):
    root = Path(root)
    folders = sorted((root / 'outputs/checkpoints').glob('mesenchymal_handoff_*'))
    if not folders:
        raise FileNotFoundError('Export the mesenchymal handoff first.')
    folder = folders[-1]  # Do not silently fall back if the latest export is broken.
    required = ['adata_mes.h5ad', 'annotation_inputs.json'] + [
        f'{method}_{part}.csv' for method in ['scvi', 'wilcoxon']
        for part in ['all', 'filtered', 'top']]
    for name in required:
        if not (folder / name).is_file() or not (folder / name).stat().st_size:
            raise ValueError(f'Incomplete latest handoff: {name}')
    a = ad.read_h5ad(folder / 'adata_mes.h5ad', backed='r')
    try:
        settings = dict(a.uns['downstream_handoff'])
        inputs = json.loads((folder / 'annotation_inputs.json').read_text(encoding='utf-8'))
        ck, lk = settings['cluster_key'], settings['manual_label_column']
        assert ck == inputs['cluster_key']
        labels = inputs['cluster_labels']
        expected = a.obs[ck].astype('string').map(labels).astype('string')
        assert expected.notna().all() and expected.equals(a.obs[lk].astype('string'))
        # Compare with the last saved executable dictionary, not notebook comments.
        nb = json.loads((root / '01_heca_integration_annotation.ipynb').read_text(encoding='utf-8'))
        dictionaries = []
        for cell in nb['cells']:
            if cell['cell_type'] != 'code':
                continue
            source = ''.join(cell['source'])
            if 'mes_cell_labels' not in source:
                continue
            for node in ast.parse(source).body:
                if isinstance(node, ast.Assign) and any(
                    isinstance(t, ast.Name) and t.id == 'mes_cell_labels' for t in node.targets
                ):
                    dictionaries.append(ast.literal_eval(node.value))
        assert dictionaries and {str(k): v.strip() for k, v in dictionaries[-1].items()} == labels
        assert a.obs_names.is_unique and a.var_names.is_unique
        assert a.raw is not None and a.raw.n_obs == a.n_obs and a.raw.n_vars > a.n_vars
        assert 'counts' in a.layers and sparse.issparse(a.layers['counts'])
        assert 'X_scVI_mesenchymal' in a.obsm and a.obsm['X_scVI_mesenchymal'].shape == (a.n_obs, 64)
        assert 'mes_scvi_neighbors' in a.uns
        assert {'annotation_discordant', 'lineage_reviewed', 'celltype', *UNIT, *FIELDS} <= set(a.obs)
        req = (root / 'requirements.heca.txt').read_text()
        env = (root / 'environment.heca.yml').read_text()
        packages = ['anndata', 'pandas', 'scanpy', 'scvi-tools', 'torch']
        runtime = {p: version(p) for p in packages}
        assert all(f'{p}=={v}'.lower() in req.lower() for p, v in runtime.items())
        assert sys.version.split()[0] == '3.11.18' and 'name: heca3' in env
        # The conda export omits several installed distributions; report the gap.
        runtime['yaml_unlisted_packages'] = [p for p, v in runtime.items()
            if f'{p}={v}' not in env and f'{p}=={v}' not in env
            and not (p == 'torch' and f'libtorch={v}' in env)]
        assert 'python=3.11.18' in env and f"libtorch={version('torch')}" in env
        return a, folder, settings, runtime
    except Exception:
        a.file.close()
        raise


def audit(a, root=Path('.')):
    root = Path(root)
    lk = a.uns['downstream_handoff']['manual_label_column']
    ck = a.uns['downstream_handoff']['cluster_key']
    obs = a.obs.copy()  # Metadata only; expression is neither copied nor transformed.
    obs['compartment'] = obs[lk].astype('string').map({
        **{k: 'stromal' for k in STROMAL}, **{k: 'mural_contractile' for k in MURAL},
        'HOXA13': 'unresolved_HOXA13_candidate', 'dHormones': 'hormone_associated_state'})
    if obs['compartment'].isna().any():
        raise ValueError('Unreviewed manual label: add an explicit compartment decision.')
    source = ad.read_h5ad(root / 'data/processed/heca_cells_10000.h5ad', backed='r')
    try:
        assert obs.index.isin(source.obs_names).all()
        original = source.obs.loc[obs.index]
        for key in ['sample', 'genotype', *FIELDS]:
            assert obs[key].astype('string').equals(original[key].astype('string'))
        clinical = source.obs.copy()
        clinical['donor'] = clinical['genotype'].astype('string')
        source_shape = source.shape
    finally:
        source.file.close()
    assert obs['donor'].astype('string').equals(obs['genotype'].astype('string'))
    assert obs['Stage'].astype('string').equals(obs['menstrual_stage'].astype('string'))
    # Use the complete repository subset for clinical conflicts, including non-mesenchymal cells.
    for frame in [clinical, obs]:
        for key in [*UNIT, *FIELDS]:
            frame[key + '_clean'] = clean(frame[key])
        if frame[[k + '_clean' for k in UNIT]].isna().any().any():
            raise ValueError('Missing unit identity; cannot count replication.')
    clinical['unit_id'] = list(map(tuple, clinical[UNIT].astype(str).to_numpy()))
    obs['unit_id'] = list(map(tuple, obs[UNIT].astype(str).to_numpy()))
    hormone = clinical['Hormonal treatment_clean'].str.lower()
    # Negative strings are only accepted when explicitly present; current source has none.
    negative = hormone.isin(['no', 'no hormones', 'no hormonal treatment', 'untreated'])
    clinical['exposure'] = np.select([
        clinical['Stage'].astype('string').str.contains('Hormones', case=False, na=False)
        | (hormone.notna() & ~negative), negative], ['exposed', 'confirmed_unexposed'], default='unknown')
    groups = clinical.groupby('unit_id', sort=True)
    records = []
    for unit, g in groups:
        row = dict(zip(UNIT, unit))
        row['unit_id'] = unit
        conflicts = []
        for key in FIELDS:
            values = sorted(g[key + '_clean'].dropna().unique())
            row[key] = ' | '.join(values) if values else '<unknown>'
            if len(values) > 1:
                conflicts.append(key)
        row['metadata_conflicts'] = ' | '.join(conflicts)
        statuses = set(g.exposure)
        row['exposure_status'] = ('exposed' if 'exposed' in statuses else
            'confirmed_unexposed' if statuses == {'confirmed_unexposed'} else 'unknown')
        row['stage_eligible'] = row['Stage'] in NATURAL_STAGES
        row['control_eligible'] = row['Group'] in {'Ctrl_Superficial', 'Ctrl_whole_uterus'}
        # Primary cohort keeps biopsy comparable; whole uterus can be reviewed separately.
        row['biopsy_eligible'] = row['Biopsy_type'] == 'Superficial_Eutopic'
        row['natural_cycle_eligible'] = (not conflicts and row['stage_eligible']
            and row['control_eligible'] and row['biopsy_eligible']
            and row['exposure_status'] == 'confirmed_unexposed')
        row['n_libraries'] = g.library.nunique()
        records.append(row)
    units = pd.DataFrame(records).set_index('unit_id')
    units['donor_has_exposure_record'] = units.donor.isin(
        units.loc[units.exposure_status.eq('exposed'), 'donor'])
    units['natural_cycle_eligible'] &= ~units.donor_has_exposure_record
    obs['exposure_status'] = obs.unit_id.map(units.exposure_status)
    obs['natural_cycle_eligible'] = obs.unit_id.map(units.natural_cycle_eligible)
    inventory = obs.groupby(list(dict.fromkeys(UNIT + FIELDS)), observed=True, dropna=False).agg(
        n_cells=('compartment', 'size'), n_libraries=('library', 'nunique')).reset_index()
    support = obs.groupby(['compartment', lk, 'Stage', 'dataset', 'Group', 'Biopsy_type',
                           'exposure_status'], observed=True, dropna=False).agg(
        n_cells=('donor', 'size'), n_donors=('donor', 'nunique'),
        n_candidate_units=('unit_id', 'nunique')).reset_index()
    conflicts = clinical.groupby('donor', observed=True)[FIELDS + ['sample', 'library', 'dataset']].nunique(dropna=False)
    tables = {
        'manual_cluster_audit': pd.crosstab(obs[ck], obs[lk]),
        'manual_vs_published': pd.crosstab(obs[lk], obs.celltype),
        'compartments': obs.groupby('compartment').agg(n_cells=('donor', 'size'), n_donors=('donor', 'nunique')),
        'discordant_cells': obs.loc[obs.annotation_discordant, ['donor', 'sample', 'dataset', 'celltype', lk, ck, 'annotation_review']],
        'uncertainty_flags': obs[[k for k in obs if any(t in k.lower() for t in ['review', 'discord', 'uncertain'])]],
        'clinical_inventory': inventory, 'source_candidate_units': units,
        'exposure_review_template': units.reset_index().assign(
            reviewed_exposure='', evidence_reference='', reviewer_notes=''),
        'state_stage_support': support, 'donor_metadata_cardinality': conflicts,
        'stage_dataset_donor_counts': pd.crosstab(obs.drop_duplicates(['donor', 'Stage', 'dataset']).Stage,
                                                obs.drop_duplicates(['donor', 'Stage', 'dataset']).dataset),
        'stage_group_biopsy_support': obs.groupby(['Stage', 'Group', 'Biopsy_type'], observed=True).agg(
            n_cells=('donor', 'size'), n_donors=('donor', 'nunique')),
        'stage_alias_check': pd.crosstab(obs.Stage, obs.menstrual_stage),
        'cell_cycle_separate': pd.crosstab(obs.Stage, obs.phase),
        'raw_metadata_values': pd.concat([obs.groupby(k, observed=True, dropna=False).size().rename('n_cells')
                                        for k in FIELDS + ['Treatment', 'Endometrial_pathology']],
                                       keys=FIELDS + ['Treatment', 'Endometrial_pathology'], names=['field', 'value']).to_frame(),
    }
    eligible = obs.loc[obs.natural_cycle_eligible & obs.compartment.eq('stromal')]
    tables['eligible_stage_support'] = eligible.groupby(['Stage', 'dataset'], observed=True).agg(
        n_cells=('donor', 'size'), n_donors=('donor', 'nunique'))
    summary = {'n_cells': len(obs), 'n_donors': obs.donor.nunique(),
        'n_candidate_units': obs.unit_id.nunique(), 'source_counts_shape': list(source_shape),
        'n_discordant': int(obs.annotation_discordant.sum()),
        'n_eligible_stromal_cells': len(eligible), 'n_eligible_donors': eligible.donor.nunique(),
        'decision': 'Descriptive audit only; no formal DE or confirmed natural-cycle expression comparison. '
                    'Review clinical exposure and biological sample identity before inference.',
        'unit_caveat': 'dataset/donor/sample is a candidate capture unit; independent biopsies are unverified. '
                       'Count donors as biological replication; technical libraries are not replicates.'}
    return obs, tables, summary


def save_audit(tables, summary, folder, runtime, root=Path('.')):
    from datetime import datetime, timezone
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out = Path(root) / 'reports/stromal_downstream' / stamp
    out.mkdir(parents=True, exist_ok=False)
    for name, table in tables.items():
        table.to_csv(out / f'{name}.csv')
    summary = {**summary, 'handoff': str(folder), 'runtime': runtime,
               'cluster_resolution_status': '1.4 selected previously; optimum not independently validated'}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    return out
