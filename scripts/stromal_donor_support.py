"""Screen donor support for recorded-stage contrasts; no expression or DE fitting."""
from datetime import datetime, timezone
from pathlib import Path
import json

from scripts.stromal_downstream import load_handoff, audit, STROMAL
import pandas as pd

STATES = sorted(STROMAL | {'dHormones'})
STAGES = ['Menstrual', 'Proliferative Early', 'Proliferative', 'Proliferative Late',
          'Secretory Early', 'Secretory Early-Mid', 'Secretory Mid', 'Secretory Late', 'Secretory']
CONTRASTS = {
    'early_vs_mid_secretory': (['Secretory Early'], ['Secretory Mid']),
    'mid_vs_late_secretory': (['Secretory Mid'], ['Secretory Late']),
    'early_vs_late_secretory': (['Secretory Early'], ['Secretory Late']),
    'early_vs_earlymid_secretory': (['Secretory Early'], ['Secretory Early-Mid']),
    'menstrual_vs_proliferative': (['Menstrual'], ['Proliferative Early', 'Proliferative', 'Proliferative Late']),
    'proliferative_vs_secretory': (
        ['Proliferative Early', 'Proliferative', 'Proliferative Late'],
        ['Secretory Early', 'Secretory Early-Mid', 'Secretory Mid', 'Secretory Late', 'Secretory']),
}
STRATA = ['dataset', 'Group', 'Biopsy_type', 'exposure_status']


def screen_support(obs, label, thresholds=(10, 20, 30), min_donors=3):
    """Count captures and donors separately; threshold each candidate capture first."""
    data = obs.loc[obs[label].isin(STATES) & obs.Stage.isin(STAGES)
                   & obs.exposure_status.isin(['unknown', 'confirmed_unexposed'])].copy()
    assert data.index.is_unique
    identity = ['dataset', 'donor', 'sample']
    if data[identity].isna().any().any():
        raise ValueError('Missing donor/capture identity.')
    clinical = ['Stage', 'Group', 'Biopsy_type', 'exposure_status']
    for key in clinical:
        data[key] = data[key].astype('string').fillna('<unknown>')
    # A capture must not have conflicting clinical metadata; do not split it silently.
    cardinality = data.groupby(identity, observed=True)[clinical].nunique()
    if (cardinality > 1).any().any():
        raise ValueError('Within-capture clinical conflict: resolve before screening.')
    keys = identity + clinical + [label]
    capture = data.groupby(keys, observed=True, dropna=False).agg(
        n_cells=('donor', 'size'), n_discordant=('annotation_discordant', 'sum'),
        n_libraries=('library', 'nunique')).reset_index()
    assert int(capture.n_cells.sum()) == len(data)
    stage_rows, contrast_rows, strata_rows = [], [], []
    for sensitivity in ['retain_discordant', 'exclude_discordant']:
        cap = capture.copy()
        if sensitivity == 'exclude_discordant':
            cap['n_cells'] = cap.n_cells - cap.n_discordant
        for threshold in thresholds:
            sufficient = cap.loc[cap.n_cells.ge(threshold)].copy()
            for state in STATES:
                original = cap.loc[cap[label].eq(state) & cap.n_cells.gt(0)]
                qualified = sufficient.loc[sufficient[label].eq(state)]
                for stage in STAGES:
                    raw = original.loc[original.Stage.eq(stage)]
                    selected = qualified.loc[qualified.Stage.eq(stage)]
                    stage_rows.append(dict(
                        state=state, Stage=stage, min_cells_per_capture=threshold,
                        uncertainty=sensitivity, n_cells=int(raw.n_cells.sum()),
                        n_donors_any=raw.donor.nunique(),
                        n_donors_qualified=selected.donor.nunique(),
                        n_qualified_captures=len(selected),
                        studies=' | '.join(sorted(selected.dataset.astype(str).unique()))))
                for name, (a_stages, b_stages) in CONTRASTS.items():
                    a = qualified.loc[qualified.Stage.isin(a_stages)]
                    b = qualified.loc[qualified.Stage.isin(b_stages)]
                    da, db = set(a.donor), set(b.donor)
                    shared_studies = sorted(set(a.dataset) & set(b.dataset))
                    best_min = 0
                    shared_strata = 0
                    combined = pd.concat([a.assign(side='A'), b.assign(side='B')])
                    for stratum, group in combined.groupby(STRATA, observed=True, dropna=False):
                        sa = set(group.loc[group.side.eq('A'), 'donor'])
                        sb = set(group.loc[group.side.eq('B'), 'donor'])
                        both = min(len(sa), len(sb))
                        best_min = max(best_min, both)
                        shared_strata += int(both > 0)
                        strata_rows.append(dict(
                            contrast=name, state=state, uncertainty=sensitivity,
                            min_cells_per_capture=threshold, **dict(zip(STRATA, stratum)),
                            n_donors_A=len(sa), n_donors_B=len(sb),
                            n_donors_in_both=len(sa & sb),
                            donor_ids_A=' | '.join(sorted(sa)), donor_ids_B=' | '.join(sorted(sb))))
                    if min(len(da), len(db)) < min_donors:
                        status = 'descriptive_insufficient_donors'
                    elif best_min >= min_donors:
                        status = 'replicated_in_shared_stratum_review_design'
                    else:
                        status = 'replicated_overall_review_confounding'
                    contrast_rows.append(dict(
                        contrast=name, state=state, uncertainty=sensitivity,
                        min_cells_per_capture=threshold, stages_A=' | '.join(a_stages),
                        stages_B=' | '.join(b_stages), n_donors_A=len(da), n_donors_B=len(db),
                        n_donors_in_both=len(da & db), n_captures_A=len(a), n_captures_B=len(b),
                        n_cells_A=int(a.n_cells.sum()), n_cells_B=int(b.n_cells.sum()),
                        shared_studies=' | '.join(shared_studies), n_shared_strata=shared_strata,
                        best_shared_stratum_min_donors=best_min, screening_status=status))
    result = {'capture_state_counts': capture, 'state_stage_support': pd.DataFrame(stage_rows),
              'contrast_support': pd.DataFrame(contrast_rows),
              'contrast_strata_support': pd.DataFrame(strata_rows),
              'donor_metadata_cardinality': cardinality}
    assert not result['contrast_support'].duplicated(
        ['contrast', 'state', 'uncertainty', 'min_cells_per_capture']).any()
    return result, data


def run_support(root=Path('.')):
    root = Path(root)
    a, folder, settings, runtime = load_handoff(root)
    try:
        obs, _, _ = audit(a, root)
    finally:
        a.file.close()
    label = settings['manual_label_column']
    tables, included = screen_support(obs, label)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out = root / 'reports/stromal_donor_support' / stamp
    out.mkdir(parents=True, exist_ok=False)
    for name, table in tables.items():
        table.to_csv(out / f'{name}.csv', index=name == 'donor_metadata_cardinality')
    primary = tables['contrast_support'].loc[
        tables['contrast_support'].min_cells_per_capture.eq(20)
        & tables['contrast_support'].uncertainty.eq('retain_discordant')].copy()
    primary.to_csv(out / 'primary_contrast_support.csv', index=False)
    stage = tables['state_stage_support']
    stage = stage.loc[stage.min_cells_per_capture.eq(20)
                      & stage.uncertainty.eq('retain_discordant')]
    matrix = stage.pivot(index='state', columns='Stage', values='n_donors_qualified').reindex(
        index=STATES, columns=STAGES).fillna(0).astype(int)
    matrix.to_csv(out / 'primary_donor_support_matrix.csv')
    provenance = dict(handoff=str(folder), runtime=runtime, n_included_cells=len(included),
        n_included_donors=included.donor.nunique(), thresholds=[10, 20, 30], min_donors=3,
        threshold_status='Pragmatic feasibility screens; not a power calculation or DE authorization.',
        cohort='Recognized recorded stages; unknown or explicitly unexposed. Unknown remains unknown. '
               'Includes cases and whole-uterus samples; strata are kept separate for confounding review.',
        capture_rule='Require threshold within dataset/donor/sample/state/stage/clinical stratum. '
                     'Never count captures/libraries as independent donors. Multiple captures are not '
                     'pooled to pass the threshold; verified same-biopsy pooling may later recover support.',
        limitations='No raw counts retrieved, no DE fitted, no formal power or design-rank check. '
                    'Clinical strata include study, Group, biopsy and exposure; other covariates remain. '
                    'Pooled phase contrasts mix detailed substage compositions. '
                    'Donor overlap requires paired/repeated-measures design review. '
                    'Sample/biopsy relationships and sampling-selection effects remain unresolved.')
    (out / 'provenance.json').write_text(json.dumps(provenance, indent=2), encoding='utf-8')
    print('Saved support audit:', out)
    print('Donors with >=20 cells in at least one capture of each state/stage:')
    print(matrix.to_string())
    print('\nPrimary contrast screen:')
    print(primary[['contrast', 'state', 'n_donors_A', 'n_donors_B',
                   'best_shared_stratum_min_donors', 'screening_status']].to_string(index=False))
    return tables, primary, matrix, out


def append_notebook(root=Path('.')):
    """Execute only the new metadata section, preserving previous notebook cells/outputs."""
    from contextlib import redirect_stdout
    import io
    import shutil
    import uuid
    root = Path(root)
    path = root / '02_stromal_downstream.ipynb'
    notebook = json.loads(path.read_text(encoding='utf-8'))
    tag = 'stromal_donor_support'
    if any(tag in c.get('metadata', {}).get('tags', []) for c in notebook['cells']):
        raise ValueError('Donor-support section already exists; rerun its cell directly.')
    text = '''## Donor support before stage differential expression

This section screens replication for within-state recorded-stage comparisons. It reads the saved
handoff metadata independently of a live kernel. It includes recognized menstrual stages without
recorded hormone exposure, retaining unknown exposure, cases and biopsy types. This is not a
confirmed untreated cohort. Original labels and all earlier results are preserved.

Candidate capture units are dataset/donor/sample. We count cells within each capture/state/stage
and clinical stratum, then count distinct donors. Technical captures do not become independent
replicates. The primary screen uses at least 20 cells per capture and 3 donors per arm; 10/30-cell
thresholds and exclusion of annotation-discordant cells are sensitivity screens. These are pragmatic
choices, not validated power thresholds. Confirming same-biopsy capture pooling may recover support.

The contrast table includes exact-stage comparisons and explicitly pooled proliferative/secretory
comparisons. Broad or intermediate stages are never reassigned to a precise substage. The detailed
table checks shared study/Group/biopsy/exposure strata. Passing a screen means design review is
worthwhile; it does not establish adequate power, an identifiable adjusted model, or natural-cycle
causation. Donor overlap, clinical covariates and biopsy identity must be checked before DE.
'''
    code = '''from scripts.stromal_donor_support import run_support
support_tables, contrast_support, donor_support, SUPPORT_DIR = run_support()
display(donor_support)
display(contrast_support)
'''
    namespace = {'__name__': '__main__'}
    outputs = []
    def display(value):
        outputs.append({'output_type': 'display_data', 'metadata': {},
                        'data': {'text/plain': value.to_string().splitlines(keepends=True)}})
    namespace['display'] = display
    stream = io.StringIO()
    with redirect_stdout(stream):
        exec(compile(code, 'donor_support_cell', 'exec'), namespace)
    outputs.insert(0, {'output_type': 'stream', 'name': 'stdout',
                       'text': stream.getvalue().splitlines(keepends=True)})
    count = max([c.get('execution_count') or 0 for c in notebook['cells']] + [0]) + 1
    common = {'metadata': {'tags': [tag]}}
    notebook['cells'].extend([
        {**common, 'id': uuid.uuid4().hex[:8], 'cell_type': 'markdown', 'source': text.splitlines(keepends=True)},
        {**common, 'id': uuid.uuid4().hex[:8], 'cell_type': 'code', 'source': code.splitlines(keepends=True),
         'execution_count': count, 'outputs': outputs}])
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    backup = root / 'outputs/notebook_backups' / f'02_stromal_downstream.before_donor_support_{stamp}.ipynb'
    backup.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, backup)
    path.write_text(json.dumps(notebook, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
    print(stream.getvalue())
    print('Previous notebook preserved:', backup)
    print('Appended and executed donor-support section only.')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--append-notebook', action='store_true')
    args = parser.parse_args()
    append_notebook() if args.append_notebook else run_support()
