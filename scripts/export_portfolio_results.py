"""Export saved DE results for the portfolio without refitting or editing notebooks."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_table(path, gene=False):
    with path.open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle)
        fields = list(reader.fieldnames)
        rows = list(reader)
    if gene:
        first = fields[0]
        fields[0] = 'gene'
        rows = [{'gene': row[first], **{k: v for k, v in row.items() if k != first}} for row in rows]
        assert len({row['gene'] for row in rows}) == len(rows), path
    return fields, rows


def write_table(path, fields, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    return float(value) if value and value.lower() != 'nan' else math.nan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sensitivity-dir', type=Path, required=True,
                        help='Explicit saved sensitivity run; never silently choose another run')
    args = parser.parse_args()
    root = Path.cwd()
    base = root / 'outputs/estromal_pseudobulk'
    sens = args.sensitivity_dir.resolve()
    sens.relative_to(root)
    out = root / 'results'
    out.mkdir(exist_ok=True)
    sources = set()
    outputs = []
    notebooks = {p: digest(root / p) for p in ['01_heca_integration_annotation.ipynb', '02_stromal_downstream.ipynb']}

    def load(path, gene=False):
        sources.add(path)
        return read_table(path, gene)

    def save(name, fields, rows):
        write_table(out / name, fields, rows)
        outputs.append(out / name)

    fields, primary = load(base / 'secretory_vs_proliferative_all_genes.csv', True)
    sig_fields, significant = load(base / 'secretory_vs_proliferative_FDR05.csv', True)
    expected_sig = {r['gene'] for r in primary if number(r['padj']) < 0.05}
    assert {r['gene'] for r in significant} == expected_sig
    by_gene = {r['gene']: r for r in primary}
    assert all(r == by_gene[r['gene']] for r in significant)
    save('estromal_DE_all_tested.csv', fields, primary)
    save('estromal_DE_FDR05.csv', sig_fields, significant)

    models = {'main': (primary, base / 'sample_metadata.csv')}
    refits = ['restricted'] + [p.name.removesuffix('_results.csv') for p in sorted(sens.glob('omit_*_results.csv'))]
    assert len(refits) == 4, 'Expected restricted model and three leave-one-secretory-donor-out models'
    for model in refits:
        _, rows = load(sens / f'{model}_results.csv', True)
        models[model] = (rows, sens / f'{model}_metadata.csv')

    summary = []
    support = []
    for model, (rows, metadata_path) in models.items():
        _, metadata = load(metadata_path)
        assert len({r['donor'] for r in metadata}) == len(metadata), metadata_path
        assert all(int(r['n_cells']) >= 20 for r in metadata)
        phases = Counter(r['phase_group'] for r in metadata)
        discoveries = [r for r in rows if number(r['padj']) < 0.05]
        summary.append(dict(model=model, contrast='Secretory / Proliferative',
            design='~ dataset + Group + phase_group', n_proliferative=phases['Proliferative'],
            n_secretory=phases['Secretory'], n_genes_retained=len(rows),
            n_genes_with_padj=sum(math.isfinite(number(r['padj'])) for r in rows),
            n_FDR05=len(discoveries), n_higher_secretory=sum(number(r['log2FoldChange']) > 0 for r in discoveries),
            n_higher_proliferative=sum(number(r['log2FoldChange']) < 0 for r in discoveries)))
        keys = ['phase_group', 'dataset', 'Group', 'Biopsy_type', 'exposure_status']
        groups = defaultdict(list)
        for row in metadata:
            groups[tuple(row[k] for k in keys)].append(row)
        for values, group in sorted(groups.items()):
            support.append(dict(model=model, **dict(zip(keys, values)),
                                n_donors=len(group), n_cells=sum(int(r['n_cells']) for r in group)))
    assert (summary[0]['n_proliferative'], summary[0]['n_secretory']) == (14, 3)
    assert summary[0]['n_FDR05'] == 247
    save('analysis_summary.csv', list(summary[0]), summary)
    save('donor_support.csv', list(support[0]), support)

    effect_fields, effects = load(sens / 'effect_consistency_all_genes.csv', True)
    for model in refits:
        index = {r['gene']: r for r in models[model][0]}
        for row in effects:
            refit = index.get(row['gene'], {})
            row[f'{model}_padj'] = refit.get('padj', '')
        effect_fields.append(f'{model}_padj')
    assert {r['gene'] for r in effects} == set(by_gene)
    consistent = sum(r['gene'] in expected_sig and r['same_direction_all_refits'].lower() == 'true' for r in effects)
    assert consistent == 247
    save('estromal_sensitivity.csv', effect_fields, effects)

    _, diagnostics = load(sens / 'Fonseca_17_gene_diagnostics.csv', True)
    save('Fonseca_17_gene_diagnostics.csv', list(diagnostics[0]), diagnostics)
    heat_fields, heat = load(base / 'estromal_DGE_panel_heatmap_values.csv', True)
    save('figure_heatmap_values.csv', heat_fields, heat)
    for extension in ['png', 'pdf']:
        source = base / f'estromal_DGE_panel.{extension}'
        target = out / source.name
        sources.add(source)
        shutil.copy2(source, target)
        assert digest(target) == digest(source)
        outputs.append(target)
    for name, original in notebooks.items():
        assert digest(root / name) == original, f'Notebook changed: {name}'
    manifest = {
        'purpose': 'Curated portfolio export from saved analyses; no model fitting',
        'export_script': 'scripts/export_portfolio_results.py',
        'sensitivity_run': sens.relative_to(root).as_posix(),
        'transformations': ['Unnamed gene-index headers renamed to gene; stored numeric strings preserved',
                            'Existing refit adjusted p-values joined by unique gene identity',
                            'Donor support and discovery counts summarized from saved tables',
                            'PNG/PDF copied byte for byte'],
        'notebook_sha256_at_export': notebooks,
        'source_files': [{'path': p.relative_to(root).as_posix(), 'sha256': digest(p)} for p in sorted(sources)],
        'exported_files': [{'path': p.relative_to(root).as_posix(), 'sha256': digest(p), 'size_bytes': p.stat().st_size} for p in outputs],
    }
    (out / 'provenance.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(summary, indent=2))
    print(f'Exported {len(outputs)} result files and provenance; notebooks and source outputs unchanged.')


if __name__ == '__main__':
    main()
