"""Package the reviewed handoff locally and record its provenance; no upload or fitting.

Run from the repository root: python -m scripts.package_mesenchymal_handoff
"""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile

from scripts.stromal_downstream import load_handoff


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('outputs/reproducibility'))
    args = parser.parse_args()
    root = Path.cwd()
    args.output = (root / args.output).resolve()
    args.output.relative_to(root)  # Packages and manifests describe workspace paths.
    a, folder, settings, _ = load_handoff(root)
    try:
        matrices = {
            'X': {'shape': list(a.shape), 'meaning': 'Log-normalized expression for selected highly variable genes'},
            'layers/counts': {'shape': list(a.layers['counts'].shape), 'meaning': 'Integer counts for selected genes; not the full-gene count input'},
            'raw/X': {'shape': list(a.raw.shape), 'meaning': 'Full-gene log-normalized expression; not raw counts'},
            'obsm/X_scVI_mesenchymal': {'shape': list(a.obsm['X_scVI_mesenchymal'].shape), 'meaning': 'Fitted mesenchymal scVI latent representation'},
        }
        label_column = str(settings['manual_label_column'])
        cluster_key = str(settings['cluster_key'])
        label_counts = {str(k): int(v) for k, v in a.obs[label_column].value_counts().items()}
    finally:
        a.file.close()
    required = ['adata_mes.h5ad', 'annotation_inputs.json'] + [
        f'{method}_{part}.csv' for method in ['scvi', 'wilcoxon']
        for part in ['all', 'filtered', 'top']]
    descriptions = {
        'adata_mes.h5ad': 'Reviewed mesenchymal AnnData with expression, counts, labels and fitted representations',
        'annotation_inputs.json': 'Manual cluster-label dictionary and annotation marker panels',
    }
    files = []
    for name in required:
        path = folder / name
        row = {
            'filename': name, 'expected_path': path.relative_to(root).as_posix(),
            'source': 'Local export from 01_heca_integration_annotation.ipynb',
            'size_bytes': path.stat().st_size, 'sha256': sha256(path),
            'meaning': descriptions.get(name, f"{name.split('_')[0]} cluster-marker statistics; {name.split('_')[1].split('.')[0]} table"),
        }
        if name.endswith('.csv'):
            import csv
            with path.open(encoding='utf-8', newline='') as handle:
                reader = csv.reader(handle)
                header = next(reader)
                row['table_shape'] = [sum(1 for _ in reader), len(header)]
                row['columns'] = header
        elif name.endswith('.json'):
            inputs = json.loads(path.read_text(encoding='utf-8'))
            row['n_cluster_labels'] = len(inputs['cluster_labels'])
            row['n_marker_panels'] = len(inputs['marker_panels'])
        else:
            row['matrices'] = matrices
        files.append(row)
    args.output.mkdir(parents=True, exist_ok=True)
    archive_path = args.output / f'{folder.name}.zip'
    # Exclusive creation prevents an old package from being silently replaced.
    with zipfile.ZipFile(archive_path, 'x', zipfile.ZIP_DEFLATED) as archive:
        for row in files:
            path = root / row['expected_path']
            archive.write(path, row['expected_path'])
        archive.writestr('HANDOFF_README.txt',
            'Local reviewed-handoff package; not publicly deposited.\n'
            'Extract at repository root; preserve outputs/checkpoints/mesenchymal_handoff_*/.\n'
            'See docs/MESENCHYMAL_HANDOFF.md and data/mesenchymal_handoff_manifest.json.\n')
    with zipfile.ZipFile(archive_path) as archive:
        assert archive.testzip() is None
        for row in files:
            with archive.open(row['expected_path']) as handle:
                digest = hashlib.file_digest(handle, 'sha256').hexdigest()
            if digest != row['sha256']:
                raise ValueError(f"Archive checksum mismatch: {row['filename']}")
    manifest = {
        'schema_version': 1, 'handoff_directory': folder.relative_to(root).as_posix(),
        'producer_notebook': '01_heca_integration_annotation.ipynb',
        'consumer': 'scripts.stromal_downstream.load_handoff',
        'cluster_key': cluster_key, 'manual_label_column': label_column,
        'annotation_status': 'Reviewed manual annotations; finer states remain provisional',
        'label_counts': label_counts,
        'redistribution_status': 'Local package only; public deposit deferred while applicable third-party data terms remain unresolved',
        'public_download_url': None,
        'input_dependencies': ['data/processed/heca_cells_10000.h5ad',
                               '01_heca_integration_annotation.ipynb',
                               'requirements.heca.txt', 'environment.heca.yml'],
        'dependency_note': 'The cell subset supplies full-gene counts for pseudobulk and original clinical metadata for the audit; the handoff alone does not replace it.',
        'regeneration_instructions': 'docs/MESENCHYMAL_HANDOFF.md#regenerate-locally',
        'files': files,
        'package': {'expected_path': archive_path.relative_to(root).as_posix(),
                    'size_bytes': archive_path.stat().st_size, 'sha256': sha256(archive_path),
                    'extract_at': 'repository root'},
    }
    target = root / 'data/mesenchymal_handoff_manifest.json'
    target.write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    inputs_path = root / 'data/input_manifest.json'
    inputs = json.loads(inputs_path.read_text(encoding='utf-8'))
    inputs['reviewed_mesenchymal_handoff'] = {
        'manifest': target.relative_to(root).as_posix(),
        'documentation': 'docs/MESENCHYMAL_HANDOFF.md',
        'availability': 'Local verified package; no public download currently provided',
    }
    inputs_path.write_text(json.dumps(inputs, indent=2) + '\n', encoding='utf-8')
    print(f'Validated and packaged {len(files)} required files: {archive_path}')
    print(f'Manifest: {target.relative_to(root)}')
    print('No source data, notebooks or analysis outputs were modified; no data were uploaded.')


if __name__ == '__main__':
    main()
