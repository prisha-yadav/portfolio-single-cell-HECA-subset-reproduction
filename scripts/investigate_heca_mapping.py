"""Read-only audit of HECA mapping; saves aggregate diagnostics, never trains."""
from pathlib import Path
import inspect
import json
import sys
import subprocess
import tempfile

if __package__:
    from . import heca_reference_mapping as hm
else:
    import heca_reference_mapping as hm

import anndata as ad
from anndata.io import read_elem, sparse_dataset
import h5py
import numpy as np
import pandas as pd
import scvi
import torch
from scipy import sparse


def run():
    scvi.settings.seed = 42
    torch.set_num_threads(2)
    out = hm.REPORTS / "investigation"
    out.mkdir(parents=True, exist_ok=True)
    saved = ad.read_h5ad(hm.ROOT / "outputs/reference_mapping/heca_mapping_notebook.h5ad")
    checkpoint = torch.load(hm.COMPAT / "model.pt", map_location="cpu", weights_only=False)
    registry = checkpoint['attr_dict']['registry_']
    genes = pd.Index(checkpoint['var_names'])
    labels = registry['field_registries']['labels']['state_registry']['categorical_mapping']
    labels = pd.Index([v for v in labels if v != 'Unknown'])
    query = hm.query_counts(saved.obs_names)
    with h5py.File(hm.SOURCE, 'r') as h:
        obs, var = read_elem(h['obs']), read_elem(h['var'])
        # Independent AnnData backed retrieval, not the helper's HDF5 reader.
    backed = ad.read_h5ad(hm.SOURCE, backed='r')
    try:
        for start in range(0, query.n_obs, 128):
            ids = query.obs_names[start:start+128]
            # Row slicing first; gene slicing on the small in-memory sparse block.
            direct = backed[ids, :].X[:, backed.var_names.get_indexer(genes)]
            if (direct != query.X[start:start+len(ids)]).nnz:
                raise ValueError('Source count mismatch')
    finally:
        backed.file.close()
    report = {
        'runtime_versions': hm.versions(), 'python': sys.version,
        'n_cells': query.n_obs, 'n_genes': query.n_vars,
        'genes_exact_checkpoint_order': query.var_names.equals(genes),
        'checkpoint_gene_registry_agrees': np.array_equal(genes, registry['field_registries']['X']['state_registry']['column_names']),
        'all_query_counts_equal_independent_subset_read': True,
        'nonnegative_integer_counts': bool(np.isfinite(query.X.data).all() and (query.X.data >= 0).all() and np.equal(query.X.data, np.floor(query.X.data)).all()),
        'genotype_strings_match_source': query.obs.genotype.astype('string').equals(obs.loc[query.obs_names, 'genotype'].astype('string')),
    }
    # All classes plus all donors represented in a small deterministic audit panel.
    panel_ids = saved.obs.groupby('celltype', observed=True).head(3).index.union(
        saved.obs.groupby('genotype', observed=True).head(1).index, sort=False)
    with h5py.File('D:/HECA/endometriumAtlasV2_cells_with_counts.h5ad', 'r') as h:
        original_obs, original_var = read_elem(h['obs']), read_elem(h['var'])
        rows = original_obs.index.get_indexer(panel_ids)
        columns = original_var.index.get_indexer(genes)
        disk = sparse_dataset(h['layers/counts'])
        original_matches = True
        for start in range(0,len(rows),32):
            rr = rows[start:start+32]
            order = np.argsort(rr)
            block = disk[rr[order], :][:, columns][np.argsort(order)]
            expected = query[panel_ids[start:start+32], :].X
            original_matches &= (block != expected).nnz == 0
        report['original_atlas_check'] = {
            'n_cells': len(panel_ids), 'n_published_classes': saved.obs.loc[panel_ids,'celltype'].nunique(),
            'n_donors': saved.obs.loc[panel_ids,'genotype'].nunique(),
            'exact_counts_match': bool(original_matches),
            'genotypes_match': original_obs.loc[panel_ids,'genotype'].astype('string').equals(query.obs.loc[panel_ids,'genotype'].astype('string')),
            'published_labels_match': original_obs.loc[panel_ids,'celltype'].astype('string').equals(saved.obs.loc[panel_ids,'celltype'].astype('string')),
            'source_row_matches': bool(np.array_equal(obs.loc[panel_ids,'source_row'], rows)),
            'original_published_hvg_gene_set_matches': set(original_var.index[original_var.highly_variable]) == set(genes),
        }
    model = hm.load_frozen(query)
    encoded = model.adata_manager.get_state_registry('batch')['categorical_mapping']
    original_batches = registry['field_registries']['batch']['state_registry']['categorical_mapping']
    expected_codes = pd.Categorical(query.obs.genotype, categories=original_batches).codes
    report['batch_registry_order_preserved'] = bool(np.array_equal(encoded, original_batches))
    report['batch_codes_exact'] = bool(np.array_equal(query.obs['_scvi_batch'], expected_codes))
    report['unlabeled_cells'] = len(model._unlabeled_indices)
    latent, probs = hm.infer(model, query)
    stored = saved.obsm['heca_probabilities']
    report['probability_columns_match_checkpoint_classes'] = probs.columns.equals(labels)
    report['class_count'] = len(labels)
    report['saved_recomputed_probability_max_abs_diff'] = float(np.abs(probs.to_numpy()-stored.to_numpy()).max())
    report['saved_recomputed_latent_max_abs_diff'] = float(np.abs(latent-saved.obsm['X_heca_mapped']).max())
    report['predicted_classes'] = int(probs.idxmax(axis=1).nunique())
    report['exact_label_agreement'] = float(probs.idxmax(axis=1).astype('string').eq(saved.obs.celltype.astype('string')).mean())
    report['classifier_repr'] = str(model.module.classifier)
    report['classifier_logits_flag'] = model.module.classifier.logits
    report['model_init_params'] = hm.jsonable(model.init_params_)
    # Exercise the old prediction formula using the currently loaded encoder and classifier.
    small = query[panel_ids].copy()
    xx = torch.tensor(small.X.toarray())
    bb = torch.tensor(small.obs['_scvi_batch'].to_numpy().reshape(-1,1), dtype=torch.int64)
    with torch.inference_mode():
        qz, _ = model.module.z_encoder(torch.log(1+xx), bb)
        legacy_formula = model.module.classifier(qz.loc)
        if model.module.classifier.logits:
            legacy_formula = torch.softmax(legacy_formula, dim=-1)
    report['old_formula_current_components_max_abs_diff'] = float(np.abs(legacy_formula.numpy()-probs.loc[panel_ids].to_numpy()).max())
    for key, tensor in checkpoint['model_state_dict'].items():
        if not torch.equal(tensor,model.module.state_dict()[key]):
            raise ValueError(f'Weights changed: {key}')
    report['all_loaded_weights_exact'] = True
    with tempfile.TemporaryDirectory(prefix='heca_legacy_panel_',dir=hm.ROOT/'outputs') as directory:
        work=Path(directory)
        sparse.save_npz(work/'counts.npz',small.X)
        hm.write_json(work/'panel.json',{'genotype':small.obs.genotype.astype(str).tolist()})
        subprocess.run([sys.executable,str(hm.ROOT/'scripts/heca_019_inference.py'),str(work),
                        str(hm.ROOT/'data/references/scvi_019/scvi_tools-0.19.0-py3-none-any.whl'),
                        str(hm.ORIGINAL)],check=True)
        legacy=np.load(work/'legacy_outputs.npz')
        reference=probs.loc[panel_ids].to_numpy()
        comparison={
            'scope':json.loads((work/'legacy_scope.json').read_text()),
            'n_cells':len(panel_ids), 'n_classes_represented':saved.obs.loc[panel_ids,'celltype'].nunique(),
            'n_donors':saved.obs.loc[panel_ids,'genotype'].nunique(),
            'max_probability_abs_difference':float(np.abs(legacy['probabilities']-reference).max()),
            'same_predicted_label_fraction':float((legacy['probabilities'].argmax(axis=1)==reference.argmax(axis=1)).mean()),
            'max_latent_abs_difference':float(np.abs(legacy['latent']-latent[query.obs_names.get_indexer(panel_ids)]).max()),
            'legacy_predicted_class_count':len(np.unique(legacy['probabilities'].argmax(axis=1))),
        }
        hm.write_json(out/'historical_comparison.json',comparison)
        report['historical_comparison']={k:v for k,v in comparison.items() if k!='scope'}
        legacy.close()
    ct = pd.crosstab(saved.obs.celltype, probs.idxmax(axis=1)).reindex(columns=labels, fill_value=0)
    ct.to_csv(out/'published_vs_predicted.csv')
    pd.DataFrame({'n_predicted': probs.idxmax(axis=1).value_counts().reindex(labels,fill_value=0),
                  'mean_probability': probs.mean(), 'max_probability':probs.max()}).to_csv(out/'class_summary.csv')
    # Only runtime implementation text, no environment mutation.
    (out/'current_classify.py.txt').write_text(inspect.getsource(model.module.classify),encoding='utf-8')
    hm.write_json(out/'audit.json',report)
    print(json.dumps({k:v for k,v in report.items() if k not in ['classifier_repr','model_init_params']},indent=2),flush=True)
    print('CLASSIFIER',report['classifier_repr'],flush=True)


if __name__ == '__main__':
    run()
