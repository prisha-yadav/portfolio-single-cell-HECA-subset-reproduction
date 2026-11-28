"""Bounded-memory reuse of the official HECA scANVI reference; no training.

Run from the repository root in heca3. See docs/MAPPING_INVESTIGATION.md.
The checkpoint must come from the official portal: torch checkpoints use pickle.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.metadata
import json
import pickle
import types

if __package__:
    from .windows_runtime import configure_conda_dlls
else:
    from windows_runtime import configure_conda_dlls
configure_conda_dlls()

import anndata as ad
from anndata.io import read_elem, sparse_dataset
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
import scvi
import torch

ROOT = Path(__file__).resolve().parents[1]
ORIGINAL = ROOT / "data/references/HECA_scanvi/model.pt"
COMPAT = ROOT / "models/HECA_scanvi_pandas2"
REPORTS = ROOT / "reports/reference_mapping"
SOURCE = ROOT / "data/processed/heca_cells_10000.h5ad"
LABELS = {"Endothelial", "Epithelial", "Immune", "Mesenchymal"}


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def versions():
    return {key: importlib.metadata.version(key) for key in
            ["scanpy", "scvi-tools", "torch", "pandas", "anndata", "numpy", "scipy"]}


def jsonable(value):
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray, pd.Index)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(jsonable(value), indent=2) + "\n", encoding="utf-8")


class PandasIndexCompat(pickle.Unpickler):
    """Resolve only the numeric Index classes removed in pandas 2."""
    def find_class(self, module, name):
        if module == "pandas.core.indexes.numeric" and name in {
            "NumericIndex", "Int64Index", "UInt64Index", "Float64Index"
        }:
            return pd.Index
        return super().find_class(module, name)


def inspect_reference():
    """Re-serialize pandas metadata, verify every weight, record exact input schema."""
    REPORTS.mkdir(parents=True, exist_ok=True)
    compat_pickle = types.ModuleType("heca_pandas_index_compat")
    compat_pickle.Unpickler = PandasIndexCompat
    compat_pickle.load = pickle.load
    checkpoint = torch.load(ORIGINAL, map_location="cpu", weights_only=False,
                            pickle_module=compat_pickle)
    registry = checkpoint["attr_dict"]["registry_"]
    setup = registry["setup_args"]
    if registry["model_name"] != "SCANVI" or setup != {
        "labels_key": "celltype", "unlabeled_category": "Unknown", "layer": None,
        "batch_key": "genotype", "size_factor_key": None,
        "categorical_covariate_keys": None, "continuous_covariate_keys": None
    }:
        raise ValueError("Unexpected reference schema; inspect before implementing mapping.")
    genes = pd.Index(checkpoint["var_names"])
    if not genes.is_unique or len(genes) != 2000:
        raise ValueError("Unexpected reference gene list.")
    COMPAT.mkdir(parents=True, exist_ok=True)
    target = COMPAT / "model.pt"
    if not target.exists():
        torch.save(checkpoint, target)
    restored = torch.load(target, map_location="cpu", weights_only=False)
    assert np.array_equal(restored["var_names"], checkpoint["var_names"])
    assert restored["model_state_dict"].keys() == checkpoint["model_state_dict"].keys()
    for key, tensor in checkpoint["model_state_dict"].items():
        assert torch.equal(tensor, restored["model_state_dict"][key]), key
    assert jsonable(restored["attr_dict"]["registry_"]) == jsonable(registry)
    with h5py.File(SOURCE, "r") as handle:
        var = read_elem(handle["var"])
    missing = genes.difference(var.index).tolist()
    pd.Series(genes, name="gene").to_csv(REPORTS / "reference_genes.csv", index=False)
    summary = {
        "source_url": "https://cellgeni.cog.sanger.ac.uk/vento/reproductivecellatlas/endometrium/model.pt",
        "original_sha256": digest(ORIGINAL), "compatible_sha256": digest(target),
        "conversion": "pandas numeric Index classes resolved as pandas.Index; weights unchanged",
        "runtime_versions": versions(), "registry": registry,
        "init_params": checkpoint["attr_dict"]["init_params_"],
        "reference_gene_count": len(genes), "missing_from_full_gene_subset": missing,
        "ordered_genes_sha256": hashlib.sha256("\n".join(genes).encode()).hexdigest(),
        "compatibility_status": "metadata inspected; see smoke.json for inference check"
    }
    write_json(REPORTS / "reference_audit.json", summary)
    return summary


def reviewed_obs(obs):
    """Do not trust an old in-memory discordance vector or coerce missing to bool."""
    obs = obs.copy()
    cleaned = {}
    for key in ["lineage_manual", "lineage"]:
        cleaned[key] = (obs[key].astype("string").str.strip()
                        .str.replace(r"\s+Cells$", "", case=False, regex=True).str.strip())
        invalid = ~cleaned[key].isin(LABELS)
        if invalid.any():
            raise ValueError(f"Missing/unrecognized {key}: {cleaned[key][invalid].unique().tolist()}")
    obs["lineage_reviewed"] = pd.Categorical(cleaned["lineage_manual"])
    obs["annotation_discordant"] = cleaned["lineage_manual"].ne(cleaned["lineage"]).astype(bool)
    return obs


def export_analysis(adata, path):
    """Small sidecar preserving cell identity, annotations and integration, without expression copies."""
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    obs = reviewed_obs(adata.obs)
    # AnnData disables writing pandas nullable-string arrays by default.
    for key in obs:
        if isinstance(obs[key].dtype, pd.StringDtype):
            obs[key] = pd.Categorical(obs[key])
    if not obs.index.is_unique or "X_integrated" not in adata.obsm:
        raise ValueError("Need unique cell IDs and saved X_integrated.")
    sidecar = ad.AnnData(X=sparse.csr_matrix((len(obs), 0)), obs=obs)
    for key in ["X_integrated", "X_umap", "X_umap_unintegrated"]:
        if key in adata.obsm:
            sidecar.obsm[key] = np.asarray(adata.obsm[key]).copy()
    sidecar.uns["purpose"] = "Analysis metadata sidecar; expression intentionally omitted"
    path.parent.mkdir(parents=True, exist_ok=True)
    sidecar.write_h5ad(path)
    return sidecar


def query_counts(cell_ids, reference_dir=COMPAT):
    """Read only small CSR row blocks, retain model genes in checkpoint order."""
    genes = scvi.model.SCANVI.prepare_query_anndata(
        None, str(reference_dir), return_reference_var_names=True)
    with h5py.File(SOURCE, "r") as handle:
        obs = read_elem(handle["obs"])
        var = read_elem(handle["var"])
        if not obs.index.is_unique or not var.index.is_unique:
            raise ValueError("Duplicate cell or gene IDs.")
        rows = obs.index.get_indexer(cell_ids)
        cols = var.index.get_indexer(genes)
        if (rows < 0).any() or (cols < 0).any():
            raise ValueError("Missing requested cells or reference genes; no silent zero padding.")
        provenance = read_elem(handle["uns/subsetting"])
        if provenance["expression_kind"] != "counts":
            raise ValueError("Source X must be the verified raw-count cell subset.")
        matrix = sparse_dataset(handle["X"])
        blocks = []
        for start in range(0, len(rows), 256):
            # Sort disk access then restore query order. No full-gene full-matrix copy.
            block_rows = rows[start:start + 256]
            order = np.argsort(block_rows)
            block = sparse.csr_matrix(matrix[block_rows[order], :])[:, cols]
            block = block[np.argsort(order)].astype(np.float32)
            if (not np.isfinite(block.data).all() or (block.data < 0).any()
                    or not np.equal(block.data, np.floor(block.data)).all()):
                raise ValueError("Invalid counts; inspect source provenance.")
            blocks.append(block)
        x = sparse.vstack(blocks, format="csr")
        query_obs = obs.iloc[rows][["genotype"]].copy()
    if query_obs["genotype"].isna().any() or (np.asarray(x.sum(axis=1)).ravel() <= 0).any():
        raise ValueError("Missing genotype or zero library in reference gene space.")
    query_obs["celltype"] = "Unknown"  # local object only; published/manual labels withheld
    query = ad.AnnData(X=x, obs=query_obs, var=pd.DataFrame(index=genes))
    assert query.obs_names.equals(pd.Index(cell_ids))
    return query


def load_frozen(query):
    """Known HECA donors: direct inference is sufficient; do not adapt reference weights."""
    registry = scvi.model.SCANVI.load_registry(str(COMPAT))
    batches = registry["field_registries"]["batch"]["state_registry"]["categorical_mapping"]
    new_batches = set(query.obs["genotype"].astype(str)) - set(batches)
    if new_batches:
        raise ValueError(f"New donors require a separate scArches workflow: {sorted(new_batches)}")
    model = scvi.model.SCANVI.load(str(COMPAT), adata=query, accelerator="cpu", device="auto")
    assert len(model._labeled_indices) == 0
    return model


def infer(model, query):
    latent = model.get_latent_representation(batch_size=128)
    probabilities = model.predict(soft=True, batch_size=128)
    if not isinstance(probabilities, pd.DataFrame) or not probabilities.index.equals(query.obs_names):
        raise ValueError("Unexpected label-probability format/order.")
    if (not np.isfinite(latent).all() or not np.isfinite(probabilities.values).all()
            or not np.allclose(probabilities.sum(axis=1), 1, atol=1e-5)
            or (probabilities.values < 0).any()):
        raise ValueError("Nonfinite embedding or invalid probabilities.")
    return latent, probabilities


def smoke():
    with h5py.File(SOURCE, "r") as handle:
        obs = read_elem(handle["obs"])
    ids = obs.groupby("genotype", observed=True).head(1).index
    query = query_counts(ids)
    model = load_frozen(query)
    latent, probabilities = infer(model, query)
    # Compare loaded tensors with converted tensors: strict loading should be exact.
    checkpoint = torch.load(COMPAT / "model.pt", map_location="cpu", weights_only=False)
    for key, tensor in checkpoint["model_state_dict"].items():
        assert torch.equal(tensor, model.module.state_dict()[key]), key
    result = {"status": "passed", "scope": "one cell per source genotype; no training",
              "n_cells": query.n_obs, "n_donors": query.obs.genotype.nunique(),
              "latent_shape": list(latent.shape), "probability_shape": list(probabilities.shape),
              "all_labels_withheld": len(model._labeled_indices) == 0,
              "weights_exactly_preserved": True, "runtime_versions": versions()}
    write_json(REPORTS / "smoke.json", result)
    return result


def map_analysis(manifest, output):
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    analysis = ad.read_h5ad(manifest)
    analysis.obs = reviewed_obs(analysis.obs)
    query = query_counts(analysis.obs_names)
    model = load_frozen(query)
    latent, probabilities = infer(model, query)
    # Small output only: annotations/representations/probabilities, no count duplication.
    analysis.obs["heca_predicted"] = probabilities.idxmax(axis=1)
    analysis.obs["heca_confidence"] = probabilities.max(axis=1)
    analysis.obsm["X_heca_mapped"] = latent
    analysis.obsm["heca_probabilities"] = probabilities
    analysis.uns["heca_mapping"] = {
        "method": "frozen HECA scANVI inference; known reference donor categories",
        "confidence_definition": "maximum classifier probability; uncalibrated",
        "limitation": "HECA subset mapped back to its training reference; not independent validation",
        "original_checkpoint_sha256": digest(ORIGINAL),
        "compatible_checkpoint_sha256": digest(COMPAT / "model.pt"),
        "source_subset_sha256": digest(SOURCE), "analysis_manifest_sha256": digest(manifest),
        "versions_json": json.dumps(versions()), "n_reference_genes": query.n_vars,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    analysis.write_h5ad(output)
    return {"output": str(output), "n_cells": analysis.n_obs,
            "discordant": int(analysis.obs.annotation_discordant.sum()), "training_epochs": 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["inspect", "smoke", "map"])
    parser.add_argument("--manifest", type=Path, default=ROOT / "outputs/reference_mapping/analysis_manifest.h5ad")
    parser.add_argument("--output", type=Path, default=ROOT / "outputs/reference_mapping/heca_mapping.h5ad")
    args = parser.parse_args()
    scvi.settings.seed = 42
    torch.set_num_threads(2)
    if args.action == "inspect":
        result = inspect_reference()
        print({k: result[k] for k in ["reference_gene_count", "missing_from_full_gene_subset", "conversion"]})
    elif args.action == "smoke":
        print(smoke())
    else:
        print(map_analysis(args.manifest, args.output))


if __name__ == "__main__":
    main()
