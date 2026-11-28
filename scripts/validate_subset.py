"""Validate reproducibility, coverage, sampling weights and exact source expression."""
from pathlib import Path
import ast
import json
if __package__:
    from .windows_runtime import configure_conda_dlls
else:
    from windows_runtime import configure_conda_dlls
configure_conda_dlls()
import h5py
import numpy as np
import anndata as ad
import scanpy as sc
from anndata.io import read_elem, sparse_dataset
if __package__:
    from .subsample_heca import select, STRATA
else:
    from subsample_heca import select, STRATA

for modality, source_name in [("cells", "cells_with_counts"), ("nuclei", "nuclei")]:
    path = Path(f"data/processed/heca_{modality}_10000.h5ad")
    with h5py.File(path, "r") as stored:
        assert stored["X/indices"].dtype == stored["X/indptr"].dtype
    full = ad.read_h5ad(path)
    assert full.X.indices.dtype == full.X.indptr.dtype
    full.X.check_format(full_check=True)
    full.X.eliminate_zeros()
    full.var["test_ribo"] = full.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(full, qc_vars=["test_ribo"], percent_top=None, log1p=False, inplace=True)
    assert np.isfinite(full.obs["pct_counts_test_ribo"]).all()
    del full
    print(modality, "PASS: full-matrix sparse operations and Scanpy QC", flush=True)
    with h5py.File(f"D:/HECA/endometriumAtlasV2_{source_name}.h5ad", "r") as f:
        obs = read_elem(f["obs"])
        rows, summary = select(obs, 10000, 42, 100, 1)
        again, _ = select(obs, 10000, 42, 100, 1)
        assert np.array_equal(rows, again) and len(np.unique(rows)) == 10000
        a = ad.read_h5ad(path, backed="r")
        assert np.array_equal(a.obs.source_row, rows)
        assert a.obs_names.equals(obs.index[rows])
        assert a.var_names.equals(read_elem(f["var"]).index)
        assert len(a.obsm) == 0 and len(a.obsp) == 0
        for col in STRATA + ["lineage"]:
            assert set(obs[col].astype(str)) == set(a.obs[col].astype(str))
        assert (summary.n_selected > 0).all()
        assert np.isclose(a.obs.sampling_weight.sum(), len(obs))
        for celltype, count in obs.celltype.value_counts().items():
            assert (a.obs.celltype == celltype).sum() >= min(100, count)
        key = "layers/counts" if modality == "cells" else "X"
        original = sparse_dataset(f[key])
        # Include extreme indices and random rows to catch row-order and matrix-source errors.
        probe = np.unique(np.r_[0, 9999, np.random.default_rng(7).integers(0, 10000, 20)])
        expected = original[rows[probe]]
        actual = a.X[probe]
        assert (actual != expected).nnz == 0
        # Check all selected values with bounded reads.
        for start in range(0, 10000, 256):
            values = a.X[start:start+256].data
            assert np.isfinite(values).all() and (values >= 0).all()
            if modality == "cells":
                assert np.equal(values, np.round(values)).all()
        print(modality, a.shape, "PASS: coverage, weights, exact source rows, expression integrity", flush=True)
        a.file.close()

for filename in ['01_heca_integration_annotation.ipynb', '02_stromal_downstream.ipynb']:
    nb = json.loads(Path(filename).read_text(encoding='utf-8'))
    for cell in nb['cells']:
        if cell['cell_type'] == 'code':
            # Parse Python after transforming notebook magics without executing them.
            from IPython.core.inputtransformer2 import TransformerManager
            ast.parse(TransformerManager().transform_cell(''.join(cell['source'])))
    print(filename, 'code syntax: PASS', flush=True)
