"""Reproducibly sample HECA with bounded expression-matrix memory.

Run from the repository root in the heca environment. Source files are read-only.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform

import anndata as ad
from anndata.io import read_elem
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

STRATA = ["celltype", "genotype", "sample", "dataset", "Stage", "Group",
          "Hormonal treatment", "Biopsy_type"]


def allocate(capacity, total, floor=0):
    """Integer proportional allocation, capped at availability, with a floor."""
    capacity = np.asarray(capacity, dtype=np.int64)
    total = min(int(total), int(capacity.sum()))
    result = np.minimum(capacity, floor)
    if result.sum() > total:
        raise ValueError("Budget too small for coverage floors; increase --n or reduce floors.")
    while result.sum() < total:
        remaining = capacity - result
        ideal = (total - result.sum()) * remaining / remaining.sum()
        extra = np.floor(ideal).astype(np.int64)
        if extra.sum() == 0:
            order = np.argsort(-ideal, kind="stable")
            extra[order[:total - result.sum()]] = 1
        result += extra
    return result


def select(obs, n, seed, rare_floor, stratum_floor):
    """Protect every observed joint stratum, then rare types, then proportional fill."""
    labels = obs[STRATA].astype("string").fillna("<missing>")
    groups = labels.groupby(STRATA, sort=True, observed=True, dropna=False).indices
    keys = list(groups)
    sizes = np.array([len(groups[k]) for k in keys])
    quota = np.minimum(sizes, stratum_floor)
    if quota.sum() > n:
        raise ValueError(f"{quota.sum()} rows needed for stratum floors, but n={n}.")
    # Add rare-type protection on top of the joint-stratum floor.
    types = sorted({k[0] for k in keys})
    for celltype in types:
        ix = np.array([i for i, k in enumerate(keys) if k[0] == celltype])
        deficit = max(0, min(rare_floor, sizes[ix].sum()) - quota[ix].sum())
        quota[ix] += allocate(sizes[ix] - quota[ix], deficit)
    if quota.sum() > n:
        raise ValueError(f"Coverage and rare-type floors require {quota.sum()} rows; n={n}.")
    quota += allocate(sizes - quota, n - quota.sum())
    rng = np.random.default_rng(seed)
    rows = np.sort(np.concatenate([rng.choice(groups[k], int(q), replace=False)
                                   for k, q in zip(keys, quota)]))
    summary = pd.DataFrame(keys, columns=STRATA)
    summary["n_source"] = sizes
    summary["n_selected"] = quota
    summary["inclusion_probability"] = quota / sizes
    return rows, summary


def stream_expression(source, output, rows, counts, chunk_rows=256):
    """Copy small contiguous source CSR blocks, retaining only selected rows."""
    shape = tuple(source.attrs["shape"])
    if source.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError("Expected CSR storage; refusing a potentially large dense conversion.")
    pointer = source["indptr"][:]
    lengths = pointer[rows + 1] - pointer[rows]
    nnz = int(lengths.sum())
    # SciPy in-place sparse operations require matching index/pointer dtypes.
    index_dtype = np.int32 if max(nnz, *shape) <= np.iinfo(np.int32).max else np.int64
    with h5py.File(output, "a") as out:
        del out["X"]
        g = out.create_group("X")
        g.attrs.update({"encoding-type": "csr_matrix", "encoding-version": "0.1.0",
                        "shape": (len(rows), shape[1])})
        data = g.create_dataset("data", (nnz,), dtype="float32", compression="gzip")
        indices = g.create_dataset("indices", (nnz,), dtype=index_dtype, compression="gzip")
        g.create_dataset("indptr", data=np.r_[0, np.cumsum(lengths, dtype=np.int64)].astype(index_dtype), compression="gzip")
        offset = 0
        for start in range(0, shape[0], chunk_rows):
            stop = min(start + chunk_rows, shape[0])
            selected = rows[(rows >= start) & (rows < stop)]
            if not len(selected):
                continue
            lo, hi = int(pointer[start]), int(pointer[stop])
            block = sparse.csr_matrix((source["data"][lo:hi], source["indices"][lo:hi],
                                       pointer[start:stop + 1] - lo), shape=(stop-start, shape[1]))
            block = block[selected-start]
            values = block.data
            if not np.isfinite(values).all() or (values < 0).any():
                raise ValueError("Nonfinite or negative expression values.")
            if counts and not np.equal(values, np.round(values)).all():
                raise ValueError("Selected count layer is not integer-valued.")
            end = offset + block.nnz
            data[offset:end] = values
            indices[offset:end] = block.indices
            offset = end
        assert offset == nnz
    return nnz


def build(path, modality, args):
    outdir, reportdir = args.output, args.reports
    stem = f"heca_{modality}_{args.n}"
    output = outdir / f"{stem}.h5ad"
    if output.exists():
        raise FileExistsError(f"{output} already exists; choose a new output folder.")
    with h5py.File(path, "r") as f:
        obs, var = read_elem(f["obs"]), read_elem(f["var"])
        n = min(args.n, len(obs))
        rows, summary = select(obs, n, args.seed, args.rare_floor, args.stratum_floor)
        counts = "layers" in f and "counts" in f["layers"]
        matrix_key = "layers/counts" if counts else "X"
        selected = obs.iloc[rows].copy()
        if not selected.index.is_unique or not var.index.is_unique:
            raise ValueError("Nonunique source cell/gene identifiers.")
        selected["source_row"] = rows
        selected["donor"] = selected["genotype"].astype(str)
        selected["menstrual_stage"] = selected["Stage"].astype(str)
        selected["menstrual_group"] = selected["Binary Stage"].astype(str)
        selected["modality"] = modality
        # A joint sample/clinical stratum has a single sampling probability.
        lookup = summary.set_index(STRATA)["inclusion_probability"]
        label_index = pd.MultiIndex.from_frame(selected[STRATA].astype("string").fillna("<missing>"))
        selected["sampling_probability"] = lookup.reindex(label_index).to_numpy()
        selected["sampling_weight"] = 1 / selected["sampling_probability"]
        stale = [c for c in var if c.startswith("highly_variable") or c in
                 {"means", "variances", "variances_norm"}]
        var = var.rename(columns={c: "published_" + c for c in stale})
        provenance = {"source_file": path.name, "source_size_bytes": path.stat().st_size,
                      "source_shape": list(f[matrix_key].attrs["shape"].astype(int)),
                      "matrix_source": matrix_key, "expression_kind": "counts" if counts else "published_log_normalized",
                      "scvi_compatible": counts, "seed": args.seed,
                      "rare_type_floor": args.rare_floor, "joint_stratum_floor": args.stratum_floor,
                      "strata": STRATA, "selected_n": n,
                      "selected_ids_sha256": hashlib.sha256("\n".join(selected.index).encode()).hexdigest(),
                      "paper_doi": "10.1038/s41588-024-01873-w"}
        temp = output.with_suffix(".partial.h5ad")
        skeleton = ad.AnnData(sparse.csr_matrix((n, len(var)), dtype=np.float32), obs=selected, var=var)
        skeleton.uns["subsetting"] = provenance
        skeleton.write_h5ad(temp)
        nnz = stream_expression(f[matrix_key], temp, rows, counts)
        check = ad.read_h5ad(temp, backed="r")
        assert check.shape == (n, len(var)) and check.obs_names.equals(selected.index)
        check.file.close()
        temp.rename(output)
        summary.to_csv(reportdir / f"{stem}.sampling_summary.csv", index=False)
        selected[["source_row", "celltype", "donor", "sample", "sampling_probability", "sampling_weight"]].to_csv(
            reportdir / f"{stem}.selected_cells.csv", index_label="cell_id")
        for column in ["celltype", "lineage", "genotype", "sample", "dataset", "Stage", "Binary Stage", "Group", "Hormonal treatment"]:
            a = obs[column].astype("string").fillna("<missing>").value_counts()
            b = selected[column].astype("string").fillna("<missing>").value_counts()
            table = pd.DataFrame({"n_source": a, "n_selected": b}).fillna(0).astype(int)
            table.to_csv(reportdir / f"{stem}.{column.replace(' ', '_')}.csv", index_label=column)
            assert (table.n_selected > 0).all(), f"Lost a {column} category"
        # Full-metadata joint counts allow exact composition plots without full expression.
        obs.groupby(["genotype", "sample", "Stage", "Binary Stage", "Group", "celltype"],
                    observed=True, dropna=False).size().rename("n_source").to_csv(
                        reportdir / f"{stem}.source_composition.csv")
        index_bytes = 4 if max(nnz, n, len(var)) <= np.iinfo(np.int32).max else 8
        provenance.update({"output_size_bytes": output.stat().st_size, "nnz": nnz,
                           "csr_index_dtype": f"int{index_bytes * 8}",
                           "csr_memory_mib": (nnz * (4 + index_bytes) + (n + 1) * index_bytes) / 2**20,
                           "python": platform.python_version(),
                           "packages": {p: importlib.metadata.version(p) for p in
                                        ["anndata", "h5py", "numpy", "pandas", "scipy"]}})
        (reportdir / f"{stem}.manifest.json").write_text(json.dumps(provenance, indent=2, default=int) + "\n")
        print(f"Saved {output}: {n:,} x {len(var):,}; {nnz:,} nonzeros; {provenance['expression_kind']}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=Path, default=Path("D:/HECA/endometriumAtlasV2_cells_with_counts.h5ad"))
    p.add_argument("--nuclei", type=Path, default=Path("D:/HECA/endometriumAtlasV2_nuclei.h5ad"))
    p.add_argument("--n", type=int, default=10000, help="Rows per modality")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--rare-floor", type=int, default=100)
    p.add_argument("--stratum-floor", type=int, default=1)
    p.add_argument("--output", type=Path, default=Path("data/processed"))
    p.add_argument("--reports", type=Path, default=Path("reports/sampling"))
    args = p.parse_args()
    if args.n < 1 or args.rare_floor < 0 or args.stratum_floor < 1:
        p.error("Require n > 0, rare-floor >= 0, stratum-floor >= 1.")
    args.output.mkdir(parents=True, exist_ok=True)
    args.reports.mkdir(parents=True, exist_ok=True)
    for modality, path in [("cells", args.cells), ("nuclei", args.nuclei)]:
        build(path, modality, args)


if __name__ == "__main__":
    main()
