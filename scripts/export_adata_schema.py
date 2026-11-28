"""Export observation/gene metadata schemas without loading expression matrices."""
from pathlib import Path
import json

from windows_runtime import configure_conda_dlls
configure_conda_dlls()
import h5py
import pandas as pd
from anndata.io import read_elem


def describe(frame):
    records = []
    for column in frame:
        s = frame[column]
        values = s.dropna().unique()
        record = {"column": column, "dtype": str(s.dtype), "n_unique": int(s.nunique()),
                  "n_missing": int(s.isna().sum()),
                  "examples": [str(v) for v in values[:8]]}
        if len(values) <= 40:
            record["values"] = [str(v) for v in values]
        if pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s):
            record["minimum"] = None if s.dropna().empty else float(s.min())
            record["maximum"] = None if s.dropna().empty else float(s.max())
        records.append(record)
    return records


def export(path):
    with h5py.File(path, "r") as f:
        obs, var = read_elem(f["obs"]), read_elem(f["var"])
        result = {"file": path.name, "shape": [len(obs), len(var)],
                  "obs_index_name": obs.index.name, "obs_index_example": str(obs.index[0]),
                  "var_index_name": var.index.name, "var_index_example": str(var.index[0]),
                  "obs": describe(obs), "var": describe(var),
                  "layers": list(f.get("layers", {})), "obsm": list(f.get("obsm", {})),
                  "obsp": list(f.get("obsp", {})), "uns": list(f.get("uns", {}))}
    output = Path("reports/schema")
    output.mkdir(parents=True, exist_ok=True)
    (output / f"{path.stem}.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(path.name, result["shape"], "obs columns", len(obs.columns), "var columns", len(var.columns))
    print("Saved complete metadata schema to", output / f"{path.stem}.json")


if __name__ == "__main__":
    for name in ["cells", "nuclei"]:
        export(Path(f"data/processed/heca_{name}_10000.h5ad"))
