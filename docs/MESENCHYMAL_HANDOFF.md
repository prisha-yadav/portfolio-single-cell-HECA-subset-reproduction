# Reviewed mesenchymal handoff

- The handoff already exists locally; it is the saved upstream result used by the downstream notebook.
- `.gitignore` excludes `*.h5ad` and `outputs/`, so committing the code does not include this handoff. A GitHub clone alone currently cannot start downstream without regenerating or separately obtaining it.
- [The manifest](../data/mesenchymal_handoff_manifest.json) records every required filename, expected destination, source, dimensions, matrix meaning, byte size and SHA-256 checksum.
- The verified local ZIP is in `outputs/reproducibility/`. It is not a public deposit and remains ignored by Git; applicable redistribution terms remain unresolved as described in [DATA_ACCESS.md](DATA_ACCESS.md).

## Required contents

```text
outputs/checkpoints/mesenchymal_handoff_20261118T005743_724522Z/
  adata_mes.h5ad
  annotation_inputs.json
  scvi_all.csv
  scvi_filtered.csv
  scvi_top.csv
  wilcoxon_all.csv
  wilcoxon_filtered.csv
  wilcoxon_top.csv
```

- `adata_mes.h5ad`: 4,822 cells × 2,000 selected genes, reviewed manual labels, counts and fitted representations. `.raw.X` contains full-gene **log expression**, not raw counts. Exact matrix dimensions are recorded in the manifest.
- `annotation_inputs.json`: the 22-cluster label dictionary and marker panels used for annotation.
- The six CSVs contain scVI and Wilcoxon marker results at all/filtered/top levels; the loader requires all six, even when a particular plot uses only one.
- A matching trained model is useful for further model inference but is not required to read this handoff or run the existing downstream analyses.
- **Keep `data/processed/heca_cells_10000.h5ad` too:** the audit reads its original clinical metadata and pseudobulk uses its full-gene integer counts. The handoff is not a standalone replacement for that input.

## Restore a separately supplied package

- Extract the ZIP at the repository root. Its entries preserve `outputs/checkpoints/mesenchymal_handoff_.../` automatically; do not flatten them into another directory.
- Compare the archive and required file checksums against the manifest before analysis.
- `load_handoff()` chooses the lexicographically latest `mesenchymal_handoff_*` folder and validates it against the saved upstream label dictionary. An incomplete newer folder causes a failure rather than a fallback; confirm which handoff you intend to use.
- Run this read-only check in the documented `heca3` environment from the repository root:

```bash
python -c "from scripts.stromal_downstream import load_handoff; a, folder, settings, runtime = load_handoff(); print(folder, a.shape); a.file.close()"
```

## Regenerate locally

- Obtain and recreate the cell subset using [DATA_ACCESS.md](DATA_ACCESS.md). Obtain the supplied HECA reference assets described in [MAPPING_INVESTIGATION.md](MAPPING_INVESTIGATION.md).
- In `01_heca_integration_annotation.ipynb`, complete the cell QC/integration, reference-mapping review, mesenchymal count reload, mesenchymal integration/clustering and selected marker analysis.
- Apply the saved `mes_cell_labels` dictionary to the selected clustering and verify marker evidence before exporting. Cluster numbers can change after refitting; do not blindly transfer a dictionary to a different clustering.
- Run the existing export cell beginning `# Check dictionary/label agreement` and containing `handoff_dir = Path("outputs/checkpoints") ...`. It writes the H5AD, annotation dictionary and six marker tables into a new timestamped folder.
- This is a notebook workflow, not a separately verified command-line rebuild. A fresh end-to-end upstream execution remains unverified; retraining may change clusters and numerical results. A regenerated export does not have to match the historical HDF5 bytes or timestamp.
- To package a validated local handoff and refresh its manifest without refitting, run `python -m scripts.package_mesenchymal_handoff`. Existing ZIPs are not overwritten; use a fresh `--output` directory when repackaging.
