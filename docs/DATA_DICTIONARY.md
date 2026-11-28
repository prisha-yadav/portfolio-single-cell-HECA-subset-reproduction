# Data and metadata

- [Data access instructions](DATA_ACCESS.md) document the original source, checksums and local subset recreation.
- Input files: `data/processed/heca_cells_10000.h5ad` and `data/processed/heca_nuclei_10000.h5ad`.
- Cell subset `.X` contains source integer counts; nuclei `.X` contains source log-normalized expression. Matrix location alone does not establish count provenance.
- Notebook `.raw` preserves full-gene log expression for marker plots; it is not a raw-count store. The mesenchymal handoff additionally retains a count layer for its selected genes.
- Cells and nuclei are separate modalities with different gene universes; do not concatenate them for count-based testing without an appropriate design and compatible counts.

## Fields that affect interpretation

- `donor` aliases `genotype`; `sample` and `library` describe sampling/capture units and are not interchangeable with donors.
- `dataset` identifies the source study. Study, biopsy extent and clinical group can confound a stage contrast.
- `Stage` and `Binary Stage` describe menstrual/hormone categories. `phase` is the inferred cellular cycle (G1/S/G2M).
- `Hormonal treatment` records clinical hormone exposure. `Treatment` describes tissue preparation.
- `Group` combines clinical group and sampling extent; `Biopsy_type` distinguishes superficial and whole-uterus sampling.
- `celltype` and `lineage` are retained published labels; notebook manual labels are separate derived annotations.
- `sampling_probability` is the within-stratum inclusion probability; `sampling_weight` is its inverse. These weights address the subset sampling design, not clinical confounding or subsequent QC loss.
- `source_row` records the original file row. Join metadata using stable observation identifiers and verify uniqueness.
- Literal `nan`, `-`, `Unknown` and `TBC` can be stored as strings. Missing exposure is not evidence of no treatment; pathology abbreviations require a verified codebook.

## Exact column inventories

- [Cell observation columns](../reports/schema/adata_cells_obs_columns.csv)
- [Cell gene columns](../reports/schema/adata_cells_var_columns.csv)
- [Nucleus observation columns](../reports/schema/adata_nuclei_obs_columns.csv)
- [Nucleus gene columns](../reports/schema/adata_nuclei_var_columns.csv)
- These CSVs include meanings, stored types, examples, missingness and field origins. Source snapshots are in `reports/schema/`.
- Regenerate the CSVs with `python scripts/build_data_dictionary.py`; refresh source snapshots separately if the inputs change.
