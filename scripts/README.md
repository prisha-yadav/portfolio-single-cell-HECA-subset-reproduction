# Maintained scripts

- Run commands from the repository root in `heca3`; the two numbered notebooks are the main analysis entry points.
- `subsample_heca.py`: deterministic, stratified 10,000-row inputs from the original atlas files. Defaults use `D:/HECA/`; inspect `--help` before rebuilding existing data.
- `validate_subset.py`: checks sampling reproducibility, coverage, sparse matrices, source expression and notebook syntax. Requires the original atlas files at `D:/HECA/`.
- `export_adata_schema.py`: metadata-only schema snapshots; `build_data_dictionary.py`: documented column CSVs in `reports/schema/`.
- `export_environment.py`: refreshes environment snapshots; use deliberately when recording a new working environment.
- `windows_runtime.py`: registers conda DLL directories before importing numerical packages on Windows.
- `heca_reference_mapping.py`: checkpoint inspection and bounded reference inference.
- `investigate_heca_mapping.py` and `heca_019_inference.py`: current/historical inference comparison; retain both.
- `stromal_downstream.py`: read-only handoff validation and clinical metadata audit.
- `python -m scripts.package_mesenchymal_handoff`: creates a local ZIP preserving the reviewed handoff paths and records file checksums and matrix meanings; performs no upload or model fitting.
- `python -m scripts.export_portfolio_results --sensitivity-dir outputs/estromal_pseudobulk/sensitivity_20261127T185005Z`: exports the selected final figure and result tables into `results/` from the saved analyses, without refitting.
- `stromal_donor_support.py`: counts independent donors and screens stage contrasts for replication and confounding.
- `python -m scripts.check_stromal_donor_support`: synthetic checks that repeated captures do not inflate donor support and confounded contrasts are flagged.
- One-off notebook builders, repair scripts and superseded diagnostics were archived locally under `outputs/repository_cleanup/`; they are not analysis entry points.
