# HECA subset reproduction

- Resource-limited partial reproduction of [Marečková et al.'s human endometrial cell atlas (HECA)](https://doi.org/10.1038/s41588-024-01873-w).
- Uses separate 10,000-cell and 10,000-nucleus subsets; this is not a reproduction of every paper figure or the full atlas.

**[View the complete upstream analysis, including all exploratory plots](https://prisha-yadav.github.io/portfolio-single-cell-HECA-subset-reproduction/notebooks/01_heca_integration_annotation.html)**

- The HTML report displays the saved code, explanations, tables and figures without running the analysis. The original notebooks remain available below for download and reuse.

## Question and main finding

- **Question:** which genes differ between eStromal cells from donors with recorded proliferative versus early/early-mid secretory stages?
- **Approach:** reviewed stromal annotation, donor-level raw-count pseudobulk DE adjusted for study and clinical group, followed by restricted-cohort and leave-one-secretory-donor-out checks.
- **Finding:** 247 genes meet FDR < 0.05 across 14 proliferative and 3 secretory donors; 135 are higher in secretory and 112 in proliferative samples. All 247 retain their effect direction across the tested sensitivity models.
- **Interpretation:** the data support stage-associated expression differences in this subset. Three secretory donors and unresolved hormone exposure limit generalization; this does not establish an untreated natural-cycle trajectory or a causal mechanism.

![eStromal differential expression and donor-level expression of leading genes](results/estromal_DGE_panel.png)

- Left: adjusted DE evidence; positive fold changes indicate higher expression in secretory samples. Right: descriptive gene-wise z-scores across donors, with phase, study and clinical-group annotations.
- [Final results and table definitions](results/README.md) · [Download figure PDF](results/estromal_DGE_panel.pdf)

## Analysis order

- [01_heca_integration_annotation.ipynb](01_heca_integration_annotation.ipynb): cell QC, scVI integration, reference-mapping checks, mesenchymal clustering and manual annotation; exports the downstream handoff.
- [02_stromal_downstream.ipynb](02_stromal_downstream.ipynb): stromal markers, recorded-stage descriptions, donor-support audit, eStromal pseudobulk differential expression, sensitivity analyses and figures. Pathway analysis is optional and exploratory.
- Saved outputs document the completed runs. Rerunning upstream training or exports can replace results; use the existing handoff when continuing downstream.

## Reproducibility status

- **View:** both notebooks contain saved figures and results; downloading expression data is unnecessary to inspect the work.
- **Inspect:** selected final tables and the figure are included in [results/](results/README.md), with source provenance and checksums.
- **Rebuild:** data-access, subset-generation and handoff instructions are provided. Fresh environment installation and top-to-bottom notebook execution have not yet been verified; this is a documented partial reproduction, not a certified end-to-end rebuild.

## Local setup

- Run from the repository root in the existing `heca3` environment and select its Jupyter kernel: `conda activate heca3`, then `jupyter lab`.
- Check the notebook's `sys.executable` if imports fail; installing into a different environment does not update the kernel.
- Keep the Windows DLL setup at the start of each notebook.
- `requirements.heca.txt` and `environment.heca.yml` record the original working environment; they are local snapshots, not portable lockfiles. The conda export omits some installed packages.
- Additional downstream packages are listed in [requirements.analysis.txt](requirements.analysis.txt). In the correct environment, install with `python -m pip install -r requirements.analysis.txt` if needed.
- Data and trained models are local and excluded from version control. Reproducing from scratch requires the original atlas files and the supplied HECA checkpoint.
- [Data access and subset recreation](docs/DATA_ACCESS.md): original download links, checksums, acquisition history and the command to rebuild both 10,000-observation inputs. Subsets are not redistributed while their applicable redistribution terms remain unresolved.

## Repository layout

- `data/processed/`: sampled H5AD inputs. `data/references/`: reference assets.
- `models/`: local trained models.
- `outputs/`: checkpoints, figures, differential-expression tables and local backups.
- `results/`: selected final figure, DE and sensitivity tables, donor-support summaries and export provenance; included with the code.
- `reports/`: saved sampling, annotation, mapping, schema and donor-support evidence.
- [scripts/](scripts/README.md): maintained input preparation, audit and reference-mapping utilities.
- [docs/](docs/DATA_DICTIONARY.md): concise scientific and data notes.

## Scientific choices and limits

- Stratified sampling preserves rare labels and metadata coverage, so unweighted subset proportions do not estimate atlas population prevalence.
- The upstream cell analysis retained 9,627 cells; the reviewed mesenchymal subset contains 4,822 cells. Its 22 selected clusters and manual state labels are provisional.
- Frozen reference mapping predicts only 13 of 36 supplied cell labels despite alignment checks. Manual review and marker evidence support the annotation; reference predictions alone do not establish fine states.
- Full-gene `.raw` in the analysis handoff contains log expression. Differential expression instead sums integer counts from the original cell subset.
- Donors are the biological replicates. Multiple captures or many cells from one donor do not supply independent donor replication.
- Unknown hormone exposure is unresolved, not confirmed untreated. Stage-associated findings cannot establish changes across a verified untreated natural cycle.
- Nuclei are retained separately; their supplied matrix is log normalized and does not support raw-count pseudobulk here.

## Details

- [Data access and subset recreation](docs/DATA_ACCESS.md)
- [Reviewed mesenchymal handoff](docs/MESENCHYMAL_HANDOFF.md): local package, file checksums, restoration and regeneration instructions.
- [Data and metadata](docs/DATA_DICTIONARY.md)
- [Reference mapping investigation](docs/MAPPING_INVESTIGATION.md)
- [Cell-cycle gene limitations](docs/CELL_CYCLE.md)
- [Stromal analysis and interpretation](docs/STROMAL_DOWNSTREAM.md)

## Licence

- Original project code and documentation are licensed under the [MIT License](LICENSE), copyright © 2026 HECA subset reproduction contributors.
- HECA datasets, reference models, third-party code and other third-party material retain their respective terms and attribution requirements; this licence does not relicense them or grant data-redistribution rights.
