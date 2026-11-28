# Final eStromal results

- Question: which genes differ between eStromal donor profiles with recorded proliferative and early/early-mid secretory stages?
- Primary analysis: one eligible capture per donor, 14 proliferative versus 3 secretory donors; PyDESeq2 design `~ dataset + Group + phase_group`.
- Positive `log2FoldChange` means higher expression in **secretory** samples; negative means higher in **proliferative** samples.
- At least 20 eStromal cells per selected capture. Sum integer counts; retain genes with at least 10 counts in at least 3 profiles. Of 17,736 input genes, 9,630 pass this filter.
- Primary result: 247 genes at adjusted p-value < 0.05; 135 higher in secretory and 112 higher in proliferative samples.
- Unknown hormone exposure remains unresolved. These are recorded-stage associations, not a verified untreated natural-cycle trajectory.

## Files

| File | Contents |
|---|---|
| [Panel PNG](estromal_DGE_panel.png), [PDF](estromal_DGE_panel.pdf) | Saved volcano and donor-level heatmap, copied unchanged. |
| [All tested genes](estromal_DE_all_tested.csv) | All 9,630 retained genes, including rows with unavailable statistical values. |
| [Significant genes](estromal_DE_FDR05.csv) | The 247 primary discoveries, with the same statistical columns. |
| [Sensitivity summary](estromal_sensitivity.csv) | Primary and refit fold changes, adjusted p-values, availability flags and effect shifts, joined by gene. |
| [Analysis summary](analysis_summary.csv) | Donor counts and discovery totals for the primary, restricted and three leave-one-out models. |
| [Donor support](donor_support.csv) | Donor and cell counts by model, phase, study, clinical group, biopsy type and exposure category; no repeated-capture inflation. |
| [Cook's-distance diagnostics](Fonseca_17_gene_diagnostics.csv) | Gene-level influence diagnostics for the high-leverage Fonseca_17 profile, including primary DE membership. |
| [Heatmap values](figure_heatmap_values.csv) | Exact plotted gene-wise z-scores; columns retain the figure's donor order. |
| [Provenance](provenance.json) | Source paths, SHA-256 checksums, transformations and export file checksums. |

## Reading the statistics

- `gene`: source gene identifier/symbol. Gene names are retained without remapping.
- `baseMean`: mean normalized count across donor profiles; `log2FoldChange`: fitted secretory/proliferative effect; `lfcSE`: its standard error; `stat`: Wald statistic; `pvalue`: unadjusted p-value; `padj`: multiple-testing-adjusted p-value.
- Missing values remain missing; they are not zero or evidence of significance. There are 7,763 available adjusted p-values and 1,867 unavailable ones in the primary model. The volcano omits the latter.
- Missing adjusted p-values can have different causes, including filtering or influence handling; inspect the fitted analysis and diagnostic outputs rather than assigning one cause to every missing value.
- Restricted analysis: superficial biopsies from Mareckova, Huang and Lai, with 10 proliferative and 3 secretory donors. Each leave-one-out model removes one of those three secretory donors.
- All 247 primary discoveries retain their effect direction across the tested refits. This is an influence diagnostic, not independent replication. Compare magnitudes and `max_LOO_shift_from_restricted`; do not demand significance with only two secretory donors remaining.
- `all_effects_available`, `all_refits_testable` and `same_direction_all_refits` are distinct saved checks. Direction agreement does not imply that every refit is significant. Refits test the same contrast; their adjusted p-values apply within each model.
- The heatmap shows 8 leading genes per direction and descriptive donor-level normalized expression. Its z-scores are not adjusted for study or clinical group, whereas the DE model is.
- This small secretory arm and clinical/study differences limit generalization and causal interpretation. No pathway claim is needed to interpret this figure.

## Recreate this export

```bash
python -m scripts.export_portfolio_results --sensitivity-dir outputs/estromal_pseudobulk/sensitivity_20261127T185005Z
```

- Requires the saved analysis outputs; it summarizes and copies results without fitting models. Numeric strings are preserved; unnamed gene-index headers become `gene`.
- The [downstream notebook](../02_stromal_downstream.ipynb) documents the analysis. A fresh full execution in a newly created environment has not yet been verified.
- Expression datasets, trained models and local archives remain outside this result package. See [data access instructions](../docs/DATA_ACCESS.md) to recreate inputs.
