# Stromal downstream analysis

## Inputs and descriptive analyses

- Run `02_stromal_downstream.ipynb` after the upstream notebook exports its reviewed mesenchymal handoff.
- `scripts/stromal_downstream.py` verifies the latest handoff against the saved upstream manual-label dictionary; a broken latest export is not silently replaced by an older one.
- The stromal analysis includes 3,947 cells across seven stromal states and `dHormones`; mural and HOXA13 labels are excluded.
- Marker plots describe expression associated with provisional states. Comparing cells to identify cluster markers does not test donor-level menstrual-stage differences.
- Recorded-stage plots retain clinical group, study and exposure context. Unknown exposure remains unresolved, so these plots do not establish an untreated natural-cycle trajectory.

## Why eStromal pseudobulk?

- Audit donor support before testing: cells improve a donor's profile, but donors supply biological replication.
- Require at least 20 eStromal cells per candidate capture and choose one largest eligible capture per donor. The selected primary contrast contains 14 proliferative and 3 secretory donors.
- Secretory donors represent early/early-mid stages; results do not describe the entire secretory phase.
- Sum original integer cell counts, not normalized expression, imputed values or `.raw` log expression.
- Retain genes with at least 10 counts in at least 3 profiles: 9,630 of 17,736 input genes pass.
- Fit PyDESeq2 with `~ dataset + Group + phase_group`; interpret the secretory-versus-proliferative coefficient with study and clinical group adjustment.

## Results and sensitivity

- Primary model: 247 genes at FDR < 0.05; 135 higher in secretory and 112 higher in proliferative samples.
- A superficial-biopsy analysis restricted to Mareckova, Huang and Lai retains 10 proliferative and 3 secretory donors; 328 genes meet FDR < 0.05 in that model.
- All 247 primary discoveries retain their fold-change direction across the tested sensitivity models. This supports directional consistency, not complete control of confounding or independent replication.
- Leaving out each secretory donor is an influence diagnostic. With only two secretory donors left, compare effect direction and magnitude rather than demanding retained significance.
- Fonseca_17 has extreme Cook's distances and unit leverage in the primary design. Its singleton study contribution complicates interpretation; the restricted analysis provides a complementary check.
- Donor-level expression plots show between-donor variation. Their log-normalized values and heatmap z-scores are descriptive and do not themselves implement the adjusted DE model.

## Optional pathways and figures

- Hallmark GSEA ranks all valid tested genes by signed Wald statistic, rather than restricting input to significant genes.
- Ten pathway findings pass the notebook's cross-model support rule, all in the proliferative direction. These are exploratory associations, not causal mechanisms.
- TGFβ and inflammatory-response gene sets were tested but were not significant in the saved results; absence of enrichment does not establish absence of biological activity.
- The final figure combines differential-expression evidence with donor-level expression of selected leading genes. Missing adjusted p-values are omitted from the volcano, not converted into significance.
- Retain notebook outputs, `reports/stromal_downstream/`, `reports/stromal_donor_support/` and the relevant `outputs/` tables and figures as the result record.
