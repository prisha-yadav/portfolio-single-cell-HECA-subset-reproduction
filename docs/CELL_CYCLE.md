# Cell-cycle assessment

- Cell-cycle expression was reviewed as a possible source of clustering structure, not as an automatic reason to discard proliferating cells.
- The supplied cell gene universe lacks CDK1, MKI67, CCNB2 and PCNA. Missing genes in the input are not evidence that the cells do not express them biologically.
- Only 31/43 S-phase and 11/54 G2/M reference genes are available in the cell input. Fresh scores from these incomplete panels would be difficult to interpret, especially for G2/M.
- Nuclei contain 42/43 S-phase and 52/54 G2/M genes, including the four seeds, but use a different modality and a log-normalized matrix. They do not restore missing cell measurements.
- Retain the inherited `phase` as source metadata; do not describe it as a newly validated score or confuse it with menstrual stage.
- No additional cell-cycle exclusion or complete fresh phase assignment was adopted. Cycling stromal cells remain a biological state for marker review.
- Saved evidence is retained in `reports/cell_cycle/`, `reports/cell_cycle_database/` and `reports/cell_cycle_validation/`.
