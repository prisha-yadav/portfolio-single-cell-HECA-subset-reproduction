# HECA reference mapping

- The upstream notebook uses `scripts/heca_reference_mapping.py` to inspect and reuse the supplied HECA scANVI checkpoint with bounded memory; it does not train that reference.
- Use the supplied trusted checkpoint and its matching labels, feature order and preprocessing. A model checkpoint alone is insufficient to establish compatible inputs.
- Reference assets and models remain local under `data/references/` and `models/`; saved audit evidence is under `reports/reference_mapping/`.

## Findings and annotation decision

- Feature alignment, checkpoint reconstruction and label decoding were checked. Frozen inference predicts only 13 of the 36 supplied cell labels.
- A historical scvi-tools 0.19 inference-code comparison on 169 cells spanning all supplied types and 63 donors matched the current implementation's predictions.
- That comparison used the current Torch runtime; it does not reproduce the complete historical environment or prove the cause of the limited predictions.
- Reference mapping is supporting evidence, not the final fine-state annotation. The notebook combines broad-lineage agreement, mesenchymal reclustering, marker expression and explicit manual review.
- The comparison uses atlas-derived data and a supplied atlas reference; agreement is not independent validation on a new cohort.
- Three broad-lineage-discordant mesenchymal cells were reviewed and retained with uncertainty flags. Downstream donor-support analyses retain this context.

## Maintained utilities

- `python scripts/heca_reference_mapping.py --help`: available checkpoint inspection and inference commands.
- `python scripts/investigate_heca_mapping.py --help`: investigation options; uses `heca_019_inference.py` for the historical-code comparison.
- The investigation is diagnostic and does not authorize interpreting collapsed predictions as verified fine-state labels.
