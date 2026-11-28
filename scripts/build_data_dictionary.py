"""Build exact per-column dictionaries from reports/schema metadata snapshots."""
import csv
import json
from pathlib import Path

OBS = {
    "n_genes": "Source-reported number of detected genes for this cell/nucleus. Inherited from upstream QC; may use a different gene universe from the subset.",
    "sample": "Source sample identifier. Can identify a donor-specific component of a pooled library; not interchangeable with donor or physical library.",
    "library": "Source sequencing/capture-library identifier. A library can contain multiple donors; confirm physical capture mapping before doublet analysis.",
    "Processing": "Source tissue processing/preservation label, e.g. Fresh or Frozen.",
    "Treatment": "Source tissue dissociation or nuclei-preparation treatment, e.g. Collagenase, Trypsin or Percoll. Not the donor's hormonal treatment.",
    "10x kit": "Reported 10x Genomics chemistry/kit version, retained as a categorical label.",
    "percent_mito": "Source mitochondrial RNA fraction, using a fraction-scale convention rather than Scanpy's 0-100 percentage. Inherited QC; gene universe and calculation stage can differ from fresh QC.",
    "n_counts": "Source-reported total count/UMI abundance for the cell/nucleus. Stored as float32; this is metadata, not the expression matrix. May differ from recomputed totals after gene filtering.",
    "scrublet_score": "Source Scrublet doublet-detection score. Higher scores indicate greater doublet-like expression under that analysis; not a calibrated cross-library probability or a new doublet call. Missing values remain missing.",
    "genotype": "Source donor identifier, including genotype-based demultiplexing assignments where used. A donor ID, not an individual's genetic variant data.",
    "Library_genotype": "Source library-plus-donor identifier used to distinguish donor-specific components of libraries. Labels were retained, not reconstructed.",
    "Group": "Combined clinical/biopsy group: Ctrl_Superficial, Endo_Superficial and, in cells, Ctrl_whole_uterus. Ctrl means control; Endo identifies the endometriosis cohort; eutopic endometrium is sampled in both.",
    "Endometriosis_stage": "Source categorical endometriosis severity/stage code, observed 0, 1, 2, 3, 4 and in cells TBC. Zero is the source no-stage/control code; retain unknown codes and consult clinical metadata before numeric/ordinal modelling.",
    "Hormonal treatment": "Reported exogenous hormone treatment/regimen. Preserve drug names and source placeholders; string nan or '-' is not automatically confirmed absence of exposure.",
    "Binary Stage": "Source broad menstrual/hormone group. Despite the name, it has more than two categories: Proliferative, Secretory, Hormones, Menstrual; nuclei also Unknown.",
    "Stage": "Detailed source menstrual/histological or hormone-associated stage, e.g. Secretory Early, Secretory Mid, Proliferative or Hormones. Not endometriosis severity.",
    "phase": "Source inferred CELL-CYCLE phase: G1, S or G2M. Not menstrual-cycle phase.",
    "dataset": "Originating study/dataset label. Cells combine seven studies; nuclei carry Mareckova_Nuclei. A study identifier, not a donor identifier.",
    "Biopsy_type": "Source sampling extent: Whole_Uterus or Superficial_Eutopic. Different biopsy extents can alter recovered cell composition.",
    "Tissue_sampled": "Source anatomical tissue label; eutopic_endometrium in both saved subsets. Disease cohort membership does not make these ectopic lesions.",
    "Age": "Source donor age in years where numeric. Cells mix exact ages, an age range such as 18-34, and placeholders; nuclei use a numeric field. Do not directly convert all cell values to numeric ages.",
    "Endometrial_pathology": "Source clinical pathology code/combination. Cells: C, E, E + F, E + A, E + A + F; nuclei additionally P, E + A + P, E + H, F + P. Exact clinical code expansions were not verified from a source codebook; do not infer diagnoses from the letters alone.",
    "celltype": "Published final cell-type/state annotation; 36 categories in cells and 31 in nuclei. This is the retained reference annotation, not a cluster discovered in this notebook.",
    "lineage": "Published broad compartment: Epithelial, Mesenchymal, Endothelial or Immune. A coarse biological label, not a computational trajectory.",
    "label_long": "Source display label combining a numeric ordering tag and cell-state name, e.g. '23 | eStromal'. The numeric tag is not this notebook's Leiden cluster ID or a measurement.",
    "source_row": "Zero-based row position of this observation in its original source H5AD, recorded at subsetting. Use stable observation IDs for joins; this position refers only to that source version.",
    "donor": "Convenience alias of genotype added by the subsetting script, used as the notebook's donor batch variable.",
    "menstrual_stage": "Convenience alias of Stage added by the subsetting script.",
    "menstrual_group": "Convenience alias of Binary Stage added by the subsetting script.",
    "modality": "Subset origin: cells for the scRNA-seq subset; nuclei for the snRNA-seq subset.",
    "sampling_probability": "Within-stratum inclusion probability n_selected/n_source from deterministic quota allocation followed by uniform sampling within that stratum; not a biological or doublet probability.",
    "sampling_weight": "Inverse sampling_probability: source rows represented by one selected observation for sampling-weighted totals. Corrects this sampling design, not later QC loss, study bias or biological confounding.",
    "discard_lowQC": "Nuclei source low-quality discard flag; all retained subset values are 'no'. Not a new assessment from this notebook.",
    "LT_celltype": "Nuclei source label-transfer cell-type prediction. Historical/intermediate label vocabulary can differ from the final celltype annotation; not a probability.",
    "LT_epi_celltype": "Nuclei source epithelial label-transfer annotation. String nan can denote missing/not-applicable prediction; not every nucleus has an epithelial label.",
    "LT_mesen_celltype": "Nuclei source mesenchymal label-transfer annotation. String nan can denote missing/not-applicable prediction; not every nucleus has a mesenchymal label.",
}
ADDED = {"source_row", "donor", "menstrual_stage", "menstrual_group", "modality", "sampling_probability", "sampling_weight"}


def var_meaning(name):
    if name.startswith("gene_ids-"):
        return "Source Ensembl gene identifier from the partition encoded by the suffix. Multiple columns result from upstream concatenation; missing entries are missing annotations, not zero expression."
    if name.startswith("feature_types-"):
        return "Source 10x feature type from the suffixed partition, generally Gene Expression. Missing annotations are retained."
    if name.startswith("n_cells-"):
        return "Source number of observations detecting this gene in the suffixed partition/study at its upstream processing stage. Not recalculated for the 10,000-row subset."
    if name == "MT" or name.startswith("MT-"):
        return "Source mitochondrial-gene membership flag, optionally study-suffixed. Preserved annotation, distinct from newly created lowercase mt."
    source_metrics = {"n_cells_by_counts": "Number of source observations with nonzero counts for this gene",
                      "mean_counts": "Mean source counts per observation for this gene",
                      "pct_dropout_by_counts": "Percentage (0-100) of source observations with zero counts for this gene; observed zeros do not prove biological absence",
                      "total_counts": "Sum of source counts for this gene across observations",
                      "n_cells": "Source count of observations detecting this gene"}
    for prefix, meaning in source_metrics.items():
        if name == prefix or name.startswith(prefix + "-"):
            return meaning + ". Applies to the upstream source partition/stage indicated by the suffix, not the current subset; may be stale after upstream filtering."
    published = {"highly_variable": "Membership in the source atlas highly-variable-gene selection",
                 "highly_variable_rank": "Rank used in source highly-variable-gene selection; lower ranks are prioritized, with missing values possible",
                 "means": "Gene mean computed for the original HVG input",
                 "variances": "Gene variance computed for the original HVG input",
                 "variances_norm": "Normalized/standardized variance statistic from original HVG selection",
                 "highly_variable_nbatches": "Number of upstream batches in which this gene was called highly variable"}
    if name.startswith("published_") and name[10:] in published:
        return published[name[10:]] + ". Renamed with published_ during subsetting to protect it from fresh Scanpy results. Not a statistic fitted to this subset."
    raise ValueError(f"Undocumented gene column: {name}")


def main():
    destination = Path("reports/schema")
    destination.mkdir(parents=True, exist_ok=True)
    count = 0
    for modality in ["cells", "nuclei"]:
        schema = json.loads(Path(f"reports/schema/heca_{modality}_10000.json").read_text())
        for axis in ["obs", "var"]:
            rows = []
            for item in schema[axis]:
                name = item["column"]
                meaning = OBS[name] if axis == "obs" else var_meaning(name)
                row = {"column": name, "dtype": item["dtype"], "meaning": meaning,
                       "origin": "subset script" if axis == "obs" and name in ADDED else "published source metadata",
                       "n_unique": item["n_unique"], "n_missing": item["n_missing"],
                       "minimum": item.get("minimum", ""), "maximum": item.get("maximum", ""),
                       "examples_json": json.dumps(item["examples"]),
                       "values_if_40_or_fewer_json": json.dumps(item.get("values", []))}
                rows.append(row)
                count += 1
            with (destination / f"adata_{modality}_{axis}_columns.csv").open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
    print(f"Documented all {count} saved metadata columns across both modalities.")


if __name__ == "__main__":
    main()
