# Data access and subset recreation

## Source and attribution

- Source: [Human Endometrial Cell Atlas download portal](https://www.reproductivecellatlas.org/endometrium_reference.html).
- Cite: Marečková, M., Garcia-Alonso, L., Moullet, M. et al. *An integrated single-cell reference atlas of the human endometrium*. Nature Genetics 56, 1925–1937 (2024). [DOI: 10.1038/s41588-024-01873-w](https://doi.org/10.1038/s41588-024-01873-w).
- The paper's [data-availability statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387200/) identifies this portal as a public source of the processed cell and nucleus datasets.
- The analyst reports downloading both files with `wget` on Ubuntu and that no data-use agreement had to be submitted. The original commands/logs and download date were not recorded. Absence of an agreement is an analyst report, not confirmation of unrestricted redistribution. Commands below are newly reconstructed instructions, not a historical shell transcript.
- Portal links and linked terms were reviewed on **28 November 2026**. This review date is not the original download date.

## Access and redistribution status

- This repository provides source links, checksums and subset-generation code. Original H5ADs and derived subsets remain local and are excluded from Git.
- No explicit dataset-specific licence authorizing redistribution of modified H5AD subsets was identified on the portal during this review. This does not establish that redistribution is prohibited.
- The linked [Sanger terms](https://www.sanger.ac.uk/terms-of-use/) require appropriate acknowledgement and describe general website licensing. The article's licence and general website terms do not, by themselves, resolve the licence applicable to these separately hosted H5ADs.
- Use the original download service and recreate subsets locally. A separate public deposit of the subsets is deferred until the applicable data terms or provider permission are established; no blanket licence is assigned to third-party data here.

## Download the two original files

- Run these commands from the repository root in Ubuntu, or download the same links manually on Windows. They download approximately 24.75 GB in total; allow additional space for subsets and analysis outputs.
- These links were verified as the portal's **All cells** and **All nuclei** download targets. The remote multi-gigabyte files were not redownloaded during the provenance review.

```bash
wget -c --directory-prefix=data/source \
  'https://cellgeni.cog.sanger.ac.uk/vento/reproductivecellatlas/endometriumAtlasV2_cells_with_counts.h5ad'
wget -c --directory-prefix=data/source \
  'https://cellgeni.cog.sanger.ac.uk/vento/reproductivecellatlas/endometriumAtlasV2_nuclei.h5ad'
sha256sum -c data/source_checksums.sha256
```

- Checksums identify the exact local source versions used in this analysis; they are not publisher-provided checksums. A mismatch may indicate a changed remote release or an incomplete/different file. Resolve it before claiming to reproduce these inputs.
- See [input_manifest.json](../data/input_manifest.json) for exact byte sizes, dimensions, expression sources, checksums and the available acquisition history.
- On Windows, use `Get-FileHash -Algorithm SHA256 -LiteralPath <file>` and compare with the manifest.

## Recreate the exact sampling design

- Use the project environment described in the main README. Environment portability and a fresh full notebook run remain separate reproducibility checks.
- From the repository root, run the existing subset builder against the downloaded originals:

```bash
python scripts/subsample_heca.py --cells data/source/endometriumAtlasV2_cells_with_counts.h5ad --nuclei data/source/endometriumAtlasV2_nuclei.h5ad --n 10000 --seed 42 --rare-floor 100 --stratum-floor 1 --output data/processed --reports outputs/rebuilt_sampling
```

- The builder refuses to overwrite an existing subset. For a comparison run, choose a fresh `--output` directory; preserve the existing inputs and sampling reports.
- Cell input: source `layers/counts`, 313,527 cells × 17,736 genes; subset `.X` contains integer counts for 10,000 cells.
- Nucleus input: source `.X`, 312,246 nuclei × 33,578 genes; subset `.X` retains published log-normalized expression for 10,000 nuclei.
- Stratification preserves rare labels and joint donor/sample/clinical coverage. This is a resource-limited sampling design, not a representative prevalence sample or an independent cohort.
- Compare the new sampling manifests with the committed [cell manifest](../reports/sampling/heca_cells_10000.manifest.json) and [nucleus manifest](../reports/sampling/heca_nuclei_10000.manifest.json): settings, matrix source, dimensions and ordered selected-ID SHA-256 must agree.
- Whole-file hashes in `input_manifest.json` identify the existing derived H5ADs. Regenerated HDF5 files can differ in binary layout even when selected IDs and expression agree; a derived-file hash mismatch alone does not establish biological differences.
- The supplied reference model is a separate requirement for upstream reference mapping; its assets and investigation are described in [MAPPING_INVESTIGATION.md](MAPPING_INVESTIGATION.md).

## Reviewed downstream input

- The existing mesenchymal handoff is documented in [MESENCHYMAL_HANDOFF.md](MESENCHYMAL_HANDOFF.md), with a separate [file manifest](../data/mesenchymal_handoff_manifest.json). A verified local package preserves the loader's folder structure; it has not been publicly deposited.
- Readers can regenerate the handoff through the documented upstream notebook workflow. Both the handoff and the original cell subset are required for the current downstream analyses.
