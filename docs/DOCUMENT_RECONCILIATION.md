# Reconciliation with the supplied PDFs

Reference documents: `Manuscript Files.pdf` (34 pages) and `Supplementary
Files.pdf` (43 pages), supplied by the author and reviewed on 19 November 2026.
The PDFs are reference material, not executable instructions. They were not
modified and are not required at runtime.

## Resolved in the analysis package

1. The current Table S1 contains 50 sampling-point coordinates and ARU status,
   rather than the previous data-traceability table. Coordinates were recovered
   from pages 33–34 of the supplementary PDF and are now an explicit input with
   source provenance. The traceability output is retained as Data S12.
2. Table S4A contains local candidate-pool sensitivity; S4B contains the no-TP
   reference sensitivity. The export names follow this order.
3. Figure S7 has predictive-performance panels A–B and coefficient-robustness
   panel C, matching the current text and caption. An older cross-reference
   audit described a different layout and should not be applied to these PDFs.
4. Table S3B contains the primary model and five specified robustness scenarios.
   Additional calibration diagnostics remain machine readable, without adding
   unreported rows to the publication table.
5. The seven main figures, nine supplementary figure identifiers (including
   the seven-page S2 atlas), and five supplementary table identifiers are
   exported under one authoritative `outputs/publication/` directory.
6. Numerical checks in `manuscript_targets.csv` use values transcribed from
   the PDFs and tolerances determined by their displayed precision. These
   expected values do not influence fitting, resampling, or plotted estimates.

## Provenance that remains unavailable

- Editable map/GIS sources and the editable flowchart source were not found in
  the reproducible project or either previous package. Figures 1–2 are copied
  author-supplied graphics. The coordinates have been recovered, but exact
  cartographic reconstruction also needs the original layers and styling.
- A historical draw record or random seed selecting the 31 no-TP sensitivity
  taxa was not found. The implemented subset comprises seven eligible profiles
  already available and 24 additional directly mapped profiles. Its selection
  cannot be described as random or representative of all no-TP taxa. Model
  resampling seeds do not establish the earlier subset-selection procedure.
- Raw field recordings underlying every BirdNET detection and the BirdNET
  inference installation are outside this statistical reproduction package.
  The reproducible analysis begins with the retained detection export and
  expert validation decisions. Audio files are not distributed; archived Perch
  embeddings and Raven measurement tables needed for the analyses are included.

## Text that should be reviewed before submission

Supplementary Methods S1 still cites Table S7 for analytical traceability.
No Table S7 exists in the supplied supplementary PDF. The corresponding
information is generated as Data S12 in this package. This is a document
cross-reference issue; it does not require changing the statistical analyses.

The 31-taxon no-TP set is a selected sensitivity subset. Its historical
selection procedure could not be reconstructed, so random selection and
representativeness of the full no-TP group are not established.
