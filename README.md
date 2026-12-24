# BirdNET performance in the Caatinga

This repository contains the retained detection and validation tables, analysis code, and supporting data needed to reproduce the manuscript results and supplementary outputs. The statistical reproduction starts from the detection and validation tables; raw field recordings used for BirdNET inference are not included.

## Run the analysis

Use R 4.4.0 and package versions recorded in `renv.lock`. From the project root, restore packages and run the single analysis script:

```r
install.packages("renv")
renv::restore(project = ".", prompt = FALSE)
```

```sh
Rscript complete_analysis.R
```

The script verifies the checksums in `data/INPUT_MANIFEST.csv`, prepares analytical inputs, refits models, performs the specified resampling and randomization procedures, and writes figures, tables, results, and verification files under `outputs/`. Generated outputs are not committed; they are recreated by the script. No interactive choices are required.

To check input-file integrity without running the analyses:

```sh
Rscript complete_analysis.R --check-inputs
```

The optional `--rebuild-trees` command requires the original BirdTree archive, which is not included. The pruned tree distributions used by the main analysis are included.

## Contents

- `complete_analysis.R`: complete documented R workflow and publication-output generation.
- `data/01_validation/`: retained BirdNET detection export, validation decisions, and compact analytical tables.
- `data/02_acoustic/`: Raven measurements, selection tables, archived Perch clip embeddings, and provenance manifests. Audio files are omitted.
- `data/03_phylogenetic/`: the 167- and 191-tip distributions of 1,000 pruned trees and taxonomic mappings.
- `data/04_study_design/`: sampling-point information and ARU status.
- `python/perch_pipeline.py`: optional code to rebuild Perch embeddings if the corresponding source recordings are obtained separately.
- `docs/`: data dictionary, provenance, document reconciliation, and manuscript-to-output crosswalk.

The archived Perch vectors allow the R analyses to run without Python, TensorFlow, model downloads, or audio recordings. The Python workflow is optional and requires audio files matching the supplied manifests. Perch model weights are downloaded by the external package when inference is run.

## Reproducibility notes

The original seed for selecting the 8,351-record validation sample could not be recovered. The selected detection records and identifiers are retained, so the analyses can be rerun on the same validation sample. The no-TP sensitivity uses a documented selected subset of 31 eligible taxa; its original selection procedure could not be reconstructed, so the subset is not claimed to be random or representative of all no-TP taxa. Model bootstrap and randomization seeds are specified in the analysis script.

See `AUDIO_PROVENANCE.md`, `PHYLOGENY_PROVENANCE.md`, and `docs/DOCUMENT_RECONCILIATION.md` for limits and source details.
