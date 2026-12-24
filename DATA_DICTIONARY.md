# Data dictionary

## `data/01_validation/birdnet_validation_clean.csv`

One row is one BirdNET detection selected for manual validation.

| Field | Meaning |
|---|---|
| `detection_key` | Unique detection identifier. |
| `audio_id` | Identifier of the original one-minute recording. |
| `predicted_species`, `predicted_species_slug` | BirdNET-assigned taxon. |
| `detection_confidence` | BirdNET confidence score retained at 0.25–1.00. |
| `detection_start_time`, `detection_end_time` | Detection time within the audio file, in seconds. |
| `source_locality`, `source_point` | Protected area and recorder point. |
| `source_*` | Original audio-file, time, and frequency metadata. |
| `validation_status` | Original manual validation label. |
| `corrected_species` | Taxon assigned after manual review, when applicable. |
| `actual_species`, `actual_species_slug` | Standardized manually resolved taxon. |
| `error_class` | `TP`, `FP_EN`, `FP_TC`, or `UNCERTAIN`. |
| `confidence_bin` | Stratum used for validation sampling. |
| `validation_notes`, `validation_validator`, `validation_updated_at` | Manual-validation provenance. |

`UNCERTAIN` records are retained for transparency but excluded from analyses
requiring a binary true-positive/false-positive outcome.

`data/01_validation/birdnet_full_output_clean.csv` contains the 146,561
retained BirdNET detections at confidence >= 0.25 needed to reconstruct the
validation sampling fractions. It includes the unique detection key,
BirdNET-predicted species, confidence, locality, point, date folder, and source
audio file. It contains no manual-validation outcomes for unreviewed records.

## Acoustic data

`data/02_acoustic/consolidated_raven_tables/raven_measurements_box_level.csv`
contains one manually delimited primary-vocalization selection per reference
recording. `raven_traits_species_means.csv` contains the arithmetic species
means. `vocal_traits_species_means_confirmed_validation.csv` is the subset
used to link confirmed validation taxa to vocal profiles.

`data/02_acoustic/perch_embeddings/perch_clip_embeddings.csv` contains one
1,280-dimensional Perch vector per selection. Species profiles are arithmetic
means across reference recordings followed by L2 normalization before cosine
distances are calculated.

`data/02_acoustic/no_tp_external_sensitivity/` contains 77 independently
selected reference recordings and Raven tables representing 30 predicted
labels without a TP in this validation dataset. Its manifest distinguishes 25
labels represented by FP-TC, four represented only by FP-EN, and one represented
only by an Uncertain outcome. The directory also contains the consolidated
Raven measurements, Perch clip embeddings, species profiles, and analytical
eligibility flags used in the supplementary sensitivity analysis.

## Phylogenetic data

`data/03_phylogenetic/birdtree_hackett_stage2_pruned_167_1000.tre` contains
1,000 pruned BirdTree topologies. `birdtree_taxon_coverage_audit.csv` records
the mapping between standardized taxon names and tree tips.

The 191-tip union distribution reproduces the no-TP sensitivity. The retained
mapping tables document every retained terminal.
