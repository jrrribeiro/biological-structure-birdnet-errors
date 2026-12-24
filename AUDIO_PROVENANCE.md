# Audio-data availability

The reproducible statistical workflow begins with the retained BirdNET detection table and expert validation decisions in `data/01_validation/`. Raw field recordings used to generate those detections are not included.

The archived Perch clip embeddings and associated metadata are included, so the complete R analysis does not require audio files. Raven measurements, selection tables, and provenance manifests are also retained.

The optional Python pipeline can regenerate Perch embeddings only when the corresponding source recordings are obtained separately and placed at paths matching the manifests. No audio recordings are distributed in this repository. Follow the relevant catalogue, contributor, and repository licensing terms when obtaining or using reference audio.
