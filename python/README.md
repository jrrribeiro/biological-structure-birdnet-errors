# Reconstructing Perch representations

`perch_pipeline.py` is the only Python analysis script. Its `all` stage runs
clip preparation, embedding extraction, and centroid aggregation. The original
environment used CPython 3.11.16 and the versions in `requirements.txt` under
Linux/WSL. FFmpeg and the pretrained `perch_8` weights are separate dependencies.

Run the stages independently if needed:

```sh
python python/perch_pipeline.py prepare primary
python python/perch_pipeline.py extract primary
python python/perch_pipeline.py aggregate primary
```

Replace `primary` with `extra` for the additional reference set. Primary has
483 selections from 167 species; extra has 77 selections from 30 species.
The manuscript's 31 no-TP sensitivity taxa use seven primary profiles plus
24 extra profiles, representing 82 recordings in total.

To check aggregation directly from archived clip embeddings without installing
TensorFlow or downloading the model, install NumPy and pandas, then run:

```sh
python python/perch_pipeline.py aggregate primary --embeddings data/02_acoustic/perch_embeddings/perch_clip_embeddings.csv
python python/perch_pipeline.py aggregate extra --embeddings data/02_acoustic/no_tp_external_sensitivity/no_tp_external_perch_clip_embeddings.csv
```

The outputs contain `species_profiles.csv` and `comparison.json`; inference
additionally produces `clip_embeddings.csv` and `inference_provenance.json`.
Comparison aligns rows by stable identifiers and reports maximum absolute
differences for both clips and centroids. A small numerical discrepancy is a
diagnostic, not an automatic scientific acceptance threshold.

Inference checkpoints require the same model, package versions, dataset, and
manifest hash. To test a different environment or model, use `--output` with
a fresh directory. Regenerated embeddings do not overwrite archived inputs.
To analyze alternative embeddings, use a separate project copy, replace both
the matching clip and species-profile tables, regenerate the data checksum
inventory, and record the changed inputs and resulting differences.
