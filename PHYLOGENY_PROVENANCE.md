# Phylogenetic-data provenance

The analyses use 1,000 Hackett-backbone BirdTree topologies pruned to 167 taxa for the primary decoder and to 191 taxa for the expanded no-TP sensitivity. The exact pruned tree distributions and taxonomic mapping tables are included under `data/03_phylogenetic/`; these are the inputs required to reproduce the reported analyses.

The original full BirdTree archive is not included. Consequently, the optional `--rebuild-trees` operation cannot run from this repository alone. It requires the source archive and reproduces the pruning step; the main analysis does not require that archive.
