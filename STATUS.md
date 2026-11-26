# Execution record

Execution date: 2026-11-26. Analysis completed with public research inputs. The exact input bytes are recorded in [the data manifest](data/sources.json). The reproduction commands are in [README.md](README.md).

Twenty-seven BCR libraries contributed to a comparison at 3,041 assigned cells per library. The outputs preserve collection visit and sorting fraction. Each point in the figure is one library.

The donor-resolved analysis links nine non-spike-sorted libraries to the authors’ singlet assignments. It includes 68,973 eligible cells from three donors over five visits. For each donor and visit, 6–78 distinct heavy-chain groups were also observed at another visit. The month-six libraries lack a matching demultiplexing file in this deposit. Exact matches can miss somatically diverged relatives, and sparse sampling limits detection of rare groups.

[Repository and current commit history](https://github.com/rodrigo790/vaccine-bcell-clonal-persistence/commits/main) · [Continuous integration](https://github.com/rodrigo790/vaccine-bcell-clonal-persistence/actions)


### Donor-resolved analysis

Use library plus barcode to join high-confidence productive heavy-chain calls and demultiplexed singlets (singlet posterior ≥0.95). Within each donor define an observational group by exact V call, J call and nucleotide junction. Count reobservation across visits, then draw 320 cells per donor and visit for each of 50 repeats. The multimodal analysis matches the same cells to RNA and surface-protein counts and reports within-library rank concordance. Counts can reflect sequencing depth.

![Reobservation within donors](results/donor_recurrence.png)

[Donor and visit counts](results/donor_visit_metrics.csv) · [RNA and surface-protein concordance](results/multimodal_concordance.csv)
