# Analysis protocol

## Question

Which B-cell groups recur across vaccine visits after matching donor and sampling depth?

## Population, analysis and validation

Read the GSE219098 processed archive. Retain high-confidence productive IGH calls from called cells. Remove ambiguous multiple-clone barcodes within each library. Estimate Shannon entropy using natural logarithms. Draw 50 subsamples without replacement at the smallest eligible library size.

## Interpretation and scope

The donor-resolved analysis links nine non-spike-sorted libraries to the authors’ singlet assignments. It includes 68,973 eligible cells from three donors over five visits. For each donor and visit, 6–78 distinct heavy-chain groups were also observed at another visit. The month-six libraries lack a matching demultiplexing file in this deposit. Exact matches can miss somatically diverged relatives, and sparse sampling limits detection of rare groups.

## Primary output

[rarefaction.csv](../results/rarefaction.csv)

## Source

[Study or method](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219098)


### Donor-resolved analysis

Use library plus barcode to join high-confidence productive heavy-chain calls and demultiplexed singlets (singlet posterior ≥0.95). Within each donor define an observational group by exact V call, J call and nucleotide junction. Count reobservation across visits, then draw 320 cells per donor and visit for each of 50 repeats. The multimodal analysis matches the same cells to RNA and surface-protein counts and reports within-library rank concordance. Counts can reflect sequencing depth.

![Reobservation within donors](../results/donor_recurrence.png)

[Donor and visit counts](../results/donor_visit_metrics.csv) · [RNA and surface-protein concordance](../results/multimodal_concordance.csv)
