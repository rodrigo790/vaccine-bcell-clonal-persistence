# Analysis protocol

## Question

How much B-cell clonal diversity remains after matching sampling depth?

## Population, analysis and validation

Read the GSE219098 processed archive. Retain high-confidence productive IGH calls from called cells. Remove ambiguous multiple-clone barcodes within each library. Estimate Shannon entropy using natural logarithms. Draw 50 subsamples without replacement at the smallest eligible library size.

## Interpretation and scope

The processed TAR contains contig and consensus files. Its clone identifiers are library-local. Persistence within a person and concordance with GEX/ADT require cross-library donor and barcode mappings. The reported endpoint is within-library diversity.

## Primary output

[rarefaction.csv](../results/rarefaction.csv)

## Source

[Study or method](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219098)
