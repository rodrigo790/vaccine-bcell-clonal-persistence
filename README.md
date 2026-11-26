# Which B-cell groups recur across vaccine visits after matching donor and sampling depth?

Twenty-seven BCR libraries contributed to a comparison at 3,041 assigned cells per library. The outputs preserve collection visit and sorting fraction. Each point in the figure is one library.

![Which B-cell groups recur across vaccine visits after matching donor and sampling depth?](results/clonal_trajectories.png)

## Study design

Read the GSE219098 processed archive. Retain high-confidence productive IGH calls from called cells. Remove ambiguous multiple-clone barcodes within each library. Estimate Shannon entropy using natural logarithms. Draw 50 subsamples without replacement at the smallest eligible library size.

The donor-resolved analysis links nine non-spike-sorted libraries to the authors’ singlet assignments. It includes 68,973 eligible cells from three donors over five visits. For each donor and visit, 6–78 distinct heavy-chain groups were also observed at another visit. The month-six libraries lack a matching demultiplexing file in this deposit. Exact matches can miss somatically diverged relatives, and sparse sampling limits detection of rare groups.

## Reproduce

Use Python 3.12 from this directory in a fresh virtual environment. The analysis downloads the cited public inputs on its first run. Set `BSC_CACHE` to reuse an existing private cache. The offline tests run with the core dependencies.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -v
python verify.py
python analysis.py
python longitudinal.py
```

The checksum command verifies the committed release. Reruns can change benchmark timings, compressed file timestamps and rendered graphics.

## Data and results

- [Primary results](results/rarefaction.csv)
- [All output tables and figures](results/)
- [Input provenance and checksums](data/sources.json)
- [Protocol](docs/protocol.md)
- [Original data or method](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219098)

The MIT license covers repository code. Original datasets, model weights and structural coordinates retain the terms of their providers. Only aggregate results are redistributed here.


### Donor-resolved analysis

Use library plus barcode to join high-confidence productive heavy-chain calls and demultiplexed singlets (singlet posterior ≥0.95). Within each donor define an observational group by exact V call, J call and nucleotide junction. Count reobservation across visits, then draw 320 cells per donor and visit for each of 50 repeats. The multimodal analysis matches the same cells to RNA and surface-protein counts and reports within-library rank concordance. Counts can reflect sequencing depth.

![Reobservation within donors](results/donor_recurrence.png)

[Donor and visit counts](results/donor_visit_metrics.csv) · [RNA and surface-protein concordance](results/multimodal_concordance.csv)
