# How much B-cell clonal diversity remains after matching sampling depth?

Twenty-seven BCR libraries contributed to a comparison at 3,041 assigned cells per library. The outputs preserve collection visit and sorting fraction. Each point in the figure is one library.

![How much B-cell clonal diversity remains after matching sampling depth?](results/clonal_trajectories.png)

## Study design

Read the GSE219098 processed archive. Retain high-confidence productive IGH calls from called cells. Remove ambiguous multiple-clone barcodes within each library. Estimate Shannon entropy using natural logarithms. Draw 50 subsamples without replacement at the smallest eligible library size.

The processed TAR contains contig and consensus files. Its clone identifiers are library-local. Persistence within a person and concordance with GEX/ADT require cross-library donor and barcode mappings. The reported endpoint is within-library diversity.

## Reproduce

Use Python 3.12 from this directory in a fresh virtual environment. The analysis downloads the cited public inputs on its first run. Set `BSC_CACHE` to reuse an existing private cache. The offline tests run with the core dependencies.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -v
python verify.py
python analysis.py
```

The checksum command verifies the committed release. Reruns can change benchmark timings, compressed file timestamps and rendered graphics.

## Data and results

- [Primary results](results/rarefaction.csv)
- [All output tables and figures](results/)
- [Input provenance and checksums](data/sources.json)
- [Protocol](docs/protocol.md)
- [Original data or method](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219098)

The MIT license covers repository code. Original datasets, model weights and structural coordinates retain the terms of their providers. Only aggregate results are redistributed here.
