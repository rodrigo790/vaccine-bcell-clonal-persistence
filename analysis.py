"""Library-level diversity in published heavy-chain cell assignments."""

import tarfile
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import entropy
from inputs import source, OUT

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219098/suppl/GSE219098_RAW.tar"


def cell_assignments(df):
    good = df.loc[
        (df.chain == "IGH") & df.is_cell & df.productive & df.high_confidence
    ].copy()
    good = good.dropna(subset=["raw_clonotype_id"])
    good = good[~good.raw_clonotype_id.isin(["None", ""])]
    distinct = good.groupby("barcode").raw_clonotype_id.nunique()
    return (
        good.loc[good.barcode.isin(distinct[distinct == 1].index)]
        .drop_duplicates("barcode")
        .raw_clonotype_id
    )


def main():
    libs = {}
    with tarfile.open(source(URL)) as archive:
        for entry in archive:
            m = re.search(
                r"(GSM\d+)_(.*?)_(v\d[DdMm]\d+).*all_contig_annotations.csv.gz$",
                entry.name,
            )
            if not m:
                continue
            d = pd.read_csv(
                archive.extractfile(entry),
                compression="gzip",
                usecols=[
                    "barcode",
                    "is_cell",
                    "chain",
                    "productive",
                    "high_confidence",
                    "raw_clonotype_id",
                ],
            )
            calls = cell_assignments(d)
            if len(calls):
                libs[m.groups()] = (d.barcode.nunique(), calls.to_numpy())
    if not libs:
        raise ValueError("No assigned libraries")
    depth = min(len(v) for _, v in libs.values())
    rng = np.random.default_rng(42)
    rows = []
    rare = []
    for (gsm, fraction, visit), (barcodes, v) in libs.items():
        counts = pd.Series(v).value_counts()
        rows.append(
            (gsm, fraction, visit, barcodes, len(v), len(counts), entropy(counts))
        )
        rr = [
            entropy(pd.Series(rng.choice(v, depth, replace=False)).value_counts())
            for _ in range(50)
        ]
        rare.append((gsm, fraction, visit, depth, np.mean(rr), np.std(rr)))
    df = pd.DataFrame(
        rows,
        columns=[
            "library",
            "fraction",
            "visit",
            "barcodes",
            "assigned_cells",
            "clones",
            "shannon",
        ],
    )
    df.to_csv(OUT / "library_coverage.csv", index=False)
    df.groupby(["fraction", "visit"]).agg(
        libraries=("library", "size"), mean_library_shannon=("shannon", "mean")
    ).to_csv(OUT / "visit_metrics.csv")
    r = pd.DataFrame(
        rare,
        columns=["library", "fraction", "visit", "cells", "mean_shannon", "sd_shannon"],
    )
    r.to_csv(OUT / "rarefaction.csv", index=False)
    order = ["v1D14", "v2D6", "v2D9", "v2D14", "v2D28", "v2M6"]
    plt.xticks(range(len(order)), order)
    for fraction, g in r.groupby("fraction"):
        plt.scatter(
            g.visit.map({v: i for i, v in enumerate(order)}),
            g.mean_shannon,
            label=fraction,
        )
    plt.ylabel(f"Rarefied Shannon entropy ({depth} cells per library)")
    plt.xlabel("Visit (source label)")
    plt.legend(fontsize=7)
    plt.tight_layout()
    plt.savefig(OUT / "clonal_trajectories.png", dpi=160)


if __name__ == "__main__":
    main()
