"""Donor-resolved recurrence and multimodal agreement in the non-spike B-cell fraction."""

import gzip
import hashlib
import io
import re
import tarfile
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import spearmanr
import matplotlib.pyplot as plt
from analysis import URL
from inputs import source, OUT

BASE = URL.rsplit("/", 1)[0] + "/GSE219098_"
ORDER = ["v1D14", "v2D6", "v2D9", "v2D14", "v2D28", "v2M6"]


def tables(kind, suffix):
    path = source(BASE + kind + "_files.tar.gz")
    with tarfile.open(path, "r|gz") as archive:
        for item in archive:
            if (
                item.isfile()
                and item.name.startswith("NonSpike_")
                and item.name.endswith(suffix)
            ):
                yield item.name[: -len(suffix)], archive.extractfile(item).read()


def group_key(donor, v_call, j_call, junction):
    return hashlib.sha256("|".join([donor, v_call, j_call, junction]).encode()).digest()


def calls():
    demux = {}
    for lib, raw in tables("demux_best", "_demux.best"):
        d = pd.read_csv(io.BytesIO(raw), sep="\t")
        d = d[(d["DROPLET.TYPE"] == "SNG") & (d["SNG.POSTERIOR"] >= 0.95)]
        demux[lib] = d.set_index("BARCODE")["SNG.BEST.GUESS"]
    libs = {}
    with tarfile.open(source(URL)) as archive:
        for item in archive:
            m = re.search(
                r"GSM\d+_(NonSpike_.+)_all_contig_annotations.csv.gz", item.name
            )
            if not m or m[1] not in demux:
                continue
            lib = m[1]
            d = pd.read_csv(
                archive.extractfile(item),
                compression="gzip",
                usecols=[
                    "barcode",
                    "is_cell",
                    "productive",
                    "high_confidence",
                    "chain",
                    "v_gene",
                    "j_gene",
                    "cdr3_nt",
                ],
            )
            d = d[
                d.is_cell & d.productive & d.high_confidence & (d.chain == "IGH")
            ].dropna()
            d = d.drop_duplicates(["barcode", "v_gene", "j_gene", "cdr3_nt"])
            d = d[~d.barcode.duplicated(keep=False)].set_index("barcode")
            d["donor"] = demux[lib].reindex(d.index)
            d = d.dropna(subset=["donor"])
            # Compare conservative observational keys only within the same donor.
            d["key"] = [
                group_key(*x)
                for x in d[["donor", "v_gene", "j_gene", "cdr3_nt"]].itertuples(
                    index=False, name=None
                )
            ]
            d["visit"] = next(v for v in ORDER if v in lib)
            libs[lib] = d[["donor", "visit", "key"]].copy()
    return libs


def main():
    libs = calls()
    all_cells = pd.concat(libs, names=["library", "barcode"]).reset_index()
    names = {d: f"donor-{i+1}" for i, d in enumerate(sorted(all_cells.donor.unique()))}
    all_cells["n_visits"] = all_cells.groupby(["donor", "key"]).visit.transform(
        "nunique"
    )
    rng = np.random.default_rng(21)
    rows = []
    rare = []
    depth = int(all_cells.groupby(["donor", "visit"]).size().min())
    for donor, d in all_cells.groupby("donor"):
        visits = {v: g for v, g in d.groupby("visit")}
        for v, g in visits.items():
            rows.append(
                [
                    names[donor],
                    v,
                    len(g),
                    g.key.nunique(),
                    g.loc[g.n_visits > 1, "key"].nunique(),
                    (g.n_visits > 1).mean(),
                ]
            )
        for trial in range(50):
            keys = {
                v: set(rng.choice(g.key.to_numpy(), depth, replace=False))
                for v, g in visits.items()
            }
            for v, k in keys.items():
                other = set().union(*(s for w, s in keys.items() if w != v))
                rare.append([names[donor], v, trial, depth, len(k), len(k & other)])
    df = pd.DataFrame(
        rows,
        columns=[
            "donor",
            "visit",
            "cells",
            "distinct_groups",
            "reobserved_groups",
            "fraction_cells_in_reobserved_groups",
        ],
    )
    df.to_csv(OUT / "donor_visit_metrics.csv", index=False)
    pd.DataFrame(
        rare, columns=["donor", "visit", "repeat", "depth", "groups", "reobserved"]
    ).to_csv(OUT / "donor_rarefaction.csv", index=False)
    for donor, g in df.groupby("donor"):
        s = g.set_index("visit").reindex(ORDER)
        plt.plot(ORDER, s.reobserved_groups / s.distinct_groups, "o-", label=donor)
    plt.ylabel("Fraction of groups seen at another visit")
    plt.xlabel("Visit after dose 1 or 2")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT / "donor_recurrence.png", dpi=160)
    if __import__("sys").argv[1:] == ["--recurrence-only"]:
        return
    barcodes = {
        k: pd.Index(gzip.decompress(raw).decode().splitlines())
        for k, raw in tables("barcodes_tsv", "_barcodes.tsv.gz")
    }
    features = {
        k: pd.read_csv(io.BytesIO(raw), compression="gzip", sep="\t", header=None)
        for k, raw in tables("features_tsv", "_features.tsv.gz")
    }
    concordance = []
    for lib, raw in tables("matrix_mtx", "_matrix.mtx.gz"):
        if lib not in libs:
            continue
        feature = features[lib]
        bcs = barcodes[lib]
        cells = libs[lib]
        idx = bcs.get_indexer(cells.index)
        mask = idx >= 0
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
            mat = mmread(stream).tocsr()
        assert mat.shape == (len(feature), len(bcs))
        for gene, adt in [
            ("MS4A1", "CD20_PROT"),
            ("CD27", "CD27_PROT"),
            ("CD38", "CD38_PROT"),
        ]:
            ids = [np.flatnonzero(feature[1] == key) for key in [gene, adt]]
            if any(len(v) != 1 for v in ids):
                continue
            values = [mat[int(v[0]), idx[mask]].toarray().ravel() for v in ids]
            concordance.append(
                [lib, gene, adt, len(cells), mask.sum(), spearmanr(*values).statistic]
            )
    pd.DataFrame(
        concordance,
        columns=[
            "library",
            "gene",
            "ADT",
            "eligible_BCR_singlets",
            "matched_cells",
            "raw_count_spearman",
        ],
    ).to_csv(OUT / "multimodal_concordance.csv", index=False)


if __name__ == "__main__":
    main()
