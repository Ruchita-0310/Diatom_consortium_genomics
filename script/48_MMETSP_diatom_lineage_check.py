#!/usr/bin/env python3
"""
48_MMETSP_diatom_lineage_check.py

Two outputs from the existing expanded DIAMOND hits (no new search):

1. exclude_ids.txt
   Every non diatom MMETSP library, for a diatom only rerun of 03_compare.py.

2. orf_lineage_summary.tsv
   For each scored ORF: number of libraries with an ortholog, number and
   fraction that are diatoms, lineage of the best hit overall, and the
   identity of the best diatom hit.

Edit the settings below and run without arguments:
    python3 scripts/48_MMETSP_diatom_lineage_check.py
"""

import os
import re
import sys
import pandas as pd

# ---------------- settings ----------------
WORK = "/work/ebg_lab/eb/diatom_consortia/mmetsp_comparison"
HITS = f"{WORK}/expanded/hits.tsv"
COMPARISON = f"{WORK}/expanded/comparison_per_gene.tsv"

# Taxonomy table with one row per MMETSP library. Default: the EUKulele
# MMETSP database already used by nf-core/metatdenovo (Section 10).
# Check the header first:  head -2 <tax-table>
# and set the column names to match. TAXON_COLS are searched for DIATOM_PATTERN.
METADATA = "/home/ruchita.solanki/eukulele_db/mmetsp/taxonomy-table.txt"
METADATA_SEP = "\t"
ID_COL = "Source_ID"                        # holds MMETSPxxxx
TAXON_COLS = ["Division", "Class", "Order", "Family", "Genus"]
GENUS_COL = "Genus"
LINEAGE_COL = "Class"                       # reported as best hit lineage

DIATOM_PATTERN = r"Bacillariophyt|Coscinodiscophyc|Mediophyc|Fragilariophyc"
LIB_REGEX = r"(MMETSP\d{4})"                # library ID inside sseqid

OUT_EXCLUDE = f"{WORK}/expanded_diatom/exclude_ids.txt"
OUT_SUMMARY = f"{WORK}/expanded/orf_lineage_summary.tsv"
# ------------------------------------------


def main():
    # latin-1 reads any byte; the table has non UTF-8 characters in free text fields
    meta = pd.read_csv(METADATA, sep=METADATA_SEP, dtype=str,
                       encoding="latin-1").fillna("")
    for c in [ID_COL, GENUS_COL, LINEAGE_COL] + TAXON_COLS:
        if c not in meta.columns:
            sys.exit(f"Column '{c}' not in {METADATA}. Columns: {list(meta.columns)}")

    meta["lib"] = meta[ID_COL].str.extract(LIB_REGEX, expand=False)
    meta = meta.dropna(subset=["lib"]).drop_duplicates("lib")
    taxon_text = meta[TAXON_COLS].agg(" ".join, axis=1)
    meta["is_diatom"] = taxon_text.str.contains(DIATOM_PATTERN, case=False, regex=True)
    meta["lineage"] = meta[LINEAGE_COL].where(meta[LINEAGE_COL] != "", "unknown")

    cols = ["qseqid", "sseqid", "pident", "length", "qcovhsp",
            "scovhsp", "evalue", "bitscore"]
    hits = pd.read_csv(HITS, sep="\t", names=cols)
    hits["lib"] = hits["sseqid"].str.extract(LIB_REGEX, expand=False)

    n_noid = hits["lib"].isna().sum()
    if n_noid:
        print(f"WARNING: {n_noid} hits have no {LIB_REGEX} in sseqid; check LIB_REGEX")
    hits = hits.dropna(subset=["lib"])

    # best hit per ORF and library, as in 03_compare.py
    hits = (hits.sort_values("bitscore", ascending=False)
                .drop_duplicates(["qseqid", "lib"]))
    hits = hits.merge(meta[["lib", "is_diatom", "lineage", GENUS_COL]],
                      on="lib", how="left")

    libs_in_hits = set(hits["lib"])
    no_meta = libs_in_hits - set(meta["lib"])
    if no_meta:
        print(f"WARNING: {len(no_meta)} libraries in hits lack metadata; "
              f"they are excluded from the diatom run. Examples: {sorted(no_meta)[:5]}")
    hits["is_diatom"] = hits["is_diatom"].fillna(False).astype(bool)

    # 1. exclude list: all non diatom libraries plus libraries without metadata
    exclude = sorted(set(meta.loc[~meta["is_diatom"], "lib"]) | no_meta)
    n_diatom = int(meta["is_diatom"].sum())
    os.makedirs(os.path.dirname(OUT_EXCLUDE), exist_ok=True)
    with open(OUT_EXCLUDE, "w") as f:
        f.write("\n".join(exclude) + "\n")
    print(f"Diatom libraries in metadata: {n_diatom}")
    print(f"Libraries written to exclude list: {len(exclude)}")

    # 2. per ORF lineage summary
    best = hits.drop_duplicates("qseqid")  # already sorted by bitscore
    best = best.set_index("qseqid")[["lineage", GENUS_COL, "pident"]]
    best.columns = ["best_hit_lineage", "best_hit_genus", "best_hit_pident"]

    g = hits.groupby("qseqid")
    summ = pd.DataFrame({
        "n_libs_hit": g["lib"].size(),
        "n_diatom_libs": g["is_diatom"].sum(),
    })
    summ["frac_diatom"] = (summ["n_diatom_libs"] / summ["n_libs_hit"]).round(3)
    dia = hits[hits["is_diatom"]].groupby("qseqid")["pident"].max()
    summ["best_diatom_pident"] = dia
    summ = summ.join(best)

    comp = pd.read_csv(COMPARISON, sep="\t")
    out = comp[["orf", "group", "module", "n_libs", "median_pident",
                "user_pct", "call"]].merge(
        summ, left_on="orf", right_index=True, how="left")
    out.to_csv(OUT_SUMMARY, sep="\t", index=False)
    print(f"Wrote {OUT_SUMMARY}")

    # short report for robust transcripts
    rob = out[(out["n_libs"] >= 20) & (out["median_pident"] >= 50)].copy()
    rob["higher"] = rob["call"].str.startswith("HIGHER")
    rep = rob.groupby(["group", "higher"]).agg(
        n=("orf", "size"),
        median_frac_diatom=("frac_diatom", "median"),
        median_diatom_libs=("n_diatom_libs", "median"),
        best_hit_diatom=("best_hit_lineage",
                         lambda s: s.fillna("").str.contains(DIATOM_PATTERN, case=False).mean()),
    ).round(3)
    print("\nRobust transcripts by group and call:")
    print(rep.to_string())


if __name__ == "__main__":
    main()
