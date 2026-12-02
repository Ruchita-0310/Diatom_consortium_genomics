#!/usr/bin/env python3
"""Summarize hmmsearch hits of the soda lake transporter families.

For each target set, writes one row per sequence with a family HMM hit:
best family, HMM E value and bitscore, contig (genome proteins), best DIAMOND
hit to the family sequences, best Swiss-Prot hit, and a class verdict
(bitscore ratio family / Swiss-Prot: >= 1.05 closer to family,
<= 0.95 closer to Swiss-Prot, otherwise ambiguous).
"""
import argparse
from pathlib import Path
import pandas as pd

TARGETS = ["genome_proteins", "transcriptome_orfs",
           "mito_6frame_code4", "plastid_6frame_code11"]


def read(path, names):
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return pd.DataFrame(columns=names)
    return pd.read_csv(p, sep="\t", header=None, names=names)


def verdict(row):
    fam, sp = row["family_bitscore"], row["sprot_bitscore"]
    if pd.isna(fam):
        return "no family DIAMOND hit"
    if pd.isna(sp):
        return "closer to family"
    r = fam / sp
    if r >= 1.05:
        return "closer to family"
    if r <= 0.95:
        return "closer to Swiss-Prot"
    return "ambiguous"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    out = Path(a.outdir)

    contig = read(out / "06_tables/braker_transcript_contig.tsv", ["seq", "contig"])
    lines = []
    for t in TARGETS:
        best = read(out / f"04_hits/{t}.best.tsv",
                    ["seq", "family", "hmm_evalue", "hmm_bitscore"])
        if best.empty:
            lines.append(f"{t}\t0 sequences with a family HMM hit")
            continue
        fam = read(out / f"05_swissprot/{t}.family.tsv",
                   ["seq", "family_hit", "family_pident", "family_aln", "family_bitscore"])
        sp = read(out / f"05_swissprot/{t}.sprot.tsv",
                  ["seq", "sprot_pident", "sprot_aln", "sprot_bitscore", "sprot_title"])
        sp["sprot_name"] = (sp["sprot_title"].str.replace(r"^\S+\s", "", regex=True)
                            .str.replace(r"\sOS=.*", "", regex=True))
        df = best.merge(fam, on="seq", how="left").merge(
            sp.drop(columns="sprot_title"), on="seq", how="left")
        if t == "genome_proteins":
            df = df.merge(contig, on="seq", how="left")
        elif t.endswith("6frame_code4") or t.endswith("6frame_code11"):
            df["contig"] = df["seq"].str.replace(r"_frame.*$", "", regex=True)
        else:
            df["contig"] = ""
        df["verdict"] = df.apply(verdict, axis=1)
        df = df.sort_values("hmm_bitscore", ascending=False)
        cols = ["seq", "contig", "family", "hmm_evalue", "hmm_bitscore",
                "family_pident", "family_bitscore", "sprot_name",
                "sprot_pident", "sprot_bitscore", "verdict"]
        df[cols].to_csv(out / f"06_tables/{t}_hmm_hits.tsv", sep="\t", index=False)

        lines.append(f"{t}\t{len(df)} sequences with a family HMM hit")
        for (f, v), n in df.groupby(["family", "verdict"]).size().items():
            lines.append(f"  {f}\t{v}\t{n}")

    (out / "06_tables/hmm_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
