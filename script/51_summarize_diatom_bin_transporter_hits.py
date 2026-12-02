#!/usr/bin/env python3
"""
Summarize alkaline transporter screen hits that fall on contigs of the diatom bin.

Reads the tables written by 50_classify_alkaline_transporter_hits.py and prints three
views restricted to the diatom bin:
  1. BRAKER4 proteins whose verdict is not "closer_to_SwissProt (different class)"
  2. metatranscriptome ORFs whose transcript was placed on a diatom bin contig
  3. six-frame blastx loci on diatom bin contigs
Contigs listed with --bacterial-contigs (identified from gene content) are flagged.

Run from the screen working directory:
    python3 scripts/51_summarize_diatom_bin_transporter_hits.py \
        --bacterial-contigs contig_3008,contig_3500,contig_4445,contig_5605
"""
import argparse
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", default="06_tables")
    ap.add_argument("--bacterial-contigs", default="",
                    help="comma separated contigs identified as bacterial from gene content")
    ap.add_argument("--out", default="06_tables/diatom_bin_hits_review.tsv")
    a = ap.parse_args()

    T = Path(a.tables)
    bact = {c for c in a.bacterial_contigs.split(",") if c}
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)

    b = pd.read_csv(T / "BRAKER_candidates_classified.tsv", sep="\t")
    b = b[~b["verdict"].str.contains("different class", na=False)].copy()
    b["bacterial_contig"] = b["contig"].isin(bact)
    b_view = b[["protein_id", "contig", "bacterial_contig", "best_family",
                "family_pident", "verdict", "sprot_name"]]

    o = pd.read_csv(T / "ORF_candidates_classified.tsv", sep="\t")
    o = o[o.get("assembly_origin", pd.Series(dtype=str)) == "diatom"].copy()
    o["bacterial_contig"] = o["assembly_contig"].isin(bact)
    o_view = o[["protein_id", "assembly_contig", "bacterial_contig", "best_family",
                "family_pident", "verdict", "sprot_name", "DL_Average_TPM"]]

    g = pd.read_csv(T / "genome_loci_diatom_genome.tsv", sep="\t")
    g["bacterial_contig"] = g["contig"].isin(bact)
    g_view = g[["locus", "contig", "bacterial_contig", "best_family", "pident",
                "overlapping_BRAKER_genes"]]

    print("== BRAKER4 proteins closer to a query family, or ambiguous")
    print(b_view.to_string(index=False))
    print("\n== Metatranscriptome ORFs placed on diatom bin contigs")
    print(o_view.to_string(index=False))
    print("\n== Six-frame loci on diatom bin contigs")
    print(g_view.to_string(index=False))

    combined = pd.concat([
        b_view.rename(columns={"protein_id": "id"}).assign(source="BRAKER4_protein"),
        o_view.rename(columns={"protein_id": "id", "assembly_contig": "contig"}).assign(source="ORF"),
        g_view.rename(columns={"locus": "id", "pident": "family_pident"}).assign(source="six_frame_locus"),
    ], ignore_index=True)
    combined.to_csv(a.out, sep="\t", index=False)
    print(f"\nWritten: {a.out}")


if __name__ == "__main__":
    main()
