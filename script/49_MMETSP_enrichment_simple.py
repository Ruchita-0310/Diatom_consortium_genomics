#!/usr/bin/env python3
"""
49_MMETSP_enrichment_simple.py

Group and module level enrichment of transcripts called HIGHER than MMETSP
references, from one comparison_per_gene.tsv. Same tests as section 26.4:
one sided Fisher exact tests, each group against all other scored
transcripts, per ORF and per contig; module level with Benjamini-Hochberg.

Use it for the all eukaryote run (MIN_LIBS = 20) and for the diatom only
run (MIN_LIBS = 10). Edit the settings and run without arguments:
    python3 49_MMETSP_enrichment_simple.py
"""

from math import comb

import numpy as np
import pandas as pd

# ---------------- settings ----------------
WORK = "/work/ebg_lab/eb/diatom_consortia/mmetsp_comparison"
RUN = "expanded_diatom"                 # "expanded" or "expanded_diatom"
MIN_LIBS = 10                           # 20 for the all eukaryote run
MIN_PIDENT = 50                         # 45 for the sensitivity run
TAG = "" if MIN_PIDENT == 50 else f"_id{MIN_PIDENT}"   # main outputs keep their names
COMPARISON = f"{WORK}/{RUN}/comparison_per_gene.tsv"
OUT_GROUPS = f"{WORK}/{RUN}/enrichment_groups{TAG}.tsv"
OUT_MODULES = f"{WORK}/{RUN}/enrichment_modules{TAG}.tsv"
MIN_MODULE_ORFS = 3
TECHNICAL_MODULES = ["RuBisCO"]         # set aside, not tested
EXCLUDED_GROUPS = ["housekeeping"]      # reference only, not tested
# ------------------------------------------


def contig_of(orf):
    return orf.rsplit(".p", 1)[0]


def fisher_greater(k, n, k_rest, n_rest):
    """One sided Fisher exact test (greater), as scipy fisher_exact.
    P(X >= k) for X ~ hypergeometric: group of n drawn from n + n_rest
    transcripts, of which k + k_rest are higher. No scipy needed."""
    k, n, k_rest, n_rest = int(k), int(n), int(k_rest), int(n_rest)
    total, hi = n + n_rest, k + k_rest
    denom = comb(total, n)
    num = sum(comb(hi, x) * comb(total - hi, n - x)
              for x in range(k, min(hi, n) + 1))
    return num / denom


def bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.minimum(q, 1)
    return out


def main():
    d = pd.read_csv(COMPARISON, sep="\t")
    d = d[(d["n_libs"] >= MIN_LIBS) & (d["median_pident"] >= MIN_PIDENT)].copy()
    d["higher"] = d["call"].str.startswith("HIGHER")
    d["contig"] = d["orf"].map(contig_of)

    tech = d[d["module"].isin(TECHNICAL_MODULES)]
    print(f"Robust transcripts: n_libs >= {MIN_LIBS}, median identity >= {MIN_PIDENT}%")
    print(f"Set aside as technical ({', '.join(TECHNICAL_MODULES)}): "
          f"{len(tech)} scored, {int(tech['higher'].sum())} higher")
    d = d[~d["module"].isin(TECHNICAL_MODULES) & ~d["group"].isin(EXCLUDED_GROUPS)]

    # contig table: a contig is higher if any of its ORFs in that group is higher
    c = (d.groupby(["group", "contig"])["higher"].any().reset_index())

    rows = []
    for grp in sorted(d["group"].unique()):
        a, b = d[d["group"] == grp], d[d["group"] != grp]
        ca, cb = c[c["group"] == grp], c[c["group"] != grp]
        rows.append({
            "group": grp,
            "orf_higher": int(a["higher"].sum()), "orf_scored": len(a),
            "P_orf": fisher_greater(a["higher"].sum(), len(a), b["higher"].sum(), len(b)),
            "contig_higher": int(ca["higher"].sum()), "contig_scored": len(ca),
            "P_contig": fisher_greater(ca["higher"].sum(), len(ca),
                                       cb["higher"].sum(), len(cb)),
        })
    g = pd.DataFrame(rows)
    g.to_csv(OUT_GROUPS, sep="\t", index=False)
    show = g.copy()
    show["P_orf"] = show["P_orf"].map(lambda x: f"{x:.2g}")
    show["P_contig"] = show["P_contig"].map(lambda x: f"{x:.2g}")
    print("\nGroup level:")
    print(show.to_string(index=False))

    rows = []
    for (grp, mod), a in d.groupby(["group", "module"]):
        if len(a) < MIN_MODULE_ORFS:
            continue
        b = d.drop(a.index)
        rows.append({"group": grp, "module": mod,
                     "orf_higher": int(a["higher"].sum()), "orf_scored": len(a),
                     "P": fisher_greater(a["higher"].sum(), len(a),
                                         b["higher"].sum(), len(b))})
    m = pd.DataFrame(rows)
    if len(m):
        m["q_BH"] = bh(m["P"])
        m = m.sort_values("P")
        m.to_csv(OUT_MODULES, sep="\t", index=False)
        print(f"\nModules tested: {len(m)}; passing FDR 0.05: {(m['q_BH'] < 0.05).sum()}")
        print(m.head(10).to_string(index=False))


if __name__ == "__main__":
    main()