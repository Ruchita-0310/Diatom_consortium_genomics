#!/usr/bin/env python3
"""
Classify Deer Lake homologs of five soda lake transporter families
(MrpA, MrpA_ast, MrpD, MrpD_ast, NaPtype).

For every candidate protein the best hit to the query families is compared with the
best Swiss-Prot hit. Mrp subunits A/D share ancestry with complex I subunits
(NuoL/M/N, nad5/nad4/nad2, ndhF/D/B), and diatoms carry many P-type ATPases, so a
BLAST hit alone does not identify a Mrp antiporter or a Na+ ATPase.

Verdict (bitscore ratio = best family hit / best Swiss-Prot hit):
  closer_to_query_family   ratio >= 1.05
  ambiguous                0.95 < ratio < 1.05
  closer_to_SwissProt      ratio <= 0.95  (class of the Swiss-Prot hit is reported)
  no_SwissProt_hit         family hit only
A Swiss-Prot hit of the same class (Mrp/Mnh/Pha/Sha antiporter for Mrp families,
Na+-only P-type ATPase for NaPtype) is labelled "consistent".

Outputs in <workdir>/06_tables/.
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

COLS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
MRP_FAMS = {"MrpA", "MrpA_ast", "MrpD", "MrpD_ast"}

# Ordered: first match wins
SPROT_CLASSES = [
    ("Mrp/Mnh/Pha/Sha antiporter", r"\b(Mrp[A-G]|Mnh[A-G]\d?|Pha[A-G]\d?|Sha[A-G])\b|"
                                    r"antiporter subunit|cation/H\(\+\) antiporter|Na\(\+\)/H\(\+\) antiporter"),
    ("membrane-bound hydrogenase", r"hydrogenase"),
    ("complex I subunit", r"NADH|NAD\(P\)H|quinone oxidoreductase|ubiquinone|Nuo[LMN]|"
                          r"\bnad[245]\b|\bndh[BDF]\b|plastoquinone"),
    ("P-type ATPase, Na+/K+", r"(Sodium/potassium|Na\(\+\)/K\(\+\)|Potassium-transporting).*ATPase"),
    ("P-type ATPase, H+/K+", r"(Hydrogen/potassium|H\(\+\)/K\(\+\)).*ATPase"),
    ("P-type ATPase, Na+ (ENA type)", r"(Sodium|Na\(\+\)).*(ATPase|pump)|\bENA\d"),
    ("P-type ATPase, Ca2+", r"Calcium|Ca\(2\+\)|SERCA|PMCA|ECA\d|ACA\d"),
    ("P-type ATPase, H+ (P3)", r"Plasma membrane ATPase|H\(\+\)-ATPase|proton.*ATPase|\bAHA\d|\bPMA\d"),
    ("P-type ATPase, Mg2+", r"Magnesium"),
    ("P-type ATPase, heavy metal (P1B)", r"Copper|Cadmium|Zinc|Lead|Silver|metal|HMA\d"),
    ("P-type ATPase, lipid flippase (P4)", r"Phospholipid|flippase|aminophospholipid|\bALA\d|DRS2|DNF\d"),
    ("P-type ATPase, P5", r"cation-transporting ATPase 13A|ATP13A|Manganese|SPF1|polyamine"),
    ("P-type ATPase, other", r"ATPase|cation-transporting"),
]


def sprot_class(name):
    if not isinstance(name, str):
        return ""
    for label, pat in SPROT_CLASSES:
        if re.search(pat, name, flags=re.I):
            return label
    return "other"


def consistent(family, cls):
    if family in MRP_FAMS:
        return cls == "Mrp/Mnh/Pha/Sha antiporter"
    if family == "NaPtype":
        return cls == "P-type ATPase, Na+ (ENA type)"
    return False


def read_hits(path, extra=None):
    names = COLS + ([extra] if extra else [])
    if not Path(path).exists() or Path(path).stat().st_size == 0:
        return pd.DataFrame(columns=names)
    df = pd.read_csv(path, sep="\t", header=None, names=names, quoting=3,
                     dtype={"qseqid": str, "sseqid": str})
    return df


def best_family_table(fwd):
    if fwd.empty:
        return pd.DataFrame()
    fwd = fwd.copy()
    fwd["family"] = fwd["sseqid"].str.split("|").str[0]
    fwd["target_cov"] = (fwd["qend"] - fwd["qstart"]).abs().add(1) / fwd["qlen"]
    fwd["ref_cov"] = (fwd["send"] - fwd["sstart"]).abs().add(1) / fwd["slen"]
    fwd = fwd.sort_values(["qseqid", "bitscore", "evalue"], ascending=[True, False, True])
    # family ranking per target, best bitscore per family
    per_fam = fwd.groupby(["qseqid", "family"], as_index=False)["bitscore"].max()
    per_fam = per_fam.sort_values(["qseqid", "bitscore"], ascending=[True, False])
    fam_list = per_fam.groupby("qseqid").apply(
        lambda d: ";".join(f"{f}:{b:.0f}" for f, b in zip(d["family"], d["bitscore"])),
        include_groups=False).rename("families_hit_bitscore")
    best = fwd.drop_duplicates("qseqid").set_index("qseqid")
    out = pd.DataFrame({
        "target_length_aa": best["qlen"],
        "best_family": best["family"],
        "best_family_hit": best["sseqid"].str.split("|", n=1).str[1],
        "family_pident": best["pident"].round(1),
        "family_evalue": best["evalue"],
        "family_bitscore": best["bitscore"],
        "target_cov": best["target_cov"].round(2),
        "family_ref_cov": best["ref_cov"].round(2),
    })
    return out.join(fam_list)


def best_sprot_table(rev):
    if rev.empty:
        return pd.DataFrame()
    rev = rev.sort_values(["qseqid", "bitscore", "evalue"], ascending=[True, False, True])
    best = rev.drop_duplicates("qseqid").set_index("qseqid")
    name = best["stitle"].str.replace(r"^\S+\s+", "", regex=True).str.replace(r"\s+OS=.*$", "", regex=True)
    org = best["stitle"].str.extract(r"OS=(.*?)\s+OX=")[0]
    return pd.DataFrame({
        "sprot_best_hit": best["sseqid"],
        "sprot_name": name,
        "sprot_organism": org,
        "sprot_pident": best["pident"].round(1),
        "sprot_bitscore": best["bitscore"],
        "sprot_class": name.map(sprot_class),
    })


def read_pfam(path):
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return pd.Series(dtype=str, name="pfam_domains")
    rows = []
    with open(p) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 21:
                continue
            rows.append((f[3], f[0], int(f[17]), float(f[12])))
    if not rows:
        return pd.Series(dtype=str, name="pfam_domains")
    d = pd.DataFrame(rows, columns=["q", "dom", "start", "ievalue"])
    d = d[d["ievalue"] <= 1e-5].sort_values(["q", "start"])
    return d.groupby("q")["dom"].apply(lambda s: "-".join(s)).rename("pfam_domains")


def verdict_row(r):
    fb, sb = r.get("family_bitscore"), r.get("sprot_bitscore")
    if pd.isna(sb):
        return "no_SwissProt_hit"
    ratio = fb / sb
    if ratio >= 1.05:
        return "closer_to_query_family"
    if ratio <= 0.95:
        tag = "consistent" if consistent(r["best_family"], r["sprot_class"]) else "different class"
        return f"closer_to_SwissProt ({tag})"
    return "ambiguous"


def classify(fwd_path, rev_path, pfam_path):
    fam = best_family_table(read_hits(fwd_path))
    if fam.empty:
        return fam
    sp = best_sprot_table(read_hits(rev_path, extra="stitle"))
    df = fam.join(sp, how="left").join(read_pfam(pfam_path), how="left")
    df["bitscore_ratio_family_vs_sprot"] = (df["family_bitscore"] / df["sprot_bitscore"]).round(2)
    df["verdict"] = df.apply(verdict_row, axis=1)
    df["full_length_like"] = (df["target_cov"] >= 0.5) & (df["family_ref_cov"] >= 0.5)
    df.index.name = "protein_id"
    return df


# ---------- BRAKER annotation context ----------
def gff_tables(gff):
    tx_contig, genes = {}, []
    with open(gff) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if f[2] in ("mRNA", "transcript") and "ID" in attrs:
                tx_contig[attrs["ID"]] = f[0]
            elif f[2] == "gene":
                genes.append((f[0], int(f[3]), int(f[4]), attrs.get("ID", "NA")))
    return tx_contig, pd.DataFrame(genes, columns=["contig", "start", "end", "gene_id"])


def fasta_ids(path):
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


# ---------- expression ----------
def load_expression(path):
    e = pd.read_csv(path, sep="\t", low_memory=False)
    orf_col = next((c for c in e.columns if c.lower() in
                    ("orf", "orf_id", "dl_orf", "dl_orf_id", "query", "qseqid")), e.columns[0])
    tpm_col = next((c for c in e.columns if "average_tpm" in c.lower()), None)
    pct_col = next((c for c in e.columns if "percentile" in c.lower()), None)
    keep = [orf_col] + [c for c in (tpm_col, pct_col) if c]
    e = e[keep].copy()
    e[orf_col] = e[orf_col].astype(str).str.replace(r"^cds\.", "", regex=True)
    e = e.drop_duplicates(orf_col).set_index(orf_col)
    e.columns = ["DL_Average_TPM", "DL_expression_percentile"][: len(e.columns)]
    return e


# ---------- contig type map ----------
def load_typemap(path):
    t = pd.read_csv(path, sep="\t", dtype=str)
    contig_col = t.columns[0]
    type_col = next((c for c in t.columns[1:]
                     if t[c].str.lower().isin(["diatom", "bacterial"]).any()), t.columns[1])
    return t.set_index(contig_col)[type_col].to_dict()


def transcript_key(x):
    m = re.match(r"^(NODE_\d+)", str(x))
    return m.group(1) if m else re.sub(r"\.p\d+$", "", str(x))


def orf_origin(paf, typemap, min_id=0.95, min_cov=0.5):
    p = Path(paf)
    if not p.exists() or p.stat().st_size == 0:
        return pd.DataFrame()
    rows = []
    with open(p) as fh:
        for line in fh:
            f = line.split("\t")
            qlen, qs, qe, match, block = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
            rows.append((transcript_key(f[0]), f[5], match / block, (qe - qs) / qlen, match))
    d = pd.DataFrame(rows, columns=["tkey", "contig", "identity", "qcov", "match"])
    d = d.sort_values("match", ascending=False).drop_duplicates("tkey").set_index("tkey")
    ok = (d["identity"] >= min_id) & (d["qcov"] >= min_cov)
    d["origin"] = "unassigned"
    d.loc[ok, "origin"] = d.loc[ok, "contig"].map(typemap).fillna("unassigned")
    d["identity"] = d["identity"].round(3)
    d["qcov"] = d["qcov"].round(2)
    return d[["contig", "identity", "qcov", "origin"]].add_prefix("assembly_")


# ---------- six-frame genome loci ----------
def genome_loci(path, genes=None, typemap=None, gap=500):
    h = read_hits(path)
    if h.empty:
        return pd.DataFrame()
    h["family"] = h["sseqid"].str.split("|").str[0]
    h["start"] = h[["qstart", "qend"]].min(axis=1)
    h["end"] = h[["qstart", "qend"]].max(axis=1)
    h = h.sort_values(["qseqid", "start"])
    loci = []
    for contig, d in h.groupby("qseqid", sort=False):
        cur = None
        for r in d.itertuples():
            if cur and r.start <= cur["end"] + gap:
                cur["end"] = max(cur["end"], r.end)
                cur["hits"].append(r)
            else:
                if cur:
                    loci.append(cur)
                cur = {"contig": contig, "start": r.start, "end": r.end, "hits": [r]}
        loci.append(cur)
    out = []
    for i, L in enumerate(loci, 1):
        best = max(L["hits"], key=lambda r: r.bitscore)
        rec = {"locus": f"locus_{i:04d}", "contig": L["contig"], "start": L["start"], "end": L["end"],
               "best_family": best.family, "best_hit": best.sseqid.split("|", 1)[1],
               "pident": round(best.pident, 1), "evalue": best.evalue, "bitscore": best.bitscore,
               "families": ";".join(sorted({r.family for r in L["hits"]}))}
        if genes is not None and not genes.empty:
            g = genes[(genes["contig"] == L["contig"]) & (genes["start"] <= L["end"]) & (genes["end"] >= L["start"])]
            rec["overlapping_BRAKER_genes"] = ";".join(g["gene_id"]) if len(g) else ""
        if typemap is not None:
            rec["contig_type"] = typemap.get(L["contig"], "not_in_map")
        out.append(rec)
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--braker-gff", required=True)
    ap.add_argument("--final-pep", required=True)
    ap.add_argument("--expression", required=True)
    ap.add_argument("--typemap", required=True)
    a = ap.parse_args()

    W = Path(a.workdir)
    T = W / "06_tables"
    T.mkdir(exist_ok=True)
    tx_contig, genes = gff_tables(a.braker_gff)
    final_roots = {re.sub(r"\.t\d+$", "", i) for i in fasta_ids(a.final_pep)}
    typemap = load_typemap(a.typemap)
    summary = []

    # BRAKER diatom proteins
    br = classify(W / "02_forward/BRAKER_vs_families.tsv",
                  W / "03_reverse/BRAKER_candidates_vs_sprot.tsv",
                  W / "03_reverse/BRAKER_candidates.pfam.domtbl")
    if not br.empty:
        br.insert(0, "contig", br.index.map(lambda x: tx_contig.get(x, "")))
        br.insert(1, "gene_root", br.index.str.replace(r"\.t\d+$", "", regex=True))
        br.insert(2, "in_final_curated_set", br["gene_root"].isin(final_roots))
        br = br.sort_values(["best_family", "family_bitscore"], ascending=[True, False])
    br.to_csv(T / "BRAKER_candidates_classified.tsv", sep="\t")
    summary.append(("BRAKER diatom proteins", br))

    # Metatranscriptome ORFs
    orf = classify(W / "02_forward/ORF_vs_families.tsv",
                   W / "03_reverse/ORF_candidates_vs_sprot.tsv",
                   W / "03_reverse/ORF_candidates.pfam.domtbl")
    if not orf.empty:
        orf = orf.join(load_expression(a.expression), how="left")
        origin = orf_origin(W / "05_origin/candidate_transcripts_vs_whole.paf", typemap)
        if not origin.empty:
            orf["transcript"] = orf.index.map(transcript_key)
            orf = orf.join(origin, on="transcript")
        orf = orf.sort_values(["best_family", "DL_Average_TPM"], ascending=[True, False])
    orf.to_csv(T / "ORF_candidates_classified.tsv", sep="\t")
    summary.append(("Metatranscriptome ORFs", orf))

    # Six-frame genome loci
    loci = {
        "diatom_genome": genome_loci(W / "04_genome/diatom_genome_blastx.tsv", genes=genes),
        "mito_code4": genome_loci(W / "04_genome/mito_code4_blastx.tsv"),
        "plastid_code11": genome_loci(W / "04_genome/plastid_code11_blastx.tsv"),
        "whole_assembly": genome_loci(W / "04_genome/whole_assembly_blastx.tsv", typemap=typemap),
    }
    for k, v in loci.items():
        v.to_csv(T / f"genome_loci_{k}.tsv", sep="\t", index=False)

    # Summary text
    lines = []
    for label, df in summary:
        lines.append(f"== {label}: {len(df)} candidate proteins (any family hit, E <= 1e-10)")
        if df.empty:
            continue
        lines.append(pd.crosstab(df["best_family"], df["verdict"]).to_string())
        if "assembly_origin" in df:
            lines.append(pd.crosstab(df["best_family"], df["assembly_origin"].fillna("unassigned")).to_string())
        lines.append("")
    for k, v in loci.items():
        lines.append(f"== six-frame loci, {k}: {len(v)}")
        if not v.empty:
            by = ["best_family", "contig_type"] if "contig_type" in v else ["best_family"]
            lines.append(v.groupby(by).size().to_string())
            if "overlapping_BRAKER_genes" in v:
                lines.append(f"loci without an overlapping BRAKER gene: {(v['overlapping_BRAKER_genes'] == '').sum()}")
        lines.append("")
    (T / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
