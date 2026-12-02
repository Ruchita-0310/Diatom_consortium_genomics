# Diatom Consortia: Metagenomic and Metatranscriptomic Pipeline

This repository documents the analyses of a diatom dominated microbial consortium enriched from Deer Lake, an alkaline soda lake in British Columbia, Canada. The dominant organism is a pennate diatom of the genus *Nitzschia*.

The workflow reconstructs the diatom genome from a mixed community, annotates and curates its genes, measures their expression, compares them with other diatoms and with cultured eukaryote transcriptomes, maps physical contacts within the consortium with Hi C, and follows the diatom 18S rRNA signal in seasonal samples from the lake.

Full commands, SLURM scripts, settings, file paths and output counts are documented in [`data_analysis.md`](data_analysis.md). Custom Python scripts are in [`scripts/`](scripts/), numbered by their role in the analysis.

---

## Workflow overview

```text
Nanopore + Illumina sequencing of the consortium
   ↓
Flye metagenome assembly
   ↓
Medaka, Polypolish and Pypolca polishing
   ↓
MetaBAT2 binning, CheckM2, GTDB-Tk and MetaEuk classification
   ↓
Organelle identification and nuclear enriched diatom genome
   ↓
18S rRNA and plastid 16S rRNA phylogenies
   ↓
BRAKER4 ET gene prediction and functional annotation
   ↓
Metatranscriptome assembly and expression integration
   ↓
Repeat analysis and curation of the nuclear gene set
   ↓
Comparison with four reference diatom genomes
   ↓
Reciprocal best hit analysis of expressed ORFs
   ↓
Expression comparison with MMETSP diatom and all eukaryote culture transcriptomes
   ↓
Hi C contact network of the consortium
   ↓
Seasonal 18S rRNA signal and environmental 18S consensus
```

---

## Genome assembly and annotation

Nanopore reads were assembled with Flye in metagenome mode and polished with Medaka (long reads) and Polypolish and Pypolca (short reads). Contigs were binned with MetaBAT2, and bacterial bins were classified with GTDB-Tk and assessed with CheckM2. Because the consortium contains a eukaryote, contigs were also classified with MetaEuk, counting organelle derived hits toward the diatom.

The diatom assembly (82.2 Mb in 3,010 contigs) recovered 86.1% of conserved stramenopile BUSCO genes. The plastid genome was recovered as one 120 kb contig. Two candidate mitochondrial contigs were identified but remain provisional. Removal of these three organelle contigs gave a nuclear enriched assembly of 81.9 Mb in 3,007 contigs.

Genes were predicted on the diatom assembly with BRAKER4 in ET mode using RNA-seq evidence (15,102 genes, 16,947 proteins, 84.8% BUSCO completeness) and annotated with Swiss-Prot, diatom UniProtKB entries and InterProScan. Models on the organelle contigs were excluded from the nuclear gene set.

---

## Phylogeny

The diatom was placed with two markers: nuclear 18S rRNA from the metatranscriptome and plastid 16S rRNA from the plastid genome. Alignments were made with Clustal Omega, trimmed with TrimAl and analysed with IQ-TREE 2.

---

## Repeat analysis and gene set curation

RepeatModeler and RepeatMasker masked 55% of the nuclear assembly. LTR retrotransposons, mainly of the Ty1/Copia type, formed the largest repeat class. The longest protein isoform was kept for each nuclear gene, and models removed from the final set were:

- two AntiFam flagged models;
- 13 proteins shorter than 50 amino acids without expression or annotation;
- 38 high confidence transposable element models, with at least half of the coding sequence in interspersed repeats and a transposable element annotation;
- 38 models on four plastid derived contigs that remained in the nuclear enriched assembly.

The final curated nuclear gene set contains **14,941 genes**.

---

## Comparison with reference diatoms

The 14,941 genes were compared with four reference diatoms:

- *Nitzschia inconspicua* (NI)
- *Seminavis robusta* (SR)
- *Phaeodactylum tricornutum* (PT)
- *Thalassiosira pseudonana* (TP)

**Nucleotide comparison.** A `dc-megablast` search (E ≤ 1e-10) found matches for 6,429 genes in at least one reference. The remaining 8,512 genes had no detected match and are labelled "Deer Lake only" in figures. This label reflects the search criteria and does not establish lineage specificity.

**Protein orthology.** OrthoFinder assigned 84.8% of Deer Lake proteins to orthogroups. Orthogroup sharing was highest with *N. inconspicua* and *S. robusta*. Because the *N. inconspicua* assembly is diploid, orthogroup sharing rather than family size was compared.

**Reciprocal best hits.** The 87,621 expressed ORFs of the metatranscriptome were compared with the four reference proteomes by forward and reverse BLASTP. Hits were integrated with eggNOG, KOfam and Pfam annotation and with the expression percentile of each ORF, and candidates in six functional systems were curated manually.

---

## Expression comparison with MMETSP cultures

Alkaline relevant, fermentation and DUF containing ORFs, plus housekeeping genes, were searched with DIAMOND against 645 MMETSP culture transcriptomes. Each Deer Lake ORF and its best ortholog in each culture library were ranked within their own transcriptome. A transcript was called higher than cultures when it exceeded the 90th percentile of culture libraries both in rank and relative to housekeeping genes. Only transcripts with orthologs in at least 20 libraries and a median identity of at least 50% were tested. RuBisCO was set aside because plastid transcripts are depleted in poly(A) selected libraries.

Two references were compared:

- **Diatom reference (main comparison):** 171 diatom libraries (class Bacillariophyta), assigned with the EUKulele MMETSP taxonomy table. Libraries of the dinotom *Kryptoperidinium* were excluded, because they mix host transcripts with those of its diatom endosymbiont.
- **All eukaryote reference:** all 645 libraries, used to test whether results depend on the lineages sampled.

Enrichment of higher transcripts was tested with one sided Fisher exact tests for each query group, at the ORF and contig level, and for each module with Benjamini Hochberg correction. The fermentation module was enriched against both references, and more strongly against diatoms. Results are shown as module level dumbbell figures (diatom reference in the main text, all eukaryote reference as a supplementary figure) and a transcript level dumbbell figure.

---

## Hi C contact network

Hi C reads were mapped to the polished whole consortium assembly (4,925 contigs). Contigs present in the diatom assembly were labelled diatom and all others bacterial. High confidence read pairs (MAPQ ≥ 30, ≥ 95% identity) were used to build a contig contact network. After removing self contacts and keeping contig pairs supported by at least two read pairs, the network contains 471 edges among 487 contigs, including contacts between diatom and bacterial contigs. Plastid and candidate mitochondrial contigs are highlighted in the network figure. An edge indicates proximity ligation support only, not an ecological interaction.

---

## Seasonal 18S signal and environmental consensus

Eukaryotic rRNA reads from 35 seasonal mat and sediment libraries, including sediment incubated in darkness for 3 and 9 months, were mapped to the Deer Lake diatom 18S sequence with BBMap (≥ 98% identity). The diatom signal was expressed as a percentage of eukaryotic rRNA reads per library and is a relative sequence signal, not an estimate of cell abundance.

A full length, reference guided environmental 18S consensus was reconstructed with `samtools consensus` from the untreated library with the most resolved positions (fall sediment), retaining mixed positions as IUPAC codes, and added to the 18S phylogeny.

---

## Software

| Analysis | Main tools |
| --- | --- |
| Assembly, polishing and binning | Flye, Medaka, Polypolish, Pypolca, MetaBAT2, CheckM2, CoverM, BUSCO |
| Taxonomy and organelles | GTDB-Tk, MetaEuk, MetaQUAST, fastANI, minimap2 |
| Phylogenetics | Barrnap, Clustal Omega, TrimAl, IQ-TREE 2 |
| Gene prediction and annotation | BRAKER4, STAR, DIAMOND, InterProScan, eggNOG mapper, KOfam, HMMER/Pfam |
| Transcriptomics | nf-core/metatdenovo, SPAdes, TransDecoder |
| Repeats and comparative genomics | RepeatModeler, RepeatMasker, BLAST+, OrthoFinder |
| MMETSP comparison | DIAMOND, seqkit, EUKulele MMETSP taxonomy |
| Hi C | BWA-MEM, samtools, YaHS, NetworkX |
| Seasonal 18S | BBMap, samtools, SILVA SSU 138.2 |
| Analysis and figures | Python, pandas, NumPy, SciPy, Matplotlib |
