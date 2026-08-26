# Spt6 UV-response analysis code

[![DOI](https://zenodo.org/badge/1340129595.svg)](https://doi.org/10.5281/zenodo.22019648)

Analysis code for **"Dual Roles of Spt6 in Coordinating the Transcriptional UV
Stress Response and Constraining Nucleotide Excision Repair"** (Holmberg,
Gong, Lu and Li), submitted to *Nucleic Acids Research*.

This repository contains everything needed to go from raw sequencing reads to
the figures and supplementary tables in that paper, for two independent
genome-wide assays in *Saccharomyces cerevisiae*: **3′ mRNA-seq** (transcript
3′-end profiling before and after UV) and **GW-CPD-seq** (genome-wide mapping
of cyclobutane pyrimidine dimers at nucleotide resolution).

> **`PROVENANCE.md` records how this deposit was assembled** — where the
> numbered run order differs from the shell scripts that originally drove the
> analysis, which software versions are attested and which are inferred, and
> which results in the paper are not produced by code here. Read it if you
> intend to re-run the pipelines or to judge what the archive covers.

---

## 1. What this is

Two Snakemake pipelines plus a shared annotation-building stage. Together they
reproduce Figures 1–7, Supplementary Figures S1–S9 and Supplementary Tables
S3–S19 of the manuscript, apart from the bench assays and the locus-specific
LAF-seq measurements (see `PROVENANCE.md` C5).

Nothing here needs a cluster scheduler; the Snakefiles use plain local
parallelism (`-j`). No absolute paths, usernames, hostnames, credentials or
scheduler account codes appear anywhere in the code — every path is relative
to the pipeline directory.

## 2. Citation

Cite both the paper and this code archive.

**Paper**

> Holmberg, H., Gong, W., Lu, C. and Li, S. Dual Roles of Spt6 in Coordinating
> the Transcriptional UV Stress Response and Constraining Nucleotide Excision
> Repair. *Nucleic Acids Research* (submitted).

**Code**

> Holmberg, H., Gong, W., Lu, C. and Li, S. Spt6 UV-response analysis code.
> Zenodo. https://doi.org/10.5281/zenodo.22019648

That is the concept DOI: it always resolves to the most recent version of this
archive, and it is the DOI cited in the paper. Each release additionally has its
own version DOI, shown on its Zenodo record, if you need to pin an exact
version.

## 3. The two pipelines

### 3′ mRNA-seq (`mrna-seq/`)

Measures polyadenylated transcript abundance by counting mRNA 3′ termini, in
WT, `spt6-hhh` and `spt6-tsh2` cells at 0, 0.5, 1 and 2 h after 40 J/m² UV
(24 libraries: 3 strains × 4 timepoints × 2 biological replicates).

Reads are adapter- and poly(A)-trimmed, read 1 is aligned to sacCer3, and
counts are tallied at the 3′-most base of each fragment then assigned to genes
using a window spanning 200 nt upstream to 50 nt downstream of each annotated
3′ UTR. DESeq2 fits `~strain + timepoint + strain:timepoint` across all
samples at once, and three families of contrasts are extracted from that single
fit: mutant-vs-WT at baseline, each strain against its own 0 h baseline, and
the strain × timepoint interaction terms (the "differential UV response").
Downstream: PCA, a variance-ranked z-score heatmap with hierarchical
clustering, GO enrichment of the clusters, gseGO for every contrast, and
LFC-versus-gene-length / LFC-versus-transcription-rate regressions.

### GW-CPD-seq (`cpd-seq/`)

Maps CPDs genome-wide at nucleotide resolution by sequencing the fragment
immediately 5′ of each lesion, across a 0/0.5/1/3 h post-UV repair timecourse
in six backgrounds (30 libraries; see `cpd-seq/sample_info.csv`).

Read pairs are trimmed and truncated to 50 nt, aligned to sacCer3 as proper
pairs, and the base immediately 3′ of each fragment's 3′ end — the 5′ base of
the CPD — is counted on the opposite strand. The pipeline then splits into two
branches that differ **only** in their normalisation baseline:

| Branch | Backgrounds | Normalised to | Target level |
|---|---|---|---|
| **TCR** | `rad16`, `rad16 spt6-hhh`, `rad16 rad26`, `rad16 rad26 spt6-hhh` | NTS of the 1000 most highly transcribed genes | 4 |
| **GGR** | `WT`, `spt6-hhh` | nucleosome dyads in transcriptionally silent subtelomeric cores | 5 |

Both branches subtract a scaled non-dipyrimidine background signal
(`bkg_frac = 0.9`) to correct for non-specific cleavage:

```
relative net CPD signal = (CPD counts per site) − 0.9 × (non-CPD counts per site)
```

Normalised counts are then aggregated into bins — scaled gene bodies, TSS-
anchored windows, or dyad-anchored windows — and plotted.

Two layers of per-site track are written as bigWig and gzipped bedGraph. Step 02
emits a counts-per-million track for all 30 libraries — the only layer comparable
across the whole series, and the only one the six unirradiated controls can carry,
since with no UV the branch normalisation factor is undefined. Step 21 emits the
branch-normalised CPD and non-CPD tracks for the 24 irradiated libraries. Both
layers are what GEO holds as processed data.

## 4. Reference genome and annotation

**Genome build: sacCer3** (*S. cerevisiae* R64). Bowtie2 index expected at
`genome/Bowtie2_sacCer3_index/sacCer3_index`.

**SGD annotation: `saccharomyces_cerevisiae.20250226.gff`** (SGD release dated
2025-02-26).

No script in the original project recorded the download location of either
file. Both are distributed from a single canonical source:

| File | Source |
|---|---|
| `sacCer3.fa.gz` (and `sacCer3.chrom.sizes`) | <https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/bigZips/> |
| `saccharomyces_cerevisiae.20250226.gff` | SGD chromosomal-feature GFF, release dated 2025-02-26 — <https://downloads.yeastgenome.org/> |

The dated GFF filename identifies the SGD release unambiguously, so the
annotation is reproducible even though the retrieval command was not recorded.

Gene models are **not** taken directly from the GFF. Stage 0 builds a
significant/major TSS–TTS annotation from three public sources in order of
precedence:

| Source | Accession | Used for |
|---|---|---|
| TIF-seq isoform profiling (Pelechano *et al.* 2013) | GSE39128 | primary TSS/TTS boundaries |
| Transcript-end mapping (Park *et al.* 2014) | — (paper supplement) | genes lacking TIF-seq support |
| NET-seq (Churchman & Weissman 2011) | GSE25107 | genes still lacking boundaries |
| PRO-seq (Booth *et al.* 2016) | GSE76142 | nascent transcription rate per gene |
| Nucleosome dyad map (Brogaard *et al.* 2012) | — (paper supplement) | dyad positions and scores |

Genes with transcription rate < 0.01 are filtered out. The remaining genes are
stratified into high (> 1.22), intermediate (0.405–1.22) and low (0.01–0.405)
transcription cohorts.

## 5. Software dependencies

`environment/environment.yml` is the authoritative list. Provenance matters
here, so it is stated plainly:

**Confirmed** — stated in the manuscript Methods and/or printed by a version
banner in the contemporaneous analysis logs:

| Tool | Version | Source of the version |
|---|---|---|
| cutadapt | 5.0 | Methods; logged banner |
| Bowtie2 | 2.5.4 | Methods |
| BEDTools | 2.31.1 | Methods |
| DESeq2 | 1.46.0 | Methods |
| clusterProfiler | 4.14.6 | Methods; logged banner |

**Captured** — read directly from the analysis environment and recorded in
`environment/tool_versions.txt` and `environment/sessionInfo.txt`:

| Tool | Version |
|---|---|
| R | 4.4.2 |
| Python | 3.10.16 |
| Snakemake | 7.32.4 |
| samtools | 1.21 |
| bedGraphToBigWig | v2.10 (bbi version 4) |
| deepTools | 3.5.5 |

`sessionInfo.txt` lists all 163 R packages in that environment, including
transitive dependencies. The Bioconductor packages are the Bioconductor 3.20
releases — the release that pairs with R 4.4.x — which `sessionInfo.txt`
confirms directly rather than by inference.

One caveat: `sessionInfo()` reports the environment as it stands now, so for
any package updated since the analysis ran, a captured version is an upper
bound rather than an exact pin. Versions corroborated by the Methods or by a
logged banner do not carry that caveat.

## 6. Installation

```bash
conda env create -f environment/environment.yml
conda activate spt6-uv
```

Then place the reference files (section 4) under `genome/` in each pipeline
directory, and the raw FASTQ under `fastq/<sample>/`.

## 7. Run order

Scripts are numbered in run order. Stage 0 must complete before either
pipeline; the two pipelines are independent of each other and may run in
either order.

```bash
# Stage 0 -- annotation (once per pipeline directory)
cd mrna-seq/genome && bash run_annotation.sh && cd ../..
cd cpd-seq/genome  && bash run_annotation.sh && cd ../..

# 3' mRNA-seq
cd mrna-seq && bash run_pipeline.sh && cd ..

# GW-CPD-seq
cd cpd-seq  && bash run_pipeline.sh && cd ..
```

### What each step consumes and produces

**`mrna-seq/` — 13 steps**

| # | Snakefile | Consumes | Produces |
|---|---|---|---|
| 01 | `01_trim.smk` | `fastq/{sample}/*_1.fq.gz` | `trimmed_fastq/` |
| 02 | `02_align_and_count_3p_termini.smk` | trimmed reads | `Results/bam/`, `Results/raw_count/` |
| 03 | `03_generate_bigwig.smk` | `Results/raw_count/` | RPM 3′-end tracks in `Results/bw/` + `Results/bedGraph/`, `Results/bw/3prime_end_library_totals.tsv` (deposited at GEO) |
| 04 | `04_gviz_tracks.smk` | bigWig | genome track panels |
| 05 | `05_assign_counts_to_genes.smk` | 3′-end counts + feature windows | `Results/CountInFeature/*/merged.tsv` |
| 06 | `06_deseq2.smk` | merged counts + `Samples_spt6.csv` | normalised counts, 17 Wald contrasts, z-scores |
| 07 | `07_zscore_heatmap.smk` | z-scores | heatmaps + cluster assignments |
| 08 | `08_cluster_GO_enrichment.smk` | cluster assignments | GO dot plots |
| 09 | `09_pca.smk` | normalised counts | PCA |
| 10 | `10_volcano_length_tx.smk` | Wald contrasts + gene annotation | LFC vs length / vs tx rate |
| 11 | `11_gsea.smk` | Wald contrasts | gseGO results and dot plots |
| 12–13 | `12_`, `13_merge2excel_*.smk` | the above | supplementary Excel tables |

**`cpd-seq/` — 21 steps**

| # | Snakefile | Consumes | Produces |
|---|---|---|---|
| 01 | `01_trim.smk` | paired FASTQ | `fastq_trimmed_50nt/` |
| 02 | `02_align_and_call_cpd_sites.smk` | trimmed pairs | `GW/bam/`, `GW/bam2count/`, CPM tracks in `GW/bw/` + `GW/bedGraph/`, `GW/bw/CPDsite_library_totals.tsv` |
| 03 | `03_normalise_GGR_subtelomeric_dyads.smk` | raw CPD counts | `GW/subtelNucNormedCounts/` |
| 04 | `04_normalise_TCR_topGeneNTS.smk` | raw CPD counts | `GW/topGeneNTSnormedCounts/` |
| 05–08 | `0*_binagg_*.smk` | normalised counts + bin definitions | `*_Bins/` |
| 09–13 | `*_plot_GGR_*.smk` | GGR bins | Figure 6 panels |
| 14–18 | `*_plot_TCR_*.smk` | TCR bins | Figure 5 panels |
| 19–20 | `*_merge2excel_*.smk` | binned values | supplementary Excel tables |
| 21 | `21_normed_tracks.smk` | `GW/topGeneNTSnormedCounts/`, `GW/subtelNucNormedCounts/` | branch-normalised CPD/nonCPD tracks in `GW/bw/` + `GW/bedGraph/` (deposited at GEO) |

## 8. Figure map

Rows marked **inferred** were matched by reading output paths and plot
parameters rather than from an explicit record — please verify
(`PROVENANCE.md` C2). "—" means no script exists (bench assay or external
method).

| Item | Pipeline | Script / step | Confidence |
|---|---|---|---|
| Fig 1A–B | — | structural rendering (PDB 3psf + AlphaFold 2) | not code |
| Fig 1C–D | — | UV spot assay | bench assay |
| Fig 2A | — | schematic | not code |
| Fig 2B | mrna-seq | `09_pca.smk` → `plot_pca.R`, top 500 | Methods-confirmed |
| Fig 2C | mrna-seq | `07_zscore_heatmap.smk` → `z_score_heatmap.R`, top 200 | Methods-confirmed |
| Fig 2D–E | mrna-seq | `08_cluster_GO_enrichment.smk` → `go_enrichment_z_score.R` | inferred |
| Fig 3A–B | mrna-seq | `11_gsea.smk` → `gsea_comparison.R`, top 20 | Methods-confirmed |
| Fig 4A–B | — | UV spot assay | bench assay |
| Fig 4C–H | — | LAF-seq — **no script in tree** | gap (C5) |
| Fig 4I–K | — | CAN1 mutagenesis, Welch's *t*-test | bench assay |
| Fig 5A–D | cpd-seq | `15_plot_TCR_genebody_tx3.smk` → `plot_smooth_frac_rem_gene_tx3_dyad.R` | inferred |
| Fig 6A–B | cpd-seq | `10_plot_GGR_genebody_tx3.smk` | inferred |
| Fig 6C–D | cpd-seq | `11_plot_GGR_nucleosome_tx3.smk`, TSS −200/+600 | inferred |
| Fig 6E–F | cpd-seq | `11_plot_GGR_nucleosome_tx3.smk`, dyad score ≥ 7 | Methods-confirmed |
| Fig 7 | — | model schematic | not code |
| Fig S1 | — | schematic | not code |
| Fig S2 | mrna-seq | `04_gviz_tracks.smk` → `gviz_tracks.R` | inferred |
| Fig S3 | mrna-seq | `11_gsea.smk`, `{mutant}_vs_WT_noUV` | inferred |
| Fig S4–S5 | mrna-seq | `11_gsea.smk`, `{strain}_{time}_vs_0h` | inferred |
| Fig S6–S7 | mrna-seq | `11_gsea.smk`, `{mutant}_vs_WT_{time}` | inferred |
| Fig S8 | mrna-seq | `10_volcano_length_tx.smk` → `volcano_GeneLengthTx.R` (tx) | inferred |
| Fig S9 | mrna-seq | `10_volcano_length_tx.smk` → `volcano_GeneLengthTx.R` (length) | inferred |
| Table S1–S2 | — | strain and oligo lists | not code |
| Table S3 | stage 0 | `sigTSS_TTS_amend2_tx_PROseq.R` | Methods-confirmed |
| Table S4 | mrna-seq | `09_pca.smk` | inferred |
| Table S5–S6 | mrna-seq | `06_deseq2.smk`, `07_zscore_heatmap.smk` | inferred |
| Table S7 | mrna-seq | `13_merge2excel_Wald_gseGO.smk` | inferred |
| Table S8–S11 | mrna-seq | `13_merge2excel_Wald_gseGO.smk` | inferred |
| Table S12–S13 | mrna-seq | `12_merge2excel_LFC.smk` | inferred |
| Table S14 | — | LAF-seq — **no script in tree** | gap (C5) |
| Table S15 | — | CAN1 mutagenesis counts | bench assay |
| Table S16 | cpd-seq | `20_merge2excel_rad16.smk` | inferred |
| Table S17–S19 | cpd-seq | `19_merge2excel_WT_spt6.smk` | inferred |

## 9. Example

`example_data/` holds the first 10,000 read pairs from one library of each
assay (~2 MB total), enough to confirm the environment is working and that the
early steps run:

```
example_data/
├── mrna-seq/fastq/N_01/N_01_example_{1,2}.fq.gz   # WT, 0 h
└── cpd-seq/fastq/B_012/B_012_example_{1,2}.fq.gz  # WT, 0 h post-UV
```

```bash
cd mrna-seq
mkdir -p fastq/N_01 && cp ../example_data/mrna-seq/fastq/N_01/* fastq/N_01/
snakemake -j 4 -s Snakefiles/01_trim.smk
snakemake -j 4 -s Snakefiles/02_align_and_count_3p_termini.smk
```

This exercises trimming, alignment and 3′-end counting. It is a smoke test, not
a reproduction: 10,000 reads will not give meaningful differential expression,
and the DESeq2 and GSEA steps need the full 24-library set. The CPD-seq
equivalent additionally needs the stage 0 annotation outputs, which are large
and are not shipped here.

## 10. Data availability

Raw and processed sequencing data:

- 3′ mRNA-seq — **GSE345054**
- GW-CPD-seq — **GSE344525**

Public datasets reanalysed here: GSE39128 (TIF-seq), GSE25107 (NET-seq),
GSE76142 (PRO-seq).

## 11. Contact

Shisheng Li — shli@lsu.edu
Department of Comparative Biomedical Sciences, School of Veterinary Medicine,
Louisiana State University, Baton Rouge, LA 70803, USA


