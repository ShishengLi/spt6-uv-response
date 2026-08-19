# Provenance and limitations

This deposit was assembled from a working analysis tree, not exported from a
repository that had been version-controlled from the start. Where the deposit
departs from the code as it was originally run, or where something could not be
established from the files themselves, it is recorded here rather than left for
a reader to discover.

Section labels (A1, B, C4 …) are referenced from comments in the scripts and
from `README.md`.

---

## A. Run order reconstructed for the deposit

The original analysis was driven by several shell scripts that had accumulated
over the course of the project. For the deposit these were consolidated into
one numbered driver per pipeline (`run_pipeline.sh`) plus a shared annotation
stage (`genome/run_annotation.sh`). No rule bodies or parameters were changed.
Five points where the consolidated order differs from the original drivers:

### A1 — `fa2CPD.R` and `fa2nonCPD.R` added to the annotation stage

These write `GW_sites/GW_CPDs.tsv` and `GW_sites/GW_nonCPDs.tsv`, which every
normalisation and bin-aggregation step of the CPD-seq pipeline consumes. They
were not called by any of the original drivers, so their output must have been
generated ad hoc. They are called at step 0.7 of
`cpd-seq/genome/run_annotation.sh`, before the binning step that first needs
them.

### A2 — `Scripts/` path prefix added

The original `compile_dyad_nuc.sh` called `Rscript dyad_in_silentSubtelCore.R`
and `Rscript dyad_TS_NTS_assign.R` without the `Scripts/` prefix that every
other line in every other driver uses; as written it only ran from inside
`Scripts/`. The prefix is added in `cpd-seq/genome/run_annotation.sh`.

### A3 — an abandoned step removed

The original `bed2bin.sh` called `genome/Snakefiles/bed2bins_telomere.smk` as
its step 7. That Snakefile was an exploratory step, was not used for any
analysis in the paper, and is not part of this deposit; the call is omitted
from `run_annotation.sh`. The bin definitions the published pipeline actually
reads come from `bed2bins_gene.smk` (gene-body) and `bed2bins_nuc.smk`
(dyad-anchored), both present. The GGR normalisation baseline — positions −20
to +40 nt around curated dyads in silent subtelomeric cores — is built by
`Scripts/dyad_in_silentSubtelCore.R` and
`GW_Snakefiles/03_normalise_GGR_subtelomeric_dyads.smk`, and does not depend on
the removed step.

### A4 — `define_antisense_range.R` added to the mRNA annotation stage

It produces `features/combined_gene_tx_density_PROseq_filtered_antisense.tsv`
and `..._strand_flip.tsv`, both consumed by `05_assign_counts_to_genes.smk`,
but was not called by the original driver. It is called at step 0.7 of
`mrna-seq/genome/run_annotation.sh`.

### A5 — trimmed-read directory name reconciled

The original `fastq_trim_50nt.smk` wrote to `trimmed_fastq_50nt/` while the
alignment step reads `fastq_trimmed_50nt/` — which is the directory name
present in the project tree, so it is the one the published results came from.
The two are reconciled to `fastq_trimmed_50nt/` in
`cpd-seq/GW_Snakefiles/01_trim.smk`.

---

## B. Software versions

The original project tree contained no environment file, `renv.lock`,
`requirements.txt` or Dockerfile, so `environment/environment.yml` was
reconstructed by reading the scripts and then pinned against the analysis
environment itself. It marks each entry `[CONFIRMED]` — stated in the Methods
or printed by a version banner in the contemporaneous logs — or `[CAPTURED]` —
read from the live environment into `environment/tool_versions.txt` and
`environment/sessionInfo.txt`.

`sessionInfo.txt` records all 163 R packages present in that environment,
including transitive dependencies not named in `environment.yml`. It also
settles two points that were previously open:

- **R is 4.4.2, not 4.4.3.** An earlier reading of the logs took 4.4.3 from
  lines of the form *"package 'data.table' was built under R version 4.4.3"*.
  That message reports the version a package was **built** under, and is
  emitted only when the running R is older — so it is consistent with, and now
  corrected to, the R 4.4.2 that `sessionInfo()` reports.
- **The Bioconductor packages are the Bioconductor 3.20 releases.** This was
  previously inferred from the DESeq2 and clusterProfiler versions;
  `sessionInfo.txt` confirms it directly.

One limitation: `sessionInfo()` reports the environment as it stands at capture
time. For any package updated between the analysis and the capture, the
recorded version is an upper bound rather than an exact pin. Entries marked
`[CONFIRMED]` are not subject to that limitation, since their source is
contemporaneous with the analysis.

---

## C. Scope

### C1 — Reference sequence and annotation sources

The genome build is sacCer3 (*S. cerevisiae* R64) and the SGD annotation is
`saccharomyces_cerevisiae.20250226.gff`, an SGD chromosomal-feature release
dated 2025-02-26, so the annotation version is unambiguous. No script in the
original tree recorded where either file was downloaded from; `README.md`
section 4 gives the canonical distribution point for each.

### C2 — Figure-to-script mapping

`README.md` section 8 maps each figure and supplementary table to the script
that produces it. Rows marked **inferred** were matched by reading output paths
and plot parameters rather than from a recorded mapping. Four parameter choices
are fixed by the Methods and are not inferences: the heatmap uses the top 200
variable genes, PCA the top 500, the GSEA dot plots the top 20 GO terms, and
the nucleosome analyses a dyad score cutoff of 7. Several rules sweep a range
around each of these values; only the value stated in the Methods appears in
the paper.

The `_t1`/`_t2`/`_t3` tier outputs of the nucleosome binning step are
intermediate products and are not used in any published panel.

### C3 — Supplementary table generation

The two `merge2excel` steps that collate binned values into the supplementary
Excel tables were not present in the original CPD-seq drivers, though the
Snakefiles existed and their outputs are cited in the manuscript. They are
included as steps 19–20 of `cpd-seq/run_pipeline.sh`.

### C4 — Deposited data tracks

Step 02 and step 21 of the CPD-seq pipeline and step 03 of the mRNA-seq
pipeline write the per-site tracks deposited at GEO. These rules were added
after the original analysis so that the deposited files are reproducible from
this archive rather than generated outside it. They reformat existing counts
and do not alter any published value.

### C5 — Analyses not covered by this code

Two sets of results in the manuscript are not produced by anything here:

- **LAF-seq (Figure 4C–H, Table S14).** Performed as described in the cited
  prior work; that method's processing code is not part of this study's
  pipeline.
- **UV survival and *CAN1* mutagenesis (Figures 1C–D, 4A–B, 4I–K, Table S15).**
  Bench assays scored as colony counts and compared with Welch's *t*-tests; no
  analysis script is involved.

---

## D. What is not in this archive

Sequencing data — raw FASTQ and processed tracks — is deposited at GEO, not
here; see `README.md` section 10. The `example_data/` directory holds small
subsampled FASTQ for one library per assay so that the pipelines can be
exercised without downloading the full dataset.
