#!/bin/bash
# ---------------------------------------------------------------------------
# 3' mRNA-seq pipeline -- full run order
#
# Rebuilt for the NAR code deposit from the authors' original driver:
#   mRNA-seq/pipelines/mRNA_seq.sh
# The Snakefiles have been renumbered in run order; the -s paths below point
# at the renumbered copies. No rule bodies or parameters were changed.
#
# Run from this directory (submission/code-deposit/mrna-seq/):
#     bash run_pipeline.sh
#
# STAGE 0 (annotation) must be run first -- see genome/run_annotation.sh.
# ---------------------------------------------------------------------------
set -euo pipefail

J=8

echo "[01] trim adapters and poly(A) tails (cutadapt)"
snakemake -j $J -s Snakefiles/01_trim.smk --rerun-incomplete

echo "[02] align read 1 (bowtie2) and count mRNA 3' termini"
snakemake -j $J -s Snakefiles/02_align_and_count_3p_termini.smk --rerun-incomplete

echo "[03] bigWig coverage tracks"
snakemake -j $J -s Snakefiles/03_generate_bigwig.smk --rerun-incomplete

echo "[04] Gviz genome tracks            -> Figure S2"
snakemake -j $J -p -r -k -s Snakefiles/04_gviz_tracks.smk

echo "[05] assign 3'-end counts to genes (200 nt up / 50 nt down of 3' UTR)"
snakemake -j $J -p -r -k -s Snakefiles/05_assign_counts_to_genes.smk --rerun-incomplete --retries 3

echo "[06] DESeq2: normalised counts, 17 Wald contrasts, variance z-scores"
snakemake -j $J -p -r -k -s Snakefiles/06_deseq2.smk --rerun-incomplete

echo "[07] z-score heatmap + hierarchical clusters   -> Figure 2C"
snakemake -j $J -p -r -k -s Snakefiles/07_zscore_heatmap.smk --rerun-incomplete

echo "[08] GO enrichment of heatmap clusters         -> Figure 2D, 2E"
snakemake -j $J -p -r -k -s Snakefiles/08_cluster_GO_enrichment.smk

echo "[09] PCA on top-variance genes                 -> Figure 2B"
snakemake -j $J -p -r -k -s Snakefiles/09_pca.smk

echo "[10] volcano / LFC vs gene length and tx rate  -> Figures S8, S9"
snakemake -j $J -p -r -k -s Snakefiles/10_volcano_length_tx.smk

echo "[11] GSEA (gseGO) for all contrasts            -> Figures 3, S3-S7"
snakemake -j $J -p -r -k -s Snakefiles/11_gsea.smk --rerun-incomplete

echo "[12] collate LFC/length/tx tables to Excel     -> Tables S12, S13"
snakemake -j $J -p -r -k -s Snakefiles/12_merge2excel_LFC.smk --rerun-incomplete

echo "[13] collate Wald + gseGO tables to Excel      -> Tables S7-S11"
snakemake -j $J -p -r -k -s Snakefiles/13_merge2excel_Wald_gseGO.smk --rerun-incomplete

echo "3' mRNA-seq pipeline finished."
