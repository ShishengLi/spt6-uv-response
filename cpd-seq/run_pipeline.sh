#!/bin/bash
# ---------------------------------------------------------------------------
# GW-CPD-seq pipeline -- full run order
#
# Rebuilt for the NAR code deposit from the authors' original drivers:
#   GW-CPD-seq/GW_pipelines/GW_fastq2counts.sh     (steps 01-02)
#   GW-CPD-seq/GW_pipelines/GW_countProcessing.sh  (steps 03-18)
# Steps 19-20 (merge2excel) existed as Snakefiles but were not present in
# either driver; they are included here because they generate the
# supplementary Excel tables cited in the manuscript. See PROVENANCE.md C3.
# Step 21 (branch-normalised tracks) is new in this deposit. It regenerates the
# bigWig and bedGraph files deposited at GEO from the step 03/04 outputs; it
# reads nothing the plotting steps write and may be run at any point after 04.
#
# The Snakefiles have been renumbered in run order. No rule bodies or
# parameters were changed, with one exception documented in the header of
# Snakefile 01 (see PROVENANCE.md A5).
#
# Run from this directory (submission/code-deposit/cpd-seq/):
#     bash run_pipeline.sh
#
# STAGE 0 (annotation) must be run first -- see genome/run_annotation.sh.
# ---------------------------------------------------------------------------
set -euo pipefail

echo "[01] trim adapters, truncate to 50 nt (cutadapt, paired-end)"
snakemake -j 8 -p -r -k -s GW_Snakefiles/01_trim.smk --rerun-incomplete

echo "[02] align read pairs (bowtie2) and count the base 5' of each CPD"
snakemake -j 8 -p -r -k -s GW_Snakefiles/02_align_and_call_cpd_sites.smk --rerun-incomplete

# --- normalisation -------------------------------------------------------
# GGR branch  (WT / spt6-hhh): normalise to subtelomeric nucleosome dyads
echo "[03] normalise GGR samples to subtelomeric dyads (target level 5)"
snakemake -j 4 -k -s GW_Snakefiles/03_normalise_GGR_subtelomeric_dyads.smk --rerun-incomplete --retries 3

# TCR branch  (rad16 backgrounds): normalise to NTS of top 1000 genes
echo "[04] normalise TCR samples to top-gene NTS (target level 4)"
snakemake -j 4 -k -s GW_Snakefiles/04_normalise_TCR_topGeneNTS.smk --rerun-incomplete --retries 3

# --- bin aggregation -----------------------------------------------------
echo "[05] bin-aggregate GGR, whole gene body"
snakemake -j 3 -k -r -s GW_Snakefiles/05_binagg_GGR_genebody.smk --rerun-incomplete --retries 3

echo "[06] bin-aggregate GGR, nucleosome-centred"
snakemake -j 2 -p -r -k -s GW_Snakefiles/06_binagg_GGR_nucleosome.smk --rerun-incomplete --retries 3

echo "[07] bin-aggregate TCR, whole gene body"
snakemake -j 3 -k -r -s GW_Snakefiles/07_binagg_TCR_genebody.smk --rerun-incomplete --retries 3

echo "[08] bin-aggregate TCR, nucleosome-centred"
snakemake -j 2 -p -r -k -s GW_Snakefiles/08_binagg_TCR_nucleosome.smk --rerun-incomplete --retries 3

# --- plotting ------------------------------------------------------------
echo "[09-13] GGR profile plots                      -> Figure 6"
snakemake -j 9 -k -s GW_Snakefiles/09_plot_GGR_genebody_all.smk
snakemake -j 9 -k -s GW_Snakefiles/10_plot_GGR_genebody_tx3.smk
snakemake -j 9 -k -s GW_Snakefiles/11_plot_GGR_nucleosome_tx3.smk
snakemake -j 9 -k -s GW_Snakefiles/12_plot_GGR_nucleosome_all.smk
snakemake -j 9 -k -s GW_Snakefiles/13_plot_GGR_subtelomeric.smk

echo "[14-18] TCR profile plots                      -> Figure 5"
snakemake -j 9 -k -s GW_Snakefiles/14_plot_TCR_genebody_all.smk
snakemake -j 9 -k -s GW_Snakefiles/15_plot_TCR_genebody_tx3.smk
snakemake -j 9 -k -s GW_Snakefiles/16_plot_TCR_nucleosome_tx3.smk
snakemake -j 9 -k -s GW_Snakefiles/17_plot_TCR_nucleosome_all.smk
snakemake -j 9 -k -s GW_Snakefiles/18_plot_TCR_subtelomeric.smk

# --- supplementary tables ------------------------------------------------
echo "[19-20] collate binned values to Excel         -> Tables S16-S19"
snakemake -j 4 -k -s GW_Snakefiles/19_merge2excel_WT_spt6.smk --rerun-incomplete
snakemake -j 4 -k -s GW_Snakefiles/20_merge2excel_rad16.smk --rerun-incomplete

# --- deposited tracks ----------------------------------------------------
echo "[21] branch-normalised CPD/nonCPD tracks (bigWig + bedGraph)  -> GEO"
snakemake -j 8 -k -s GW_Snakefiles/21_normed_tracks.smk --rerun-incomplete

echo "GW-CPD-seq pipeline finished."
