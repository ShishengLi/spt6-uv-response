#!/bin/bash
# ---------------------------------------------------------------------------
# STAGE 0 -- build the genome annotation used by the GW-CPD-seq pipeline.
#
# Rebuilt for the NAR code deposit from the authors' original drivers:
#   GW-CPD-seq/genome/pipelines/compile_gene_ranges.sh
#   GW-CPD-seq/genome/pipelines/compile_dyad_nuc.sh
#   GW-CPD-seq/genome/pipelines/bed2bin.sh
#
# Three deviations from the originals, all documented in PROVENANCE.md:
#   A1  fa2CPD.R / fa2nonCPD.R were not called by any original driver even
#       though every downstream step consumes their output. They are added
#       here at the point where their output is first required.
#   A2  compile_dyad_nuc.sh called "Rscript dyad_in_silentSubtelCore.R" and
#       "Rscript dyad_TS_NTS_assign.R" without the Scripts/ prefix used on
#       every other line. The prefix is added here.
#   A3  bed2bin.sh referenced genome/Snakefiles/bed2bins_telomere.smk, which
#       is not present in the project tree. That call is omitted here.
#
# Run from this directory (submission/code-deposit/cpd-seq/genome/):
#     bash run_annotation.sh
#
# Requires the reference downloads listed in README.md section 4.
# ---------------------------------------------------------------------------
set -euo pipefail

echo "[0.1] extract ORF/CDS intervals from the SGD GFF"
Rscript Scripts/gff2CDS_bed12.R
Rscript Scripts/gff2CDS_exons_bed.R
Rscript Scripts/gff2CDSspan_bed.R

echo "[0.2] major/significant TSS-TTS from TIF-seq isoforms (GSE39128)"
Rscript Scripts/TSS_TTS_from_ORF_transcripts.R

echo "[0.3] amend boundaries with Park et al. 2014 transcript ends"
Rscript Scripts/sigTSS_TTS_amend1.R

echo "[0.4] amend boundaries with NET-seq signal (GSE25107)"
Rscript Scripts/sigTSS_TTS_amend2.R

echo "[0.5] attach PRO-seq transcription rates (GSE76142)  -> Table S3"
Rscript Scripts/sigTSS_TTS_amend2_tx_PROseq.R

echo "[0.6] filter to sub-ranges used for TCR normalisation"
Rscript Scripts/sigTSS_TTS_amend2_tx_PROseq_filter_subRange.R

# --- A1: dipyrimidine site catalogue (added; see PROVENANCE.md A1) -----
echo "[0.7] enumerate CPD (dipyrimidine) and non-CPD positions genome-wide"
Rscript Scripts/fa2CPD.R
Rscript Scripts/fa2nonCPD.R

echo "[0.8] bin the gene ranges"
snakemake -j 8 -p -r -k -s Snakefiles/bed2bins_gene.smk --rerun-incomplete

# --- A2: Scripts/ prefix added --------------------------------------------
echo "[0.9] select nucleosome dyads in transcriptionally silent subtelomeres"
Rscript Scripts/dyad_in_silentSubtelCore.R

echo "[0.10] assign each dyad to the TS or NTS of its host gene"
Rscript Scripts/dyad_TS_NTS_assign.R

echo "[0.11] bin the nucleosome ranges"
snakemake -j 8 -p -r -k -s Snakefiles/bed2bins_nuc.smk --rerun-incomplete

echo "Annotation build finished."
