#!/bin/bash
# ---------------------------------------------------------------------------
# STAGE 0 -- build the genome annotation used by the 3' mRNA-seq pipeline.
#
# Rebuilt for the NAR code deposit from the authors' original driver:
#   mRNA-seq/genome/pipelines/compile_gene_ranges.sh
#
# Steps 0.1-0.5 are byte-identical to the corresponding scripts in
# cpd-seq/genome/Scripts/ (verified by checksum); both pipelines derive the
# same gene models. Steps 0.6-0.7 are specific to the mRNA-seq branch.
#
# One deviation, documented in PROVENANCE.md:
#   A4  define_antisense_range.R is not called by the original driver, but it
#       produces features/combined_gene_tx_density_PROseq_filtered_antisense
#       .tsv and ..._strand_flip.tsv, which Snakefile 05 consumes. It is
#       added here.
#
# Run from this directory (submission/code-deposit/mrna-seq/genome/):
#     bash run_annotation.sh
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

echo "[0.6] build the 3' UTR counting windows (200 nt up / 50 nt down)"
Rscript Scripts/3primeUTR_fa2bed.R

# --- A4: added; see PROVENANCE.md A4 -----------------------------------
echo "[0.7] define antisense / strand-flipped counting ranges"
Rscript Scripts/define_antisense_range.R

echo "Annotation build finished."
