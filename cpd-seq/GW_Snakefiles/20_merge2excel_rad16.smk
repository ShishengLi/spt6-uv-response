# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/merge2excel_rad16_gene_tx3_dyad.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s GW_Snakefiles/merge2excel_rad16_gene_tx3_dyad.smk --rerun-incomplete

import os

# 1. Grab all matching wildcards safely
ALL_SAMPLES, = glob_wildcards("GW/topNTSnormedCounts_Bins_plots_spt6/gene_tx3_dyad/profile/gene_UpDown200/{sample}.tsv")

# 2. Filter out any potential garbage or summary tracks if they accidentally match
SAMPLES = [s for s in ALL_SAMPLES if not s.endswith('_summary') and s != ""]

rule all:
    input:
        "GW/topNTSnormedCounts_Bins_plots_spt6/gene_tx3_dyad/profile/gene_UpDown200/spt6_summary.xlsx"

rule merge_tsv_to_excel:
    input:
        expand("GW/topNTSnormedCounts_Bins_plots_spt6/gene_tx3_dyad/profile/gene_UpDown200/{sample}.tsv", sample=SAMPLES)
    output:
        "GW/topNTSnormedCounts_Bins_plots_spt6/gene_tx3_dyad/profile/gene_UpDown200/spt6_summary.xlsx"
    log:
        "logs/tsv_merge.log"
    shell:
        """
        Rscript GW_Scripts/merge2excel.R {output} {input} > {log} 2>&1
        """
