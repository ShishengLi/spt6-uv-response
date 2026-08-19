# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/merge2excel_WT_spt6_gene_nuc_tx3.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s GW_Snakefiles/merge2excel_WT_spt6_gene_nuc_tx3.smk --rerun-incomplete

import os

# 1. Grab all matching wildcards safely
ALL_SAMPLES, = glob_wildcards("GW/rXnucNormedCounts_Bins_plots_plots_la_WT_spt6/{sample}.tsv")

# 2. Filter out any potential garbage or summary tracks if they accidentally match
SAMPLES = [s for s in ALL_SAMPLES if not s.endswith('_summary') and s != ""]

rule all:
    input:
        "GW/rXnucNormedCounts_Bins_plots_plots_la_WT_spt6/WT_spt6_summary.xlsx"

rule merge_tsv_to_excel:
    input:
        expand("GW/rXnucNormedCounts_Bins_plots_plots_la_WT_spt6/{sample}.tsv", sample=SAMPLES)
    output:
        "GW/rXnucNormedCounts_Bins_plots_plots_la_WT_spt6/WT_spt6_summary.xlsx"
    log:
        "logs/tsv_merge.log"
    shell:
        """
        Rscript GW_Scripts/merge2excel.R {output} {input} > {log} 2>&1
        """
