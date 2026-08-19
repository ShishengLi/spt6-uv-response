# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/Deseq.smk
# ---------------------------------------------------------------
# snakemake -j 8  -p -r -k -s Snakefiles/Deseq.smk --rerun-incomplete

import pandas as pd

# 1. SETUP
df = pd.read_csv("Samples_spt6.csv", dtype=str)
df.columns = df.columns.str.strip()
df = df.apply(lambda col: col.str.strip() if col.dtype == "object" else col)

# 2. DEFINE CONTRAST NAMES
# Single-coefficient maps (11 terms)
CLEAN_NAMES = [
    "spt6_hhh_vs_WT_noUV", "spt6_tsh2_vs_WT_noUV", 
    "WT_0.5h_vs_0h", "WT_1h_vs_0h", "WT_2h_vs_0h", 
    "spt6_hhh_vs_WT_0.5h", "spt6_tsh2_vs_WT_0.5h", 
    "spt6_hhh_vs_WT_1h", "spt6_tsh2_vs_WT_1h", 
    "spt6_hhh_vs_WT_2h", "spt6_tsh2_vs_WT_2h"
]

# Within-strain recovery complex contrasts (6 terms)
COMPLEX_NAMES = [
    "spt6_hhh_0.5h_vs_0h", "spt6_hhh_1h_vs_0h", "spt6_hhh_2h_vs_0h",
    "spt6_tsh2_0.5h_vs_0h", "spt6_tsh2_1h_vs_0h", "spt6_tsh2_2h_vs_0h"
]

# Total Wald files to expect (17 total)
ALL_WALD_NAMES = CLEAN_NAMES + COMPLEX_NAMES

# Target rule to collect downstream results
rule all:
    input:
        "Results/DESeq_SPT6/normalized_counts.tsv",
        expand("Results/DESeq_SPT6/Wald/{name}.csv", name=ALL_WALD_NAMES),
        "Results/DESeq_SPT6/var_z_score.csv"

rule deseq_spt6:
    input:
        meta = "Samples_spt6.csv",
        counts = "Results/CountInFeature/sense_UTR/merged.tsv"
    output:
        norm_count = "Results/DESeq_SPT6/normalized_counts.tsv",
        csvs = expand("Results/DESeq_SPT6/Wald/{name}.csv", name=ALL_WALD_NAMES)
    params:
        out_dir = "Results/DESeq_SPT6",
        names_str = ",".join(CLEAN_NAMES)
    log: 
        "logs/deseq/spt6_analysis.log"
    shell:
        r"""
        mkdir -p {params.out_dir}/Wald
        Rscript --vanilla Scripts/Deseq_spt6.R \
            "{input.meta}" \
            "{input.counts}" \
            "{params.out_dir}" \
            "{params.names_str}" > {log} 2>&1
        """

rule var_z_score:
    input:
        counts = "Results/DESeq_SPT6/normalized_counts.tsv",
        meta = "Samples_spt6.csv"
    output:
        csv = "Results/DESeq_SPT6/var_z_score.csv"
    log:
        "logs/deseq/var_z_score.log"
    shell:
        r"""
        Rscript --vanilla Scripts/var_z_score.R \
            "{input.counts}" \
            "{input.meta}" \
            "{output.csv}" > {log} 2>&1
        """
#end
