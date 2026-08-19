# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/merge2excel_Wald_gseGO.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s Snakefiles/merge2excel_Wald_gseGO.smk --rerun-incomplete

# Capture all files in the flat Wald directory
WALD_SAMPLES, = glob_wildcards("Results/DESeq_SPT6/Wald/{sample}.csv")

# Capture sets (directories) and samples for GSEA
GSEA_SETS, GSEA_SAMPLES = glob_wildcards("Results/DESeq_SPT6/GSEA/{set}/{sample}.csv")
UNIQUE_GSEA_SETS = list(set(GSEA_SETS))

rule all:
    input:
        # 1. Target for merging all Wald files into one workbook
        "Results/DESeq_SPT6/Wald/Wald_summary.xlsx",
        # 2. Target for merging GSEA subdirectories into individual workbooks
        expand("Results/DESeq_SPT6/GSEA/{gsea_set}_summary.xlsx", gsea_set=UNIQUE_GSEA_SETS)


# Rule for Wald files (straightforward expansion since it's one directory)
rule merge_wald_to_excel:
    input:
        csvs = expand("Results/DESeq_SPT6/Wald/{sample}.csv", sample=WALD_SAMPLES)
    output:
        "Results/DESeq_SPT6/Wald/Wald_summary.xlsx"
    log:
        "logs/Wald_merge.log"
    shell:
        """
        Rscript Scripts/merge2excel.R {output} {input.csvs} > {log} 2>&1
        """


# Rule for GSEA files (uses a filtering function to isolate each subfolder's CSVs)
rule merge_gsea_to_excel:
    input:
        csvs = lambda wildcards: expand(
            "Results/DESeq_SPT6/GSEA/{set}/{sample}.csv",
            set=wildcards.gsea_set,
            sample=[s for d, s in zip(GSEA_SETS, GSEA_SAMPLES) if d == wildcards.gsea_set]
        )
    output:
        "Results/DESeq_SPT6/GSEA/{gsea_set}_summary.xlsx"
    log:
        "logs/gsea_{gsea_set}_merge.log"
    shell:
        """
        Rscript Scripts/merge2excel.R {output} {input.csvs} > {log} 2>&1
        """
