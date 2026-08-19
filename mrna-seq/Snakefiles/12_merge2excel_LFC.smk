# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/merge2excel_LFC_geneLengthTx.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s Snakefiles/merge2excel_LFC_geneLengthTx.smk --rerun-incomplete

# Capture sets (directories) and samples for volcano folder
SETS, SAMPLES = glob_wildcards("Results/DESeq_SPT6/volcano/{set}/{sample}.csv")

# Get a clean, unique list of directories so each Excel file is only requested once
UNIQUE_SETS = list(set(SETS))

rule all:
    input:
        # Fixed the double quote typo and swapped SETS for UNIQUE_SETS
        expand("Results/DESeq_SPT6/volcano/{set}_summary.xlsx", set=UNIQUE_SETS)

rule merge_csv_to_excel:
    input:
        csvs = lambda wildcards: expand(
            "Results/DESeq_SPT6/volcano/{set}/{sample}.csv",
            set=wildcards.set,
            # This list comprehension maps perfectly to select only the matching samples
            sample=[s for d, s in zip(SETS, SAMPLES) if d == wildcards.set]
        )
    output:
        "Results/DESeq_SPT6/volcano/{set}_summary.xlsx"
    log:
        "logs/csv_{set}_merge.log"
    shell:
        """
        Rscript Scripts/merge2excel.R {output} {input.csvs} > {log} 2>&1
        """
