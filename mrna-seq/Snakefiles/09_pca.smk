# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/plots_pca.smk
# ---------------------------------------------------------------
# snakemake -j 8  -p -r -k -s Snakefiles/plots_pca.smk

TOP_VAR = [500, 1000]

rule all:
    input:
        expand("Results/DESeq_SPT6/PCA/PCA_{top}_variables.tsv", top=TOP_VAR),
        expand("Results/DESeq_SPT6/PCA/PCA_{top}_variables.png", top=TOP_VAR)
        
rule plot_pca:
    input:
        counts = "Results/DESeq_SPT6/normalized_counts.tsv",
        meta = "Samples_spt6.csv"
    output:
        tsv="Results/DESeq_SPT6/PCA/PCA_{top}_variables.tsv",
        png="Results/DESeq_SPT6/PCA/PCA_{top}_variables.png"
    params:
        var = "{top}"
    log:
        "logs/plot_pca_{top}.log"
    shell:
        "Rscript Scripts/plot_pca.R {input.counts} {input.meta} {output.tsv} {output.png} {params.var} > {log} 2>&1"
#end
