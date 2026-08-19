# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/heatmap.smk
# ---------------------------------------------------------------
# snakemake -j 8  -p -r -k -s Snakefiles/heatmap.smk --rerun-incomplete

TOP_VARS = [100, 150, 200, 250, 300, 350, 400, 450, 500]

rule all:
    input:
        expand("Results/DESeq_SPT6/heatmap/top{var}variables_z_score_Heatmap.png", var=TOP_VARS),
        expand("Results/DESeq_SPT6/heatmap/top{var}variables_z_score_clusters.tsv", var=TOP_VARS)

rule z_score_heatmap:
    input:
        z_score = "Results/DESeq_SPT6/var_z_score.csv"
    output:
        png = "Results/DESeq_SPT6/heatmap/top{var}variables_z_score_Heatmap.png",
        tsv = "Results/DESeq_SPT6/heatmap/top{var}variables_z_score_clusters.tsv"
    log:
        "logs/deseq/heatmap/top{var}_heatmap.log"
    shell:
        # Pass the input file, the specific wildcard, and the two output paths
        "Rscript Scripts/z_score_heatmap.R {input.z_score} {wildcards.var} {output.png} {output.tsv} > {log} 2>&1"
#end
