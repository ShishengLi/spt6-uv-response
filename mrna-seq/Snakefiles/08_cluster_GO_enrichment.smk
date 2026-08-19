# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/plots_z-scoreGO.smk
# ---------------------------------------------------------------
# snakemake -j 8  -p -r -k -s Snakefiles/plots_z-scoreGO.smk

import pandas as pd
from natsort import natsorted

TOP_VARS = [100, 150, 200, 250, 300, 350, 400, 450, 500]
z_score_CLUSTERS = [1, 2] 

rule all:
    input:
        expand("Results/DESeq_SPT6/heatmap/z_scoreGO/top{var}variable_cluster_{cluster}.csv", var=TOP_VARS, cluster=z_score_CLUSTERS),
        expand("Results/DESeq_SPT6/heatmap/z_scoreGO/top{var}variable_cluster_{cluster}.png", var=TOP_VARS, cluster=z_score_CLUSTERS)
        

rule go_z_score:
    input:
        z_score = "Results/DESeq_SPT6/heatmap/top{var}variables_z_score_clusters.tsv"
    output:
        csv = "Results/DESeq_SPT6/heatmap/z_scoreGO/top{var}variable_cluster_{cluster}.csv",
        png = "Results/DESeq_SPT6/heatmap/z_scoreGO/top{var}variable_cluster_{cluster}.png"
    params:
        title = "GO enrichment Cluster"
    log:
        "logs/deseq/top{var}variable_cluster_{cluster}.log"
    shell:
        """
        Rscript Scripts/go_enrichment_z_score.R {input.z_score} {wildcards.var} {wildcards.cluster} {output.csv} {output.png} "{params.title}" > {log} 2>&1
        """
#end
