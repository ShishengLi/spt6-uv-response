# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/plots_volcano.smk
# ---------------------------------------------------------------
# snakemake -j 8  -p -r -k -s Snakefiles/plots_volcano.smk

wildcards = glob_wildcards("Results/DESeq_SPT6/Wald/{comp}.csv")
COMP = wildcards.comp

MUTANTS = ["spt6_hhh", "spt6_tsh2"]

rule all:
    input:
        expand("Results/DESeq_SPT6/volcano/LFC_padj/{comp}.png", comp=COMP),
        expand("Results/DESeq_SPT6/volcano/LFC_gene_length/{comp}.csv", comp=COMP),
        expand("Results/DESeq_SPT6/volcano/LFC_gene_length/{comp}.png", comp=COMP),
        expand("Results/DESeq_SPT6/volcano/LFC_gene_tx/{comp}.csv", comp=COMP),
        expand("Results/DESeq_SPT6/volcano/LFC_gene_tx/{comp}.png", comp=COMP)

rule volcano_LFC_padj:
    input:
        csv = "Results/DESeq_SPT6/Wald/{comp}.csv"
    output:
        "Results/DESeq_SPT6/volcano/LFC_padj/{comp}.png"
    params:
        comp = "{comp}"
    shell:
        "mkdir -p Results/DESeq_SPT6/volcano/LFC_padj && "
        "Rscript Scripts/volcano_LFC_padj.R {input.csv} {params.comp} {output}"

rule volcano_LFC_gene_length_tx:
    input:
        csv = "Results/DESeq_SPT6/Wald/{comp}.csv",
        gene = "genome/Compiled_gene_range/sigTSS_TTS_amend2_tx_PROseq.csv"
    output:
        length_csv = "Results/DESeq_SPT6/volcano/LFC_gene_length/{comp}.csv",
        length = "Results/DESeq_SPT6/volcano/LFC_gene_length/{comp}.png",
        tx_csv = "Results/DESeq_SPT6/volcano/LFC_gene_tx/{comp}.csv",
        tx = "Results/DESeq_SPT6/volcano/LFC_gene_tx/{comp}.png"
    params:
        comp = "{comp}"
    shell:
        "mkdir -p Results/DESeq_SPT6/volcano/LFC_gene_length Results/DESeq_SPT6/volcano/LFC_gene_tx && "
        "Rscript Scripts/volcano_GeneLengthTx.R {input.csv} {input.gene} {params.comp} {output.length_csv} {output.length} {output.tx_csv} {output.tx}"

#end
