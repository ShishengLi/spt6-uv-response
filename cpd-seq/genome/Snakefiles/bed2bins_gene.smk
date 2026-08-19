# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Snakefiles/bed2bins_gene.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s Snakefiles/bed2bins_gene.smk --rerun-incomplete

rule all:
    input:
        "Compiled_gene_range/bins/gene_UpDown200_bins",
        "Compiled_gene_range/bins/TSS_200up_600down_bins",
        "Compiled_gene_range/sigTSS_TTS_amend2_tx_PROseq_top1000.bed",
        "Compiled_gene_range/STDbins/topGeneSTDbins"

rule gene_UpDown_200:
    input:
        "Compiled_gene_range/gene_UpDown200.bed"
    output:
        "Compiled_gene_range/bins/gene_UpDown200_bins"
    params:
        head = 200,
        tail = 200,
        h_bin_w = 50,
        t_bin_w = 50,
        body_bins = 20
    log:
        "logs/binning/gene_UpDown_200.log"
    shell:
        """
        Rscript Scripts/bed2bin_HeadBodyTail_genes.R \
            {input} {params.head} {params.tail} {params.h_bin_w} {params.t_bin_w} {params.body_bins} {output} > {log} 2>&1
        """

rule TSS_200up_600down:
    input:
        "Compiled_gene_range/TSS_200up_600down.bed"
    output:
        "Compiled_gene_range/bins/TSS_200up_600down_bins"
    params:
        head_size = 200
    log:
        "logs/binning/TSS_200up_600down.log"
    shell:
        """
        Rscript Scripts/bed2bin_nt_HeadBody_genes.R \
            {input} {output} {params.head_size} > {log} 2>&1
        """

rule topGeneSTD:
    input:
        "Compiled_gene_range/TSS_200up_600down.bed"
    output:
        top_bed = "Compiled_gene_range/sigTSS_TTS_amend2_tx_PROseq_top1000.bed",
        bin     = "Compiled_gene_range/STDbins/topGeneSTDbins"
    log:
        "logs/binning/topGeneSTD.log"
    shell:
        """
        Rscript Scripts/bed2STDbin_topGeneNTS.R \
            {input} {output.top_bed} {output.bin} > {log} 2>&1
        """

