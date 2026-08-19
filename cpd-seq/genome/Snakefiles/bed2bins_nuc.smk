# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Snakefiles/bed2bins_nuc.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s Snakefiles/bed2bins_nuc.smk --rerun-incomplete

rule all:
    input:
        "Nucleosomes/bins/dyad_gene_annotated_UpDown90_bins",
        "Nucleosomes/STDbins/nucSTDbins"

rule nuc_bin_strandAware:
    input:
        "Nucleosomes/dyad_gene_annotated_UpDown90.bed"
    output:
        "Nucleosomes/bins/dyad_gene_annotated_UpDown90_bins"
    log:
        "logs/nuc_bin_strandAware.log"
    shell:
        """
        Rscript Scripts/bed2bin_nt_centered_strandAware_nuc.R {input} {output} > {log} 2>&1
        """

rule nuc_bin_in_subtel:
    input:
        "Nucleosomes/dyad_in_silentSubtelCore_UpDown90.bed"
    output:
        "Nucleosomes/STDbins/nucSTDbins"
    log:
        "logs/nuc_bin_in_subtel.log"
    shell:
        """
        Rscript Scripts/bed2STDbins_subtelNuc.R {input} {output} > {log} 2>&1
        """
