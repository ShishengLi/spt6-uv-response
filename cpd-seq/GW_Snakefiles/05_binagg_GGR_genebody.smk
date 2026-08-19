# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/binAgg_subtelNucNormedCounts_gene_dyad.smk
# ---------------------------------------------------------------
# snakemake -j 4 -k -s GW_Snakefiles/binAgg_subtelNucNormedCounts_gene_dyad.smk --rerun-incomplete --retries 3

# Unpack wildcards safely using standard Snakemake syntax
SAMPLES, = glob_wildcards("GW/subtelNucNormedCounts/{sample}_CPD.tsv")
FEATURES, = glob_wildcards("genome/Compiled_gene_range/bins/{feature}_bins")

print("--- DEBUGGING WILDCARDS ---")
print("Found SAMPLES:", SAMPLES)
print("Found FEATURES:", FEATURES)

rule all:
    input:
        expand("GW/subtelNucNormedCounts_Bins/gene_tx3_dyad/{feature}/{sample}.tsv", feature=FEATURES, sample=SAMPLES),
        expand("GW/subtelNucNormedCounts_Bins/gene_all_dyad/{feature}/{sample}.tsv", feature=FEATURES, sample=SAMPLES)

rule gene_CPDs:
    input:
        counts  = expand("GW/subtelNucNormedCounts/{{sample}}_{cpd}.tsv", cpd=["CPD", "nonCPD"]),
        CPD     = "genome/GW_sites/GW_CPDs.tsv",
        nonCPD  = "genome/GW_sites/GW_nonCPDs.tsv",
        feat    = "genome/Compiled_gene_range/bins/{feature}_bins",
        dyad    = "genome/Nucleosomes/dyad_gene_annotated.bed"
    output:
        tx  = "GW/subtelNucNormedCounts_Bins/gene_tx3_dyad/{feature}/{sample}.tsv",
        com = "GW/subtelNucNormedCounts_Bins/gene_all_dyad/{feature}/{sample}.tsv"
    params: 
        bkg_frac = 0.9
    log:
        "logs/gene_CPDs/{feature}_{sample}.log"
    resources:
        mem_mb = 4000 
    shell:
        """
        Rscript --vanilla GW_Scripts/binAgg_StrandAware_NTS_TS_gene_dyad.R \
            {input.counts} \
            {input.CPD} \
            {input.nonCPD} \
            {input.feat} \
            {input.dyad} \
            {params.bkg_frac} \
            {output.tx} \
            {output.com} > {log} 2>&1
        """
