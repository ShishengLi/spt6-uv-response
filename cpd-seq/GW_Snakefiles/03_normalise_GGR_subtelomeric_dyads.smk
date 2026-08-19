# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/normCounts_by_subtelNuc.smk
# ---------------------------------------------------------------
# snakemake -j 4 -k -s GW_Snakefiles/normCounts_by_subtelNuc.smk --rerun-incomplete --retries 3
import pandas as pd

meta = pd.read_csv("sample_info.csv")
meta.columns = meta.columns.str.strip() 
meta = meta.apply(lambda c: c.str.strip() if c.dtype == "object" else c) 

# Extracted SAMPLES filter excluding genotypes containing "rad16"
SAMPLES = sorted(meta.loc[
    (meta["type"] == "GW") & 
    (meta["timepoint"] != "U") & 
    (~meta["genotype"].str.contains("rad16", na=False)), 
    "sample"
].dropna().unique())

rule all:
    input:
        expand("GW/subtelNucNormedCounts/{sample}_CPD.tsv", sample=SAMPLES),
        expand("GW/subtelNucNormedCounts/{sample}_nonCPD.tsv", sample=SAMPLES)

rule norm_subtelNuc:
    input:
        sam = "GW/bam2count/{sample}.tsv",
        bin = "genome/Nucleosomes/STDbins/nucSTDbins",
        cpd = "genome/GW_sites/GW_CPDs.tsv",
        noncpd = "genome/GW_sites/GW_nonCPDs.tsv"
    output:
        cpd = "GW/subtelNucNormedCounts/{sample}_CPD.tsv",
        noncpd = "GW/subtelNucNormedCounts/{sample}_nonCPD.tsv"
    params:
        dyad_score = 0,
        bin_start = -20,
        bin_end = 40,
        norm_to = 5,
        bkg_frac = 0.9
    log:
        "logs/norm_subtelNuc/{sample}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/normCounts_by_subtelNuc.R \
        {input.sam} {input.bin} {input.cpd} {input.noncpd} \
        {params.dyad_score} {params.bin_start} {params.bin_end} {params.norm_to} {params.bkg_frac} \
        {output.cpd} {output.noncpd} > {log} 2>&1
        """
