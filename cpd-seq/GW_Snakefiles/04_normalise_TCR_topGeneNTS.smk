# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/normCounts_by_topGeneNTS.smk
# ---------------------------------------------------------------
# snakemake -j 4 -k -s GW_Snakefiles/normCounts_by_topGeneNTS.smk --rerun-incomplete --retries 3
import pandas as pd

meta = pd.read_csv("sample_info.csv")
meta.columns = meta.columns.str.strip() 
meta = meta.apply(lambda c: c.str.strip() if c.dtype == "object" else c) 

# Extracted SAMPLES filter based on your updated rad16 regex criteria
SAMPLES = sorted(meta.loc[
    (meta["type"] == "GW") & 
    (meta["timepoint"] != "U") & 
    meta["genotype"].str.contains(r"^rad16.*", na=False), 
    "sample"
].dropna().unique())

rule all:
    input:
        expand("GW/topGeneNTSnormedCounts/{sample}_CPD.tsv", sample=SAMPLES),
        expand("GW/topGeneNTSnormedCounts/{sample}_nonCPD.tsv", sample=SAMPLES)

rule norm_topNTS:
    input:
        sam = "GW/bam2count/{sample}.tsv",
        bin = "genome/Compiled_gene_range/STDbins/topGeneSTDbins",
        cpd = "genome/GW_sites/GW_CPDs.tsv",
        noncpd = "genome/GW_sites/GW_nonCPDs.tsv"
    output:
        cpd = "GW/topGeneNTSnormedCounts/{sample}_CPD.tsv",
        noncpd = "GW/topGeneNTSnormedCounts/{sample}_nonCPD.tsv"
    params:
        norm_to = 4,
        bkg_frac = 0.9
    log:
        "logs/norm_topNTS/{sample}_.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/normCounts_by_topGeneNTS.R \
        {input.sam} {input.bin} {input.cpd} {input.noncpd} \
        {params.norm_to} {params.bkg_frac} {output.cpd} {output.noncpd} > {log} 2>&1
        """
