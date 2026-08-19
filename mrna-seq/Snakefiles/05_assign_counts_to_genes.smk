# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/feature_intersect.smk
# ---------------------------------------------------------------
# snakemake -j 8  -p -r -k -s Snakefiles/feature_intersect.smk --rerun-incomplete --retries 3

import pandas as pd
#ensure natural, rather than alphabetic, sorting of samples
from natsort import natsorted 

df = pd.read_csv("Samples_spt6.csv", dtype=str)
df.columns = df.columns.str.strip()           # trim any stray spaces in headers
df = df.apply(lambda col: col.str.strip() if col.dtype == "object" else col)

SAMPLES = natsorted(df.loc[df["group"] == "spt6", "sample"].dropna().unique())

FEATURES = ["sense_UTR", "antisense", "strand_flip"]

# Dictionary to map feature names to their specific files
FEATURE_FILES = {
    "sense_UTR": "features/3prime_UTRs_200up_50down.tsv",
    "antisense": "features/combined_gene_tx_density_PROseq_filtered_antisense.tsv",
    "strand_flip": "features/combined_gene_tx_density_PROseq_filtered_strand_flip.tsv"
}

rule all:
    input:
        expand("Results/CountInFeature/{feature}/{sample}.tsv", feature=FEATURES, sample=SAMPLES),
        expand("Results/CountInFeature/{feature}/merged.tsv", feature=FEATURES)

rule feature_intersect:
    input:
        counts = "Results/raw_count/{sample}.tsv",
        # Use a lambda to select the correct feature file based on the wildcard
        feature = lambda wildcards: FEATURE_FILES[wildcards.feature]
    output:
        "Results/CountInFeature/{feature}/{sample}.tsv"
    log:
        "logs/intersect/{feature}/{sample}.log"
    threads: 1
    shell:
        r"""
        Rscript --vanilla Scripts/feature_intersect.R \
            "{input.counts}" \
            "{input.feature}" \
            "{output}" > "{log}" 2>&1
        """

rule merge_counts:
    input:
        natsorted(expand("Results/CountInFeature/{{feature}}/{sample}.tsv", sample=SAMPLES))
    output:
        "Results/CountInFeature/{feature}/merged.tsv"
    log:
        "logs/merg_count/{feature}.log"

    shell:
        "Rscript Scripts/merge_count.R {input} {output} > {log} 2>&1"
#end


