# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/fastq_trim.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s Snakefiles/fastq_trim.smk --rerun-incomplete

from snakemake.io import glob_wildcards

SAMPLES, PREFIXES = glob_wildcards("fastq/{sample}/{prefix}_1.fq.gz")

# Map each sample name to its full file prefix
SAMPLE_TO_PREFIX = dict(zip(SAMPLES, PREFIXES))

rule all:
    input:
        expand("trimmed_fastq/{sample}_1.fq.gz", sample=SAMPLES)

rule cutadapt:
    input:
        # Use lambda functions to look up the prefix for the requested {sample}
        lambda wildcards: f"fastq/{wildcards.sample}/{SAMPLE_TO_PREFIX[wildcards.sample]}_1.fq.gz"
    output:
        "trimmed_fastq/{sample}_1.fq.gz"
    threads: 8
    log:
        "logs/cutadapt/{sample}_1.log" 
    shell:
        # Use {threads} instead of hardcoded 10
        """
        cutadapt -j {threads} -u 18 -a "A{{20}}" -g ACACGACGCTCTTCCGATCT \
            -q 20 -m 15 -o {output} {input} 2> {log}
        """
#end
