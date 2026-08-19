# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/fastq_trim_50nt.smk
# NOTE ADDED FOR THE DEPOSIT (not in the authors' original file):
# the output directory was 'trimmed_fastq_50nt/' in the original, but the
# next step (02_align_and_call_cpd_sites.smk) reads 'fastq_trimmed_50nt/',
# which is also the directory name present in the project tree. The two
# names have been reconciled here to 'fastq_trimmed_50nt/'.
# The project tree contains 'fastq_trimmed_50nt/', so that is the directory
# the published results were produced from. See PROVENANCE.md item A5.
# ---------------------------------------------------------------
#snakemake -j 8 -p -r -k -s GW_Snakefiles/fastq_trim_50nt.smk --rerun-incomplete

from snakemake.io import glob_wildcards

SAMPLES, PREFIXES = glob_wildcards("fastq/{sample}/{prefix}_1.fq.gz")

# Map each sample name to its full file prefix
SAMPLE_TO_PREFIX = dict(zip(SAMPLES, PREFIXES))

rule all:
    input:
        expand("fastq_trimmed_50nt/{sample}_1.fq.gz", sample=SAMPLES),
        expand("fastq_trimmed_50nt/{sample}_2.fq.gz", sample=SAMPLES)

rule cutadapt_pe:
    input:
        # Use lambda functions to look up the prefix for the requested {sample}
        r1 = lambda wildcards: f"fastq/{wildcards.sample}/{SAMPLE_TO_PREFIX[wildcards.sample]}_1.fq.gz",
        r2 = lambda wildcards: f"fastq/{wildcards.sample}/{SAMPLE_TO_PREFIX[wildcards.sample]}_2.fq.gz"
    output:
        fq1 = "fastq_trimmed_50nt/{sample}_1.fq.gz",
        fq2 = "fastq_trimmed_50nt/{sample}_2.fq.gz"
    log:
        "logs/cutadapt/{sample}.log"
    threads: 4
    shell:
        r"""
        mkdir -p "fastq_trimmed_50nt" "logs/cutadapt"
        #the lengths of R1 and R2 must be at least 20 and 15 nt, respectively
        cutadapt -j {threads} \
            -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
            -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTG \
            -q 10 \
            -m 20:15 \
            -l 50 \
            -o {output.fq1} \
            -p {output.fq2} \
            {input.r1} {input.r2} > {log} 2>&1
        """
