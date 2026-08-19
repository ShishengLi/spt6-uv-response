# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/termin_counts.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s Snakefiles/termin_counts.smk --rerun-incomplete

# Extract sample names from FASTQ files
wildcards = glob_wildcards("trimmed_fastq/{sample}_1.fq.gz")
SAMPLES = wildcards.sample

rule all:
    input:
        expand("Results/bam/{sample}.bam", sample=SAMPLES),
        expand("Results/bam/{sample}.bam.bai", sample=SAMPLES),
        expand("Results/bam/{sample}.flagstat", sample=SAMPLES),
        expand("Results/raw_count/{sample}.tsv", sample=SAMPLES)

rule bowtie2:
    input:
        "trimmed_fastq/{sample}_1.fq.gz"
    output:
        "Results/bam/{sample}.bam"
    threads: 8
    log:
        "logs/bowtie2/{sample}.log"
    shell:
        r"""
        set -euo pipefail
        bowtie2 -p {threads} --very-sensitive --no-unal \
            -x genome/Bowtie2_sacCer3_index/sacCer3_index {input} 2> {log} \
        | samtools view -h -F 0x800 - \
        | samtools view -b - \
        | samtools sort -@ {threads} -o {output}
        """

rule bam_indexer:
    input:
        "Results/bam/{sample}.bam"
    output:
        bai="Results/bam/{sample}.bam.bai",
        flagstat="Results/bam/{sample}.flagstat"
    shell:
        """
        samtools flagstat {input} > {output.flagstat} &&
        samtools index {input}
        """

rule bamToBed:
    input:
        "Results/bam/{sample}.bam"
    output:
        "Results/raw_count/{sample}.tsv"
    threads: 4
    shell:
        r"""
        set -euo pipefail
        tmpdir=$(mktemp -d)
        trap 'rm -rf "$tmpdir"' EXIT

        bamToBed -i {input} \
        | awk 'BEGIN {{OFS = "\t"}} 
               {{
                   if ($6 == "+") {{
                       print $1, $3, $3, "1", $6;
                   }} else if ($6 == "-" && $2 > 0) {{
                       print $1, $2, $2, "1", $6;
                   }}
               }}' \
        | LC_ALL=C sort --parallel={threads} -T "$tmpdir" -k1,1 -k2,2n \
        | bedtools groupby -g 1,2,3,5 -c 4 -o sum \
        | awk 'BEGIN {{OFS="\t"}} {{print $1, $2, $3, $5, $4}}' \
        > {output}
        """
#end
