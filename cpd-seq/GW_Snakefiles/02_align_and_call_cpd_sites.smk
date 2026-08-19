# snakemake -j 8 -p -r -k -s GW_Snakefiles/GW_counts_end2end.smk --rerun-incomplete

#When Bowtie2 finds a read that maps perfectly to multiple different locations (because of your -k 50 flag), it doesn't know which one is "correct." It assigns a Mapping Quality (MAPQ) of 0 or 1. To keep the reads aligned to repetitive sequences:
# The Telomeres and Subtelomeres: Specifically the Y' elements and terminal repeats.
# rDNA Clusters: The massive tandem repeats on Chromosome XII.
# Ty Transposons:

# ---------------------------------------------------------------------------
# CHANGES vs the original (all marked "GEO:" or "FIX:" inline)
#   FIX: rule all no longer requests GW/mtNormedCounts/{sample}.tsv — no rule in
#        this or any other Snakefile produces it, so the workflow could not run.
#   FIX: bamToCount now drops positions past the end of a chromosome. The
#        original guarded pos > 0 (left edge) but not the right edge, so a
#        minus-strand read ending at the last base of a chromosome yielded
#        pos = chromLength + 1. Four such sites appear in B_001 alone; they are
#        invalid coordinates and make bedGraphToBigWig abort.
#   GEO: new rule cpd_tracks builds the deposited per-site tracks — CPM-
#        normalised, one file per strand, as both bedGraph.gz and bigWig.
# ---------------------------------------------------------------------------

import pandas as pd

df = pd.read_csv("sample_info.csv", dtype=str)
df.columns = df.columns.str.strip()           # trim any stray spaces in headers
df = df.apply(lambda col: col.str.strip() if col.dtype == "object" else col)

SAMPLES = sorted(df.loc[(df["type"] == "GW"), "sample"].dropna().unique())

# GEO: chromosome sizes, needed for bigWig and for the end-of-chromosome guard.
CHROM_SIZES = "genome/Refs/saccer3.chrom.sizes"

rule all:
    input:
        expand("GW/bam/{sample}.bam", sample=SAMPLES),
        expand("GW/bam/{sample}.bam.bai", sample=SAMPLES),
        expand("GW/bam2count/{sample}.tsv", sample=SAMPLES),
        # FIX: removed expand("GW/mtNormedCounts/{sample}.tsv", sample=SAMPLES)
        # GEO: deposited tracks
        expand("GW/bedGraph/{sample}_CPDsite_CPM_{strand}.bedGraph.gz",
               sample=SAMPLES, strand=["plus", "minus"]),
        expand("GW/bw/{sample}_CPDsite_CPM_{strand}.bw",
               sample=SAMPLES, strand=["plus", "minus"]),
        "GW/bw/CPDsite_library_totals.tsv"

rule bowtie2_random_assign:
    input:
        r1 = "fastq_trimmed_50nt/{sample}_1.fq.gz",
        r2 = "fastq_trimmed_50nt/{sample}_2.fq.gz"
    output:
        bam = "GW/bam/{sample}.bam",
        log = "GW/log/{sample}.bowtie2.log",
        bai = "GW/bam/{sample}.bam.bai"
    threads: 4
    shell:
        r"""
        mkdir -p "$(dirname {output.bam})" "$(dirname {output.log})"

        # Bowtie2 default behavior (without -k or -a) reports ONE alignment.
        # Use --seed to ensure reproducibility of the "random" assignment.
        bowtie2 -p {threads} --very-sensitive --no-unal --seed 42 \
            -x genome/Bowtie2_sacCer3_index/sacCer3_index \
            -1 {input.r1} -2 {input.r2} -I 0 -X 800 2> {output.log} \
        | samtools view -h -f 2 -F 0x800 - \
        | samtools sort -@ {threads} -o {output.bam}

        samtools index {output.bam}
        """

rule bamToCount:
    input:
        bam = "GW/bam/{sample}.bam",
        sizes = CHROM_SIZES          # FIX: needed for the right-edge guard
    output:
        tsv = "GW/bam2count/{sample}.tsv"
    threads: 4
    shell:
        r"""
        # 1. Create the file and write the header first
        echo -e "chr\tstart\tscore\tstrand" > {output.tsv}

        # 2. Process the data and APPEND (>>) it to the file
        # 3. uniq -c outputs: [count] [chr] [pos] [strand]
        #
        # FIX: the CPD 5' base sits one nucleotide beyond the read's 5' end, so a
        # read flush against either end of a chromosome projects off the end.
        # The original dropped pos == 0 at the left edge; this also drops
        # pos > chromLength at the right edge. Both are non-existent positions.
        samtools view -u -f 64 {input.bam} \
        | bedtools bamtobed -i stdin \
        | awk -v OFS="\t" '
               NR == FNR {{ len[$1] = $2 + 0; next }}
               {{
                   if ($6 == "+") {{
                       strand = "-"; pos = $2;
                   }} else if ($6 == "-") {{
                       strand = "+"; pos = $3 + 1;
                   }}
                   if (pos > 0 && pos <= len[$1]) print $1, pos, strand;
               }}' {input.sizes} - \
        | LC_ALL=C sort --parallel={threads} -k1,1 -k2,2n -k3,3 \
        | uniq -c \
        | awk 'BEGIN {{OFS="\t"}} {{print $2, $3, $1, $4}}' \
        >> {output.tsv}
        """

# ---------------------------------------------------------------------------
# GEO: per-site tracks for deposition.
#
# Value = counts per million: a site's count divided by the library's total
# CPD-site count summed over BOTH strands, times 1e6. This is the only layer
# that is comparable across all 30 libraries, including the six unirradiated
# controls, which carry no branch normalisation factor (with no UV there is no
# CPD induction, so the factor is undefined).
#
# The bedGraph is not a throwaway: bedGraphToBigWig consumes it, and it is kept
# so the deposit can use either format without rerunning anything.
#
# Positions in bam2count are 1-based; bedGraph is 0-based half-open, so each
# site becomes [pos-1, pos).
# ---------------------------------------------------------------------------
rule cpd_tracks:
    input:
        tsv = "GW/bam2count/{sample}.tsv",
        sizes = CHROM_SIZES
    output:
        bg_plus  = "GW/bedGraph/{sample}_CPDsite_CPM_plus.bedGraph.gz",
        bg_minus = "GW/bedGraph/{sample}_CPDsite_CPM_minus.bedGraph.gz",
        bw_plus  = "GW/bw/{sample}_CPDsite_CPM_plus.bw",
        bw_minus = "GW/bw/{sample}_CPDsite_CPM_minus.bw",
        total    = "GW/bw/totals/{sample}.txt"
    threads: 4
    log:
        "logs/cpd_tracks/{sample}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output.bg_plus})" "$(dirname {output.bw_plus})" \
                 "$(dirname {output.total})" "$(dirname {log})"
        tmpdir=$(mktemp -d)
        trap 'rm -rf "$tmpdir"' EXIT

        # The same end-of-chromosome guard as bamToCount is applied here too, so
        # this rule also works on bam2count tables produced before that fix —
        # without it bedGraphToBigWig aborts on the handful of positions that
        # project one base past a chromosome end.
        total=$(awk 'NR == FNR {{len[$1] = $2 + 0; next}}
                     FNR > 1 && $2 >= 1 && $2 <= len[$1] {{s += $3}}
                     END {{printf "%d", s + 0}}' {input.sizes} {input.tsv})
        if [ "$total" -le 0 ]; then
            echo "{wildcards.sample}: no counts, cannot compute CPM" >&2
            exit 1
        fi
        printf "%s\t%s\t%.12g\n" "{wildcards.sample}" "$total" \
            "$(awk -v t=$total 'BEGIN {{printf "%.12g", 1000000 / t}}')" > {output.total}
        echo "{wildcards.sample}: total CPD-site counts (both strands) = $total" > {log}

        for strand in plus minus; do
            if [ "$strand" = "plus" ]; then sym="+"; else sym="-"; fi
            awk -v OFS="\t" -v t="$total" -v sym="$sym" '
                 NR == FNR {{ len[$1] = $2 + 0; next }}
                 FNR > 1 && $4 == sym && $2 >= 1 && $2 <= len[$1] {{
                     printf "%s\t%d\t%d\t%.8g\n", $1, $2 - 1, $2, $3 * 1000000 / t
                 }}' {input.sizes} {input.tsv} \
            | LC_ALL=C sort --parallel={threads} -T "$tmpdir" -k1,1 -k2,2n \
            > "$tmpdir/$strand.bedGraph"
        done

        bedGraphToBigWig "$tmpdir/plus.bedGraph"  {input.sizes} {output.bw_plus}
        bedGraphToBigWig "$tmpdir/minus.bedGraph" {input.sizes} {output.bw_minus}

        gzip -c "$tmpdir/plus.bedGraph"  > {output.bg_plus}
        gzip -c "$tmpdir/minus.bedGraph" > {output.bg_minus}
        """

rule cpd_library_totals:
    """One table making the CPM tracks reversible: count = round(CPM * total / 1e6)."""
    input:
        expand("GW/bw/totals/{sample}.txt", sample=SAMPLES)
    output:
        "GW/bw/CPDsite_library_totals.tsv"
    shell:
        r"""
        printf "library\ttotal_CPD_site_counts_both_strands\tCPM_scale_factor\n" > {output}
        cat {input} >> {output}
        """
#end
