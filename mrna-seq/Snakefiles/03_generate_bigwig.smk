# snakemake -j 8 -s Snakefiles/generate_bw.smk --rerun-incomplete

# ---------------------------------------------------------------------------
# CHANGES vs the original (marked "FIX:" / "GEO:" inline)
#   FIX: chrom_sizes path was genome/sacCer3.chrom.sizes, which does not exist.
#        The real file is genome/Refs/saccer3.chrom.sizes — different directory
#        AND different capitalisation, so the original fails on a case-sensitive
#        filesystem even after the directory is corrected.
#   GEO: the gzipped bedGraph is now a kept output rather than a temp file.
#        bedGraphToBigWig builds it anyway, so retaining it costs one gzip and
#        about the same disk as the bigWig (2.8 MB vs 2.96 MB for N_01_plus),
#        and it lets the deposit switch format without recomputing anything.
#        This mirrors the two GW-CPD-seq track Snakefiles.
#   GEO: per-library 3'-end totals are written out, so the RPM tracks are
#        reversible to integer per-site counts: count = round(|RPM| * total/1e6).
#        Values are printed at 8 significant figures to make that exact.
#   NOTE: rule average_stranded_bw calls bigwigAverage, which is deepTools and
#        exists only from deepTools 3.5.2 onward. deepTools is absent from
#        environment/environment.yml in the code deposit — add
#        "- deeptools>=3.5.2" or this rule cannot run.
# ---------------------------------------------------------------------------

import pandas as pd

METADATA_FILE = "Samples_spt6.csv"
raw_df = pd.read_csv(METADATA_FILE)

# Dynamically extract sample list and conditions
SAMPLES = list(raw_df["sample"].unique())
STRAINS = list(raw_df["strain"].unique())
TIMEPOINTS = list(raw_df["timepoint"].unique())
STRANDS = ["plus", "minus"]

CHROM_SIZES = "genome/Refs/saccer3.chrom.sizes"      # FIX: was genome/sacCer3.chrom.sizes


def get_raw_bws(wildcards):
    matched_samples = raw_df[
        (raw_df["strain"] == wildcards.strain) &
        (raw_df["timepoint"] == wildcards.timepoint)
    ]["sample"].tolist()
    return [f"Results/bw/{sample}_{wildcards.strand}.bw" for sample in matched_samples]


rule all:
    input:
        expand("Results/bw/{sample}_plus.bw", sample=SAMPLES),
        expand("Results/bw/{sample}_minus.bw", sample=SAMPLES),
        expand("Results/bedGraph/{sample}_{strand}.bedGraph.gz",
               sample=SAMPLES, strand=STRANDS),
        "Results/bw/3prime_end_library_totals.tsv",
        expand("Results/bw_average/{strain}_{timepoint}_{strand}_avg.bw",
               strain=STRAINS, timepoint=TIMEPOINTS, strand=STRANDS)


rule tsv_to_stranded_bigwig:
    """Splits the 3'-end count TSV by strand and creates forward/reverse bigWig files"""
    input:
        tsv="Results/raw_count/{sample}.tsv",
        chrom_sizes=CHROM_SIZES
    output:
        plus_bw="Results/bw/{sample}_plus.bw",
        minus_bw="Results/bw/{sample}_minus.bw",
        plus_bg="Results/bedGraph/{sample}_plus.bedGraph.gz",     # GEO: kept, not temp
        minus_bg="Results/bedGraph/{sample}_minus.bedGraph.gz",
        total="Results/bw/totals/{sample}.txt"
    threads: 4
    log:
        "logs/tsv2bw/{sample}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output.plus_bw})" "$(dirname {output.plus_bg})" \
                 "$(dirname {output.total})" "$(dirname {log})"
        tmpdir=$(mktemp -d)
        trap 'rm -rf "$tmpdir"' EXIT

        # 1. Total library score, summed over BOTH strands
        total_counts=$(awk '{{sum += $4}} END {{printf "%d", sum + 0}}' {input.tsv})
        if [ "$total_counts" -le 0 ]; then
            echo "{wildcards.sample}: no 3'-end counts" >&2
            exit 1
        fi

        echo "Sample {wildcards.sample} Total 3'-end Counts: $total_counts" > {log}
        printf "%s\t%s\t%.12g\n" "{wildcards.sample}" "$total_counts" \
            "$(awk -v t=$total_counts 'BEGIN {{printf "%.12g", 1000000 / t}}')" > {output.total}

        # 2/3. Split by strand, RPM-normalise. Minus-strand values are written
        #      negative — the display convention this pipeline has always used.
        #      %.8g rather than awk's default %.6g so that
        #      round(|RPM| * total / 1e6) recovers the integer count exactly.
        awk -v OFS="\t" -v total="$total_counts" \
            '$5 == "+" {{ printf "%s\t%d\t%d\t%.8g\n", $1, $2 - 1, $3, ($4 * 1000000) / total }}' \
            {input.tsv} \
        | LC_ALL=C sort --parallel={threads} -T "$tmpdir" -k1,1 -k2,2n \
        > "$tmpdir/plus.bedgraph"

        awk -v OFS="\t" -v total="$total_counts" \
            '$5 == "-" {{ printf "%s\t%d\t%d\t%.8g\n", $1, $2 - 1, $3, (-$4 * 1000000) / total }}' \
            {input.tsv} \
        | LC_ALL=C sort --parallel={threads} -T "$tmpdir" -k1,1 -k2,2n \
        > "$tmpdir/minus.bedgraph"

        # 4. Convert to BigWig, then keep the bedGraph too
        bedGraphToBigWig "$tmpdir/plus.bedgraph"  {input.chrom_sizes} {output.plus_bw}
        bedGraphToBigWig "$tmpdir/minus.bedgraph" {input.chrom_sizes} {output.minus_bw}

        gzip -c "$tmpdir/plus.bedgraph"  > {output.plus_bg}
        gzip -c "$tmpdir/minus.bedgraph" > {output.minus_bg}
        """


rule library_totals:
    """One table making the RPM tracks reversible: count = round(|RPM| * total / 1e6)."""
    input:
        expand("Results/bw/totals/{sample}.txt", sample=SAMPLES)
    output:
        "Results/bw/3prime_end_library_totals.tsv"
    shell:
        r"""
        printf "library\ttotal_3prime_end_counts_both_strands\tRPM_scale_factor\n" > {output}
        cat {input} >> {output}
        """


rule average_stranded_bw:
    # Requires deepTools >= 3.5.2 (bigwigAverage does not exist in 3.5.1).
    # These averaged tracks are a display convenience and are NOT deposited to
    # GEO — GEO wants per-sample processed data.
    input:
        bws=get_raw_bws
    output:
        avg_bw="Results/bw_average/{strain}_{timepoint}_{strand}_avg.bw"
    threads: 4
    log:
        "logs/bw_average/{strain}_{timepoint}_{strand}.log"
    shell:
        r"""
        mkdir -p "$(dirname {output.avg_bw})" "$(dirname {log})"
        bigwigAverage -b {input.bws} -o {output.avg_bw} --binSize 1 \
            -p {threads} > {log} 2>&1
        """
#end
