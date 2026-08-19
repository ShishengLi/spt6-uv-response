# snakemake -j 8 -p -r -k -s GW_Snakefiles/GW_normed_tracks.smk --rerun-incomplete
#
# GEO: builds the deposited branch-normalised CPD tracks.
#
# Run after normCounts_by_topGeneNTS.smk and normCounts_by_subtelNuc.smk. It only
# reformats their outputs — no numbers change.
#
#   TCR branch (topGeneNTS): rad16, rad16 spt6-hhh, rad16 rad26, rad16 rad26 spt6-hhh
#   GGR branch (subtelNuc):  wild type, spt6-hhh
#
# The six unirradiated libraries (timepoint == "U") are absent from both branches
# and therefore from this Snakefile, exactly as in the two normCounts Snakefiles:
# with no UV there is no CPD induction, the net CPD signal in the normalisation
# window sits at background, and the scaling factor — a fixed target level divided
# by that signal — is undefined. Their CPM tracks come from GW_counts_end2end.smk.
#
# Input columns:  chr  start  raw_score  score  strand   (start is 1-based)
# The deposited value is `score`, the normalised one. bedGraph is 0-based
# half-open, so each site becomes [start-1, start).
#
# Both bedGraph.gz and bigWig are produced. bedGraphToBigWig needs the bedGraph
# anyway, so keeping it costs one gzip and leaves the deposit free to use either.

import pandas as pd

meta = pd.read_csv("sample_info.csv", dtype=str)
meta.columns = meta.columns.str.strip()
meta = meta.apply(lambda c: c.str.strip() if c.dtype == "object" else c)

_gw = (meta["type"] == "GW") & (meta["timepoint"] != "U")

TCR_SAMPLES = sorted(meta.loc[
    _gw & meta["genotype"].str.contains(r"^rad16.*", na=False), "sample"
].dropna().unique())

GGR_SAMPLES = sorted(meta.loc[
    _gw & (~meta["genotype"].str.contains("rad16", na=False)), "sample"
].dropna().unique())

BRANCH = {s: ("TCR", "topGeneNTSnormedCounts") for s in TCR_SAMPLES}
BRANCH.update({s: ("GGR", "subtelNucNormedCounts") for s in GGR_SAMPLES})

KINDS = ["CPD", "nonCPD"]
STRANDS = ["plus", "minus"]
CHROM_SIZES = "genome/Refs/saccer3.chrom.sizes"


def _targets(ext, subdir):
    return [f"GW/{subdir}/{s}_{k}_norm{BRANCH[s][0]}_{st}.{ext}"
            for s in BRANCH for k in KINDS for st in STRANDS]


rule all:
    input:
        _targets("bedGraph.gz", "bedGraph"),
        _targets("bw", "bw")


def _src(wildcards):
    tag, subdir = BRANCH[wildcards.sample]
    if wildcards.branch != tag:
        raise ValueError(
            f"{wildcards.sample} is normalised on the {tag} branch, not {wildcards.branch}")
    return f"GW/{subdir}/{wildcards.sample}_{wildcards.kind}.tsv"


rule normed_tracks:
    input:
        tsv = _src,
        sizes = CHROM_SIZES
    output:
        bg_plus  = "GW/bedGraph/{sample}_{kind}_norm{branch}_plus.bedGraph.gz",
        bg_minus = "GW/bedGraph/{sample}_{kind}_norm{branch}_minus.bedGraph.gz",
        bw_plus  = "GW/bw/{sample}_{kind}_norm{branch}_plus.bw",
        bw_minus = "GW/bw/{sample}_{kind}_norm{branch}_minus.bw"
    wildcard_constraints:
        kind = "CPD|nonCPD",
        branch = "TCR|GGR"
    threads: 4
    log:
        "logs/normed_tracks/{sample}_{kind}_norm{branch}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output.bg_plus})" "$(dirname {output.bw_plus})" \
                 "$(dirname {log})"
        tmpdir=$(mktemp -d)
        trap 'rm -rf "$tmpdir"' EXIT

        for strand in plus minus; do
            if [ "$strand" = "plus" ]; then sym="+"; else sym="-"; fi
            awk -v OFS="\t" -v sym="$sym" '
                NR == FNR {{ len[$1] = $2 + 0; next }}
                FNR > 1 && $5 == sym && $2 >= 1 && $2 <= len[$1] {{
                    printf "%s\t%d\t%d\t%.8g\n", $1, $2 - 1, $2, $4
                }}' {input.sizes} {input.tsv} \
            | LC_ALL=C sort --parallel={threads} -T "$tmpdir" -k1,1 -k2,2n \
            > "$tmpdir/$strand.bedGraph"
        done

        wc -l "$tmpdir/plus.bedGraph" "$tmpdir/minus.bedGraph" > {log}

        bedGraphToBigWig "$tmpdir/plus.bedGraph"  {input.sizes} {output.bw_plus}
        bedGraphToBigWig "$tmpdir/minus.bedGraph" {input.sizes} {output.bw_minus}

        gzip -c "$tmpdir/plus.bedGraph"  > {output.bg_plus}
        gzip -c "$tmpdir/minus.bedGraph" > {output.bg_minus}
        """
#end
