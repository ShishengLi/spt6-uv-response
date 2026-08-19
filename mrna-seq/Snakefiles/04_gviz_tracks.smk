# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/gviz_track.smk
# ---------------------------------------------------------------
# snakemake -j 8 -p -r -k -s Snakefiles/gviz_track.smk

import pandas as pd

METADATA_FILE = "Samples_spt6.csv"
raw_df = pd.read_csv(METADATA_FILE)

# Global constants for genomic region of interest
CHROM = "chrXV"
START = "864000"
END = "878000"
Y_HEIGHT = ["41", "430"]

# Dynamically extract unique values from metadata
STRAINS = list(raw_df["strain"].unique())
TIMEPOINTS = list(raw_df["timepoint"].unique())
STRANDS = ["plus", "minus"]


rule all:
    input:
        expand(
            f"Results/gviz_track/averaged_tracks_{{strain}}_{CHROM}_{START}_{END}_{{y_height}}.png",
            strain=STRAINS,
            y_height=Y_HEIGHT
        )

rule plot_genomic_tracks:
    input:
        meta=METADATA_FILE,
        bws=expand("Results/bw_average/{{strain}}_{timepoint}_{strand}_avg.bw", timepoint=TIMEPOINTS, strand=STRANDS)
    output:
        png=f"Results/gviz_track/averaged_tracks_{{strain}}_{CHROM}_{START}_{END}_{{y_height}}.png"
    params:
        chrom=CHROM,
        start=START,
        end=END,
        strain="{strain}",
        y_height="{y_height}",
        plot_width=3.2,
        plot_height=3
    log:
        "logs/tracks/track_height_{strain}_{y_height}.log"
    shell:
        """
        Rscript --vanilla Scripts/gviz_tracks.R \
            {input.meta} \
            {output.png} \
            {params.chrom} \
            {params.start} \
            {params.end} \
            {params.strain} \
            {params.y_height} \
            {params.plot_width} \
            {params.plot_height} > {log} 2>&1
        """
#end
