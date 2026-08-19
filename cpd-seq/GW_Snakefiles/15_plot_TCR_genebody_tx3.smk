# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/plot_topGeneNTSnormed_gene_tx3_dyad.smk
# ---------------------------------------------------------------
# snakemake -j 9 -k -s GW_Snakefiles/plot_topGeneNTSnormed_gene_tx3_dyad.smk

import pandas as pd
from snakemake.io import glob_wildcards

# -----------------------------------------------------------------------------
# 1. Feature Extraction & Categorization
# -----------------------------------------------------------------------------
wc = glob_wildcards("GW/topGeneNTSnormedCounts_Bins/gene_tx3_dyad/{feature}/{rest}")
ALL_FEATURES = sorted(set(wc.feature))

# Split into FEATURES1 (gene features) and FEATURES2 (section/dyad features)
FEATURES1 = [f for f in ALL_FEATURES if f.startswith("gene")]
FEATURES2 = [f for f in ALL_FEATURES if f not in FEATURES1]

# Safe regex expressions for wildcard_constraints
F1_REGEX = "|".join(FEATURES1) if FEATURES1 else "$a"
F2_REGEX = "|".join(FEATURES2) if FEATURES2 else "$a"

# -----------------------------------------------------------------------------
# 2. Metadata Parsing & Direct Mapping
# -----------------------------------------------------------------------------
meta = pd.read_csv("sample_info.csv")
meta = meta.apply(lambda x: x.str.strip() if x.dtype == "object" else x)

rad16_meta = meta[(meta["type"] == "GW") & (meta["genotype"].str.contains("rad16", na=False))].copy()
GENOTYPES = sorted(rad16_meta["genotype"].unique())

SAMPLE_MAP = rad16_meta.set_index(["genotype", "timepoint"])["sample"].to_dict()

def get_cpd_file(wildcards, timepoint):
    sample = SAMPLE_MAP.get((wildcards.genotype, timepoint))
    if sample:
        return f"GW/topGeneNTSnormedCounts_Bins/gene_tx3_dyad/{wildcards.feature}/{sample}.tsv"
    raise KeyError(f"Missing sample mapping for genotype '{wildcards.genotype}' at timepoint '{timepoint}'")

# -----------------------------------------------------------------------------
# 3. Rules
# -----------------------------------------------------------------------------
rule all:
    input:
        # Request outputs for FEATURES1 (gene-centric)
        expand("GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/profile/{feature}/{genotype}.png", feature=FEATURES1, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/frac_rem/{feature}/{genotype}.png", feature=FEATURES1, genotype=GENOTYPES),
        # Request outputs for FEATURES2 (dyad-centric)
        expand("GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/profile/{feature}/{genotype}_dyad.png", feature=FEATURES2, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/frac_rem/{feature}/{genotype}_dyad.png", feature=FEATURES2, genotype=GENOTYPES)

rule whole_gene_profile:
    wildcard_constraints:
        feature = F1_REGEX
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/profile/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/profile/{feature}/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to TSS (bin)",
        y_label = "CPDs/dipyrimidine",
        x_start = -4,
        x_end = 23,
        y_start = 0,
        y_end = 5,
        v_line1 = -0.5,
        v_line2 = 19.5,
        plot_width = 12,
        plot_height = 6
    log: "logs/whole_gene/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_noSmooth_profile_gene_tx3.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{params.genotype}" "{output.tsv}" "{output.png}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" \
          "{params.x_start}" "{params.x_end}" "{params.y_start}" \
          "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" > "{log}" 2>&1
        """

rule whole_gene_frac_rem:
    wildcard_constraints:
        feature = F1_REGEX
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/frac_rem/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/frac_rem/{feature}/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to TSS (bin)",
        y_label = "CPD fraction remaining",
        x_start = -4,
        x_end = 23,
        y_start = 0,
        y_end = 1.1,
        v_line1 = -0.5,
        v_line2 = 19.5,
        plot_width = 12,
        plot_height = 6
    log: "logs/whole_gene_dyad_frac_rem/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_noSmooth_frac_rem_gene_tx3.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{params.genotype}" "{output.tsv}" "{output.png}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" > "{log}" 2>&1
        """

rule section_gene_dyad_profile:
    wildcard_constraints:
        feature = F2_REGEX
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/profile/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/profile/{feature}/{genotype}_dyad.png",
        png_nd = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/profile/{feature}/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to TSS (nt)",
        y_label = "CPDs/dipyrimidine",
        x_start = -200,
        x_end = 600,
        y_start = 0,
        y_end = 5,
        v_line1 = 0,
        v_line2 = 0,
        plot_width = 12,
        plot_height = 6,
        smooth = 10
    log: "logs/section_gene/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_smooth_profile_gene_tx3_dyad.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{output.tsv}" "{output.png}" "{output.png_nd}" "{params.genotype}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" "{params.smooth}" > "{log}" 2>&1
        """

rule section_gene_dyad_frac_rem:
    wildcard_constraints:
        feature = F2_REGEX
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/frac_rem/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/frac_rem/{feature}/{genotype}_dyad.png",
        png_nd = "GW/topGeneNTSnormedCounts_Bins_plots/gene_tx3_dyad/frac_rem/{feature}/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to TSS (nt)",
        y_label = "CPD fraction remaining",
        x_start = -200,
        x_end = 600,
        y_start = 0,
        y_end = 1.1,
        v_line1 = 0,
        v_line2 = 0,
        plot_width = 12,
        plot_height = 6,
        smooth = 10
    log: "logs/section_gene_dyad_frac_rem/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_smooth_frac_rem_gene_tx3_dyad.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{output.tsv}" "{output.png}" "{output.png_nd}" "{params.genotype}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" "{params.smooth}" > "{log}" 2>&1
        """
