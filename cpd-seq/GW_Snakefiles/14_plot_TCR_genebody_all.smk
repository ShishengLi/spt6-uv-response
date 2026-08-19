# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/plot_topGeneNTSnormed_gene_all_dyad.smk
# ---------------------------------------------------------------
# snakemake -j 9 -k -s GW_Snakefiles/plot_topGeneNTSnormed_gene_all_dyad.smk --rerun-incomplete --retries 3

import pandas as pd
from snakemake.io import glob_wildcards

# -----------------------------------------------------------------------------
# Feature Extraction & Categorization
# -----------------------------------------------------------------------------
wc = glob_wildcards("GW/topGeneNTSnormedCounts_Bins/gene_all_dyad/{feature}/{rest}")
all_features = set(wc.feature)

FEATURES1 = sorted([f for f in all_features if f.startswith("gene")])
FEATURES2 = sorted([f for f in all_features if not f.startswith("gene")])

# Safe regex expressions for wildcard_constraints
REGEX_FEAT1 = "|".join(FEATURES1) if FEATURES1 else "$^"
REGEX_FEAT2 = "|".join(FEATURES2) if FEATURES2 else "$^"

# -----------------------------------------------------------------------------
# Metadata Parsing & Direct Mapping
# -----------------------------------------------------------------------------
meta = pd.read_csv("sample_info.csv")
meta = meta.apply(lambda x: x.str.strip() if x.dtype == "object" else x)

rad16_meta = meta[(meta["type"] == "GW") & (meta["genotype"].str.contains("rad16", na=False))].copy()

GENOTYPES = sorted(rad16_meta["genotype"].unique())
SAMPLE_MAP = rad16_meta.set_index(["genotype", "timepoint"])["sample"].to_dict()

def get_cpd_file(wildcards, timepoint):
    sample = SAMPLE_MAP.get((wildcards.genotype, timepoint))
    if sample:
        return f"GW/topGeneNTSnormedCounts_Bins/gene_all_dyad/{wildcards.feature}/{sample}.tsv"
    return "MISSING_SAMPLE"

# -----------------------------------------------------------------------------
# Rules
# -----------------------------------------------------------------------------
rule all:
    input:
        # Whole gene outputs (FEATURES1)
        expand(
            "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/{plot_type}/{feature}/{genotype}.png",
            plot_type=["profile", "frac_rem"],
            feature=FEATURES1,
            genotype=GENOTYPES
        ),
        # Section dyad outputs (FEATURES2)
        expand(
            "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/{plot_type}/{feature}/{genotype}{suffix}.png",
            plot_type=["profile", "frac_rem"],
            feature=FEATURES2,
            genotype=GENOTYPES,
            suffix=["", "_dyad"]
        )

rule whole_gene_profile:
    wildcard_constraints:
        feature = REGEX_FEAT1
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/profile/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/profile/{feature}/{genotype}.png"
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
        plot_width = 6,
        plot_height = 6
    log: "logs/whole_gene/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_noSmooth_profile_gene_all.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{params.genotype}" "{output.tsv}" "{output.png}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" > "{log}" 2>&1
        """

rule whole_gene_frac_rem:
    wildcard_constraints:
        feature = REGEX_FEAT1
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/frac_rem/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/frac_rem/{feature}/{genotype}.png"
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
        plot_width = 6,
        plot_height = 6
    log: "logs/whole_gene_dyad_frac_rem/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_noSmooth_frac_rem_gene_all.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{params.genotype}" "{output.tsv}" "{output.png}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" > "{log}" 2>&1
        """

rule section_gene_dyad_profile:
    wildcard_constraints:
        feature = REGEX_FEAT2
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/profile/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/profile/{feature}/{genotype}_dyad.png",
        png_nd = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/profile/{feature}/{genotype}.png"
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
        plot_width = 6,
        plot_height = 6,
        smooth = 10
    log: "logs/section_gene/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_smooth_profile_gene_all_dyad.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{params.genotype}" "{output.tsv}" "{output.png}" "{output.png_nd}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" "{params.x_start}" \
          "{params.x_end}" "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" "{params.smooth}" > "{log}" 2>&1
        """

rule section_gene_dyad_frac_rem:
    wildcard_constraints:
        feature = REGEX_FEAT2
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/frac_rem/{feature}/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/frac_rem/{feature}/{genotype}_dyad.png",
        png_nd = "GW/topGeneNTSnormedCounts_Bins_plots/gene_all_dyad/frac_rem/{feature}/{genotype}.png"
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
        plot_width = 6,
        plot_height = 6,
        smooth = 10
    log: "logs/section_gene_dyad_frac_rem/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_smooth_frac_rem_gene_all_dyad.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{params.genotype}" "{output.tsv}" "{output.png}" "{output.png_nd}" \
          "{params.title}" "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" "{params.smooth}" > "{log}" 2>&1
        """
