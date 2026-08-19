# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/plot_topGeneNTSnormed_nuc_tx_all.smk
# ---------------------------------------------------------------
# snakemake -j 9 -k -s GW_Snakefiles/plot_topGeneNTSnormed_nuc_tx_all.smk

import pandas as pd
from snakemake.io import glob_wildcards

# -----------------------------------------------------------------------------
# 1. Feature Discovery
# -----------------------------------------------------------------------------
wc = glob_wildcards("GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/{feature}/{rest}")
FEATURES = sorted(set(wc.feature))

# -----------------------------------------------------------------------------
# 2. Metadata Filtering & Lookup Map
# -----------------------------------------------------------------------------
meta = pd.read_csv("sample_info.csv")
meta = meta.apply(lambda x: x.str.strip() if x.dtype == "object" else x)

rad16_meta = meta[(meta["type"] == "GW") & (meta["genotype"].str.contains("rad16", na=False))].copy()
GENOTYPES = sorted(rad16_meta["genotype"].unique())

SAMPLE_MAP = rad16_meta.set_index(["genotype", "timepoint"])["sample"].to_dict()

def get_cpd_file(wildcards, timepoint):
    sample = SAMPLE_MAP.get((wildcards.genotype, timepoint))
    if sample:
        return f"GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/{wildcards.feature}/{sample}.tsv"
    raise KeyError(f"Missing sample mapping for genotype '{wildcards.genotype}' at timepoint '{timepoint}'")

# -----------------------------------------------------------------------------
# 3. Execution Rules
# -----------------------------------------------------------------------------
rule all:
    input:
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_noSmooth/{genotype}.tsv", feature=FEATURES, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_noSmooth/{genotype}.png", feature=FEATURES, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_noSmooth/{genotype}.tsv", feature=FEATURES, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_noSmooth/{genotype}.png", feature=FEATURES, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_smooth/{genotype}.tsv", feature=FEATURES, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_smooth/{genotype}.png", feature=FEATURES, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_smooth/{genotype}.tsv", feature=FEATURES, genotype=GENOTYPES),
        expand("GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_smooth/{genotype}.png", feature=FEATURES, genotype=GENOTYPES)


rule nuc_profile_noSmooth:
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_noSmooth/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_noSmooth/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to dyad (nt)",
        y_label = "CPDs/dipyrimidine",
        x_start = -90,
        x_end = 90,
        y_start = 0,
        y_end = 5,
        v_line1 = 0,
        v_line2 = 0,
        plot_width = 6,
        plot_height = 6,
        load_adj = 1.1
    log: "logs/nuc_profile_noSmooth/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_noSmooth_profile_nuc_tx_all.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{output.tsv}" "{output.png}" "{params.genotype}" "{params.title}" \
          "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" "{params.load_adj}" > "{log}" 2>&1
        """

rule nuc_frac_rem_noSmooth:
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_noSmooth/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_noSmooth/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to dyad (nt)",
        y_label = "CPD fraction remaining",
        x_start = -90,
        x_end = 90,
        y_start = 0,
        y_end = 1.1,
        v_line1 = 0,
        v_line2 = 0,
        plot_width = 6,
        plot_height = 6
    log: "logs/nuc_frac_rem_noSmooth/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_noSmooth_frac_rem_nuc_tx_all.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{output.tsv}" "{output.png}" "{params.genotype}" "{params.title}" \
          "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" > "{log}" 2>&1
        """

rule nuc_profile_Smooth:
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_smooth/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/profile_smooth/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to dyad (nt)",
        y_label = "CPDs/dipyrimidine",
        x_start = -90,
        x_end = 90,
        y_start = 0,
        y_end = 5,
        v_line1 = 0,
        v_line2 = 0,
        plot_width = 6,
        plot_height = 6,
        smooth = 4,
        load_adj = 1.1
    log: "logs/nuc_profile_Smooth/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_smooth_profile_nuc_tx_all.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{output.tsv}" "{output.png}" "{params.genotype}" "{params.title}" \
          "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" "{params.smooth}" "{params.load_adj}" > "{log}" 2>&1
        """

rule nuc_frac_rem_Smooth:
    input:
        CPD_0h  = lambda wc: get_cpd_file(wc, "0h"),
        CPD_05h = lambda wc: get_cpd_file(wc, "0.5h"),
        CPD_1h  = lambda wc: get_cpd_file(wc, "1h"),
        CPD_3h  = lambda wc: get_cpd_file(wc, "3h")
    output:
        tsv = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_smooth/{genotype}.tsv",
        png = "GW/topGeneNTSnormedCounts_Bins_plots/nuc_tx_all/{feature}/frac_rem_smooth/{genotype}.png"
    params:
        genotype = "{genotype}",
        title = "{feature}",
        x_label = "Distance to dyad (nt)",
        y_label = "CPD fraction remaining",
        x_start = -90,
        x_end = 90,
        y_start = 0,
        y_end = 1.1,
        v_line1 = 0,
        v_line2 = 0,
        plot_width = 6,
        plot_height = 6,
        smooth = 4
    log: "logs/nuc_frac_rem_smooth/{feature}_{genotype}.log"
    shell:
        r"""
        Rscript --vanilla GW_Scripts/plot_smooth_frac_rem_nuc_tx_all.R \
          "{input.CPD_0h}" "{input.CPD_05h}" "{input.CPD_1h}" "{input.CPD_3h}" \
          "{output.tsv}" "{output.png}" "{params.genotype}" "{params.title}" \
          "{params.x_label}" "{params.y_label}" "{params.x_start}" "{params.x_end}" \
          "{params.y_start}" "{params.y_end}" "{params.v_line1}" "{params.v_line2}" \
          "{params.plot_width}" "{params.plot_height}" "{params.smooth}" > "{log}" 2>&1
        """
