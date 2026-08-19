# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Snakefiles/plots_GSEA.smk
# ---------------------------------------------------------------
# snakemake -j 8  -p -r -k -s Snakefiles/plots_GSEA.smk --rerun-incomplete
import pandas as pd
from natsort import natsorted

MUTANTS = ["spt6_hhh", "spt6_tsh2"]
TIMES = ["0.5h", "1h", "2h"]
TOP_GOS = [20, 40, 60, 80, 100]

wildcard_constraints:
    mutant = "|".join(MUTANTS),
    time = r"[0-9\.]+h",
    top_go = r"\d+"

rule all:
    input:
        # 1. Master GSEA CSVs (Calculated ONCE per contrast)
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_noUV/{mutant}_vs_WT_noUV.csv", mutant=MUTANTS),
        expand("Results/DESeq_SPT6/GSEA/WT_postUV/WT_{time}_vs_0h.csv", time=TIMES),
        expand("Results/DESeq_SPT6/GSEA/mutant_postUV/{mutant}_{time}_vs_0h.csv", mutant=MUTANTS, time=TIMES),
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_postUV/{mutant}_vs_WT_{time}.csv", mutant=MUTANTS, time=TIMES),

        # 2. Top GO Dotplots across top_go cutoffs
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_noUV/{mutant}_vs_WT_noUV_GO{top_go}.png", mutant=MUTANTS, top_go=TOP_GOS),
        expand("Results/DESeq_SPT6/GSEA/WT_postUV/WT_{time}_vs_0h_GO{top_go}.png", time=TIMES, top_go=TOP_GOS),
        expand("Results/DESeq_SPT6/GSEA/mutant_postUV/{mutant}_{time}_vs_0h_GO{top_go}.png", mutant=MUTANTS, time=TIMES, top_go=TOP_GOS),
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_postUV/{mutant}_vs_WT_{time}_GO{top_go}.png", mutant=MUTANTS, time=TIMES, top_go=TOP_GOS),

        # 3. Timepoint Comparisons (Single summary CSV + top_go PNGs)
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary.csv", mutant=MUTANTS),
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary_GO{top_go}.png", mutant=MUTANTS, top_go=TOP_GOS),
        
        # Updated targets for positive and negative plots
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary_GO_topPos{top_go}_topNeg{top_go}_positive.png", mutant=MUTANTS, top_go=TOP_GOS),
        expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary_GO_topPos{top_go}_topNeg{top_go}_negative.png", mutant=MUTANTS, top_go=TOP_GOS)


# --- 1. GSEA CALCULATIONS (Runs once per contrast) ---

rule gsea_spt6_vs_WT_noUV:
    input:  csv = "Results/DESeq_SPT6/Wald/{mutant}_vs_WT_noUV.csv"
    output: csv = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_noUV/{mutant}_vs_WT_noUV.csv"
    log:    "logs/gsea/calc_{mutant}_0h.log"
    shell:  "Rscript Scripts/gsea_enrichment.R {input.csv} {output.csv} > {log} 2>&1"

rule gsea_WT_timepoints:
    input:  csv = "Results/DESeq_SPT6/Wald/WT_{time}_vs_0h.csv"
    output: csv = "Results/DESeq_SPT6/GSEA/WT_postUV/WT_{time}_vs_0h.csv"
    log:    "logs/gsea/calc_WT_{time}.log"
    shell:  "Rscript Scripts/gsea_enrichment.R {input.csv} {output.csv} > {log} 2>&1"

rule gsea_mutant_timepoints:
    input:  csv = "Results/DESeq_SPT6/Wald/{mutant}_{time}_vs_0h.csv"
    output: csv = "Results/DESeq_SPT6/GSEA/mutant_postUV/{mutant}_{time}_vs_0h.csv"
    log:    "logs/gsea/calc_{mutant}_{time}.log"
    shell:  "Rscript Scripts/gsea_enrichment.R {input.csv} {output.csv} > {log} 2>&1"

rule gsea_mutant_vs_WT_timepoints:
    input:  csv = "Results/DESeq_SPT6/Wald/{mutant}_vs_WT_{time}.csv"
    output: csv = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_postUV/{mutant}_vs_WT_{time}.csv"
    log:    "logs/gsea/calc_{mutant}_vs_WT_{time}.log"
    shell:  "Rscript Scripts/gsea_enrichment.R {input.csv} {output.csv} > {log} 2>&1"


# --- 2. GSEA PLOTTING (Generates PNGs per top_go) ---

rule plot_gsea_spt6_vs_WT_noUV:
    input:  csv = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_noUV/{mutant}_vs_WT_noUV.csv"
    output: png = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_noUV/{mutant}_vs_WT_noUV_GO{top_go}.png"
    params: 
        title = "gseGO: {mutant} vs WT, no UV",
        top_go = "{top_go}"
    log:    "logs/gsea/plot_{mutant}_0h_GO{top_go}.log"
    shell:  "Rscript Scripts/plot_gsea.R {input.csv} {output.png} '{params.title}' '{params.top_go}' > {log} 2>&1"

rule plot_gsea_WT_timepoints:
    input:  csv = "Results/DESeq_SPT6/GSEA/WT_postUV/WT_{time}_vs_0h.csv"
    output: png = "Results/DESeq_SPT6/GSEA/WT_postUV/WT_{time}_vs_0h_GO{top_go}.png"
    params: 
        title = "gseGO: WT, {time} after UV",
        top_go = "{top_go}"
    log:    "logs/gsea/plot_WT_{time}_GO{top_go}.log"
    shell:  "Rscript Scripts/plot_gsea.R {input.csv} {output.png} '{params.title}' '{params.top_go}' > {log} 2>&1"

rule plot_gsea_mutant_timepoints:
    input:  csv = "Results/DESeq_SPT6/GSEA/mutant_postUV/{mutant}_{time}_vs_0h.csv"
    output: png = "Results/DESeq_SPT6/GSEA/mutant_postUV/{mutant}_{time}_vs_0h_GO{top_go}.png"
    params: 
        title = "gseGO: {mutant}, {time} after UV",
        top_go = "{top_go}"
    log:    "logs/gsea/plot_{mutant}_{time}_GO{top_go}.log"
    shell:  "Rscript Scripts/plot_gsea.R {input.csv} {output.png} '{params.title}' '{params.top_go}' > {log} 2>&1"

rule plot_gsea_mutant_vs_WT_timepoints:
    input:  csv = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_postUV/{mutant}_vs_WT_{time}.csv"
    output: png = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_postUV/{mutant}_vs_WT_{time}_GO{top_go}.png"
    params: 
        title = "gseGO: {mutant} over WT, {time} after UV",
        top_go = "{top_go}"
    log:    "logs/gsea/plot_{mutant}_vs_WT_{time}_GO{top_go}.log"
    shell:  "Rscript Scripts/plot_gsea.R {input.csv} {output.png} '{params.title}' '{params.top_go}' > {log} 2>&1"


# --- 3. MULTI-TIMEPOINT COMPARISON ---

rule summarize_gsea_timepoints:
    input:  csvs = expand("Results/DESeq_SPT6/GSEA/mutant_vs_WT_postUV/{{mutant}}_vs_WT_{time}.csv", time=TIMES)
    output: csv = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary.csv"
    params: labels = "0.5h,1h,2h"
    log:    "logs/gsea/summary_{mutant}_timepoints.log"
    shell:
        """
        FILES=$(echo {input.csvs} | tr ' ' ',')
        Rscript Scripts/gsea_comparison_summary.R "$FILES" "{params.labels}" "{output.csv}" > {log} 2>&1
        """

rule compare_gsea_timepoints_plot_top_absolute_NES:
    input:  csv = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary.csv"
    output: png = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary_GO{top_go}.png"
    params:
        labels = "0.5h,1h,2h",
        title = "gseGO: {mutant} over WT after UV",
        top_go = "{top_go}"
    log:    "logs/gsea/plot_{mutant}_timepoints_GO{top_go}_NES.log"
    shell:  "Rscript Scripts/gsea_comparison.R '{input.csv}' '{params.labels}' '{output.png}' '{params.title}' '{params.top_go}' > {log} 2>&1"

rule compare_gsea_timepoints_plot_toUpDown_NES:
    input:
        csv = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary.csv"
    output:
        pos_png = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary_GO_topPos{top_go}_topNeg{top_go}_positive.png",
        neg_png = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary_GO_topPos{top_go}_topNeg{top_go}_negative.png"
    params:
        base_png = "Results/DESeq_SPT6/GSEA/mutant_vs_WT_timepointComparison/{mutant}_timepoints_summary_GO_topPos{top_go}_topNeg{top_go}.png",
        labels   = "0.5h,1h,2h",
        title    = "gseGO: {mutant} over WT after UV",
        top_go   = "{top_go}"
    log:
        "logs/gsea/plot_{mutant}_timepoints_GO{top_go}_NESup_down.log"
    shell:
        "Rscript Scripts/gsea_comparison_UpDown.R '{input.csv}' '{params.labels}' '{params.base_png}' '{params.title}' '{params.top_go}' > {log} 2>&1"
