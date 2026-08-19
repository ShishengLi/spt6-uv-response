# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Snakefiles/binAgg_topGeneNTSnormedCounts_nuc.smk
# ---------------------------------------------------------------
# snakemake -j 3 -p -r -k -s GW_Snakefiles/binAgg_topGeneNTSnormedCounts_nuc.smk --rerun-incomplete

SAMPLES = glob_wildcards("GW/topGeneNTSnormedCounts/{sample}_CPD.tsv").sample

rule all:
    input:
        # Strand Aware - tx3
        expand("GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad{i}_tx3/{sample}.tsv", i=[5,6,7,8,9], sample=SAMPLES),
        expand("GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad_t{t}_tx3/{sample}.tsv", t=[1,2,3], sample=SAMPLES),
        
        # Strand Aware - tx_all
        expand("GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad{i}_tx_all/{sample}.tsv", i=[5,6,7,8,9], sample=SAMPLES),
        expand("GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad_t{t}_tx_all/{sample}.tsv", t=[1,2,3], sample=SAMPLES),
        
        # subtelNuc Strand Aware (no tx)
        expand("GW/topGeneNTSnormedCounts_Bins/subtelNuc/subtelNuc_stranded_dyad{i}/{sample}.tsv", i=["All",1,2,3,4,5], sample=SAMPLES)

rule nuc_CPDs_binStrandAware:
    input:
        counts  = expand("GW/topGeneNTSnormedCounts/{{sample}}_{cpd}.tsv", cpd=["CPD", "nonCPD"]),
        CPD    = "genome/GW_sites/GW_CPDs.tsv",
        nonCPD = "genome/GW_sites/GW_nonCPDs.tsv",
        feat   = "genome/Nucleosomes/bins/dyad_gene_annotated_UpDown90_bins"
    output:
        # threshold tx3
        d1="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad5_tx3/{sample}.tsv",
        d2="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad6_tx3/{sample}.tsv",
        d3="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad7_tx3/{sample}.tsv",
        d4="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad8_tx3/{sample}.tsv",
        d5="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad9_tx3/{sample}.tsv",
        # threshold all
        da1="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad5_tx_all/{sample}.tsv",
        da2="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad6_tx_all/{sample}.tsv",
        da3="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad7_tx_all/{sample}.tsv",
        da4="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad8_tx_all/{sample}.tsv",
        da5="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad9_tx_all/{sample}.tsv",
        # tiers tx3
        dt1="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad_t1_tx3/{sample}.tsv",
        dt2="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad_t2_tx3/{sample}.tsv",
        dt3="GW/topGeneNTSnormedCounts_Bins/nuc_tx3/nuc_stranded_dyad_t3_tx3/{sample}.tsv",
        # tiers all
        dta1="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad_t1_tx_all/{sample}.tsv",
        dta2="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad_t2_tx_all/{sample}.tsv",
        dta3="GW/topGeneNTSnormedCounts_Bins/nuc_tx_all/nuc_stranded_dyad_t3_tx_all/{sample}.tsv"
    params: 
        NCPscore_noise_ratio = 1,
        bkg_frac = 0.9
    log: "logs/nuc_CPDs_binStrandAware/{sample}.log"
    shell:
        "Rscript GW_Scripts/binAgg_StrandAware_NTS_TS_nuc.R "
        "{input.counts} {input.CPD} {input.nonCPD} {input.feat} "
        "{output.d1} {output.d2} {output.d3} {output.d4} {output.d5} "
        "{output.da1} {output.da2} {output.da3} {output.da4} {output.da5} "
        "{output.dt1} {output.dt2} {output.dt3} "
        "{output.dta1} {output.dta2} {output.dta3} {params.NCPscore_noise_ratio} {params.bkg_frac} > {log} 2>&1"

rule CPDs_in_subtelNuc_binStrandAware:
    input:
        counts  = expand("GW/topGeneNTSnormedCounts/{{sample}}_{cpd}.tsv", cpd=["CPD", "nonCPD"]),
        CPD    = "genome/GW_sites/GW_CPDs.tsv",
        nonCPD = "genome/GW_sites/GW_nonCPDs.tsv",
        feat   = "genome/Nucleosomes/STDbins/nucSTDbins"
    output:
        d0="GW/topGeneNTSnormedCounts_Bins/subtelNuc/subtelNuc_stranded_dyadAll/{sample}.tsv",
        d1="GW/topGeneNTSnormedCounts_Bins/subtelNuc/subtelNuc_stranded_dyad1/{sample}.tsv",
        d2="GW/topGeneNTSnormedCounts_Bins/subtelNuc/subtelNuc_stranded_dyad2/{sample}.tsv",
        d3="GW/topGeneNTSnormedCounts_Bins/subtelNuc/subtelNuc_stranded_dyad3/{sample}.tsv",
        d4="GW/topGeneNTSnormedCounts_Bins/subtelNuc/subtelNuc_stranded_dyad4/{sample}.tsv",
        d5="GW/topGeneNTSnormedCounts_Bins/subtelNuc/subtelNuc_stranded_dyad5/{sample}.tsv",
    params: 
        bkg_frac = 0.9
    log: "logs/CPDs_in_subtelNuc_binStrandAware/{sample}.log"
    shell:
        "Rscript GW_Scripts/binAgg_StrandAware_NTS_TS_subtelNuc.R "
        "{input.counts} {input.CPD} {input.nonCPD} {input.feat} "
        "{output.d0} {output.d1} {output.d2} {output.d3} {output.d4} {output.d5} {params.bkg_frac} > {log} 2>&1"
