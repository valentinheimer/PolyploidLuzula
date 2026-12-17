#!bin/bash

# Script to infer pairing frequencies for each species across locus trees
batch="Polyploid_polarization" #CHANGE


# List of species to loop through
IT="IT1" # iteration; change accordingly
SPECIES_LIST=("ALP_DIPLOID" "DIV_DIPLOID" "MUL_DIPLOID") # datasets
SAMPLE_LIST=("LALP_20782_01" "LDIV_12511_02" "LALP_22262_05") # sample name of polyploid
REF_LIST=("LCAM_11371_01" "LCAM_11371_01" "LCAM_11371_01") # sample used as reference sequence. change for each iteration accordingly!



# Loop over each species
for index in "${!SPECIES_LIST[@]}"; do
    IT=$IT
    SPEC="${SPECIES_LIST[$index]}"
    SAMPLE="${SAMPLE_LIST[$index]}"
    REF="${REF_LIST[$index]}"
    OUTGROUP="LNIV_40881_01"


echo "Processing species: $SPEC"

basedir="/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/All/Polyploids_polarization/STRICT_Lniv/20c_ALT1_ASTRAL"
wd=$basedir/$SPEC/${IT}_${REF}


# execute R script
Rscript --no-save $basedir/07s_Polyploid_pairing_analysis.R \
                            "$wd/GENE_TREES.genes_trimN-ALT.fasta_UFBoot_MFP_ModelFinder-BS20.newick" \
                            "$SAMPLE" \
                            "$OUTGROUP" \
                             $wd \
                            "sister_ID_analysis_GENE_TREES.txt"
done