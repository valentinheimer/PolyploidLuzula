#!/bin/bash
#
#$ -N ASTRAL
#$ -l h_vmem=4G
#$ -l h_rt=00:20:00
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd   
#$ -M valentin.heimer@uibk.ac.at
#$ -m e


# ASTRAL executable path
ASTRAL=/scratch/c7171227/Software/ASTRAL/astral.5.7.8.jar

batch="Polyploid_polarization_Lniv" #CHANGE

# List of species to loop through
IT="IT1" # iteration; change accordingly
SPECIES_LIST=("ALP_DIPLOID" "DIV_DIPLOID" "MUL_DIPLOID") # datasets
SAMPLE_LIST=("LALP_20782_01" "LDIV_12511_02" "LALP_22262_05") # sample name of polyploid
REF_LIST=("LCAM_11371_01" "LCAM_11371_01" "LCAM_11371_01") # sample used as reference sequence. change for each iteration accordingly!




# Model and feature type
MODEL_outfilename=MFP_ModelFinder
FT[1]=genes

# Initial path
SRCDIR_INI=$(pwd)

# Loop over each species
for index in "${!SPECIES_LIST[@]}"; do
    SPEC="${SPECIES_LIST[$index]}"
    SAMPLE="${SAMPLE_LIST[$index]}"
    REF="${REF_LIST[$index]}"
    POLYP[1]=$SAMPLE
    OG="LNIV_40881_01"
    
    echo "Processing species: $SPEC"
    # Input and output directories for this species
    AA[1]="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/20c_ALT1_ASTRAL/${SPEC}/${IT}_${REF}"
    RR[1]="${AA[1]}"

    # Ensure output directory exists
    mkdir -p "${RR[1]}"

    # Loop over genomic features (e.g., genes)
    for n in `seq 1 1 1`; do
        GO_FEATURE="${FT[$n]}"

        for k in `seq 1 1 1`; do  # Cycle through reference genomes
            for m in `seq 1 1 1`; do  # Polyploid ID
                GO_POLYP="${POLYP[$m]}"
                GO_AA="${AA[$k]}"
                GO_RR="${RR[$k]}"

                # File suffixes
                AUX_prefix_out=""
                InFileSUF="GENE_TREES.${GO_FEATURE}_trimN-ALT.fasta_UFBoot_${MODEL_outfilename}${AUX_prefix_out}.newick"
                OUTfile="ASTRAL.${GO_FEATURE}_trimN-ALT.fasta_UFBoot_${MODEL_outfilename}${AUX_prefix_out}"

                # Clear previous output files
                rm -f "$GO_RR/${OUTfile}-BS20.newick" "$GO_RR/${OUTfile}-BS20.quartet.t8.newick"

                echo
                echo "Processing species: ${SPEC}"
                echo "Input file suffix: ${InFileSUF}"
                echo "Output file base: ${OUTfile}"
                echo "AA directory: ${GO_AA}"
                echo "RR directory: ${GO_RR}"
                echo

                # Move to the appropriate directory
                cd "$GO_RR"

                # Conda environment activation for Newick utilities
                py
                conda activate newick_utils

                # Contract low support branches in the gene trees
                nw_ed "$GO_AA/$InFileSUF" 'i & b<=30' o > "$GO_AA/${InFileSUF%.newick}-BS20.newick"

                # Run ASTRAL for the consensus tree
                java -jar "$ASTRAL" \
                     -i "$GO_AA/${InFileSUF%.newick}-BS20.newick" \
                     -o "$GO_RR/${OUTfile}-BS20.newick" \
                     --outgroup $OG \
                     -x

                # Run ASTRAL with quartet support
                java -jar "$ASTRAL" \
                     -i "$GO_AA/${InFileSUF%.newick}-BS20.newick" \
                     -o "$GO_RR/${OUTfile}-BS20.quartet.t8.newick" \
                     --outgroup $OG \
                     -t 8 \
                     -x

                # Note: The `-x` flag runs the exact version of the ASTRAL algorithm (recommended for small species sets).
            done
        done
    done
done

echo "Done!"

