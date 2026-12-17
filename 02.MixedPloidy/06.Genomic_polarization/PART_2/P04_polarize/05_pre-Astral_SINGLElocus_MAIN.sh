#!/bin/bash
#
#$ -N preASTRAL
#$ -l h_vmem=2G
#$ -l h_rt=00:20:00
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd  
#$ -M valentin.heimer@uibk.ac.at
#$ -m e


batch="Polyploid_polarization_Lniv" #CHANGE

# List of species to loop through
IT="IT1" # iteration; change accordingly
SPECIES_LIST=("ALP_DIPLOID" "DIV_DIPLOID" "MUL_DIPLOID") # datasets
SAMPLE_LIST=("LALP_20782_01" "LDIV_12511_02" "LALP_22262_05") # sample name of polyploid
REF_LIST=("LCAM_11371_01" "LCAM_11371_01" "LCAM_11371_01") # sample used as reference sequence. change for each iteration accordingly!



# Loop over each species
for index in "${!SPECIES_LIST[@]}"; do
    SPEC="${SPECIES_LIST[$index]}"
    SAMPLE="${SAMPLE_LIST[$index]}"
    REF="${REF_LIST[$index]}"
    POLYP[1]=$SAMPLE
     
    echo "Processing species: $SPEC"

# Remember initial path
SRCDIR_INI="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch"

# Paths and folder names
declare -A AA
declare -A RR

# Output directory
RR_BASE="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/20c_ALT1_ASTRAL"
GLF="$SRCDIR_INI/INFORMATIVE_SITES"

# Model name and feature type
MODEL_outfilename=MFP_ModelFinder
FT[1]=genes

    
    # Define species-specific directories
    AA[1]="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/20b_ALT1_RUN_IQ-TREE2_${SPEC}"
    RR[1]="${RR_BASE}/${SPEC}"

    # Create output directory for this species
    mkdir -p "${RR[1]}"

    # Loop through genomic features (e.g., genes)
    for n in `seq 1 1 1`; do
        GO_FEATURE="${FT[$n]}"

        for k in `seq 1 1 1`; do  # Cycle through reference genomes
            for m in `seq 1 1 1`; do  # Polyploid ID
                GO_POLYP="${POLYP[$m]}"
                GO_AA="${AA[$k]}/${IT}_${REF}"
                GO_RR="${RR[$k]}/${IT}_${REF}"
                mkdir -p "$GO_RR"

                # No slim suffix
                AUX_prefix_out=""

                # Gene list file pathqsat
                GL="${GLF}/${SPEC}/${IT}_${REF}/00_Arabidopsis_gene_list_${GO_FEATURE}_${MODEL_outfilename}_${GO_POLYP}${AUX_prefix_out}_TRIM_MAX-00000.txt"

                # Read gene list
                unset GENE_LIST
                x=1
                while read -r LINE; do
                    GENE_LIST[$x]="$LINE"
                    let "x+=1"
                done < "$GL"
                N_GENES="${#GENE_LIST[@]}"

                # Input and output files
                InFileSUF="${GO_FEATURE}_trimN-ALT.fasta_UFBoot_${MODEL_outfilename}${AUX_prefix_out}.iqtree"
                OUTfile="GENE_TREES.${GO_FEATURE}_trimN-ALT.fasta_UFBoot_${MODEL_outfilename}${AUX_prefix_out}.newick"

                # Clear previous output file
                rm -f "${GO_RR}/${OUTfile}"

                echo "Processing species: ${SPEC}"
                echo "Input file suffix: ${InFileSUF}"
                echo "Output file: ${OUTfile}"
                echo "Gene list file: ${GL}"
                echo "AA directory: ${GO_AA}"
                echo "RR directory: ${GO_RR}"
                echo "Total number of genes: ${N_GENES}"
                echo

                # Change to AA directory for processing
                cd "$GO_AA"

                # Loop through genes and extract IQ-TREE consensus tree
                for i in `seq 1 1 $N_GENES`; do
                    GO_GENE="${GENE_LIST[$i]}"
                    # Append consensus tree in newick format for each gene
                    cat "${GO_GENE}.${InFileSUF}" | grep -A 2 'Consensus tree in newick format:' | tail -1 >> "${GO_RR}/${OUTfile}"
                done

                # Optionally, remove gene names from the output (uncomment if needed)
                # sed -i 's/_BPEV01.C[0-9]*.G[0-9]*//g' "${GO_RR}/${OUTfile}"
            done
        done
    done
done


echo "Done!"
