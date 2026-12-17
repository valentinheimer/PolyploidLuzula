
#!/bin/bash
#

## Script used to polarize allotetraploid sequence in the MSA.
## Polarization done separately for each locus.

batch="Polyploid_polarization_Lniv" #CHANGE


# List of species to loop through
SPECIES_LIST=("ALP_DIPLOID" "DIV_DIPLOID" "MUL_DIPLOID") # datasets
SAMPLE_LIST=("LALP_20782_01" "LDIV_12511_02" "LALP_22262_05") # sample name of polyploid
REF_LIST=("LCAM_11371_01" "LCAM_11371_01" "LCAM_11371_01") # sample used as reference sequence. change for each iteration accordingly!



# Loop over each species
for index in "${!SPECIES_LIST[@]}"; do
    SPEC="${SPECIES_LIST[$index]}"
    SAMPLE="${SAMPLE_LIST[$index]}"
    REF="${REF_LIST[$index]}"
    
    echo "Processing species: $SPEC"

    # Paths and folder names
    SRCDIR_INI=$(pwd)  # Remember initial path
    INPUT_FOLDER="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/16_MS_alignment_IUPAC_${SPEC}"
    OUTPUT_FOLDER="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/20a_Polarize_IUPAC_ALT1_${SPEC}"

    mkdir -p "$OUTPUT_FOLDER"

    # Polyploid ID and reference sequence
    POLYP="$SAMPLE"
    REFGEN="$REF"

    # File containing gene list
    GENE_LIST="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/00_gene_list_${SPEC}.txt"

    # Genomic feature
    FEATURE="genes"

    # Number of species (including outgroup species)
    # Retrieve the first gene from the gene list file
    FIRST_GENE=$(head -n 1 "$GENE_LIST")

    # Count the number of species for only the first gene’s single-locus fasta file
    NUM_SPECIES=$(grep -c '>' "$INPUT_FOLDER/${FIRST_GENE}.${FEATURE}.fa")


    echo "Feature: $FEATURE, Polyploid: $POLYP, Reference: $REFGEN, Num Species: $NUM_SPECIES"
    echo "Gene list file: $GENE_LIST"
    echo "Input folder: $INPUT_FOLDER"
    echo "Output folder: $OUTPUT_FOLDER"

    # Loop through genomic features
    for n in 1; do
        GO_FEATURE="$FEATURE"
        GO_AA="$INPUT_FOLDER"
        GO_GL="$GENE_LIST"
        GO_NSPEC="$NUM_SPECIES"

        # Define output path for each polyploid and reference genome
        GO_RR="${OUTPUT_FOLDER}/${REF}"
        mkdir -p "$GO_RR"


        # Submit job for polarization
        qsub 01b_polarize_TETRA_query.sh "$GO_AA" \
                                            "$GO_RR" \
                                            "$GO_NSPEC" \
                                            "$POLYP" \
                                            "$REFGEN" \
                                            "$GO_GL" \
                                            "$GO_FEATURE"
        
        cd "$SRCDIR_INI"
        sleep 0.1
        echo

    done
done



