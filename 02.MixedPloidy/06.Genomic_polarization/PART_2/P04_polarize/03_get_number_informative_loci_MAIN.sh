#!/bin/bash
#
#$ -N Infogenes
#$ -l h_vmem=1G
#$ -q short.q
#$ -l h_rt=00:20:00
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e

echo
echo "Starting Uppmax jobs ..."
echo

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
    
    echo "Processing species: $SPEC"
    

    #### paths and folder names
    SRCDIR_INI="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch"
    SAMPLE_LIST="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/00_sampleList_${SPEC}.txt"
    AA="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/20b_ALT1_RUN_IQ-TREE2_${SPEC}"
    RR="${SRCDIR_INI}/INFORMATIVE_SITES/${SPEC}/${IT}_${REF}"  # Species-specific directory for each run
    mkdir -p "$RR"   # Ensure that RR directory structure is created

    # Polyploid ID
    POLYP[1]="${SAMPLE}"

    # Number of species
    NSPEC=$(wc -l < "$SAMPLE_LIST")

    # FEATURE: GENE EXON INTRON
    FT[1]=genes

    # Model name
    MODEL_outfilename=MFP_ModelFinder

    # Gene list
    GL[1]="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/00_gene_list_${SPEC}.txt"

    ######## read gene list
    declare -A GENE_LIST
    i=1
    while read -r LINE; do
        GENE_LIST[$i]="$LINE"
        let "i+=1"
    done < "${GL[1]}"

    N_GENES="${#GENE_LIST[@]}"

    for n in 1; do  # Genomic feature (gene exon intron)
        GO_FEATURE="${FT[$n]}"
        for j in 1; do  # Cycle through reference genomes 
            for m in 1; do  # Polyploid ID
                GO_POLYP="${POLYP[$m]}"
                GO_AA="${AA}/${IT}_${REF}"   # Setting path for GO_AA
                GO_RR="${RR}"               # Using species-specific output path

                AUX_prefix_out=""
                OUTfile="INFORMATIVE_SITES_03.${GO_FEATURE}_UFBoot_${MODEL_outfilename}_${GO_POLYP}${AUX_prefix_out}.txt"
                rm -f "${GO_RR}/$OUTfile"

                echo "$OUTfile"
                echo "$GO_AA"
                echo "$GO_RR"

                for i in `seq 1 ${N_GENES}`; do  # Cycle through genes
                    GO_GENE="${GENE_LIST[$i]}"
                    InFileSUF="${GO_GENE}.${GO_FEATURE}_trimN-ALT.fasta_UFBoot_${MODEL_outfilename}${AUX_prefix_out}.log"

                    cd "$GO_AA"  # Move to AA directory for gene-specific files
                    
                    NPS_AUX="$(grep 'parsimony-informative' "$InFileSUF" | cut -f1 -d' ')"
                    NPS[$i]="$NPS_AUX"
                    
                    if [[ "${NPS[$i]}" -ge 5 ]]; then
                        NPSF[$i]=OK
                    else
                        NPSF[$i]=FAIL
                    fi
                    
                    NSEQ[$i]="$(grep 'Alignment has' "$InFileSUF" | cut -f3 -d' ')"
                    
                    if [[ "${NSEQ[$i]}" = "$NSPEC" ]]; then
                        NSEQF[$i]=OK
                    else
                        NSEQF[$i]=FAIL
                    fi

                    # Check for identical nucleotide composition
                    INC_AUX="$(grep 'is identical to' "$InFileSUF")"
                    if [[ -z "$INC_AUX" ]]; then
                        INC[$i]=OK
                    else
                        INC[$i]=FAIL
                    fi
                    
                    # Check for bootstrap convergence
                    BS_AUX="$(grep 'WARNING: bootstrap analysis did not converge' "$InFileSUF")"
                    if [[ -z "$BS_AUX" ]]; then
                        BS[$i]=OK
                    else
                        BS[$i]=FAIL
                    fi
                done

                rm -f "$GO_RR/_AUX_${OUTfile}"
                for i in `seq 1 ${N_GENES}`; do
                    echo "${GENE_LIST[$i]} ${NPS[$i]} ${NPSF[$i]} ${GA[$i]} ${INC[$i]} ${BS[$i]} ${NSEQ[$i]} ${NSEQF[$i]}" >> "$GO_RR/_AUX_${OUTfile}"
                done

                cat "$GO_RR/_AUX_${OUTfile}" | sort -k2 -nr > "$GO_RR/${OUTfile}"
                rm -f "$GO_RR/_AUX_${OUTfile}"
            done
        done
    done
done
