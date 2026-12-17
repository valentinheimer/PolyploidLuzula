#!/bin/bash


## Run IQ-TREE2 separately for each locus


#remember initial path
SRCDIR_INI=$(pwd)    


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

                                       	 

###################################### input folder 

    declare -A AA
    declare -A RR
    
    AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/20a_Polarize_IUPAC_ALT1_${SPEC}
    
    
    
    			               			
    ###################################### output folder
    RR[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/20b_ALT1_RUN_IQ-TREE2_${SPEC}
    
    mkdir -p ${RR[1]}
    
    # polyploid ID
    POLYP[1]=${SAMPLE}
    
    
    
    
    
    # Gene list (=loci)
    GL=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/00_gene_list_${SPEC}.txt
    
    
    
    #### FEATURE: GENE EXON INTRON
    FT[1]=genes
    
    
    # Number of bootstraps
    BS=1000
    
    
    MODEL_IQTREE2=MFP
    
    # model name to be included in output file(s)
    
    MODEL_outfilename=MFP_ModelFinder
    
    
    
    for n in `seq 1 1 1`; do		# genomic feature (gene exon intron)
    
       GO_FEATURE=${FT[$n]}
    
       for j in `seq 1 1 1`; do  					         # species datasets  
    
             for m in `seq 1 1 1`; do 			# polyploid ID
    
                GO_POLYP=${POLYP[$m]}
    
                GO_AA=${AA[$j]}/${IT}_${REF}
                GO_RR=${RR[$j]}/${IT}_${REF}
                mkdir -p $GO_RR
    
    
                #input file suffix
                InFileSUF=${GO_FEATURE}_trimN-ALT.fasta
    
                # Outgroup sequence
                OUTG="LNIV_40881_01"
    
    
                echo $GO_POLYP
                echo $InFileSUF
                echo $GL
                echo $MODEL_IQTREE2
                echo $MODEL_IQTREE2_RATE
                echo $MODEL_outfilename
                echo $OUTG
                echo $GO_AA
                echo $GO_RR
    
                qsub 02b_IQ-TREE2_SINGLElocus_ultrafastBS_SLIM_query.sh $GO_AA \
                                                                 $InFileSUF \
                                                                 $GO_RR \
                                                                 $BS \
                                                                 ${MODEL_outfilename} \
                                                                 $MODEL_IQTREE2 \
                                                                 $GL \
                                                                 $OUTG
    
    
             echo
    
          done
       done
done
done
