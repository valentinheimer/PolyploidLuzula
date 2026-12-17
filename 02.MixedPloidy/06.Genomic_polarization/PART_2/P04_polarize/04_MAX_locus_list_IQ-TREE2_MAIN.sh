#!/bin/bash
#
#$ -N maxgene
#$ -l h_vmem=1G
#$ -l h_rt=00:20:00
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd  
#$ -M valentin.heimer@uibk.ac.at
#$ -m e
 





## Generate list of loci that pass all filters (determined using 03_get_number_informative_loci_MAIN.sh)




#### paths and folder names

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

    #### paths and folder names
    SRCDIR_INI=$(pwd)                                           	 
    SAMPLE_LIST="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/$batch/00_sampleList_${SPEC}.txt"

     
    # Polyploid ID
    POLYP[1]="${SAMPLE}"


    ###################################### input files 
    
    declare -A AA
    
    AA=${SRCDIR_INI}/INFORMATIVE_SITES
    
                   			
    
    
    
    #### FEATURE: GENE EXON INTRON
    FT[1]=genes # placeholder name, not actual genes
    
    
    
    
    # model name
    MODEL_outfilename=MFP_ModelFinder
    
    
    
    
    for n in `seq 1 1 1`; do		# genomic feature (gene exon intron)
    
       GO_FEATURE=${FT[$n]}
    
       for j in `seq 1 1 1`; do  					         # cycle through ref genomes  
    
          for m in `seq 1 1 1`; do 			# polyploid ID
    
             GO_POLYP=${POLYP[$m]}
    
             GO_AA=${AA}/${SPEC}/${IT}_${REF}
             mkdir -p $GO_AA
             GO_RR=${GO_AA}
             #mkdir -p $GO_RR
    
             # NO SLIM
             AUX_prefix_out=""
    
             #input file
             Infile=INFORMATIVE_SITES_03.${GO_FEATURE}_UFBoot_${MODEL_outfilename}_${GO_POLYP}${AUX_prefix_out}.txt
    
    
             #outfile
             OUT_FILE=00_Arabidopsis_gene_list_${GO_FEATURE}_${MODEL_outfilename}_${GO_POLYP}${AUX_prefix_out}_TRIM_MAX-00000.txt
             
    
             cat $GO_AA/${Infile} | grep -v FAIL | cut -f1 -d' ' > $GO_RR/$OUT_FILE
    
    
    
          done
       done
    done
done



#runtime: < 1 min 

