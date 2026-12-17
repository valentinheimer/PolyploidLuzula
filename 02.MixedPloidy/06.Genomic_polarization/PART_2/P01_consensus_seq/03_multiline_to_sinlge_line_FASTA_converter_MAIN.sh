#!/bin/bash

##### Paths and folders

#remember initial path
SRCDIR_INI=$(pwd) 

# Path to folder containing input data
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/14_consensus_seq_IUPAC_SG



# Sample list
SPL=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList.txt

    




######## read sample list

declare -A SAMPLE_LIST

i=1

while read -r LINE                                                                      
do
   SAMPLE_LIST[1,$i]=$LINE
   SAMPLE_LIST_1[$i]=$LINE
   let "i+=1"
done < ${SPL}


### Number of samples
N_SAMPLES=${#SAMPLE_LIST_1[@]}






cd $SRCDIR_INI


for k in `seq 1 1 1`; do 			  # loop through reference genomes
      for i in `seq 1 1 $N_SAMPLES`; do         # loop through samples  
      
      GO_AA=${AA[$k]}
      GO_RR=${GO_AA}
      DNAFILE_A=${SAMPLE_LIST[1,$i]}-bcftoolsConsensus_FINAL.fa.gz         
      GO_SAMPLE=${SAMPLE_LIST[1,$i]}

      echo   
      echo $GO_SAMPLE
      echo $DNAFILE_A
      echo $GO_AA
      echo $GO_RR
                                           
      qsub $SRCDIR_INI/03b_multiline_to_sinlge_line_FASTA_converter_query.sh $GO_AA/$DNAFILE_A \
                                                                              ${DNAFILE_A} \
                                                                              $GO_RR \
                                                                              $GO_SAMPLE 



                                                      
      
	  
      done
done



echo
