#!/bin/bash


####input data files and paths

#remember current path
SRCDIR=$(pwd)                                      


# Folder containing VCF files
AA=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering





# Sample list
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_diploid.txt			# diploid
SPL[2]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_tetraploid.txt         # tetraploid
SPL[3]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_hexaploid.txt    # hexaploid

#FLAG ploidy
FLAG_ploidy[1]=2
FLAG_ploidy[2]=4
FLAG_ploidy[3]=6




######## read sample list

declare -A SAMPLE_LIST

i=1

while read -r LINE                                                                      
do
   SAMPLE_LIST[1,$i]=$LINE
   SAMPLE_LIST_1[$i]=$LINE
   let "i+=1"
done < ${SPL[1]}


### Number of samples
N_SAMPLES[1]=${#SAMPLE_LIST_1[@]}



i=1

while read -r LINE                                                                      
do
   SAMPLE_LIST[2,$i]=$LINE
   SAMPLE_LIST_2[$i]=$LINE
   let "i+=1"
done < ${SPL[2]}


### Number of samples
N_SAMPLES[2]=${#SAMPLE_LIST_2[@]}



i=1

while read -r LINE                                                                      
do
   SAMPLE_LIST[3,$i]=$LINE
   SAMPLE_LIST_3[$i]=$LINE
   let "i+=1"
done < ${SPL[3]}


### Number of samples
N_SAMPLES[3]=${#SAMPLE_LIST_3[@]}










######## run jobs

cd $SRCDIR

for j in `seq 1 1 3`; do  			# loop through datasets
   for i in `seq 1 1 ${N_SAMPLES[$j]}`; do       # loop through samples      
               
      GO_AA=${AA}
      GO_RR=${GO_AA}
      GO_SAMPLE=${SAMPLE_LIST[$j,$i]}
      GO_PLOIDY=${FLAG_ploidy[$j]}
		
      echo                                       
      echo $GO_PLOIDY $GO_SAMPLE
      echo $GO_AA
   
      qsub 14b_VCFstats_single-VCF_Phylogeny_query.sh $GO_AA \
                                                           $GO_SAMPLE \
                                                           $GO_RR \
                                                           $GO_PLOIDY

                                                               
      #sleep 0.1                                                     
		 

  done
done

echo

