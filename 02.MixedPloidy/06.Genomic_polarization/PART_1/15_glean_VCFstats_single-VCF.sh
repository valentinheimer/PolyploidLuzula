#!bin/bash

# Script used to glean number of variants etc for each VCF file





#### #paths


#remember current path
SRCDIR=$(pwd)                                               				


#input folder
# Folder containing VCF files
AA=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering




# Sample list 
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList.txt



#output file	
OUTF=Glean_number_variants_15_glean_VCFstats_single-VCF.txt			



#results folder	
RR=$SRCDIR	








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





  

   
rm -f $RR/$OUTF
echo "Sample" "Total_number_of_snps" "Total_number_of_indels" "Proportion_heterozygotes" "proportion_homozygotes" "proportion_missing" "proportion_fail" "average_read_depth_ALLsites" "average_read_depth_PASSsites" > $RR/$OUTF


for j in `seq 1 1 1`; do  		 

   GO_AA=${AA}

   for i in `seq 1 1 ${N_SAMPLES[$j]}`; do          # loop through samples

         GO_SAMPLE=${SAMPLE_LIST[$j,$i]}
         echo $GO_SAMPLE
   
         aux_data="$(cat $GO_AA/${GO_SAMPLE}_vcfStats.txt | tail -1 )"
   
         echo $GO_SAMPLE $aux_data >> $RR/$OUTF

   done
done
