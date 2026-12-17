#!/bin/bash


# create different VCF files for SNPs and INDELS




###### paths and folders

#remember initial path
SRCDIR_INI=$(pwd)                                           	



##### Folder containing VCF files
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/GATK/out/vcf/polarization
AA[2]=${AA[1]}




##### output folder
RR[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering
RR[2]=${RR[1]}
RR[3]=${RR[1]}
# Intervals list (BED format) exome data 
# NA


# Sample list
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_diploid.txt # diploid
SPL[2]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_tetraploid.txt # tetraploid
SPL[3]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_hexaploid.txt # hexaploid
#NOTE: in the end, polarization was only performed for tetraploids as the method has been developed for tetraploids only

   
########### Reference genome 
## >>> NOTE: Original reference genome included empty lines; these have been removed using:
#sed '/^\s*$/d' Lsyl_OX326961.1_genome.fasta > Lsyl_OX326961.1_genome_CLEAN.fasta
refGenome=Lsyl_OX326961.1_genome_CLEAN.fasta
refGenomefolder=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/reference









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
done < ${SPL[2]}


### Number of samples
N_SAMPLES[3]=${#SAMPLE_LIST_3[@]}






declare -A READS

# get data files
for j in `seq 1 1 3`; do 
   for i in `seq 1 1 ${N_SAMPLES[$j]}`; do        
      READS[$j,$i]=${SAMPLE_LIST[$j,$i]}.vcf.gz
   done
done










### Process VCF files

cd $SRCDIR_INI

for j in `seq 1 1 3`; do     				# loop through sample sets (ploidies)               
		
   GO_AA=${AA[$j]}
   GO_RR=${RR[$j]}
   #GO_ANNF=${ANNF[$j]}
   mkdir -p $GO_RR
	  
      for i in `seq 1 1 ${N_SAMPLES[$j]}`; do  				# loop through samples
	  
	  
         DNAFILE_A=${READS[$j,$i]}                    
         GO_SAMPLE=${SAMPLE_LIST[$j,$i]}                  
   
         echo
         echo $DNAFILE_A
         echo $GO_SAMPLE
         echo $GO_AA
         echo $GO_RR
         #echo $GO_ANNF
                                           
         qsub $SRCDIR_INI/02b_SelectVariants_SINGLE_Phylogeny_query.sh $GO_AA/$DNAFILE_A \
                                                                         ${DNAFILE_A} \
                                                                         $GO_RR \
                                                                         $refGenome \
                                                                         $refGenomefolder

                                                                                                              
    #                                                                         $GO_ANNF \     
		 
	 done
	  

done


                                 
echo
