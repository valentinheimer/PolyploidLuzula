#!/bin/bash
#
#$ -N SNPglean
#$ -l h_vmem=4G
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd 
#$ -M valentin.heimer@uibk.ac.at
#$ -m e



#Script used to glean number of variants in VCF file



##### paths


#remember current path
SRCDIR=$(pwd)                                               				
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp

#input folder
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering
AA[2]=${AA[1]}
AA[3]=${AA[1]}



# Sample list (exome+WGS)
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_diploid.txt			# diploid
SPL[2]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_tetraploid.txt         # tetraploid
SPL[3]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_hexaploid.txt         # hexaploid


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










###### glean info 


#output file	
OUTF=Glean_number_variants_12_FilterVariants_HF_SINGLE.txt
rm -f $RR/$OUTF
echo 'Sample' 'SNP' 'indels' > $RR/$OUTF



for k in `seq 1 1 3`; do 			# loop through ploidies

    GO_AA=${AA[$k]}
    echo
    echo $GO_AA


        for i in `seq 1 1 ${N_SAMPLES[$k]}`; do  				# loop through samples

           GO_SAMPLE[1]=${SAMPLE_LIST[$k,$i]}_snps-filtered_tranche_2_PHYLO.vcf.gz
	       GO_SAMPLE[2]=${SAMPLE_LIST[$k,$i]}_indels-filtered_tranche_2_PHYLO.vcf.gz

           ##### exclude non-variant sites and sites that FAILED
           #echo 'Cleaning...'
           for n in `seq 1 1 2`; do 		# this loop will also remove 'N' and complex substitutions shown in field 4 of the VCF file
              echo $GO_AA/${GO_SAMPLE[$n]}
              zcat $GO_AA/${GO_SAMPLE[$n]} | grep -v '^#' > $SNIC_TMP/${GO_SAMPLE[$n]}__aux_pass.txt
              awk '$5 != "." { print $0 }' $SNIC_TMP/${GO_SAMPLE[$n]}__aux_pass.txt > $SNIC_TMP/${GO_SAMPLE[$n]}__aux_pass1.txt
              awk '$5 != "*" { print $0 }' $SNIC_TMP/${GO_SAMPLE[$n]}__aux_pass1.txt > $SNIC_TMP/${GO_SAMPLE[$n]}__aux_pass.${n}.txt
           done

           echo 'Gleaning...'
           NVAR_SNP="$(cat $SNIC_TMP/${GO_SAMPLE[1]}__aux_pass.1.txt | grep PASS | wc -l)"
           NVAR_INDELS="$(cat $SNIC_TMP/${GO_SAMPLE[2]}__aux_pass.2.txt | grep PASS | wc -l)"
	
           echo $NVAR_SNP
           echo ${SAMPLE_LIST[$k,$i]} $NVAR_SNP $NVAR_INDELS >> $RR/$OUTF
						    
   
       done	


done
