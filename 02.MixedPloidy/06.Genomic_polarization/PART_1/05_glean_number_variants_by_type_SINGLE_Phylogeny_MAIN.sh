#!/bin/bash
#
#$ -N SNPglean
#$ -l h_vmem=4G
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e

echo
echo "Starting SNPglean"
date -u


#Script used to glean number of variants in VCF file



##### paths

#remember current path
SRCDIR=$(pwd)                                               				
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp

#input folder
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering
AA[2]=${AA[1]}
AA[3]=${AA[1]}

# Sample list
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_diploid.txt # diploid
SPL[2]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_tetraploid.txt # tetraploid
SPL[3]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_hexaploid.txt # hexaploid
#NOTE: in the end, polarization was only performed for tetraploids as the method has been developed for tetraploids only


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
done < ${SPL[2]}


### Number of samples
N_SAMPLES[3]=${#SAMPLE_LIST_3[@]}





#output file (root)
OUTF=Glean_number_variants_05_after_fix_invariant_sites_SINGLE_OUT.txt

rm -f $RR/$OUTF
echo 'sample' 'SNP' 'indels' > $RR/$OUTF


for j in `seq 1 1 3`; do     				# loop through ploidies  		

    GO_AA=${AA[$j]}
    echo $GO_AA

    for i in `seq 1 1 ${N_SAMPLES[$j]}`; do  				# loop through samples
	        
        GO_SAMPLE[1]=${SAMPLE_LIST[$j,$i]}_snps-CLEAN.vcf.gz
        #GO_SAMPLE[2]=${SAMPLE_LIST[$j,$i]}_indels.vcf.gz
		   
        for n in `seq 1 1 1`; do 		# snps only, as indel files do not contain '.' or '*' alternative sites; this loop will also remove 'N' and complex substitutions shown in field 4 of the VCF file
           ##### exclude non-variant sites
	       echo $GO_AA/${GO_SAMPLE[$n]}
           zcat $GO_AA/${GO_SAMPLE[$n]} | grep -v '^#' > $SNIC_TMP/__aux_pass.txt
           awk '$5 != "." { print $0 }' $SNIC_TMP/__aux_pass.txt > $SNIC_TMP/__aux_pass1.txt
	       awk '$5 != "*" { print $0 }' $SNIC_TMP/__aux_pass1.txt > $SNIC_TMP/__aux_pass.${n}.txt
        done
 
       echo 'Gleaning...'
       NVAR_SNP="$(cat $SNIC_TMP/__aux_pass.1.txt | wc -l)"
       #NVAR_INDELS="$(zcat $GO_AA/${GO_SAMPLE[2]} | grep -v '^#' | wc -l)"

	
       #echo ${SAMPLE_LIST[$j,$i]} $NVAR_SNP $NVAR_INDELS >> $RR/$OUTF	
       echo ${SAMPLE_LIST[$j,$i]} $NVAR_SNP >> $RR/$OUTF		
	   echo
	   echo	
	
	   rm -f $SNIC_TMP/__aux_pass*	
		   
	done	
	
		    
   
done




echo
echo "Done!"
date -u
echo



#runtime: 30 min



