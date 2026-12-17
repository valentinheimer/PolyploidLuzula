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





##### paths


#remember current path
SRCDIR=$(pwd)                                               				
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp

#input folder
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering
AA[2]=${AA[1]}

# Input file
InFile[1]=MASTER_SingleRuns_ALLsamples_RAW.vcf.gz
InFile[2]=MASTER_SingleRuns_ALLsamples_RAW_0.25fract.vcf.gz

#results folder	
RR=$SRCDIR	







#output file (root)
OUTF=Glean_number_variants_08_after_merge_vcfs.txt

rm -f $RR/$OUTF
echo 'sample' 'SNP' 'indels' > $RR/$OUTF


for j in `seq 1 1 2`; do     				# loop through input files		

    GO_AA=${AA[$j]}
    echo $GO_AA

    GO_SAMPLE[1]=${InFile[$j]}
	   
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
       echo ${GO_SAMPLE[1]} $NVAR_SNP >> $RR/$OUTF		
       echo
       echo	
	
       rm -f $SNIC_TMP/__aux_pass*	
		   

done




echo
echo "Done!"
date -u
echo



#runtime: 
