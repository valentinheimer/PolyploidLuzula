#!/bin/bash

### IMPORTANT:

### Before running this script, get list of nucleotides present in reference genome (that is, check whether there are sites coded other than ACGT). Then, adjust 'query' script accordingly.
### Use the following code to check nucleotide list in ref genome:
### cat refgenome.fa | grep -v '^>' | fold -w1 | sort | uniq -c

# Luzula sylvatica
#cat Lsyl_OX326961.1_genome_CLEAN.fasta | grep -v '^>' | fold -w1 | sort | uniq -c 
#146092991 A
#68950009 C
#69048785 G
#  29600 N
#146549400 T

# L. sylvatica genome contains only characters accepted by 'bcftools consensus': OK!


##### Paths and folders

#remember initial path
SRCDIR_INI=$(pwd) 

#input folder
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization/GATK_HardFiltering


# Path to results folder
RR[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization/14_consensus_seq_IUPAC_SG




# Sample list
SPL=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization/00_sampleList.txt




# Intervals list (BED format) exome data 
ANNF[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization/pseudo_annotation_regions_per_chrom_clean.bed



########### Reference genome
refGenome[1]=Lsyl_OX326961.1_genome_CLEAN.fasta
refGenomefolder[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization/reference



                    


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










######## run jobs


cd $SRCDIR_INI

for k in `seq 1 1 1`; do 						# loop through reference genomes
	
     refGenome=${refGenome[$k]}
     refGenomefolder=${refGenomefolder[$k]}
	
       for i in `seq 1 1 $N_SAMPLES`; do      # loop through samples              
   
          GO_AA=${AA[$k]}
          GO_RR=${RR[$k]}
          GO_ANNF=${ANNF[$k]}
          DNAFILE_A=${SAMPLE_LIST[1,$i]}_snps-filtered_tranche_2_PHYLO-CLEAN.vcf.gz              
          GO_SAMPLE=${SAMPLE_LIST[1,$i]}
          mkdir -p $GO_RR
   
          echo $GO_SAMPLE
          echo $DNAFILE_A
          echo $GO_ANNF
          echo $refGenomefolder/$refGenome
          echo $GO_AA
          echo $GO_RR
                                           
          qsub $SRCDIR_INI/01b_bcftools-consensus-IUPAC_RadSeq_query.sh $GO_AA \
                                                            ${DNAFILE_A} \
                                                            $GO_RR \
                                                            $GO_SAMPLE \
					 		    $refGenome \
					 		    $refGenomefolder \
							    $GO_ANNF

                                     
         echo
		 
       done
done



echo
