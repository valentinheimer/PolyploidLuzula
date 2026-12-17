#!/bin/bash

# Third step in the creation of a high quality set of known variants: filter variants (SNPs and INDELS, separately)



###### paths and folders

#remember initial path
SRCDIR_INI=$(pwd)                                           	



#### Input folder
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering
AA[2]=${AA[1]}
AA[3]=${AA[1]}

# Intervals list (BED format) [pseudo-annotation file] produced with scripts 17 and 18 (pseudo_annotation_regions_per_chrom_clean.bed but without header)
ANNF[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/pseudo_annotation_regions_per_chrom_clean.bed
ANNF[2]=${ANNF[1]}
ANNF[3]=${ANNF[1]}


# Sample list (exome+WGS)
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_diploid.txt			# diploid
SPL[2]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_tetraploid.txt         # tetraploid
SPL[3]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_hexaploid.txt         # hexaploid



# ploidy
PLOIDY[1]=2
PLOIDY[2]=4
PLOIDY[3]=6


########### Reference genome (unmasked)
refGenome=Lsyl_OX326961.1_genome_CLEAN.fasta
refGenomefolder=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/reference	


# Flag mapper
FLAG_MAPPER=BWA

# Variant type
VART[1]=snps
VART[2]=indels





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








### Process VCF files

cd $SRCDIR_INI

for j in `seq 1 1 3`; do         # loop through ploidies 			

      GO_AA=${AA[$j]}
      GO_RR=$GO_AA
      GO_ANNF=${ANNF[$j]}
	  
      for i in `seq 1 1 ${N_SAMPLES[$j]}`; do  				# loop through samples
	  
         for n in `seq 1 1 2`; do  				# variant type
         
   	    GO_SAMPLE=${SAMPLE_LIST[$j,$i]}    
            VAR_TYPE=${VART[$n]}         
            GO_PLOIDY=${PLOIDY[$j]}  
   	    GO_MAPPER=${FLAG_MAPPER}

            if [[ $VAR_TYPE = "snps" ]] ; then
	        DNAFILE_A=${GO_SAMPLE}_${VAR_TYPE}-CLEAN.vcf.gz
            elif [[ $VAR_TYPE = "indels" ]] ; then
                DNAFILE_A=${GO_SAMPLE}_${VAR_TYPE}.vcf.gz
            fi   

            echo $DNAFILE_A
            echo $VAR_TYPE
            echo $GO_PLOIDY
            echo $GO_MAPPER
            echo $GO_AA
            echo $GO_RR 
    	    echo $GO_ANNF
		 
		 
		                      
            qsub 11b_FilterVariants_HF_tranche2_Phylogeny_SINGLE_query.sh $GO_AA/$DNAFILE_A \
                                                                                        ${DNAFILE_A} \
                                                                                        $GO_RR \
                                                                                        $refGenome \
                                                                                        $refGenomefolder \
                                                                                        $GO_MAPPER \
                                                                                        $VAR_TYPE \
                                                                                        $GO_PLOIDY \
                                                                                        $GO_ANNF
			 
   
                                             
															                                                      
            echo
			
	     done
      done
done


                              
echo
