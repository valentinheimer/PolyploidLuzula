#!/bin/bash




### Fixes problem with GATK versions 4.2.3.0 through 4.5.0.0
### Issue: in GATK versions listed above, missing sites are genotyped as 0/0 instead of the standard ./.
### See https://gatk.broadinstitute.org/hc/en-us/articles/6012243429531-GenotypeGVCFs-and-the-death-of-the-dot-obsolete-as-of-GATK-4-6-0-0
### See https://github.com/broadinstitute/gatk/issues/8328

### Script used to fix invariant sites in VCF file
### i) if invariant site has DP>0 in GT filed, then genotype set to 0/0
### ii) if invariant site has DP=0 in GT field, then genotype set to ./.
###
### IMPORATNT NOTICE: ASSUME THAT GENOTYPING FOR VARIANT SITES IS DONE PROPERLY (FOR INSTANCE, DISREGARD DP FILEDS IN GENOTYPE FILEDS as the latter are not accurate even in the initial g.VCF files!)







###### paths and folders

#remember initial path
SRCDIR_INI=$(pwd) 



# Folder containing VCF files
AA=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering
AA[2]=${AA[1]}
AA[3]=${AA[1]}



# Sample list
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_diploid.txt # diploid
SPL[2]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_tetraploid.txt # tetraploid
SPL[3]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_hexaploid.txt # hexaploid
#NOTE: in the end, polarization was only performed for tetraploids as the method has been developed for tetraploids only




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




### Process VCF files

for j in `seq 1 1 3`; do 				# loop through sample list 

      GO_AA=${AA}
      GO_RR=${GO_AA}

      for i in `seq 1 1 ${N_SAMPLES[$j]}`; do  				# loop through samples   
   
		 DNAFILE_A=${SAMPLE_LIST[$j,$i]}_snps.vcf.gz
                 
         echo $DNAFILE_A
         echo $GO_AA 
	     echo $GO_RR
      
         cd $SRCDIR_INI                  
                
         qsub 04b_fix_invariant_sites_Phylogeny_query.sh $GO_AA \
                                                          ${DNAFILE_A} \
							                              $GO_RR
	  



         #sleep 0.1                                              
         echo
      done

done

                                
echo













