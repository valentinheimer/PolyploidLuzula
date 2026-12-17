#!/bin/bash


# Combine VCF filles:



############### input data files and paths

#remember initial path
SRCDIR_INI=$(pwd)



# vcf list
SPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_mergevcf_AllSamples_RAW-vcfs.list	# before hard filtering
SPL_NOPL[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_mergevcf_AllSamples_RAW_NOPL-vcfs.list # additional list of files with PL tag removed (to be able to merge them with bcftools. Can be created from original list like so: sed 's/CLEAN/CLEAN_NOPL/g' 00_mergevcf_AllSamples_RAW-vcfs.list >> 00_mergevcf_AllSamples_RAW_NOPL-vcfs.list


###### Output folder
RR=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering


#Output file (root name)
outFile_root[1]=MASTER_SingleRuns_ALLsamples_RAW	# before hard filtering




# Max PLOIDY in dataset
PLOIDY[1]=6 


				
########### Reference genome
refGenome=Lsyl_OX326961.1_genome_CLEAN.fasta
refGenomefolder=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/reference





cd $SRCDIR_INI

for i in `seq 1 1 1`; do 		# loop through sample lists

         #GO_RR=${RR}/${RRsub[$i]}
         GO_RR=${RR}
         GO_SPL=${SPL[$i]}
         GO_SPL_NOPL=${SPL_NOPL[$i]}
         GO_OUTFILE=${outFile_root[$i]}
         GO_PLOIDY=${PLOIDY[$i]}

      
         echo $GO_SPL
         echo $GO_PLOIDY
         echo $GO_OUTFILE
         echo $GO_RR
         echo $refGenomefolder/$refGenome
                                           
         qsub $SRCDIR_INI/06b_mergeVCFs_query.sh $GO_RR \
					 	     $refGenome \
					 	     $refGenomefolder \
						     $GO_SPL \
						     $GO_OUTFILE \
                             $GO_PLOIDY \
                             $GO_SPL_NOPL

                                                               
         #sleep 0.1                                                  
         echo
	

done




                               
echo

