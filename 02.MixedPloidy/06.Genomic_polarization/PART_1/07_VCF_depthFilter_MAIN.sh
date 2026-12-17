#!/bin/bash

## Filter VCF, keep sites that have reads (d >=1)
## This will be used to generate a pseudo-annotation file from RADseq data





############### input data files and paths

#remember initial path
SRCDIR_INI=$(pwd)




# input folder
AA=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/GATK_HardFiltering


# input VCF file
VCF_in[1]=MASTER_SingleRuns_ALLsamples_RAW.vcf.gz





cd $SRCDIR_INI

for i in `seq 1 1 1`; do 		# loop through vcf files

         GO_RR=${AA}
         GO_VCF=${VCF_in[$i]}

         echo $GO_VCF
         echo $AA
         echo $GO_RR
                                           
         qsub $SRCDIR_INI/07b_VCF_depthFilter_query.sh $AA \
						        $GO_VCF \
                                                        $GO_RR

                                                 

	

done


                              
echo
