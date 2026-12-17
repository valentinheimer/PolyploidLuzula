#!/bin/bash
#
#$ -N VCF_depthFilter
#$ -l h_vmem=4G
#$ -q std.q
#$ -pe openmp 2-6
#$ -cwd 
#$ -M valentin.heimer@uibk.ac.at
#$ -m e





module load gatk/4.2.5.0



## SnpSift (SnpSift version 5.0)
## https://pcingola.github.io/SnpEff/ss_filter/
SnpSift=/scratch/c7171227/Software/snpEff/snpEff/SnpSift.jar




############### input data files and paths

#remember initial path
SRCDIR_INI=$(pwd)   
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp
	
# input folder
AA=${1:?msg}

# input file
VCF_in=${2:?msg}			

# output folder
RR=${3:?msg}





echo
echo "Input file:" $VCF_in
echo "Input folder:" $AA
echo "Output folder:" $RR







####### Filter VCF file based on read depth (keep only sites that have at least one read to define pseudo annotation file)


echo
echo
echo "Filter per genotype DP"
echo

zcat $AA/$VCF_in > $SNIC_TMP/_VCFin.vcf

java -Xmx5G -jar $SnpSift \
                 filter "( GEN[*].DP > 0 )" \
                 $SNIC_TMP/_VCFin.vcf \
                 > $SNIC_TMP/_VCFin_DPpass.vcf




# bgzip vcf file
cat $SNIC_TMP/_VCFin_DPpass.vcf | bgzip > $RR/${VCF_in%.vcf.gz}-DPfilter.vcf.gz



#### Get first two columns of VCF file
zcat $RR/${VCF_in%.vcf.gz}-DPfilter.vcf.gz | grep -v '^#' | cut -f1-5 > $RR/List_chromosome_position_DPfilter.txt
