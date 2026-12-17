#!/bin/bash
#
#$ -N MergeVcfs
#$ -l h_vmem=80G
#$ -q bigmem.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e




## SnpSift (SnpSift version 5.0)
## https://pcingola.github.io/SnpEff/ss_filter/
#SnpSift=/crex1/proj/snic2017-7-149/private/Luis/z_APPS/snpEff/SnpSift.jar




############### input data files and paths

#remember initial path
SRCDIR_INI=$(pwd)   
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp
	
#output file
RR=${1:?msg}

# reference genome
refGenome=${2:?msg}			

# reference genome folder
refGenomefolder=${3:?msg}

# VCF file list
SPL=${4:?msg}

# Output file name
outFile_root=${5:?msg}

# Max ploidy in dataset
PLOIDY=${6:?msg}

# list containg vcf names after PL removal
SPL_NOPL=${7:?msg}



echo
echo "Sample list (BAM):" $SPL
echo "max ploidy in dataset:" $PLOIDY
#echo "Intervals list:" $ANNF
echo "Output folder:" $RR
echo "output file (root):" ${outFile_root}

echo "Reference genome:" $refGenome
echo "Reference genome folder:" $refGenomefolder
echo






########### copy reference genome to scratch disk

cd $SNIC_TMP
rsync -ah $refGenomefolder/${refGenome%.fa*}* .






py # to use conda on Leo
conda activate bcftools

# remove PL field to be able to merge vcfs
while read -r FILE; do
  echo "Processing" $FILE
  NEWFILE="${FILE%%.*}_NOPL.vcf.gz"
  echo $NEWFILE
  bcftools annotate -x FORMAT/PL $FILE -Oz -o $NEWFILE
  tabix $NEWFILE
done < $SPL


# merge VCF files
bcftools merge \00_mergevcf_AllSamples_RAW_NOPL-vcfs.list
      --file-list $SPL_NOPL \
      -Oz \
      -o $RR/${outFile_root}.vcf.gz

tabix $RR/${outFile_root}.vcf.gz





module load gatk/4.2.5.0 




####### include only variants if genotyping has been done in at least 75% of the samples.   
echo
echo
echo "Filter per nocall-fraction"
echo

gatk --java-options "-Xmx5g" \
     SelectVariants \
     -R $SNIC_TMP/${refGenome} \
     -V $RR/${outFile_root}.vcf.gz \
     --max-nocall-fraction 0.75 \
     --remove-unused-alternates true \
     --exclude-non-variants true \
     --exclude-filtered true \
     -O $RR/${outFile_root}_0.25fract.vcf.gz


# --max-nocall-fraction 	Maximum fraction of samples with no-call genotypes (default: 1.0)
# --remove-unused-alternates	Remove alternate alleles not present in any genotypes (default: false)
# --exclude-non-variants	Don't include non-variant sites (default: false)
# --exclude-filtered		Don't include filtered sites. If this flag is enabled, sites that have been marked as filtered (i.e. have anything other than `.` or `PASS` in the FILTER field) will be excluded from the output. (default: false)




# clean scratch disk
#rm -f $SNIC_TMP/${outFile_root}*
#rm -f $SNIC_TMP/${refGenome%.fa*}*
#rm -f $SNIC_TMP/_*
