#!/bin/bash
#
#$ -N HardFilter
#$ -l h_vmem=6G
#$ -q std.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e



module load gatk/4.2.5.0

# Script used to perform hard filtering on snps, invariant sites, and indel variants



############### input data files and paths

#remember initial path
SRCDIR_INI=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv


#read VCF file (with path)
READ1=${1:?msg}

#read VCF file (without path)
VCF1=${2:?msg}

#output file (root name)
RR=${3:?msg}

# reference genome
refGenome=${4:?msg}	

# reference genome folder
refGenomefolder=${5:?msg}

# mapper flag
FLAG_MAPPER=${6:?msg}

# Variant type
VART=${7:?msg}

# Ploidy
PLOIDY=${8:?msg}

# interval list (BED format) [target genes]
ANNF=${9:?msg}




echo
echo "VCF file:" $READ1
echo "Variant type:" $VART
echo "Ploidy:" $PLOIDY
echo "Mapper:" $FLAG_MAPPER
echo "Interval list:" $ANNF
echo "Reference genome:" $refGenome
echo "Reference genome folder:" $refGenomefolder
echo "Output folder:" $RR
echo
echo






########### copy reference genome to scratch disk
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp
cd $SNIC_TMP
rsync -ah $refGenomefolder/${refGenome%.fa*}* .




################# Create intervals list (target genes)

### Convert position 0 to position 1 (GATK does not accept position 0)
echo
awk 'BEGIN {OFS="\t"} $2 == "0" {$2 = "1"}; 1'  $ANNF > $SNIC_TMP/__aux0.txt

### Convert intervals list to chr1:100-200 format
echo
cat $SNIC_TMP/__aux0.txt | cut -f1 > $SNIC_TMP/__aux1.txt
cat $SNIC_TMP/__aux0.txt | cut -f2 > $SNIC_TMP/__aux2.txt
cat $SNIC_TMP/__aux0.txt | cut -f3 > $SNIC_TMP/__aux3.txt
paste -d':' $SNIC_TMP/__aux1.txt $SNIC_TMP/__aux2.txt > $SNIC_TMP/__auxA.txt
paste -d'-' $SNIC_TMP/__auxA.txt $SNIC_TMP/__aux3.txt > $SNIC_TMP/__targets.intervals





################ Select variants	

if [[ $FLAG_MAPPER = "BWA" && $VART = "snps" && $PLOIDY = "2" ]] ; then

   OUTF=${VCF1%-CLEAN.vcf.gz}

   gatk --java-options "-Xmx5g" \
   VariantFiltration \
   -R $SNIC_TMP/${refGenome} \
   -V $READ1 \
   --filter-name "QD_filter" \
   --filter-expression "QD < 2.0" \
   --filter-name "MQ_filter" \
   --filter-expression "MQ < 40.0" \
   --filter-name "MQRankSum_filter_min" \
   --filter-expression "MQRankSum < -12.5" \
   --filter-name "MQRankSum_filter_max" \
   --filter-expression "MQRankSum > 12.5" \
   --filter-name "ReadPosRankSum_filter_min" \
   --filter-expression "ReadPosRankSum < -15.0" \
   --filter-name "ReadPosRankSum_filter_max" \
   --filter-expression "ReadPosRankSum > 15.0" \
   --filter-name "Depth_filter_min" \
   --filter-expression "DP < 5.0" \
   --filter-name "FS_filter" \
   --filter-expression "FS > 60.0" \
   --intervals $SNIC_TMP/__targets.intervals \
   --verbosity ERROR \
   -O $RR/${OUTF}-filtered_tranche_2_PHYLO.vcf.gz


fi 



if [[ $FLAG_MAPPER = "BWA" && $VART = "snps" && $PLOIDY = "4" ]] ; then

   OUTF=${VCF1%-CLEAN.vcf.gz}

   gatk --java-options "-Xmx5g" \
   VariantFiltration \
   -R $SNIC_TMP/${refGenome} \
   -V $READ1 \
   --filter-name "QD_filter" \
   --filter-expression "QD < 2.0" \
   --filter-name "MQ_filter" \
   --filter-expression "MQ < 40.0" \
   --filter-name "MQRankSum_filter_min" \
   --filter-expression "MQRankSum < -12.5" \
   --filter-name "MQRankSum_filter_max" \
   --filter-expression "MQRankSum > 12.5" \
   --filter-name "ReadPosRankSum_filter_min" \
   --filter-expression "ReadPosRankSum < -15.0" \
   --filter-name "ReadPosRankSum_filter_max" \
   --filter-expression "ReadPosRankSum > 15.0" \
   --filter-name "Depth_filter_min" \
   --filter-expression "DP < 5.0" \
   --filter-name "FS_filter" \
   --filter-expression "FS > 60.0" \
   --intervals $SNIC_TMP/__targets.intervals \
   --verbosity ERROR \
   -O $RR/${OUTF}-filtered_tranche_2_PHYLO.vcf.gz


fi 



if [[ $FLAG_MAPPER = "BWA" && $VART = "snps" && $PLOIDY = "6" ]] ; then

   OUTF=${VCF1%-CLEAN.vcf.gz}

   gatk --java-options "-Xmx5g" \
   VariantFiltration \
   -R $SNIC_TMP/${refGenome} \
   -V $READ1 \
   --filter-name "QD_filter" \
   --filter-expression "QD < 2.0" \
   --filter-name "MQ_filter" \
   --filter-expression "MQ < 40.0" \
   --filter-name "MQRankSum_filter_min" \
   --filter-expression "MQRankSum < -12.5" \
   --filter-name "MQRankSum_filter_max" \
   --filter-expression "MQRankSum > 12.5" \
   --filter-name "ReadPosRankSum_filter_min" \
   --filter-expression "ReadPosRankSum < -15.0" \
   --filter-name "ReadPosRankSum_filter_max" \
   --filter-expression "ReadPosRankSum > 15.0" \
   --filter-name "Depth_filter_min" \
   --filter-expression "DP < 5.0" \
   --filter-name "FS_filter" \
   --filter-expression "FS > 60.0" \
   --intervals $SNIC_TMP/__targets.intervals \
   --verbosity ERROR \
   -O $RR/${OUTF}-filtered_tranche_2_PHYLO.vcf.gz


fi 





### INDELS (not used )

if [[ $VART = "indels" && $PLOIDY = "2" ]] ; then

   OUTF=${VCF1%.vcf.gz}

   gatk --java-options "-Xmx5g" \
   VariantFiltration \
   -R $SNIC_TMP/${refGenome} \
   -V $READ1 \
   --filter-name "QD_filter" \
   --filter-expression "QD < 2.0" \
   --filter-name "MQRankSum_filter_min" \
   --filter-expression "MQRankSum < -12.5" \
   --filter-name "MQRankSum_filter_max" \
   --filter-expression "MQRankSum > 12.5" \
   --filter-name "ReadPosRankSum_filter_min" \
   --filter-expression "ReadPosRankSum < -15.0" \
   --filter-name "ReadPosRankSum_filter_max" \
   --filter-expression "ReadPosRankSum > 15.0" \
   --filter-name "FS_filter" \
   --filter-expression "FS > 60.0" \
   --intervals $SNIC_TMP/__targets.intervals \
   --verbosity ERROR \
   -O $RR/${OUTF}-filtered_tranche_2_PHYLO.vcf.gz


fi 


if [[ $VART = "indels" && $PLOIDY = "4" ]] ; then

   OUTF=${VCF1%.vcf.gz}

   gatk --java-options "-Xmx5g" \
   VariantFiltration \
   -R $SNIC_TMP/${refGenome} \
   -V $READ1 \
   --filter-name "QD_filter" \
   --filter-expression "QD < 2.0" \
   --filter-name "MQRankSum_filter_min" \
   --filter-expression "MQRankSum < -12.5" \
   --filter-name "MQRankSum_filter_max" \
   --filter-expression "MQRankSum > 12.5" \
   --filter-name "ReadPosRankSum_filter_min" \
   --filter-expression "ReadPosRankSum < -15.0" \
   --filter-name "ReadPosRankSum_filter_max" \
   --filter-expression "ReadPosRankSum > 15.0" \
   --filter-name "FS_filter" \
   --filter-expression "FS > 60.0" \
   --intervals $SNIC_TMP/__targets.intervals \
   --verbosity ERROR \
   -O $RR/${OUTF}-filtered_tranche_2_PHYLO.vcf.gz


fi 



if [[ $VART = "indels" && $PLOIDY = "6" ]] ; then

   OUTF=${VCF1%.vcf.gz}

   gatk --java-options "-Xmx5g" \
   VariantFiltration \
   -R $SNIC_TMP/${refGenome} \
   -V $READ1 \
   --filter-name "QD_filter" \
   --filter-expression "QD < 2.0" \
   --filter-name "MQRankSum_filter_min" \
   --filter-expression "MQRankSum < -12.5" \
   --filter-name "MQRankSum_filter_max" \
   --filter-expression "MQRankSum > 12.5" \
   --filter-name "ReadPosRankSum_filter_min" \
   --filter-expression "ReadPosRankSum < -15.0" \
   --filter-name "ReadPosRankSum_filter_max" \
   --filter-expression "ReadPosRankSum > 15.0" \
   --filter-name "FS_filter" \
   --filter-expression "FS > 60.0" \
   --intervals $SNIC_TMP/__targets.intervals \
   --verbosity ERROR \
   -O $RR/${OUTF}-filtered_tranche_2_PHYLO.vcf.gz


fi 


echo
echo "Done!"

echo

#runtime:  2h


