#!/bin/bash
#
#$ -N FixInvariants
#$ -l h_vmem=40G
#$ -q bigmem.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e


### Fixes problem with GATK versions 4.2.3.0 through 4.5.0.0
### Issue: in GATK versions listed above, missing sites are genotyped as 0/0 instead of the standard ./.
### See https://gatk.broadinstitute.org/hc/en-us/articles/6012243429531-GenotypeGVCFs-and-the-death-of-the-dot-obsolete-as-of-GATK-4-6-0-0
### See https://github.com/broadinstitute/gatk/issues/8328

### Script used to fix invariant sites in VCF file
### i) if invariant site has DP>0 in GT filed, then genotype set to 0/0
### ii) if invariant site has DP=0 in GT field, then genotype set to ./.



module load gatk/4.2.5.0





############### input data files and paths

#remember initial path
SRCDIR_INI=$(pwd)
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp

# input folder
AA=${1:?msg}

#read VCF file (without path)
VCF1=${2:?msg}		

# output folder
RR=${3:?msg}




echo
echo "VCF file:" $VCF1
echo "Input folder:" $AA
echo "Output folder:" $RR
echo
echo






# Fix invariants
cd $SNIC_TMP
gunzip -c $AA/$VCF1 > $SNIC_TMP/${VCF1%.gz}
rsync -ah $SRCDIR_INI/04s_fix_invariant_sites_NOFilter.py .

python3 04s_fix_invariant_sites_NOFilter.py ${VCF1%.gz} 




# bgzip vcf file
cat $SNIC_TMP/${VCF1%.vcf.gz}-CLEAN.vcf | bgzip > $RR/${VCF1%.vcf.gz}-CLEAN.vcf.gz




######### Index VCF file
gatk --java-options "-Xmx5G" \
	            IndexFeatureFile \
	            -I $RR/${VCF1%.vcf.gz}-CLEAN.vcf.gz




# clean scratch disk
cd $SNIC_TMP
rm -f $SNIC_TMP/04s_fix_invariant_sites_NOFilter.py
rm -f $SNIC_TMP/${VCF1%.gz}
rm -f $SNIC_TMP/*-CLEAN.vcf

