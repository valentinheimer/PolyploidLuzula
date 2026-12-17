#!/bin/bash
#
#$ -N FixInvariants
#$ -l h_vmem=30G
#$ -q std.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e



### Script used to fix invariant sites in VCF file
### i) if invariant site has DP>0 in GT filed, then PASS and 0/0
### ii) if invariant site has DP=0 in GT field, then FAIL and ./.
###
### IMPORATNT NOTICE: ASSUME THAT GENOTYPING FOR VARIANT SITES IS DONE PROPERLY (FOR INSTANCE, DISREGARD DP FILDS IN GENOTYPE FILEDS as the latter are not accurate even in the initial g.VCF files!)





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
rsync -ah $SRCDIR_INI/13s_fix_invariant_sites.py .

python3 13s_fix_invariant_sites.py ${VCF1%.gz} 




# copy results to output folder
#cd $AA
gzip -c $SNIC_TMP/${VCF1%.vcf.gz}-CLEAN.vcf > $RR/${VCF1%.vcf.gz}-CLEAN.vcf.gz


# clean scratch disk
cd $SNIC_TMP
