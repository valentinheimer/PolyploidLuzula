#!/bin/bash
#
#$ -N SelectVar
#$ -l h_vmem=10G
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e


echo
echo "Starting SelectVar"
date -u


module load gatk/4.2.5.0 



# Split VCF file into SNP and INDEL variants



############### input data files and paths

#remember initial path
SRCDIR_INI=$(pwd)


#read VCF file (with path)
READ1=${1:?msg}

#read VCF file (without path)
VCF1=${2:?msg}		

#output file (root name)
RR=${3:?msg}

# interval list (BED format) exome data [target genes]
#ANNF=${4:?msg}

# reference genome
refGenome=${4:?msg}			

# reference genome folder
refGenomefolder=${5:?msg}




### Output name (root)
OUTF=${VCF1%.vcf.gz}



echo
echo "VCF file:" $READ1
echo "Interval list:" $ANNF
echo "Reference genome:" $refGenome
echo "Reference genome folder:" $refGenomefolder
echo "Output folder:" $RR
echo
echo






########### copy reference genome to scratch disk

cd $SRCDIR_INI
#rsync -ah $refGenomefolder/${refGenome%.fa*}* .





####### Extract SNPs and invariant sites from call set

gatk --java-options "-Xmx5g" \
     SelectVariants \
     -R $refGenomefolder/${refGenome} \
     -V $READ1 \
     --select-type-to-include SNP \
     --select-type-to-include NO_VARIATION \
     -O $RR/${OUTF}_snps.vcf.gz





echo
echo

####### Extract INDELS from call set (are not used, though) 

gatk --java-options "-Xmx5g" \
     SelectVariants \
     -R $refGenomefolder/${refGenome} \
     -V $READ1 \
     --select-type-to-include INDEL \
     -O $RR/${OUTF}_indels.vcf.gz




echo
echo




echo
echo "Done!"
date -u
echo