#!/bin/bash
#
#$ -N slFASTA
#$ -l h_vmem=2G
#$ -q std.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e




## Script used to convert consensus sequences (fasta file) from multiline to single line.

echo
echo "slFASTA"
date -u




#read file name (with path)
READ1=${1:?msg}

#read file name (without path)
InFile1=${2:?msg}		

#output folder (root name)
RR=${3:?msg}

#sample name
sampleName=${4:?msg}




#remember initial path
SRCDIR_INI=$(pwd)                                           	
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp

echo
echo $sampleName
echo $READ1
echo


# uncompress fasta
gunzip -c $READ1 > $SNIC_TMP/${sampleName}.fa


# convert to single line fasta
awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' < $SNIC_TMP/${sampleName}.fa > $SNIC_TMP/${sampleName}-bcftoolsConsensus_FINAL_singleLine_AUX.fa
#awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' < $READ1 > $SNIC_TMP/${sampleName}-bcftoolsConsensus_FINAL_singleLine_AUX.fa


##note: must edit output file and remove first line (empty)
cat $SNIC_TMP/${sampleName}-bcftoolsConsensus_FINAL_singleLine_AUX.fa | tail -n +2 > $SNIC_TMP/${sampleName}-bcftoolsConsensus_FINAL_singleLine.fa


# compress fasta
gzip -c $SNIC_TMP/${sampleName}-bcftoolsConsensus_FINAL_singleLine.fa > $RR/${sampleName}-bcftoolsConsensus_FINAL_singleLine.fa.gz


## clean auxiliary files
cd $SNIC_TMP
rm -f $SNIC_TMP/${sampleName}*



echo
echo "Done!"
date -u
echo
