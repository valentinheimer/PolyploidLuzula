#!/bin/bash
#
#$ -N getfasta
#$ -l h_vmem=10G
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd  
#$ -M valentin.heimer@uibk.ac.at
#$ -m e



## Script used to fetch exonic (or intragenic) sequences for each sample.

echo
echo "getfasta"
date -u



#read file name (with path)
READ1=${1:?msg}

#read file name (without path)
InFile1=${2:?msg}		

#output folder (root name)
RR=${3:?msg}

#sample name
sampleName=${4:?msg}

# interval list (BED format) [target exons or introns]
ANNF=${5:?msg}

# genomic feature (exons or introns)
Gfeature=${6:?msg}


#remember initial path
SRCDIR_INI=$(pwd)                                           	
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp




# uncompress fasta
zcat $READ1 > $SNIC_TMP/${InFile1%.gz}


echo
echo $sampleName
echo $READ1
echo $Gfeature
echo "Interval list:" $ANNF
echo




#### Get fasta for each locus listed in bed file ####
py
conda activate bedtools
bedtools getfasta -name \
	          -fo $SNIC_TMP/${sampleName}.${Gfeature}_AUX.fa \
                  -fi $SNIC_TMP/${InFile1%.gz} \
	          -bed $ANNF


# notes (bedtools getfasta)
# -name			Use the “name” column in the BED file for the FASTA headers in the output FASTA file.
# -fo			Specify an output file name. By default, output goes to stdout.
# -fi 			<input FASTA>
# -bed 			<BED/GFF/VCF>





# clean sequence headers (issue with some headers in intron files)
sed 's/;zero_length_insertion=True//g' $SNIC_TMP/${sampleName}.${Gfeature}_AUX.fa > $RR/${sampleName}.${Gfeature}.fa



##### Remove auxiliary files
cd $SNIC_TMP
rm -f $SNIC_TMP/${InFile1%.gz}
rm -f $SNIC_TMP/${sampleName}.${Gfeature}_AUX.fa



echo
echo "Done!"
date -u
echo

#runtime: < 30 sec 
