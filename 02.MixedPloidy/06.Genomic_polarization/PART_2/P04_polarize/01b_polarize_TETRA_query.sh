#!/bin/bash
#
#$ -N polarize
#$ -l h_vmem=1G
#$ -q short.q
#$ -pe openmp 2-6
#$ -l h_rt=02:00:00
#$ -cwd  
#$ -M valentin.heimer@uibk.ac.at
#$ -m e


## Script used to polarize allotetraploid sequence in the MSA.
## Polarization done separately for each locus.





#### paths and folder names

# remember initial path
SRCDIR_INI=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv     
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp

# input folder
AA=${1:?msg}

# output folder 
RR=${2:?msg}

# Number of species
NSPEC=${3:?msg}

# Polyploid ID
POLYP=${4:?msg}

# Ref sequence ID (polarizing sequence)
REFspecies=${5:?msg}

## gene list
GL=${6:?msg}

## genomic feature
GO_FEATURE=${7:?msg}





echo
echo $GO_FEATURE
echo $AA
echo $RR
echo $GL
echo "Number of species:" $NSPEC
echo "Polyploid:" $POLYP
echo "Reference sequence (polarizing sequence):" $REFspecies
echo





######## read gene list

i=1

while read -r LINE                                                                      
do
   GENE_LIST[$i]=$LINE
   let "i+=1"
done < ${GL}

N_GENES=${#GENE_LIST[@]}






cd $RR


for i in `seq 1 1 $N_GENES`; do

   # input MSA
   GO_MSA=${GENE_LIST[$i]}.${GO_FEATURE}_trimN.fa
   rsync -ah $AA/$GO_MSA $RR/$GO_MSA

   echo $i $GO_MSA

   # polarize sequences (first check whether source MSA is empty)
   if [ -s $RR/$GO_MSA ]
   then
      python3 $SRCDIR_INI/01s_polarizeTETRA.py $GO_MSA $NSPEC $REFspecies $POLYP
#      python3 01s_polarizeTETRA_ALL.py $GO_MSA $NSPEC $REFspecies $POLYP              
   else
      touch $RR/${GO_MSA%.fa}-ALT.fasta    	#if MSA file is empty
   fi

   rm -f $SNIC_TMP/AUX*
   rm -f $RR/$GO_MSA

done


# Runtime: 2h
