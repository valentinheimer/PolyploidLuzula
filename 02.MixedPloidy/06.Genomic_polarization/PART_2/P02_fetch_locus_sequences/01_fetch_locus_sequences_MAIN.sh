#!bin/bash


##### Paths and folders

#remember initial path
SRCDIR_INI=$(pwd) 

# Path to folder containing input data
AA[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/14_consensus_seq_IUPAC_SG


# Path to results folder
RR[1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/15_fetch_gene_sequences_IUPAC_SG



# Sample list
SPL=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList.txt



# Intervals list (BED format)
declare -A ANNF
ANNF[1,1]=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/pseudo_annotation_regions_per_chrom_clean.bed


# Genomic feature
Gfeature[1]=genes # obviously there are no genes when working with RADseq. This is just a placeholder / kept from the original WGS script
#Gfeature[2]=exons
#Gfeature[3]=introns




######## read sample list

declare -A SAMPLE_LIST

i=1

while read -r LINE                                                                      
do
   SAMPLE_LIST[1,$i]=$LINE
   SAMPLE_LIST_1[$i]=$LINE
   let "i+=1"
done < ${SPL}



### Number of samples
N_SAMPLES=${#SAMPLE_LIST_1[@]}






cd $SRCDIR_INI

for n in `seq 1 1 1`; do 				# loop through genomic features (genes, exons, introns)
   for k in `seq 1 1 1`; do 				# loop through reference genomes
      for i in `seq 1 1 $N_SAMPLES`; do     	       	# loop through samples      

            GO_AA=${AA[$k]}
            GO_RR=${RR[$k]}     
	    DNAFILE_A=${SAMPLE_LIST[1,$i]}-bcftoolsConsensus_FINAL_singleLine.fa.gz  
	    GO_SAMPLE=${SAMPLE_LIST[1,$i]} 
	    GO_Gfeature=${Gfeature[$n]}
	    GO_ANN=${ANNF[$k,$n]}
            mkdir -p $GO_RR
	     
            echo
            echo $GO_SAMPLE  
            echo $DNAFILE_A    
            echo $GO_AA
            echo $GO_RR
	    echo $GO_Gfeature
            echo $GO_ANN
                                           
            qsub $SRCDIR_INI/01b_fetch_locus_sequences_query.sh $GO_AA/$DNAFILE_A \
                                                 $DNAFILE_A \
                                                 $GO_RR \
                                                 $GO_SAMPLE \
												 $GO_ANN \
												 $GO_Gfeature


                                               
            echo
			
      done
   done
done


echo
