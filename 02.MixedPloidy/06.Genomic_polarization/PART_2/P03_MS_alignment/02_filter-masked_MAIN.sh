#!/bin/bash

# List of datasets (different polyploids)
SPECIES_LIST=("ALP_DIPLOID" "DIV_DIPLOID" "MUL_DIPLOID") # datasets

for SPEC in "${SPECIES_LIST[@]}"; do
    echo "Generating SGE submission script for species: $SPEC"
    
    # Define the SGE job script for each species
    SGE_SCRIPT="${SPEC}_filterN.sh"
    
    # Create a new SGE job submission script for each species
    cat <<EOF > "$SGE_SCRIPT"
#!/bin/bash
#
#$ -N filterN_${SPEC}
#$ -l h_vmem=2G
#$ -q short.q
#$ -pe openmp 2-6
#$ -l h_rt=01:00:00
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e

# Activate Conda environment for trimal
py
conda activate trimal

# Define directories for input/output for the current species
SRCDIR_INI=\$(pwd)
SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp_${SPEC}
mkdir -p \${SNIC_TMP}

# Paths to input and sample list files for the current species
INPUT_FOLDER="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/16_MS_alignment_IUPAC_${SPEC}"
SAMPLE_LIST="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_${SPEC}.txt"
GENE_LIST_FILE="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_gene_list_${SPEC}.txt"

# Gap threshold calculation
NSAMPLE=\$(wc -l < "\$SAMPLE_LIST")  
#gapTH_tmp=\$(echo "1 - ( (\${NSAMPLE} - 2) / \${NSAMPLE})" | bc -l)  
#gapTH=\$(printf "%.2f" "\$gapTH_tmp")
gapTH=0.5 # only variants called in at least 50% of samples

# Output file for statistics
OUTF="Glean_02_filter-masked_${SPEC}"

# Read gene list into arrays
declare -A GENE_LIST
declare -a GENE_LIST_1
i=1

while read -r LINE; do
   GENE_LIST[1,\$i]=\$LINE
   GENE_LIST_1[\$i]=\$LINE
   i=\$((i + 1))
done < "\$GENE_LIST_FILE"

# Number of genes
N_GENES[1]=\${#GENE_LIST_1[@]}

# Genomic feature
GF[1]="genes"

cd "\$SRCDIR_INI"

for n in 1; do    # Genomic feature cycle
   GO_FEATURE=\${GF[\$n]}

   for k in 1; do  # Reference genome cycle
      GO_AA=\$INPUT_FOLDER
      GO_RR=\$INPUT_FOLDER

      OUTF_GO="\${OUTF}_\${GO_FEATURE}.txt"
      rm -f "\$SRCDIR_INI/\$OUTF_GO"
      echo "gene Masked_before Masked_after Percentage_masked_before Percentage_masked_after" > "\$SRCDIR_INI/\$OUTF_GO"
			
      for i in \$(seq 1 \${N_GENES[\$k]}); do   # Gene cycle
         GO_GENE=\${GENE_LIST[\$k,\$i]}
         REF_FASTA="\${GO_GENE}.\${GO_FEATURE}.fa"
               
         # Sequence transformations
         tr a-z A-Z < "\$GO_AA/\$REF_FASTA" > "\$SNIC_TMP/__\${GO_GENE}_AUX_1.fa"
         sed '/^>/ s/-/_/g' "\$SNIC_TMP/__\${GO_GENE}_AUX_1.fa" > "\$SNIC_TMP/__\${GO_GENE}_AUX_2.fa"
         sed 's/-/Z/g' "\$SNIC_TMP/__\${GO_GENE}_AUX_2.fa" > "\$SNIC_TMP/__\${GO_GENE}_AUX_3.fa"
         sed 's/N/-/g' "\$SNIC_TMP/__\${GO_GENE}_AUX_3.fa" > "\$SNIC_TMP/__\${GO_GENE}_AUX_4.fa"

         # Run trimal
         trimal -in "\$SNIC_TMP/__\${GO_GENE}_AUX_4.fa" \
                -out "\$SNIC_TMP/__\${GO_GENE}_AUX_5.fa" \
                -gapthreshold "\$gapTH" \
                -cons 0

         # Post-processing transformations
         sed 's/-/N/g' "\$SNIC_TMP/__\${GO_GENE}_AUX_5.fa" > "\$SNIC_TMP/__\${GO_GENE}_AUX_6.fa"
         sed 's/Z/-/g' "\$SNIC_TMP/__\${GO_GENE}_AUX_6.fa" > "\$SNIC_TMP/__\${GO_GENE}_AUX_7.fa"
         tr a-z A-Z < "\$SNIC_TMP/__\${GO_GENE}_AUX_7.fa" > "\$SNIC_TMP/__\${GO_GENE}_AUX_8.fa"
         awk '/^>/ {printf("\\n%s\\n",\$0); next;} {printf("%s",\$0);} END {printf("\\n");}' < "\$SNIC_TMP/__\${GO_GENE}_AUX_8.fa" | tail -n +2 > "\$GO_RR/\${REF_FASTA%.fa}_trimN.fa"

         # Statistics
         N_before="\$(grep -v '^>' "\$GO_AA/\$REF_FASTA" | grep -io 'N' | wc -l)"
         N_after="\$(grep -v '^>' "\$GO_RR/\${REF_FASTA%.fa}_trimN.fa" | grep -io 'N' | wc -l)"
         T_before="\$(grep -v '^>' "\$GO_AA/\$REF_FASTA" | grep -io '[A-T]' | wc -l)"
         T_after="\$(grep -v '^>' "\$GO_RR/\${REF_FASTA%.fa}_trimN.fa" | grep -io '[A-T]' | wc -l)"

         # Masked percentages, handle division by zero
         aux_100="100"
         PERCT_before=\$(if [ -z "\$N_before" ] || [ "\$T_before" -eq 0 ]; then echo "0"; else awk '{print \$1*\$2/\$3}' <<<"\$aux_100 \$N_before \$T_before"; fi)
         PERCT_after=\$(if [ -z "\$N_after" ] || [ "\$T_after" -eq 0 ]; then echo "0"; else awk '{print \$1*\$2/\$3}' <<<"\$aux_100 \$N_after \$T_after"; fi)

         echo "\$GO_GENE \$N_before \$N_after \$PERCT_before \$PERCT_after" >> "\$SRCDIR_INI/\$OUTF_GO"

         # Cleanup
         rm -f "\$SNIC_TMP/__*.fa"
      done
   done
done

echo
echo "Done processing species: \$SPEC"

EOF

    # Sumit script
    qsub "$SGE_SCRIPT"
    echo "Submitted job for species: $SPEC"

done

echo "Done generating and submitting all SGE scripts."

