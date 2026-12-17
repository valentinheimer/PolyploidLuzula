#!/bin/bash

# List of datasets (different polyploids)
SPECIES_LIST=("ALP_DIPLOID" "DIV_DIPLOID" "MUL_DIPLOID") # datasets

# Remember initial path
SRCDIR_INI=$(pwd)

# Loop over each species
for SPEC in "${SPECIES_LIST[@]}"; do
    # Create a separate submission script for each species
    SCRIPT_NAME="submit_${SPEC}.sh"
    rm "$SCRIPT_NAME"
    cat << EOF > "$SCRIPT_NAME"
#!/bin/bash
#
#$ -N MSA_${SPEC}
#$ -l h_vmem=2G
#$ -q short.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e

# Paths specific to the species
AA="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/15_fetch_gene_sequences_IUPAC_SG" # input
RR="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/16_MS_alignment_IUPAC_${SPEC}" # output
SPL="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/00_sampleList_${SPEC}.txt" # samples to include in this MSA (one polyploid + diploids at a time)

# Remember initial path
SRCDIR_INI=$(pwd)

# Create output folder for the species
mkdir -p "\$RR"

# Gene list file
GL="\$SRCDIR_INI/00_gene_list_${SPEC}.txt" # the same for all species anyway, but just to be sure
#get gene list from fasta
cat /scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/15_fetch_gene_sequences_IUPAC_SG/Lpal_12561_01.genes.fa | \\
    grep '^>' | cut -f2 -d'>' > "\$GL"

# Read sample list
declare -A SAMPLE_LIST
i=1
while read -r LINE; do
   SAMPLE_LIST[\$i]=\$LINE
   i=\$((i + 1))
done < "\$SPL"

# Number of samples
N_SAMPLES=\${#SAMPLE_LIST[@]}

# Read gene list
declare -A GENE_LIST
i=1
while read -r LINE; do
   GENE_LIST[\$i]=\$LINE
   i=\$((i + 1))
done < "\$GL"

# Number of genes
N_GENES=\${#GENE_LIST[@]}

# Store sample file names in array
declare -A READS
for i in \$(seq 1 "\$N_SAMPLES"); do
    READS[\$i]="\${SAMPLE_LIST[\$i]}.genes.fa"
done

# Create fasta file containing sequence for a specific gene for all samples
for n in \$(seq 1 "\$N_GENES"); do
    GO_GENE=\${GENE_LIST[\$n]}
    GO_OUTFILE="\${RR}/\${GO_GENE}.genes.fa"
    rm -f "\$GO_OUTFILE"  # Ensure output file is empty at start

    for i in \$(seq 1 "\$N_SAMPLES"); do
        DNAFILE_GENES="\${READS[\$i]}"
        GO_SAMPLE="\${SAMPLE_LIST[\$i]}"

        header_AUX="\$GO_SAMPLE"
        body_AUX="\$(grep -A 1 "\$GO_GENE" "\$AA/\$DNAFILE_GENES" | grep -v "^>")"

        echo ">\$header_AUX" >> "\$GO_OUTFILE"
        echo "\$body_AUX" >> "\$GO_OUTFILE"
    done
done
EOF

    qsub $SCRIPT_NAME
    echo "Created and submitted submission script: $SCRIPT_NAME"

    
done
