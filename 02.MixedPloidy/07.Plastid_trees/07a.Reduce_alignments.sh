#### 1. Reduce files to contain the same samples
#### Reduce_alignments.sh ####
# Run like this: bash Reduce_alignments.sh Core_species_combined_V1_17_12_2024_trimmed_edited.nex All_species_V5_17_12_2024_checked_edited_trimmed_clean
# get sample names from alignment and reduce other alignment to contain only these
# requires both files to be in the same folder
#!/bin/bash

# Ensure the script is called with two arguments
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <first_alignment_file> <second_alignment_file>"
    exit 1
fi

# Assign command-line arguments to variables (remove .nex extension if present)
FIRST_ALIGNMENT=$(basename "$1" .nex)
SECOND_ALIGNMENT=$(basename "$2" .nex)

echo "First alignment base name: $FIRST_ALIGNMENT"
echo "Second alignment base name: $SECOND_ALIGNMENT"


##### 1. Reduce V5 alignment #####

# Get names from the first alignment
awk '{print $1}' "${FIRST_ALIGNMENT}.nex" | cut -d _ -f 1,2,3 | sed "s/'//g" | grep 'L' | sort | uniq > samples_V1 # sed to remove leading ' in sample names

# Reduce the second alignment to match the first alignment
>${SECOND_ALIGNMENT}_reduced_to_V1.nex
# Add Nexus header
head -n 7 "${SECOND_ALIGNMENT}.nex" > header_V5
cat header_V5 > "${SECOND_ALIGNMENT}_reduced_to_V1.nex"

# Add sequences for matching samples
while read -r SAMPLE; do
    echo "Processing sample: $SAMPLE"
    grep "$SAMPLE" "${SECOND_ALIGNMENT}.nex" >> "${SECOND_ALIGNMENT}_reduced_to_V1.nex" 
done < samples_V1

# Update number of taxa in the second alignment
Ntax_V5=$(tail -n +8 "${SECOND_ALIGNMENT}_reduced_to_V1.nex" | wc -l)
Ntax_V5_old=$(grep "NTAX" "${SECOND_ALIGNMENT}.nex" | awk '{print $2}')
sed -i "s/${Ntax_V5_old}/NTAX=${Ntax_V5}/g" "${SECOND_ALIGNMENT}_reduced_to_V1.nex"

# Add Nexus footer
tail -n 20 "${SECOND_ALIGNMENT}.nex" > footer_V5
cat footer_V5 >> "${SECOND_ALIGNMENT}_reduced_to_V1.nex"

# Check sample names and identify duplicates
grep 'L' "${SECOND_ALIGNMENT}_reduced_to_V1.nex" | awk '{print $1}'
awk '{print $1}' "${SECOND_ALIGNMENT}_reduced_to_V1.nex" | grep '^L' | sort | uniq -d


##### 2. Reduce V1 alignment #####

# Subset the first alignment to match the reduced second alignment
awk '{print $1}' "${SECOND_ALIGNMENT}_reduced_to_V1.nex" | cut -d _ -f 1,2,3 | grep 'L' > samples_V5

# Add header to the reduced first alignment
>${FIRST_ALIGNMENT}_reduced_to_V5.nex
head -n 7 "${FIRST_ALIGNMENT}.nex" > header_V1
cat header_V1 > "${FIRST_ALIGNMENT}_reduced_to_V5.nex"

# Add sequences for matching samples
while read -r SAMPLE; do
    echo "Processing sample: $SAMPLE"
    grep "$SAMPLE" "${FIRST_ALIGNMENT}.nex" >> "${FIRST_ALIGNMENT}_reduced_to_V5.nex"
done < samples_V5

# Update number of taxa in the first alignment
Ntax_V1=$(tail -n +8 "${FIRST_ALIGNMENT}_reduced_to_V5.nex" | wc -l)
Ntax_V1_old=$(grep "NTAX" "${FIRST_ALIGNMENT}.nex" | awk '{print $2}')
sed -i "s/${Ntax_V1_old}/NTAX=${Ntax_V1}/g" "${FIRST_ALIGNMENT}_reduced_to_V5.nex"

# Add Nexus footer
tail -n 20 "${FIRST_ALIGNMENT}.nex" > footer_V1
cat footer_V1 >> "${FIRST_ALIGNMENT}_reduced_to_V5.nex"

# Check sample names and identify duplicates
grep 'L' "${FIRST_ALIGNMENT}_reduced_to_V5.nex" | awk '{print $1}'
awk '{print $1}' "${FIRST_ALIGNMENT}_reduced_to_V5.nex" | grep '^L' | sort | uniq -d

