# script to concatenate nexus files (concat_nexus.py)
# Run like this: python3 concat_nexus.py Core_species_combined_V1_17_12_2024_trimmed_edited_reduced_to_V5.nex All_species_V5_17_12_2024_checked_edited_trimmed_clean_reduced_to_V1.nex
import sys
from Bio import AlignIO

# Check if the user provided the required command-line arguments
if len(sys.argv) != 3:
    print("Usage: python script.py <file1.nex> <file2.nex>")
    sys.exit(1)

# Load the two NEXUS files from command-line arguments
file1 = sys.argv[1]
file2 = sys.argv[2]

# Parse the alignments
alignment1 = AlignIO.read(file1, "nexus")
alignment2 = AlignIO.read(file2, "nexus")

# Check that the taxa match in both files
taxa1 = [record.id for record in alignment1]
taxa2 = [record.id for record in alignment2]

if set(taxa1) != set(taxa2):
    raise ValueError("Taxa names in the two files do not match!")

# Create a dictionary to hold concatenated sequences
concatenated = {taxon: "" for taxon in taxa1}

# Add sequences from the first alignment
for record in alignment1:
    concatenated[record.id] += str(record.seq)

# Add sequences from the second alignment
for record in alignment2:
    concatenated[record.id] += str(record.seq)

# Determine alignment length
total_length = len(next(iter(concatenated.values())))

# Write the concatenated alignment to a new NEXUS file
output_file = "concatenated_alignment.nex"
with open(output_file, "w") as outfile:
    # Write NEXUS header
    outfile.write("#NEXUS\n\n")
    outfile.write("BEGIN DATA;\n")
    outfile.write(f"    DIMENSIONS NTAX={len(concatenated)} NCHAR={total_length};\n")
    outfile.write("    FORMAT DATATYPE=DNA MISSING=? GAP=-;\n")
    outfile.write("    MATRIX\n")
    
    # Write the sequences
    for taxon, sequence in concatenated.items():
        outfile.write(f"{taxon} {sequence}\n")
    
    outfile.write(";\nEND;\n")

print(f"Concatenated alignment written to {output_file}")
