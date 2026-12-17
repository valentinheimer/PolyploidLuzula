# Load required library
library(dplyr)

# Read the bedfile
bed_data <- read.table("pseudo_annotation.bed", header = TRUE, stringsAsFactors = FALSE)

# Ensure column names are correct
colnames(bed_data) <- c("chr", "start", "stop", "Nsnp", "length")

# Function to divide chromosome into regions with approximately equal SNP counts
split_into_equal_snp_regions <- function(chrom_data, n_regions = 20) {
  total_snps <- sum(chrom_data$Nsnp)
  snps_per_region <- total_snps %/% n_regions  # Integer division for exact SNP target
  
  # Initialize an empty data frame for new regions
  new_regions <- data.frame(chr = character(), start = numeric(), stop = numeric(), Nsnp = numeric(), length = numeric(), stringsAsFactors = FALSE)
  
  current_start <- chrom_data$start[1]
  current_snps <- 0
  current_length <- 0
  region_counter <- 1
  
  for (i in 1:nrow(chrom_data)) {
    row <- chrom_data[i, ]
    remaining_snps_needed <- snps_per_region - current_snps
    
    if (row$Nsnp >= remaining_snps_needed) {
      # Calculate where to end the region within this row
      fraction_of_row_used <- remaining_snps_needed / row$Nsnp
      split_position <- as.integer(row$start + (row$stop - row$start) * fraction_of_row_used)
      
      # Create a region with integer SNP counts
      new_region <- data.frame(chr = row$chr,
                               start = current_start,
                               stop = split_position,
                               Nsnp = current_snps + remaining_snps_needed,
                               length = current_length + (split_position - current_start))
      new_regions <- rbind(new_regions, new_region)
      
      # Reset for the next region, starting at the new position
      current_start <- split_position + 1
      current_snps <- row$Nsnp - remaining_snps_needed
      current_length <- row$stop - split_position
      
      # Increment region counter
      region_counter <- region_counter + 1
      if (region_counter > n_regions) break
    } else {
      # Accumulate SNPs and length for the current region
      current_snps <- current_snps + row$Nsnp
      current_length <- current_length + (row$stop - row$start)
    }
  }
  
  return(new_regions)
}

# Split data by chromosome into a list of data frames
chrom_groups <- bed_data %>%
  group_by(chr) %>%
  group_split()

# Apply the function to each chromosome group
results_list <- lapply(chrom_groups, function(chrom_data) {
  split_into_equal_snp_regions(chrom_data)
})

# Combine the results back into one data frame
result <- do.call(rbind, results_list)

# Check that total SNPs match
cat("Original total SNPs:", sum(bed_data$Nsnp), "\n")
cat("New total SNPs:", sum(result$Nsnp), "\n")
cat("Difference:", sum(bed_data$Nsnp) - sum(result$Nsnp), "\n")

# Write the output to a new file
write.table(result, "pseudo_annotation_regions_per_chrom.bed", sep = "\t", row.names = FALSE, quote = FALSE)
