#!/usr/bin/env python3
import pysam
import random
import sys

if len(sys.argv) < 3:
    print(f"Usage: {sys.argv[0]} input.vcf.gz output.vcf.gz")
    sys.exit(1)

input_vcf = sys.argv[1]
output_vcf = sys.argv[2]

# Open VCF file with pysam
vcf_in = pysam.VariantFile(input_vcf, "r")
vcf_out = pysam.VariantFile(output_vcf, "wz", header=vcf_in.header)

locus_snps = []
last_chrom = None
last_pos = None

def flush_locus(snplist):
    """Write one random SNP from the current locus to output"""
    if snplist:
        record = random.choice(snplist)
        vcf_out.write(record)

for rec in vcf_in:
    chrom = rec.chrom
    pos = rec.pos

    if last_chrom is None:
        # first SNP
        last_chrom = chrom
        last_pos = pos
        locus_snps = [rec]
        continue

    # If SNP is within 270 bp of last locus start and same chromosome → same locus
    if chrom == last_chrom and pos - last_pos <= 270:
        locus_snps.append(rec)
    else:
        # New locus → flush old locus and start new one
        flush_locus(locus_snps)
        locus_snps = [rec]
        last_chrom = chrom
        last_pos = pos

# flush the last locus
flush_locus(locus_snps)

vcf_in.close()
vcf_out.close()

