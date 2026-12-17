#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   ./private_alleles_bcftools.sh input.vcf popmap.txt [--exclude-ref]
#
# popmap.txt must have two columns: SAMPLE_ID<whitespace>POPULATION
# Example:
# sampleA POP1
# sampleB POP1
# sampleC POP2

VCF="$1"
POPMAP="$2"
EXCLUDE_REF="${3:-}"

command -v bcftools >/dev/null 2>&1 || { echo "bcftools not found in PATH"; exit 1; }

# get samples in VCF (in VCF order)
samples_line=$(bcftools query -l "$VCF" | paste -sd $'\t' -)
if [ -z "$samples_line" ]; then
  echo "No samples found in VCF (bcftools query -l returned empty)."
  exit 1
fi

# temp file for genotype table (will include header)
tmpfile=$(mktemp /tmp/genotypes.XXXXXX.tsv)
trap 'rm -f "$tmpfile"' EXIT

# header
printf "CHROM\tPOS\t%s\n" "$samples_line" > "$tmpfile"

# genotypes in same sample order (one line per variant)
bcftools query -f '%CHROM\t%POS[\t%GT]\n' "$VCF" >> "$tmpfile"

# AWK: read popmap, check sample mapping, count private alleles per population
awk -v popmap="$POPMAP" -v exclude_ref="$EXCLUDE_REF" '
BEGIN {
    FS = OFS = "\t"
    # read popmap without using "next" in BEGIN
    while ((getline line < popmap) > 0) {
        # ignore comments/blank lines
        if (line !~ /^[[:space:]]*#/ && line !~ /^[[:space:]]*$/) {
            n = split(line, a, /[[:space:]]+/)
            if (n >= 2) {
                sample = a[1]
                population = a[2]
                pop_of_sample[sample] = population
                pops_seen[population] = 1
            }
        }
    }
    close(popmap)
}
NR==1 {
    # header: sample names in fields 3..NF
    for (i=3; i<=NF; i++) sample_name[i] = $i
    next
}
{
    # per-variant processing
    delete alleles_seen
    for (i=3; i<=NF; i++) {
        s = sample_name[i]
        p = (s in pop_of_sample) ? pop_of_sample[s] : ""
        if (p == "" || $i == "") continue
        gt = $i
        gsub(/[\/|]/, " ", gt)   # separate alleles by spaces
        delete tmp_alleles
        n = split(gt, tmp_alleles, " ")
        for (j=1; j<=n; j++) {
            allele = tmp_alleles[j]
            if (allele == ".") continue
            alleles_seen[allele] = 1
            present[p, allele] = 1
        }
    }

    # check which alleles are private
    for (allele in alleles_seen) {
        if (exclude_ref == "--exclude-ref" && allele == "0") continue
        count_pops = 0
        owner = ""
        for (p in pops_seen) {
            if ((p, allele) in present) {
                count_pops++
                owner = p
                if (count_pops > 1) break
            }
        }
        if (count_pops == 1) priv[owner]++
    }

    # clear present array for this variant
    for (p in pops_seen) {
        for (allele in alleles_seen) delete present[p, allele]
    }
}
END {
    # print counts per population
    for (p in pops_seen) {
        printf "%s\t%d\n", p, (p in priv ? priv[p] : 0)
    }
}
' "$tmpfile" | sort
