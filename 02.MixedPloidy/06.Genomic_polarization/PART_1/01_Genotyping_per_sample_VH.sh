##### Individual genotpying using GATK and 24 regions (each chromosome split into four regions) #####

# Genotype individual gvcf
# Important notice: vcf must contain invariant sites if used for pyhlogenomic analyses! Remove invariant later if needed

while read -r SAMPLE _; do
echo $SAMPLE
rm  sub_GATK_GenotypeGVCFs_${SAMPLE}.sh 
echo -e "
#!/bin/bash
#$ -N GATK_Genotype_$(echo ${SAMPLE} | sed 's/:/_/g')
#$ -l h_vmem=20G
#$ -q std.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e


wd="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/GATK"
reference_folder="/scratch/c7171227/LUZALP/3RAD/Data/reference/reference/GATK"
input="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/GATK/out/gvcf"
output="/scratch/c7171227/LUZALP/3RAD/Analysis/Core/GATK/out/vcf/polarization"
reference=\$reference_folder/Lsyl_OX326961.1_genome.fasta

cd \$wd
SAMPLE=$SAMPLE

module load gatk/4.2.5.0

gatk --java-options "\""-Xmx18g"\"" GenotypeGVCFs \
   -R \$reference \
   -all-sites \
   -L GenotypeGVCFs_intervals.list \
   -V \${input}/${SAMPLE}.g.vcf.gz \
   -O \${output}/\${SAMPLE}.vcf.gz 


" >> sub_GATK_GenotypeGVCFs_${SAMPLE}.sh 
done < 00_sampleList.txt


# submit all jobs
while read -r SAMPLE _; do
qsub sub_GATK_GenotypeGVCFs_${SAMPLE}.sh 
done < 00_sampleList.txt
