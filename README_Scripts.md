# Title of the repository: Hybridization and Polyploidy shaped the Evolutionary History of a Complex of Cryptic Species in European Woodrushes (Luzula sect. Luzula)

---

*Brief summary of repository contents.*

Script archive for:\
**Hybridization and Polyploidy shaped the Evolutionary History of a Complex of Cryptic Species in European Woodrushes (Luzula sect. Luzula)**
by Valentin Heimer, Pau Carnicero, Carolina Carrizo García, Andreas Hilpold, Jasna Dolenc Koce, J. Luis Leal, Mingai Li, Claudio Varotto, Peter Schönswetter, Božo Frajman

This repository contains scripts to process genomic data derived from ddRADseq and Sanger sequencing of plastid regions. For each analysis, the most scripts that should allow replication of the workflow are included. Datasets used for these analyses are organized in a corresponding structure available on Dryad (http://datadryad.org/share/t4ST2MaMXSx_i-COh6hEFPAhCOm15xffpAA3yfOEkbk). Demultiplexed ddRADseq reads are available from NCBI under BioProjects PRJNA1225458 and PRJNA1313421.

 In the present work, we analyze a large-scale (n = 1,002) genomic dataset of European species of Luzula sect. Luzula to disentangle their evolutionary history. We first reconstructed phylogenetic relationships and assessed gene flow among diploids, establishing a baseline for investigating the origin of polyploids. By analyzing patterns of genotype frequencies and genetic affinities to diploids, we then inferred the most likely parental species of polyploids.

\##################################################

## Description of the repository structure

### Summary of the repository

Scripts in this repository are structured into four subfolders (00.Demultiplexing_Alignment, 01.Diploids, 02.MixedPloidy, 03.Tetraploids) corresponding to the different datasets analyzed in the manuscript.
Each of these subfolders contains separate folders for every analysis performed, which contain the most relevant scripts to produce the results presented in the manuscript.


### Schema of data archive


Scripts/
├── 00.Demultiplexing_Alignment
│   ├── 01.Demultiplexing.md
│   └── 02.Alignment.md
├── 01.Diploids
│   ├── 00.STACKS
│   │   └── 01.STACKS.md
│   ├── 01.IQTREE
│   │   └── 01.IQ-TREE.md
│   ├── 02.SNAPP
│   │   └── 02.SNAPP.md
│   ├── 03.STRUCTURE
│   │   └── 03.STRUCTURE.md
│   └── 04.Dsuite
│       └── 04.Dsuite.md
├── 02.MixedPloidy
│   ├── 00.GATK
│   │   └── 01.GATK.md
│   ├── 01.IQTREE
│   │   └── 01.IQ-TREE.md
│   ├── 02.Dsuite
│   │   └── 02.Dsuite.md
│   ├── 03.STRUCTURE
│   │   ├── All_samples
│   │   │   ├── 03a.vcf_to_structure_hexa.py
│   │   │   └── 03.STRUCTURE.md
│   │   └── Balanced_subset
│   │       ├── 03a.vcf_to_structure_hexa.py
│   │       └── 03.STRUCTURE.md
│   ├── 04.Polyrelatedness
│   │   ├── 04a.Plot_Polyrelatedness.R
│   │   └── 04.Poylrelatedness.md
│   ├── 05.Treemix
│   │   ├── 05a.Step1_TreeMix.sh
│   │   ├── 05b.Step2_4_TreeMix.R
│   │   ├── 05c.Step3_TreeMix.sh
│   │   ├── 05d.TreeMix_functions.R
│   │   └── 05.Treemix.md
│   ├── 06.Genomic_polarization
│   │   ├── PART_1
│   │   │   ├── 00_mergevcf_AllSamples_RAW_NOPL-vcfs.list
│   │   │   ├── 00_mergevcf_AllSamples_RAW-vcfs.list
│   │   │   ├── 00_sampleList_diploid.txt
│   │   │   ├── 00_sampleList_hexaploid.txt
│   │   │   ├── 00_sampleList_MERGED.txt
│   │   │   ├── 00_sampleList_tetraploid.txt
│   │   │   ├── 00_sampleList.txt
│   │   │   ├── 01_Genotyping_per_sample_VH.sh
│   │   │   ├── 02b_SelectVariants_SINGLE_Phylogeny_query.sh
│   │   │   ├── 02_SelectVariants_SINGLE_MAIN.sh
│   │   │   ├── 03_glean_number_variants_by_type_SINGLE_Phylogeny_MAIN.sh
│   │   │   ├── 04b_fix_invariant_sites_Phylogeny_query.sh
│   │   │   ├── 04_fix_invariant_sites_SINGLE_MAIN.sh
│   │   │   ├── 04s_fix_invariant_sites_NOFilter.py
│   │   │   ├── 05_glean_number_variants_by_type_SINGLE_Phylogeny_MAIN.sh
│   │   │   ├── 06b_mergeVCFs_query.sh
│   │   │   ├── 06_mergeVCFs_MAIN.sh
│   │   │   ├── 07b_VCF_depthFilter_query.sh
│   │   │   ├── 07_VCF_depthFilter_MAIN.sh
│   │   │   ├── 08_glean_number_variants_by_type_MERGED_Phylogeny_MAIN.sh
│   │   │   ├── 09_generate_pseudo_annotation.R
│   │   │   ├── 10_get_regions_per_chromosome_from_pseudo_annotation.R
│   │   │   ├── 11b_FilterVariants_HF_tranche2_Phylogeny_SINGLE_query.sh
│   │   │   ├── 11_FilterVariants_HF_SINGLE_MAIN.sh
│   │   │   ├── 12_glean_number_variants_by_type_Phylogeny_SINGLE_MAIN.sh
│   │   │   ├── 13b_fix_invariant_sites_Phylogeny_query.sh
│   │   │   ├── 13_fix_invariant_sites_SINGLE_MAIN.sh
│   │   │   ├── 13s_fix_invariant_sites.py
│   │   │   ├── 14b_VCFstats_single-VCF_Phylogeny_query.sh
│   │   │   ├── 14_VCFstats_single-VCF_SINGLE_MAIN.sh
│   │   │   ├── 15_glean_VCFstats_single-VCF.sh
│   │   │   ├── Glean_number_variants_03_after_SelectVariants_SINGLE_OUT.txt
│   │   │   ├── Glean_number_variants_05_after_fix_invariant_sites_SINGLE_OUT.txt
│   │   │   ├── Glean_number_variants_08_after_merge_vcfs.txt
│   │   │   ├── Glean_number_variants_12_FilterVariants_HF_SINGLE.txt
│   │   │   ├── Glean_number_variants_15_glean_VCFstats_single-VCF.txt
│   │   │   ├── pseudo_annotation.bed
│   │   │   └── pseudo_annotation_CLEAN.bed
│   │   └── PART_2
│   │       ├── P01_consensus_seq
│   │       │   ├── 00_sampleList.txt
│   │       │   ├── 01b_bcftools-consensus-IUPAC_RadSeq_query.sh
│   │       │   ├── 01_bcftools-consensus-IUPAC_RadSeq_MAIN.sh
│   │       │   ├── 03b_multiline_to_sinlge_line_FASTA_converter_query.sh
│   │       │   ├── 03_multiline_to_sinlge_line_FASTA_converter_MAIN.sh
│   │       │   └── summary_IUPAC_fasta.txt
│   │       ├── P02_fetch_locus_sequences
│   │       │   ├── 01b_fetch_locus_sequences_query.sh
│   │       │   └── 01_fetch_locus_sequences_MAIN.sh
│   │       ├── P03_MS_alignment
│   │       │   ├── 01_Create_multispecies_fasta.sh
│   │       │   └── 02_filter-masked_MAIN.sh
│   │       └── P04_polarize
│   │           ├── 01b_polarize_TETRA_query.sh
│   │           ├── 01_polarize_TETRA_MAIN.sh
│   │           ├── 01s_polarizeTETRA.py
│   │           ├── 02b_IQ-TREE2_SINGLElocus_ultrafastBS_SLIM_query.sh
│   │           ├── 02_IQ-TREE2_SINGLElocus_ultrafastBS_SLIM_MAIN.sh
│   │           ├── 03_get_number_informative_loci_MAIN.sh
│   │           ├── 04_MAX_locus_list_IQ-TREE2_MAIN.sh
│   │           ├── 05_pre-Astral_SINGLElocus_MAIN.sh
│   │           ├── 06_Astral_SINGLElocus_MAIN.sh
│   │           ├── 07_Polyploid_pairing_analysis.sh
│   │           ├── 07s_Polyploid_pairing_analysis.R
│   │           └── 08_infer_polyploid_pairing_weights.R
│   └── 07.Plastid_trees
│       ├── 07a.Reduce_alignments.sh
│       ├── 07b.concat_nexus.py
│       ├── 07c.IQTREE_plastid.md
│       └── 07d.Haplotype_map.R
└── 03.Tetraploids
    ├── 01.nQuire
    │   ├── 01a.visualize_nQuire.R
    │   └── 01.nQuire.md
    ├── 02.GTFrequencies
    │   ├── 02a.Plot_GT_freqs.R
    │   └── 02.Extract_AF_AC.md
    └── 03.STRUCTURE
        ├── 03a.vcf_to_structure.py
        └── 03.STRUCTURE.md
