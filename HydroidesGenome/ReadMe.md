# Genome assembly, annotation and mitochondrial genomes of Hydroides elegans

This folder contains the scripts used for the analyses conducted as part of the genome paper on Hydroides elegans. More details can be found in the paper itself.

## Analytical procedures

### Genome assembly and quality control

1. GenomeSizeEstimation_Smudgeplot_v1.1.sh: Bash script to estimate genome size and heterozygosity from k-mer coverage distributions (JellyFish v2.3, GenomeScope2) and to infer ploidy (Smudgeplot v0.2.4). Kmer size was set to 21.
2. AssemblyHifiAsm_QualityAssessment_v3.2.sh: Bash script for the de novo assembly of the HiFi reads with HiFiasm v0.25 (-s 0.32), conversion of the GFA files to FASTA (primary assembly and haplotigs 1 and 2), and the first quality check (QUAST v5.0.2, Merqury v1.3, BUSCO v5.4.7, Blobtools v3.1.4). The settings used were a query with genes from mitochondrial genome of _Platynereis dumerlii_ (NC_000931), an e-value of 1e-20 and keeping only the best hit (1). 
3. sbatch_Hydro_Filter.sh plus QC_Assembly_v1.2: Bash scripts for the removal of potential contaminants with Blobtools (filtering by coverage, GC content and contig length) and the quality check of the filtered assemblies.
4. PurgeDups_QualityAssessment_v4.0.sh: Bash script for the purging of heterozygous duplications from the filtered assemblies with Purge_dups v1.0.1 and the quality check of the filtered and purged assemblies.

### Heterozygosity among conserved genes (BUSCO loci)
5. BuscoAnalyses_v1.1.sh: Bash script to run BUSCO v6.0.0 in genome mode (lophotrochozoa_odb12) on the concatenated haplotigs 1 and 2 (filtered, before Purge_dups).
6. sbatch_extract_fna.sh: Bash script to extract the CDS of each multi-copy BUSCO locus from the BUSCO GFF files with gffread.
7. sbatch_Heterozygosity_among_BUSCO_seqs_1assembly.sh: Bash script to rename the sequence headers of each multi-copy BUSCO locus (<busco_id>_copy1, _copy2, …).
8. sbatch_Heterozygosity_align2distances.sh: Bash script to keep bi-allelic loci (exactly two copies), align them codon-aware with MACSE, and calculate the p-distance per locus and summary statistics (N loci, mean, median, minimum, maximum).

### Read coverage
9. CountReadlength.sh: Bash script to count the read length of each sequence read.

### Repeat annotation
10. RepeatModeling_v1.0.sh: Bash script for the de novo identification of repeats with RepeatModeler v2.0.6 (-LTRStruct).
11. RepeatMasking_v1.2.sh: Three rounds of masking with RepeatMasker (simple repeats, Dfam Metazoa, custom library), including ProcessRepeats and the repeat landscape plots.

### Gene annotation
12. Annotation_v1.1.sh: Bash script for protein-coding gene annotation on the soft-masked purged primary assembly: protein alignment with Miniprot, ab initio prediction with GALBA/AUGUSTUS, integration with EvidenceModeler, filtering of low-quality models (diamond v2.0.7, minimum ORF of 50 amino acids), functional annotation (InterProScan v5.62-94.0, diamond blastp against UniProt, merged with AGAT) and BUSCO completeness check in protein mode. Further setting applied were: proteins from the closely related species _Galeolaria caespitosa_, the uniprot database, the Spiralia OrthoDB12 database for the BUSCO analyses, and a minimal size of the ORF models of 50 aa.

### Mitochondrial genomes
13. Sbatch_mt_ReadMapping_comb_longRead.sh: Bash script to map the HiFi reads to the two mitochondrial consensus sequences with Minimap2 v2.17 and to sort and index the alignments with SAMtools v1.16.1.
14. Mitochondrial Annotation: Description of the annotation of the mitochondrial genomes with the MITOS2 web server (genetic code 5, RefSeq89 Metazoa), manual curation (cox1 as first gene; atp8 and nad4 recovered by alignment) and the generation of circular (Chloroplot) and linear (circularMT) genome maps. MITOS2 and the manual curation were not run as scripts.

