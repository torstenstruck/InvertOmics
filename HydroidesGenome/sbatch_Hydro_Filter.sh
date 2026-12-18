#!/bin/sh


set -o errexit


### filtering and QC on the primary assembly
module --quiet purge  # Reset the modules to the system default
module load Blobtools/3.1.4

#Primary
blobtools filter --query-string "gc--Min=0.330&gc--Max=0.420&MappedReads_Hydro_RefG5_1run.fastq_pri_asm.contigs.fasta.sorted_cov--Max=150&MappedReads_Hydro_RefG5_1run.fastq_pri_asm.contigs.fasta.sorted_cov--Min=50.0&length--Min=100000" --fasta ./Hydro_RefG5_1run.fastq_pri_asm.contigs.fasta --output BlobDir_Filtered_pri ./BlobtoolsResults_Primary

sh QC_Assembly_v1.2.sh \
 Hydro_RefG5_1run.fastq \
 Hydro_RefG5_1run.fastq_pri_asm.contigs.filtered.fasta \
 Hydro_RefG5_1run.fastq.meryl \
 Filter_Primary 1e-20 1 64 yes yes yes yes > QC_Assembly_Filter2_Pri.out

#Haplotig1
blobtools filter --query-string "gc--Min=0.336&gc--Max=0.400&length--Max=58500000&MappedReads_Hydro_RefG5_1run.fastq_hap1_asm.contigs.fasta.sorted_cov--Min=50.0&MappedReads_Hydro_RefG5_1run.fastq_hap1_asm.contigs.fasta.sorted_cov--Max=120&length--Min=100000" --fasta ./Hydro_RefG5_1run.fastq_hap1_asm.contigs.fasta --output BlobDir_Filtered_hap1 ./BlobtoolsResults_Haplotig1

sh QC_Assembly_v1.2.sh \
 Hydro_RefG5_1run.fastq \
 Hydro_RefG5_1run.fastq_hap1_asm.contigs.filtered.fasta \
 Hydro_RefG5_1run.fastq.meryl \
 Filter_hap1 1e-20 1 64 yes yes yes yes > QC_Assembly_Filter2_hap1.out

#Haplotig2

blobtools filter --query-string "gc--Min=0.336&gc--Max=0.399&length--Min=100000&MappedReads_Hydro_RefG5_1run.fastq_hap2_asm.contigs.fasta.sorted_cov--Min=56.9&MappedReads_Hydro_RefG5_1run.fastq_hap2_asm.contigs.fasta.sorted_cov--Max=177" --fasta ./Hydro_RefG5_1run.fastq_hap2_asm.contigs.fasta --output BlobDir_Filtered_hap2 ./BlobtoolsResults_Haplotig2

sh QC_Assembly_v1.2.sh \
 Hydro_RefG5_1run.fastq \
 Hydro_RefG5_1run.fastq_hap2_asm.contigs.filtered.fasta \
 Hydro_RefG5_1run.fastq.meryl \
 Filter_hap2 1e-20 1 64 yes yes yes yes > QC_Assembly_Filter2_hap2.out
