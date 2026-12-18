#!/bin/bash
#SBATCH --job-name=RefG5_mt_ReadMapping_comb            # Job name
#SBATCH --output=RefG5_comb_mt_ReadMapping_output.log     # Output log file inside Spades directory
#SBATCH --error=RefG5_comb_mt_ReadMapping_error.log       # Error log file inside Spades directory
#SBATCH --nodes=1                                  # Number of nodes
#SBATCH --ntasks=1                                 # Number of tasks
#SBATCH --cpus-per-task=16                          # Number of CPU cores
#SBATCH --mem-per-cpu=25G                                  # Increased memory allocation
#SBATCH --time=1-00:00:00                            # Time limit (HH:MM:SS)
#SBATCH --account=nn9408k
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=samanep@uio.no

## Module versions are for nhm01
 
set -o errexit
set -o nounset

module --quiet purge

echo "Loading minimap2 module..."
module load minimap2/2.17-GCC-8.3.0

# Align HiFi reads to the reference
minimap2 -a Consensus_RefG5_mt_comb.fasta /storage/Samaneh/250422_LH00534.B.Project_Pazoki-DNA1-2025-03-10/LongReads/Hydro_RefG5_1run.fastq > aligned_reads_hifi_mt_comb.sam

# Load SAMtools module
echo "Loading SAMtools module..."
module load SAMtools/1.16.1-GCC-11.3.0

# Convert and sort the SAM file to BAM format
echo "Converting SAM to BAM and sorting..."
samtools view -b aligned_reads_hifi_mt_comb.sam | samtools sort -o aligned_reads_hifi_mt_comb.bam
samtools index aligned_reads_hifi_mt_comb.bam

echo "Alignment, conversion, and indexing complete."