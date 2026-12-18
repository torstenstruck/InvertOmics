#!/bin/sh

# (c) Torsten Hugo Struck @14.02.2026

set -o errexit

### Usage of pipeline ###
# sh QC_Assembly_v1.1.sh [Path and name to fastq file] [Name of assembly file] [Name to meryl database] [Name of extension to results] [e value] [Maximum number of hits] [Maximum number of threads] [Run Quast] [Run Merqury] [Run BUSCO] [Run Blobtools] > FilteredDatasets_QualityAssessment_Pipeline.out
#
# 1) Path and name of fastq file: name of the fastq or fasta used for the original assembly pipeline
# 2) Name of assembly file: name of the fasta file to be used for assessing the quality
# 3) Name of meryl database: name of the meryl database (.meryl) to be used for the merqury analyses (assuming that it is in the same folder from which the analysis is started; if this is not the case then provide the path before the name)
# 4) Name of extension to results: Name of the extension to the results folders (e.g., Hifi_Primary or Purged_Hap1)
# 5) e value: the e value to be used for the different blast searches (e.g., 1e-20)
# 6) Maximum number of hits: the maximum number of hits to be saved in the blast searches (e.g., 1)
# 7) Maximum number of threads: the maximum number of threads that should be used (e.g., 64) IMPORTANT NOTE: It must be an even number!!!
# 8) Run Quast: yes or no, if Quast analyses shall be done 
# 9) Run Merqury: yes or no, if Merqury analyses shall be done 
# 10) Run BUSCO: yes or no, if BUSCO analyses shall be done 
# 11) Run Blobtools: yes or no, if Blobtools analyses shall be done 
#
# example of usage: sh QC_Assembly_v1.1.sh ../reads.fastq assembly.fasta reads.fastq.meryl Hifi_Primary 1e-20 1 64 yes yes yes no > QC_Assembly.out
#
# IMPORTANT NOTE: The parameters have to be provided in this order and a value for each parameter has to be provided!!!
# IMPORTANT NOTE: If you do changes to the script ALWAYS save the file under a different name. Do NOT modify this master script.
# IMPORTANT NOTE: Recovery points have still to be implemented.

### Version history ###
# v1.0: Based on FilteredDatasets_QualityAssessment_v4.0.sh; using Diamond instead of blast suite; additionally, intension is that it is called each time separately after assembly, filtering or purging
# v1.1: Made the diamond search and minimap2 consecutive instead of parallel; allows all threads for both processes instead of half; introduced checks for the input arguments; made each QC step selectable via the command line with "yes" and "no" options for Quast, Merqury, BUSCO and Blobtools; moved BUSCO analysis to a function and added a check in the Blobtool analyses if the relevant BUSCO file exists, if not a BUSCO analysis is run first 
# v1.2: Fix a mistake with the BUSCO assignment in Blobtools, fixing an issue with one of the Blobtool folders

#!/usr/bin/env bash

# Check that 11 arguments are provided
if [ "$#" -ne 11 ]; then
    echo "ERROR: 11 arguments are required after the script name 'QC_Assembly_v1.1.sh'."
    echo "Usage:"
    echo "  sh QC_Assembly_v1.1.sh FASTQ ASS MERYL EXTENSION EVALUE MAXHITS THREADS QUAST_ANA MERQURY_ANA BUSCO_ANA BLOBTOOLS_ANA"
    exit 1
fi

### Variables ###
FASTQ=$1
ASS=$2
MERYL=$3
EXTENSION=$4
EVALUE=$5
MAXHITS=$6
THREADS=$7
# Normalize yes/no flags to lowercase immediately
QUAST_ANA=$(echo "$8"  | tr '[:upper:]' '[:lower:]')
MERQURY_ANA=$(echo "$9" | tr '[:upper:]' '[:lower:]')
BUSCO_ANA=$(echo "${10}" | tr '[:upper:]' '[:lower:]')
BLOBTOOLS_ANA=$(echo "${11}" | tr '[:upper:]' '[:lower:]')

SECONDS=0

############################
# BASIC FILE/DIR CHECKS
############################

# FASTQ: file must exist and be non-empty
if [ ! -s "$FASTQ" ]; then
    echo "ERROR: FASTQ file '$FASTQ' does not exist or is empty."
    exit 1
fi

# ASS: file must exist and be non-empty
if [ ! -s "$ASS" ]; then
    echo "ERROR: Assembly FASTA file '$ASS' does not exist or is empty."
    exit 1
fi

# MERYL: must be a non-empty directory
if [ ! -d "$MERYL" ]; then
    echo "ERROR: MERYL '$MERYL' must be an existing directory."
    exit 1
fi
# Check directory is not empty
if ! ls -A "$MERYL" >/dev/null 2>&1; then
    echo "ERROR: MERYL directory '$MERYL' exists but is empty."
    exit 1
fi

############################
# EVALUE AND MAXHITS CHECKS
############################

# EVALUE: must be a positive number acceptable to BLAST/DIAMOND
# Allow forms like: 1, 1.0, 0.001, 1e-5, 1E-5
if ! [[ "$EVALUE" =~ ^([0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?)$ ]]; then
    echo "ERROR: EVALUE '$EVALUE' is not a valid numeric value (e.g. 1e-5, 0.001, 1)."
    exit 1
fi

# MAXHITS: positive integer
if ! [[ "$MAXHITS" =~ ^[0-9]+$ ]] || [ "$MAXHITS" -le 0 ]; then
    echo "ERROR: MAXHITS '$MAXHITS' must be a positive integer."
    exit 1
fi

############################
# THREADS CHECK
############################

# THREADS: numeric and divisible by 2
if ! [[ "$THREADS" =~ ^[0-9]+$ ]]; then
    echo "ERROR: THREADS '$THREADS' must be an integer."
    exit 1
fi

if [ $((THREADS % 2)) -ne 0 ]; then
    echo "ERROR: THREADS '$THREADS' must be divisible by 2."
    exit 1
fi

############################
# YES/NO CHECKS (QUAST, MERQURY, BUSCO, BLOBTOOLS)
############################

check_yes_no() {
    local var_name="$1"
    local value="$2"

    if [ "$value" != "yes" ] && [ "$value" != "no" ]; then
        echo "ERROR: $var_name must be 'yes' or 'no' (case-insensitive), but got '$value'."
        exit 1
    fi
}

check_yes_no "QUAST_ANA"    "$QUAST_ANA"
check_yes_no "MERQURY_ANA"  "$MERQURY_ANA"
check_yes_no "BUSCO_ANA"    "$BUSCO_ANA"
check_yes_no "BLOBTOOLS_ANA" "$BLOBTOOLS_ANA"

# print out settings for the pipeline to the log
echo -e "The pipeline was called as follows:" > QC_Assembly.log
echo -e "sh QC_Assembly_v1.1.sh ${FASTQ} ${ASS} ${MERYL} ${EXTENSION} ${EVALUE} ${MAXHITS} ${THREADS} ${QUAST_ANA} ${MERQURY_ANA} ${BUSCO_ANA} ${BLOBTOOLS_ANA}" >> QC_Assembly.log
echo -e "Name and path of the fastq file: ${FASTQ}" >> QC_Assembly.log
echo -e "Name of the fasta file: ${ASS}" >> QC_Assembly.log
echo -e "Name of the meryl database: ${MERYL}" >> QC_Assembly.log
echo -e "Name of extension: ${EXTENSION}" >> QC_Assembly.log
echo -e "e value: ${EVALUE}" >> QC_Assembly.log
echo -e "Maximum number of saved blast hits: ${MAXHITS}" >> QC_Assembly.log
echo -e "Maximum number of threads: ${THREADS}" >> QC_Assembly.log
echo -e "Run Quast analysis: ${QUAST_ANA}" >> QC_Assembly.log
echo -e "Run Merqury analysis: ${MERQURY_ANA}" >> QC_Assembly.log
echo -e "Run BUSCO analysis: ${BUSCO_ANA}" >> QC_Assembly.log
echo -e "Run Blobtools analysis: ${BLOBTOOLS_ANA}" >> QC_Assembly.log
DATE=$(date)
echo -e "\nPipeline was started: $DATE" >> QC_Assembly.log 

### Different subscripts used during the script ###
function BuscoAnalyses () {
# Set the local variables
local ASSEMBLY=$1

  module --quiet purge
  module load BUSCO/5.4.7-foss-2022b 
  export AUGUSTUS_CONFIG_PATH=/storage/ConfigFiles/BRAKER2/config/
  export BUSCO_CONFIG_FILE=/storage/ConfigFiles/BUSCO/config.ini

  # set the BUSCO settings
  busco -i ${ASSEMBLY} -l metazoa_odb10 --out BUSCO_Metazoa_Filtered -m geno -c ${THREADS} -f > Busco_${ASSEMBLY}.log

  ### Sorting results ###
  mv Busco_${ASSEMBLY}.log BUSCO_Metazoa_Filtered/

  ### Renaming to user-specified extension
  mv BUSCO_Metazoa_Filtered/ BUSCO_Metazoa_$EXTENSION/

}

function Map_reads_to_assembly () {
# Set the local variables
local ASSEMBLY=$1

module load minimap2/2.29-GCCcore-13.3.0
module load SAMtools/1.21-GCC-13.3.0
minimap2 -ax map-pb -t ${THREADS}  ${ASSEMBLY} ${FASTQ} | samtools view -buS - | samtools sort - -o MappedReads_${ASSEMBLY}.sorted.bam
samtools index MappedReads_${ASSEMBLY}.sorted.bam 
samtools index -c MappedReads_${ASSEMBLY}.sorted.bam
samtools stats MappedReads_${ASSEMBLY}.sorted.bam > MappedReads_${ASSEMBLY}.sorted.bam.stats
grep ^COV MappedReads_${ASSEMBLY}.sorted.bam.stats | cut -f 2- > MappedReads_${ASSEMBLY}.sorted.bam.stats.coverage
module load gnuplot/5.2.8-GCCcore-8.3.0
plot-bamstats -p MappedReads_${ASSEMBLY}.sorted.bam.sorted.bam.stats.vis MappedReads_${ASSEMBLY}.sorted.bam.stats
echo -e "Mapping ended at time $(date).\n"
}

function BlobtoolAnalyses () {
# Set the local variables
local ASSEMBLY=$1

module load DIAMOND/2.0.7-GCC-10.2.0 

# Generate Diamond hit table for Blobtool analyses and map the reads to the assembly
echo -e "Diamond search started at $(date)"
diamond blastx \
        --query ${ASSEMBLY} \
        --db /storage/InvertOmics/00_Scripts/01_Databases/Diamond_search/uniprot_sprot_tax.dmnd \
        --outfmt 6 qseqid staxids bitscore qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
        --sensitive \
        --max-target-seqs ${MAXHITS} \
        --evalue ${EVALUE} \
        --threads ${THREADS} \
        > ${ASSEMBLY}.blobplot.diamond.out
echo -e "Diamond search ended and mapping started at $(date)"
Map_reads_to_assembly ${ASSEMBLY}
echo -e "Mapping ended at time $(date).\n"

### Run actual blobtool analyses ###
module load blobtoolkit/4.4.6

#Create the BlobtoolsResults folder containing the assembly
blobtools create --fasta ${ASSEMBLY} BlobtoolsResults_Filtered
#Add Diamond hit information to the BlobtoolsResults folder
blobtools add --hits ${ASSEMBLY}.blobplot.diamond.out --taxrule bestsumorder --taxdump ./taxdump BlobtoolsResults_Filtered
#Add mapping coverage to the BlobtoolsResults folder
blobtools add --cov MappedReads_${ASSEMBLY}.sorted.bam BlobtoolsResults_Filtered
#Add BUSCO scores to the BlobtoolsResults folder
BUSCO_FILE="./BUSCO_Metazoa_${EXTENSION}/run_metazoa_odb10/full_table.tsv"

if [ -s "$BUSCO_FILE" ]; then
    # File exists and is not empty
    blobtools add --busco "$BUSCO_FILE" BlobtoolsResults_Filtered
else
    # File does not exist or is empty
    echo "The BUSCO file could not be found, running therefore now first a BUSCO analysis with metazoa_odb10."
    BuscoAnalyses ${ASS}
    # After BUSCO analysis, run blobtools add
    blobtools add --busco "$BUSCO_FILE" BlobtoolsResults_Filtered
fi
}

### Quality assessment using Quast on the data ###
if [ "$QUAST_ANA" = "yes" ]; then
  echo -e "\nRunning QUAST analyses on the contigs" >> QC_Assembly.log
  echo -e "\n${DATE}"
  echo -e "\nStep 1: Running QUAST analyses on the data"
  module --quiet purge
  module load QUAST/5.2.0-gfbf-2023a 
  
  # run quast on both data
  quast.py -o Quast_Filtered ${ASS}

  ### Renaming to user-specified extension
  mv Quast_Filtered/ Quast_$EXTENSION/

fi

DURA_QUAST_SEC=$SECONDS
DURA_QUAST=$(($DURA_QUAST_SEC/3600))
DATE=$(date)
echo -e "Duration of QUAST analysis in hours: ${DURA_QUAST}" >> QC_Assembly.log

### Quality assessment using Merquery on purged primary and alternative assembly###
if [ "$MERQURY_ANA" = "yes" ]; then
  echo -e "\nRunning Merqury analyses on the contigs" >> QC_Assembly.log
  echo -e "\n${DATE}"
  echo -e "\nStep 2: Running Merqury analyses on the contigs"

  module --quiet purge
  module load merqury/1.3

  #define path to merqury srcipts
  export MERQURY=/opt/software/custom/software/merqury-1.3/

  #run merqury analysis
  sh /opt/software/custom/software/merqury-1.3/merqury.sh ${MERYL} ${ASS} Filtered > Filtered_merqury.out 2> Filtered_merqury.err
  mkdir Merquery_results_Filtered
  mv Filtered\.* Merquery_results_Filtered/
  mv Filtered_mer* Merquery_results_Filtered/

  ### Renaming to user-specified extension
  mv Merquery_results_Filtered/ Merquery_results_$EXTENSION/
  mv logs/Filtered.spectra-cn.log logs/$EXTENSION.spectra-cn.log

fi

DURA_MERQURY_SEC=$SECONDS
DURA_MERQURY=$((($DURA_BUSCO_SEC-$DURA_QUAST_SEC)/3600))
DATE=$(date)
echo -e "Duration of Merqury analysis in hours: ${DURA_MERQURY}" >> QC_Assembly.log

### BUSCO check on assembled data ###
if [ "$BUSCO_ANA" = "yes" ]; then
  echo -e "\nRunning BUSCO analyses on the contigs using the following command line: busco -i ${ASS} -l metazoa_odb10 --out BUSCO_Metazoa_Filtered -m geno -c ${THREADS} -f > Busco_${ASS}.log" >> QC_Assembly.log
  echo -e "\n${DATE}"
  echo -e "\nStep 3: Running the BUSCO analysis"

  BuscoAnalyses ${ASS}

  ### Cleaning up folder ###
  echo -e "\nCleaning up the data" >> QC_Assembly.log
  echo -e "\n${DATE}"
  echo -e "\nCleaning up the data"
  rm -rf busco_downloads/
  rm -rf busco_data

fi

DURA_BUSCO_SEC=$SECONDS
DURA_BUSCO=$((($DURA_BUSCO_SEC-$DURA_MERQURY_SEC)/3600))
DATE=$(date)
echo -e "Duration of BUSCO analysis in hours: ${DURA_BUSCO}" >> QC_Assembly.log

### Run blobtool analyses ###
### load necessary for modules for the preparation steps ###
if [ "$BLOBTOOLS_ANA" = "yes" ]; then
  echo -e "\nRunning the Blobtools analysis on the contigs using the following command lines:" >> QC_Assembly.log
  echo -e "diamond blastx --query ${ASSEMBLY} --db /storage/InvertOmics/00_Scripts/01_Databases/Diamond_search/uniprot_sprot_tax.dmnd --outfmt 6 qseqid staxids bitscore qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore --sensitive --max-target-seqs ${MAXHITS} --evalue ${EVALUE} --threads ${THREADS} > ${ASSEMBLY}.blobplot.diamond.out" >> QC_Assembly.log

  echo -e "\nblobtools create --fasta ${ASS} BlobtoolsResults_Filtered" >> QC_Assembly.log
  echo -e "blobtools add --hits ${ASS}.blobplot.blast.out --taxrule bestsumorder --taxdump ./taxdump BlobtoolsResults_Filtered" >> QC_Assembly.log
  echo -e "blobtools add --cov MappedReads_${ASS}.sorted.bam BlobtoolsResults_Filtered" >> QC_Assembly.log
  echo -e "blobtools add --busco ./BUSCO_Metazoa_${EXTENSION}/run_metazoa_odb10/full_table.tsv BlobtoolsResults_Filtered" >> QC_Assembly.log

  echo -e "\n\n*********** To display the data in a webserver do the following: ***********" >> QC_Assembly.log
  echo -e "blobtools view --remote ./BlobtoolsResults_Filtered" >> QC_Assembly.log
  echo -e "follow the instructions at https://github.com/blobtoolkit/tutorials/blob/main/2021-04-28_blobtoolkit_commandline_mollusc.md for \"Run a viewer for a BlobDir\", start at \"Run the blobtools view command:\"" >> QC_Assembly.log
  echo -e "\n${DATE}"
  echo -e "\nStep 4: Running the Blobtools analysis"

  #Fetch the NCBI Taxdump and blast-ready database
  mkdir -p taxdump;
  cd taxdump;
  curl -L ftp://ftp.ncbi.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz | tar xzf -;
  cd ..;

  module --quiet purge
  BlobtoolAnalyses ${ASS}

  #Background reading and help:
  #https://blobtoolkit.genomehubs.org/blobtools2/
  #https://www.youtube.com/channel/UC6QimXygwjaX2CGZ8cgjNxw
  #https://github.com/blobtoolkit/tutorials/blob/main/2021-04-28_blobtoolkit_commandline_mollusc.md

  #To display the data in a webserver do the following
  #blobtools view --remote ./BlobtoolsResults_Filtered 
  #follow the instructions in the last link above for "Run a viewer for a BlobDir", start at "Run the blobtools view command:"

  ### Cleaning up folder ###
  echo -e "\nCleaning up the data" >> QC_Assembly.log
  echo -e "\n${DATE}"
  echo -e "\nStep 6: Cleaning up the data"
  rm -rf *.dmp nodesDB.txt nucl_gb.accession2taxid
  rm -rf taxdump/

  ### Sorting results ###
  mkdir -p BAM_results_Filtered
  mv MappedReads_* BAM_results_Filtered/

  ### Renaming to user-specified extension
  if [ -d "BlobDir_Filtered" ]; then
    mv BlobDir_Filtered/ "BlobDir_${EXTENSION}"/
  fi
  mv BlobtoolsResults_Filtered/ BlobtoolsResults_$EXTENSION/
  mv BAM_results_Filtered/ BAM_results_$EXTENSION/

fi

DURA_BLOB_SEC=$SECONDS
DURA_BLOB=$((($DURA_BLOB_SEC-$DURA_BUSCO_SEC)/3600))
DATE=$(date)
echo -e "Duration of the BlobTools analysis in hours: ${DURA_BLOB}" >> QC_Assembly.log

DURA_ALL=$(($SECONDS/3600))
DATE=$(date)
echo -e "Duration of all analyses in hours: ${DURA_ALL}" >> QC_Assembly.log
echo -e "\nThe quality assessment pipeline ended at ${DATE}" >> QC_Assembly.log
echo -e "\n${DATE}"
echo -e "\nAnalyses finished.\n\n"
