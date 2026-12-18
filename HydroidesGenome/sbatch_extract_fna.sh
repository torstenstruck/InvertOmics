#!/bin/sh

#SBATCH --job-name=gff2CDS
#SBATCH --output=Busco_gff2CDS-%j.txt
#SBATCH --time=120-0:00:00
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=50G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=samanep@nhm.uio.no

set -o errexit

module purge

source /storage/conda/samanep/miniconda/etc/profile.d/conda.sh
conda activate gff-tools

cd /storage/Samaneh/PolyGene/01_LongReads/3_HifiAsm_assembly_s0.32/BUSCO_heteroz/Hp1.2_Cat/01_BUSCO_analyses/BUSCO_Hydro_RefG5_1run_fastq_2haps_filtered/run_lophotrochozoa_odb12/busco_sequences

GENOME="/storage/Samaneh/PolyGene/01_LongReads/3_HifiAsm_assembly_s0.32/BUSCO_heteroz/Hp1.2_Cat/Hydro_RefG5_1run.fastq_2haps_filtered.fasta"

for sub in *_busco_sequences; do
    [ -d "$sub" ] || continue
    echo "Extracting CDS in $sub"
    cd "$sub"
    for g in *.gff; do
        base=${g%.gff}
        gffread "$g" -g "$GENOME" -x "${base}.cds.fna"
    done
    cd - >/dev/null
done
