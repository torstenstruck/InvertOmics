#!/bin/bash
#SBATCH --job-name=MultiCopyBuscoSeq
#SBATCH --output=MultiCopyBuscoSeq_slurm-%j.txt
#SBATCH --time=0-1:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=samanep@nhm.uio.no

# --- Paths -------------------------------------------------------------------
# Directory with BUSCO multi-copy nucleotide sequences (.fna) from the combined run
ASM_DIR="/storage/Samaneh/PolyGene/01_LongReads/3_HifiAsm_assembly_s0.32/BUSCO_heteroz/Hp1.2_Cat/01_BUSCO_analyses/BUSCO_Hydro_RefG5_1run_fastq_2haps_filtered/run_lophotrochozoa_odb12/busco_sequences/multi_copy_busco_sequences"

# Where to write renamed multi-copy BUSCO loci
OUT_DIR="./Hp1.2_Cat/busco_multicopy_renamed"

mkdir -p "$OUT_DIR"

total=0
skipped=0

# Loop over all multi-copy BUSCO .fna files
for f in "$ASM_DIR"/*.fna; do
    # if no .fna files, skip
    [[ -e "$f" ]] || continue

    id=$(basename "$f" .fna)
    out_file="$OUT_DIR/${id}.fna"

    # count sequences
    n_seqs=$(grep -c "^>" "$f")

    if [[ "$n_seqs" -lt 2 ]]; then
        echo "WARNING: $id has only $n_seqs sequence(s) - skipping"
        ((skipped++))
        continue
    fi

    copy=1
    # rewrite headers as id_copy1, id_copy2, ...
    while IFS= read -r line; do
        if [[ "$line" == ">"* ]]; then
            echo ">${id}_copy${copy}"
            ((copy++))
        else
            echo "$line"
        fi
    done < "$f" > "$out_file"

    ((total++))
done

echo "================================"
echo "      Multicopy BUSCO Summary   "
echo "================================"
echo "Files processed:   $total"
echo "Files skipped:     $skipped"
echo "Output directory:  $OUT_DIR"
echo "================================"
