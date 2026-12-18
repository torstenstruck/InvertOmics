#!/bin/bash
#SBATCH --job-name=BUSCO_codon_align_pdist
#SBATCH --output=BUSCO_codon_align_pdist_slurm-%j.txt
#SBATCH --time=0-4:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=samanep@nhm.uio.no

# --- Paths -------------------------------------------------------------------
IN_DIR="./busco_multicopy_renamed"
ALIGN_DIR="./busco_alignments_codon"
RESULTS="./busco_pdistance_codon.tsv"

mkdir -p "$ALIGN_DIR"

# --- Environment -------------------------------------------------------------
module --quiet purge

# conda for MACSE
source /storage/conda/samanep/miniconda/etc/profile.d/conda.sh
conda activate macse-env

MACSE="macse"

# Python module
module load Python/3.13.5-GCCcore-14.3.0

# --- Header ------------------------------------------------------------------
echo -e "busco_id\taligned_length\tmismatches\tgaps\tp_distance" > "$RESULTS"

# --- Process only files with exactly 2 copies --------------------------------
total=0
skipped=0

for f in "$IN_DIR"/*.fna; do
    [[ -e "$f" ]] || continue

    n_seqs=$(grep -c "^>" "$f")

    if [[ "$n_seqs" -ne 2 ]]; then
        echo "WARNING: $(basename "$f") has $n_seqs sequences (need exactly 2) - skipping"
        ((skipped++))
        continue
    fi

    base=$(basename "$f" .fna)
    aligned="$ALIGN_DIR/${base}.codon_aln.fna"

    # --- Step 1: Codon-aware alignment with MACSE --------------------------
    $MACSE -prog alignSequences \
           -seq "$f" \
           -out_NT "$aligned" \
           -gc_def 1 \
           > /dev/null 2>&1

    if [[ ! -s "$aligned" ]]; then
        echo "WARNING: MACSE failed or empty alignment for $base - skipping"
        ((skipped++))
        continue
    fi

    # --- Step 2: Calculate p-distance with Python -------------------------
    python3 - "$aligned" "$base" "$RESULTS" << 'EOF'
# -*- coding: utf-8 -*-
import sys

aln_file = sys.argv[1]
busco_id = sys.argv[2]
results  = sys.argv[3]

# Parse the two sequences
seqs = {}
current = None
with open(aln_file) as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            current = line[1:]
            seqs[current] = []
        else:
            if current is not None:
                seqs[current].append(line)

if len(seqs) != 2:
    print(f"WARNING: {busco_id} alignment does not contain exactly 2 sequences - skipping", file=sys.stderr)
    sys.exit(1)

names = list(seqs.keys())
seq1  = "".join(seqs[names[0]]).upper()
seq2  = "".join(seqs[names[1]]).upper()

if len(seq1) != len(seq2):
    print(f"WARNING: {busco_id} sequences not same length after alignment - skipping", file=sys.stderr)
    sys.exit(1)

aligned_len = len(seq1)
mismatches  = 0
gaps        = 0
comparable  = 0

for a, b in zip(seq1, seq2):
    if a == "-" or b == "-":
        gaps += 1
    else:
        comparable += 1
        if a != b:
            mismatches += 1

# If identical or no comparable sites, skip this locus
if mismatches == 0 or comparable == 0:
    sys.exit(1)

# p-distance excludes gap columns
p_dist = mismatches / comparable

with open(results, "a") as out:
    out.write(f"{busco_id}\t{aligned_len}\t{mismatches}\t{gaps}\t{p_dist}\n")
EOF

    if [[ $? -ne 0 ]]; then
        ((skipped++))
    else
        ((total++))
    fi
done

# --- Summary statistics -------------------------------------------------------
echo ""
echo "================================"
echo "   Codon-aware Alignment Summary"
echo "================================"
echo "Files aligned (non-identical): $total"
echo "Files skipped:                 $skipped"
echo "Results file:                  $RESULTS"
echo "================================"
echo ""
echo "--- P-distance Statistics ---"
python3 - "$RESULTS" << 'EOF'
# -*- coding: utf-8 -*-
import sys

results = sys.argv[1]
values = []

with open(results) as fh:
    next(fh)  # skip header
    for line in fh:
        parts = line.strip().split("\t")
        if len(parts) < 5:
            continue
        if parts[4] != "NA":
            try:
                values.append(float(parts[4]))
            except ValueError:
                continue

if values:
    values.sort()
    n    = len(values)
    mean = sum(values) / n
    med  = values[n // 2]
    mn   = values[0]
    mx   = values[-1]

    print(f"N loci:            {n}")
    print(f"Mean p-distance:   {mean:.6f}  ({mean*100:.4f}%)")
    print(f"Median p-distance: {med:.6f}  ({med*100:.4f}%)")
    print(f"Min p-distance:    {mn:.6f}  ({mn*100:.4f}%)")
    print(f"Max p-distance:    {mx:.6f}  ({mx*100:.4f}%)")
else:
    print("No valid p-distance values found")
EOF
