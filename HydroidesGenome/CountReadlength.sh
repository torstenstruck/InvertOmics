#!/bin/sh

# (c) Sam Pazoki @21.04.2026
# This script is to count the short reads 

set -o errexit

#!/bin/bash
set -euo pipefail

# Pattern base name (adjust if needed)
base="28-Mw8_S749_L008"
suffix="_001.fastq.gz"

r1="${base}_R1${suffix}"
r2="${base}_R2${suffix}"

# If you want to match with wildcard in directory, uncomment and use:
# r1=$(ls ${base}_R1*_001.fastq.gz 2>/dev/null | head -n1)
# r2=$(ls ${base}_R2*_001.fastq.gz 2>/dev/null | head -n1)

# Verify files exist
if [[ ! -f "$r1" ]]; then echo "ERROR: $r1 not found" >&2; exit 1; fi
if [[ ! -f "$r2" ]]; then echo "ERROR: $r2 not found" >&2; exit 1; fi

# Count reads using '+' line count (FASTQ: 1 '+' per read)
reads_r1=$(zgrep -c '^+$' "$r1")
reads_r2=$(zgrep -c '^+$' "$r2")

echo "$r1 : $reads_r1 reads"
echo "$r2 : $reads_r2 reads"

# Show first header lines (first read) for quick name check
echo
echo "First 2 header lines from each file (for name comparison):"
echo "------------------- $r1 -------------------"
zcat "$r1" | sed -n '1,2p'
echo "------------------- $r2 -------------------"
zcat "$r2" | sed -n '1,2p'
echo "--------------------------------------------"

# Compare counts
if [[ "$reads_r1" -eq "$reads_r2" ]]; then
  echo "Read counts match."
else
  echo "Read counts differ by $(( reads_r1 > reads_r2 ? reads_r1 - reads_r2 : reads_r2 - reads_r1 )) reads."
fi

# Optional: report total paired reads expected (min of the two)
paired_expected=$(( reads_r1 < reads_r2 ? reads_r1 : reads_r2 ))
echo "Estimated paired reads (min of R1,R2): $paired_expected"

# Exit with non-zero if dramatic mismatch (e.g., >1% difference)
diff=$(( reads_r1 > reads_r2 ? reads_r1 - reads_r2 : reads_r2 - reads_r1 ))
total=$(( reads_r1 > reads_r2 ? reads_r1 : reads_r2 ))
if [[ $total -gt 0 ]]; then
  pct=$(( diff * 100 / total ))
  if [[ $pct -gt 1 ]]; then
    echo "WARNING: read count mismatch >1% ($pct%)" >&2
    exit 2
  fi
fi

exit 0
