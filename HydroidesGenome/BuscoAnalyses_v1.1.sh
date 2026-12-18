#!/bin/bash

# (c) Torsten Hugo Struck @03.02.2026, with the assistance of ChatGPT 

# Exit on error, undefined variable check (treat as error), pipeline failure detection
set -euo pipefail 

### Usage of pipeline ###
# sh BuscoAnalyses_v1.1.sh  > BuscoAnalyses.out
#

#Version history
#v1.1: added a block extracting the BUSCO scores

####### Activate the required conda environment #######
# >>> mamba initialize >>>
# !! Contents within this block are managed by 'mamba shell init' !!
export MAMBA_EXE='/storage/conda/torsths/miniforge3/bin/mamba';
export MAMBA_ROOT_PREFIX='/storage/conda/torsths/miniforge3';
__mamba_setup="$("$MAMBA_EXE" shell hook --shell bash --root-prefix "$MAMBA_ROOT_PREFIX" 2> /dev/null)"
if [ $? -eq 0 ]; then
    eval "$__mamba_setup"
else
    alias mamba="$MAMBA_EXE"  # Fallback on help from mamba activate
fi
unset __mamba_setup
# <<< mamba initialize <<<

# Detect whether "nounset" (set -u) is enabled in this shell
nounset_enabled=false
if [ "$(set -o | awk '/nounset/ {print $2}')" = "on" ]; then
  nounset_enabled=true
fi

# Ensure the variable is defined (preserve existing non-empty value). For some reason, it needs to be set each time again mamba commands are executed
# The parameter expansion ${VAR:-} is safe under set -u.
export QT_XCB_GL_INTEGRATION="${QT_XCB_GL_INTEGRATION:-}"

# Logging when nounset is enabled
printf '%s: Setting variables ...\n' "$(date --iso-8601=seconds)" > Mamba_setting.log
if [ "$(set -o | awk '/nounset/ {print $2}')" = "on" ]; then
  printf '%s: Info: nounset is enabled; QT_XCB_GL_INTEGRATION=%q\n' \
    "$(date --iso-8601=seconds)" "$QT_XCB_GL_INTEGRATION" >> Mamba_setting.log
fi

QT_XCB_GL_INTEGRATION="${QT_XCB_GL_INTEGRATION:-}" mamba activate base
QT_XCB_GL_INTEGRATION="${QT_XCB_GL_INTEGRATION:-}" mamba activate busco6


# Paths (adjust if needed)
INPUT_DIR="."
OUT_DIR="01_BUSCO_analyses"
LINEAGE="lophotrochozoa_odb12"
MODE="geno"       # genome mode
CPUS=32

# Ensure output dir exists
mkdir -p "$OUT_DIR"


# After activating mamba env, before BUSCO runs:

# give Java more heap for bbtools (stats.sh)
export BBMAP_JAVA_MEM=12g
export _JAVA_OPTIONS='-Xmx12g'

# give Java more heap for bbtools (stats.sh)
export BBMAP_JAVA_MEM=24g
export _JAVA_OPTIONS='-Xmx24g'

# Loop over common fasta extensions. Handles spaces in filenames.
shopt -s nullglob
for asm in "$INPUT_DIR"/*.{fna,fa,fasta}; do
    # If pattern didn't match any file, the literal pattern is returned; ensure it's a real file
    [ -f "$asm" ] || continue

    # Base name without directory and extension
    base=$(basename "$asm")
    name="${base%.*}"    

    # replace dots and dashes with underscores
    safe_name=${name//./_}
    safe_name=${safe_name//-/_}

    # collapse repeated underscores until none remain
    while [[ "$safe_name" == *__* ]]; do
      safe_name=${safe_name//__/_}
    done

    # BUSCO output directory name (BUSCO will create $OUT_DIR/<outname>)
    busco_outname="BUSCO_${safe_name}"

    # Log file (captures stdout+stderr from busco CLI)
    logfile="${OUT_DIR}/Busco_${safe_name}.log"

    echo "========================================"
    echo "Starting BUSCO for: $asm"
    echo "BUSCO output dir name: $busco_outname"
    echo "Log: $logfile"
    echo "========================================"

    # Run BUSCO
    # Use --out for output base name. Use --cpu (or -c) to set cores.
    # -f to force overwrite if results exist
    busco \
      -i "$asm" \
      -l "$LINEAGE" \
      --out "$busco_outname" \
      -m "$MODE" \
      --cpu "$CPUS" \
      -f \
      > "${logfile}" 2>&1

    # Move the BUSCO output directory into the OUT_DIR (busco creates it in current working dir)
    # BUSCO usually writes the output folder in the current working directory; if it writes where you run, move it.
    if [ -d "$busco_outname" ]; then
        mv -v "$busco_outname" "$OUT_DIR/"
    else
        # Some BUSCO versions accept a --outpath or write directly to the path; if they already wrote inside OUT_DIR this may not be necessary.
        echo "Note: BUSCO output directory '$busco_outname' not found in CWD. Check BUSCO behavior or your version."
    fi

    echo "Finished BUSCO for: $asm"
    echo
done

echo "All done. BUSCO outputs (and logs) are in: $OUT_DIR"

#############################################
# Collect BUSCO summary statistics into TSV #
#############################################

summary_tsv="${OUT_DIR}/BUSCO_summary.tsv"

# Header
echo -e "assembly\tcomplete\tsingle_copy\tduplicated\tfragmented\tmissing" > "$summary_tsv"

# Loop over all BUSCO summary files
shopt -s nullglob
for summary in "$OUT_DIR"/BUSCO_*/short_summary*.txt; do
    [ -f "$summary" ] || continue

    # Get the BUSCO directory name, then strip the BUSCO_ prefix
    busco_dir=$(basename "$(dirname "$summary")")
    assembly=${busco_dir#BUSCO_}

    # Extract the line with the BUSCO percentages (leading whitespace allowed)
    line=$(grep -E '^[[:space:]]*C:' "$summary" || true)
    [ -n "$line" ] || continue

    # Example line:
    #     C:64.3%[S:55.7%,D:8.6%],F:3.3%,M:32.4%,n:1252,E:41.4%

    # Strip leading whitespace to simplify the sed patterns
    line=$(echo "$line" | sed -E 's/^[[:space:]]+//')

    complete=$(   echo "$line" | sed -E 's/^C:([0-9.]+)%.*/\1/' )
    single_copy=$(echo "$line" | sed -E 's/^C:[0-9.]+%\[S:([0-9.]+)%.*/\1/' )
    duplicated=$( echo "$line" | sed -E 's/^C:[0-9.]+%\[S:[0-9.]+%,D:([0-9.]+)%.*/\1/' )
    fragmented=$( echo "$line" | sed -E 's/^C:[0-9.]+%.*F:([0-9.]+)%.*/\1/' )
    missing=$(    echo "$line" | sed -E 's/^C:[0-9.]+%.*M:([0-9.]+)%.*/\1/' )

    echo -e "${assembly}\t${complete}\t${single_copy}\t${duplicated}\t${fragmented}\t${missing}" >> "$summary_tsv"
done

echo "BUSCO summary table written to: $summary_tsv"

QT_XCB_GL_INTEGRATION="${QT_XCB_GL_INTEGRATION:-}"  mamba deactivate
QT_XCB_GL_INTEGRATION="${QT_XCB_GL_INTEGRATION:-}"  mamba deactivate

