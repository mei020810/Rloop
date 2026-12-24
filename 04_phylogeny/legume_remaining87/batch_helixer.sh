#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

WORKDIR="/data/mshe/deepRloopPro_data/legume_phylogeny/legume_remaining87"
cd "$WORKDIR"

GENOME_DIR="genomes"
OUTDIR="02_helixer"
RUNNER="../run_helixer.sh"

MODEL="/home/mshe/.local/share/Helixer/models/land_plant/land_plant_v0.3_a_0080.h5"

EXPECTED=87
MIN_FREE_GIB=500

mkdir -p "$OUTDIR"/{gff3,logs,tmp}

STAMP=$(date +%Y%m%d_%H%M%S)
FAILED="${OUTDIR}/failed_samples_${STAMP}.txt"
BATCH_LOG="${OUTDIR}/logs/batch_helixer_${STAMP}.log"

touch "$FAILED"

exec > >(tee -a "$BATCH_LOG") 2>&1

# Check software and script
command -v Helixer.py >/dev/null
test -f "$RUNNER"

# Find all genome FASTA files
mapfile -d '' -t fastas < <(
    find -L "$GENOME_DIR" -maxdepth 1 -type f \
        \( -iname "*.fna" -o -iname "*.fa" \
        -o -iname "*.fasta" -o -iname "*.sequence" \) \
        -print0 | sort -z
)

TOTAL=${#fastas[@]}

echo "Total genomes: $TOTAL"

if [[ "$TOTAL" -ne "$EXPECTED" ]]; then
    echo "[ERROR] Expected $EXPECTED genomes, found $TOTAL"
    exit 1
fi

# Save input manifest
MANIFEST="${OUTDIR}/genome_manifest_${STAMP}.tsv"

printf 'Sample\tFASTA\n' > "$MANIFEST"

for fasta in "${fastas[@]}"; do
    sample="${fasta##*/}"
    sample="${sample%.*}"
    printf '%s\t%s\n' "$sample" "$fasta" >> "$MANIFEST"
done

# Check GFF3
valid_gff() {
    [[ -s "$1" ]] && \
    awk -F '\t' '
        !/^#/ && NF == 9 {
            if ($3 == "gene") gene = 1
            if ($3 == "mRNA") mrna = 1
            if ($3 == "CDS") cds = 1
        }
        END {
            exit !(gene && mrna && cds)
        }
    ' "$1"
}

success=0
skipped=0
failed=0

record_failed() {
    echo "[FAILED] $1: $2"
    printf '%s\n' "$1" >> "$FAILED"
    failed=$((failed + 1))
}

# Run Helixer sequentially
for fasta in "${fastas[@]}"; do

    sample="${fasta##*/}"
    sample="${sample%.*}"

    GFF="${OUTDIR}/gff3/${sample}.helixer.gff3"
    DONE="${OUTDIR}/gff3/${sample}.done"
    LOG="${OUTDIR}/logs/${sample}.helixer.log"

    echo "========================================"
    echo "Time: $(date '+%F %T')"
    echo "Processing: $sample"

    was_done=0

    if [[ -f "$DONE" ]]; then
        was_done=1
    else
        # Check available disk space
        free_kib=$(df -Pk . | awk 'END {print $4}')

        if (( free_kib < MIN_FREE_GIB * 1024 * 1024 )); then
            echo "[STOP] Available disk space is too low."
            df -h .
            break
        fi

        # Call the existing single-genome script
        if ! bash "$RUNNER" "$sample" "$fasta"; then
            rm -f "$DONE"
            record_failed "$sample" "Helixer execution failed"
            continue
        fi
    fi

    # Validate annotation output
    if [[ ! -f "$DONE" ]] || ! valid_gff "$GFF"; then
        if [[ "$was_done" -eq 0 ]]; then
            rm -f "$DONE"
        fi

        record_failed "$sample" "Invalid GFF3 or missing done marker"
        continue
    fi

    # Verify model recorded in the log
    if ! grep -Fq "'model_filepath': '$MODEL'" "$LOG"; then
        record_failed "$sample" "Model path could not be confirmed"
        echo "[STOP] Check model information before continuing."
        break
    fi

    if [[ "$was_done" -eq 1 ]]; then
        echo "[SKIP] $sample"
        skipped=$((skipped + 1))
    else
        echo "[OK] $sample"
        success=$((success + 1))
    fi

done

# Summary
unprocessed=$((TOTAL - success - skipped - failed))

echo "========================================"
echo "Batch summary"
echo "Total genomes: $TOTAL"
echo "Newly completed: $success"
echo "Already completed: $skipped"
echo "Failed: $failed"
echo "Unprocessed: $unprocessed"

if [[ -s "$FAILED" ]]; then
    echo "Failed samples:"
    cat "$FAILED"
else
    echo "No failed samples."
fi

echo "Batch log: $BATCH_LOG"
echo "Failed list: $FAILED"
echo "Input manifest: $MANIFEST"

if (( failed > 0 || unprocessed > 0 )); then
    exit 1
fi
