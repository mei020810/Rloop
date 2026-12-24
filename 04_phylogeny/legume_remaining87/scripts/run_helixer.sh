#!/usr/bin/env bash
set -euo pipefail
sample="$1"
fasta="$2"
species=$(echo "$sample" | cut -d_ -f1-2)

OUTDIR="02_helixer"
GFF="${OUTDIR}/gff3/${sample}.helixer.gff3"
LOG="${OUTDIR}/logs/${sample}.helixer.log"
DONE="${OUTDIR}/gff3/${sample}.done"
TMPDIR="${OUTDIR}/tmp"
mkdir -p "${OUTDIR}/gff3" "${OUTDIR}/logs" "$TMPDIR"

# 已经成功跑过就跳过
if [ -f "$DONE" ]; then
    echo "[SKIP] $sample"
    exit 0
fi

# 删除上一次可能中断留下的不完整结果
rm -f "$GFF"
echo "[START] $sample"

Helixer.py \
    --lineage land_plant \
    --fasta-path "$fasta" \
    --species "$species" \
    --temporary-dir "$TMPDIR" \
    --gff-output-path "$GFF" \
    > "$LOG" 2>&1

touch "$DONE"
echo "[OK] $sample"
