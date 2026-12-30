
#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

WORK=/data/mshe/deepRloopPro_data/legume_phylogeny/soybean_Wm82_v6/rloop_prediction

cd "$WORK"

SP="Glycine_max"
PREFIX="Glycine_max_v6_LIS"

FASTA="../${PREFIX}.fna"
CHROM="chromsizes/${PREFIX}.chrom.sizes"
FWD="results/${PREFIX}_final_predict.bed"
REV="results/${PREFIX}_rev_final_predict.bed"

OUT="rloop_summary_v6.tsv"
EXT="rloop_summary_v6_extended.tsv"

command -v bedtools >/dev/null || {
    echo "[ERROR] bedtools not found"
    exit 1
}

for file in "$FASTA" "${FASTA}.fai" "$CHROM" "$FWD" "$REV"; do
    [[ -s "$file" ]] || {
        echo "[ERROR] Missing file: $file"
        exit 1
    }
done

# Prevent overwriting existing summaries
for file in "$OUT" "$EXT"; do
    [[ ! -e "$file" ]] || {
        echo "[ERROR] Output already exists: $file"
        exit 1
    }
done

TMP=$(mktemp -d "$WORK/.summary_v6.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

# 1. Validate and sort BED files
sort_bed() {
    local chrom="$1"
    local bed="$2"
    local strand="$3"
    local output="$4"

    awk -v strand="$strand" '
        NR==FNR {
            sizes[$1]=$2
            next
        }

        {
            if (NF<6 || !($1 in sizes) ||
                $2 !~ /^[0-9]+$/ ||
                $3 !~ /^[0-9]+$/ ||
                $3<=$2 || $3>sizes[$1] ||
                $6!=strand) {

                bad++

                if (bad<=3)
                    print "[BAD_BED]", FILENAME, FNR, $0 > "/dev/stderr"
            } else {
                print
            }
        }

        END {
            if (bad) exit 1
        }
    ' "$chrom" "$bed" |
        bedtools sort -g "$chrom" -i - > "$output"
}

sort_bed "$CHROM" "$FWD" '+' "$TMP/fwd.sorted.bed"
sort_bed "$CHROM" "$REV" '-' "$TMP/rev.sorted.bed"

echo "[OK] BED validation"

# 2. Genome size
genome_bp=$(awk '{s+=$2} END{printf "%.0f",s}' "$CHROM")

assembly_bp=$(awk '{s+=$2} END{printf "%.0f",s}' "${FASTA}.fai")

chr_n=$(wc -l < "$CHROM")

diff -u <(cut -f1,2 "${FASTA}.fai") "$CHROM"

[[ "$chr_n" -eq 20 && "$genome_bp" -eq 1011128777 ]] || {
    echo "[ERROR] Unexpected chromosome count or genome size"
    exit 1
}

fraction=$(awk -v g="$genome_bp" -v a="$assembly_bp" '
    BEGIN{printf "%.2f",100*g/a}
')

# 3. R-loop counts and raw lengths
read -r wn wb <<< "$(awk '
    {n++; bp+=$3-$2}
    END{printf "%d %.0f\n",n,bp}
' "$TMP/fwd.sorted.bed")"

read -r cn cb <<< "$(awk '
    {n++; bp+=$3-$2}
    END{printf "%d %.0f\n",n,bp}
' "$TMP/rev.sorted.bed")"

total=$((wn+cn))

[[ "$wn" -eq 91712 && "$cn" -eq 92246 ]] || {
    echo "[ERROR] R-loop counts differ from previous QC"
    exit 1
}

# 4. Union coverage using the original summary method
union_bp=$(
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3}' "$FWD" "$REV" |
    sort -k1,1 -k2,2n -k3,3n |
    awk '
        NR==1 {
            chr=$1; start=$2; end=$3
            next
        }

        $1==chr && $2<=end {
            if ($3>end) end=$3
            next
        }

        {
            sum+=end-start
            chr=$1; start=$2; end=$3
        }

        END {
            if (NR>0) sum+=end-start
            printf "%.0f",sum
        }
    '
)

# 5. Main chromosome GC content
gc=$(awk '
    NR==FNR {
        wanted[$1]=1
        n++
        next
    }

    /^>/ {
        header=substr($0,2)
        split(header,parts,/[ \t]/)
        use=(parts[1] in wanted)
        if (use) found++
        next
    }

    use {
        seq=toupper($0)
        gc+=gsub(/[GC]/,"",seq)
        at+=gsub(/[AT]/,"",seq)
    }

    END {
        if (found!=n || gc+at==0) exit 1
        printf "%.6f",gc/(gc+at)
    }
' "$CHROM" "$FASTA")

echo "[OK] Genome size and GC content"

# 6. Forward/reverse event overlap
fwd_overlap_n=$(
    bedtools intersect -sorted -g "$CHROM" -u \
        -a "$TMP/fwd.sorted.bed" \
        -b "$TMP/rev.sorted.bed" |
    wc -l
)

rev_overlap_n=$(
    bedtools intersect -sorted -g "$CHROM" -u \
        -a "$TMP/rev.sorted.bed" \
        -b "$TMP/fwd.sorted.bed" |
    wc -l
)

fwd_unique_n=$((wn-fwd_overlap_n))
rev_unique_n=$((cn-rev_overlap_n))

# 7. Nonredundant strand-specific coverage
bedtools merge -i "$TMP/fwd.sorted.bed" \
    > "$TMP/fwd.merged.bed"

bedtools merge -i "$TMP/rev.sorted.bed" \
    > "$TMP/rev.merged.bed"

fwd_bp=$(awk '{s+=$3-$2} END{printf "%.0f",s+0}' \
    "$TMP/fwd.merged.bed")

rev_bp=$(awk '{s+=$3-$2} END{printf "%.0f",s+0}' \
    "$TMP/rev.merged.bed")

intersection_bp=$(
    bedtools intersect -sorted -g "$CHROM" -wo \
        -a "$TMP/fwd.merged.bed" \
        -b "$TMP/rev.merged.bed" |
    awk '{s+=$NF} END{printf "%.0f",s+0}'
)

# 8. Independent union coverage check
calc_union=$((fwd_bp+rev_bp-intersection_bp))

[[ "$calc_union" -eq "$union_bp" ]] || {
    echo "[ERROR] Union coverage disagrees"
    echo "Original method: $union_bp"
    echo "Merged method: $calc_union"
    exit 1
}

echo "[OK] Union coverage cross-check"

# 9. Calculate summary statistics
mean=$(awk -v b="$((wb+cb))" -v n="$total" '
    BEGIN{printf "%.2f",b/n}
')

density=$(awk -v n="$total" -v g="$genome_bp" '
    BEGIN{printf "%.2f",n/g*100000000}
')

coverage=$(awk -v b="$union_bp" -v g="$genome_bp" '
    BEGIN{printf "%.4f",b/g*100}
')

fwd_frac=$(awk -v x="$fwd_overlap_n" -v n="$wn" '
    BEGIN{printf "%.6f",x/n}
')

rev_frac=$(awk -v x="$rev_overlap_n" -v n="$cn" '
    BEGIN{printf "%.6f",x/n}
')

jaccard=$(awk -v i="$intersection_bp" -v u="$union_bp" '
    BEGIN{printf "%.6f",i/u}
')

# 10. Write basic summary
header=$'Species\tPrediction_prefix\tGenome_bp\twRloop_count\tcRloop_count\tTotal_count\tMean_length_bp\tDensity_per_100Mb\tUnion_covered_bp\tCoverage_percent\tSource'

row=$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' \
    "$SP" "$PREFIX" "$genome_bp" \
    "$wn" "$cn" "$total" \
    "$mean" "$density" "$union_bp" \
    "$coverage" "NEW")

printf '%s\n%s\n' "$header" "$row" > "$TMP/basic.tsv"

# 11. Write extended summary
ext_header=$'Assembly_bp\tMain_chr_n\tMain_chr_fraction_percent\tGC_content_main_chr\tfwd_overlap_n\tfwd_unique_n\tfwd_overlap_frac\trev_overlap_n\trev_unique_n\trev_overlap_frac\tfwd_merged_bp\trev_merged_bp\tintersection_bp\tfwd_rev_jaccard'

{
    printf '%s\t%s\n' "$header" "$ext_header"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$row" "$assembly_bp" "$chr_n" "$fraction" "$gc" \
        "$fwd_overlap_n" "$fwd_unique_n" "$fwd_frac" \
        "$rev_overlap_n" "$rev_unique_n" "$rev_frac" \
        "$fwd_bp" "$rev_bp" "$intersection_bp" "$jaccard"
} > "$TMP/extended.tsv"

mv "$TMP/basic.tsv" "$OUT"
mv "$TMP/extended.tsv" "$EXT"

echo "========================================"
echo "Forward R-loops: $wn"
echo "Reverse R-loops: $cn"
echo "Total R-loops: $total"
echo "Mean length: $mean bp"
echo "Density per 100 Mb: $density"
echo "Union coverage: $union_bp bp"
echo "Coverage percentage: $coverage%"
echo "GC content: $gc"
echo "Intersection: $intersection_bp bp"
echo "Jaccard: $jaccard"
echo "========================================"
echo "[PASS] $OUT"
echo "[PASS] $EXT"
