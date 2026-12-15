# Previously proposed overlap statistics; no actual run result is recorded.
import csv
from pathlib import Path
from collections import Counter, defaultdict

base = Path("06_orthofinder/zhao2021")

audit = base / "zhao_1559_marker_audit.tsv"
mapping = Path(
    "06_orthofinder/final_tree/legume75_subfamily_mapping.tsv"
)

with open(mapping) as f:
    species = {
        r["Species"] for r in csv.DictReader(f, delimiter="\t")
    }

rows = []

with open(audit) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        matched = set(
            x for x in r["Matched_species"].split(",") if x
        )

        rows.append({
            "Marker": r["Marker"],
            "N_match": len(matched),
            "Matched_species": matched
        })

hist = Counter(r["N_match"] for r in rows)

print("========== 1. Marker匹配物种数量 ==========")
print("总基因数:", len(rows))

for n in sorted(hist):
    print(f"匹配{n}个物种: {hist[n]}个基因")

print("\n========== 2. 不同覆盖水平的基因数 ==========")

for n in [1, 2, 3, 5, 10, 15, 20]:
    count = sum(r["N_match"] >= n for r in rows)
    print(f"至少匹配{n}个物种: {count}")

species_count = Counter()

for r in rows:
    for sp in r["Matched_species"]:
        species_count[sp] += 1

print("\n========== 3. 各物种参考基因覆盖数量 ==========")

for sp in sorted(species):
    print(sp, species_count[sp], sep="\t")

missing = species - set(species_count)

print("\n没有精确匹配的物种:")
print(sorted(missing))

with open(base / "zhao_marker_overlap_summary.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Marker", "N_match", "Matched_species"])

    for r in rows:
        w.writerow([
            r["Marker"],
            r["N_match"],
            ",".join(sorted(r["Matched_species"]))
        ])

with open(base / "zhao_species_marker_coverage.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Species", "Marker_count"])

    for sp in sorted(species):
        w.writerow([sp, species_count[sp]])

print("\n输出文件:")
print("zhao_marker_overlap_summary.tsv")
print("zhao_species_marker_coverage.tsv")
