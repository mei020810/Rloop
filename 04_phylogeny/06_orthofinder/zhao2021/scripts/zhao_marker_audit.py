# Original audit code preserved from the visible chat; do not run over existing outputs
# unless you intend to reproduce them. The marker ID suffix handling is historical.
import tarfile
import csv
import re
from pathlib import Path
from collections import Counter

base = Path(
    "06_orthofinder/zhao2021/"
    "Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master/"
    "1559_low_copy_nuclear_genes"
)

mapping = Path(
    "06_orthofinder/final_tree/legume75_subfamily_mapping.tsv"
)

with open(mapping) as f:
    species = {
        row["Species"]
        for row in csv.DictReader(f, delimiter="\t")
    }

def read_fasta(handle):
    name = None
    seq = []

    for line in handle:
        line = line.decode("utf-8", errors="replace").strip()

        if not line:
            continue

        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)

            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line)

    if name is not None:
        yield name, "".join(seq)


rows = []
taxa_counter = Counter()
errors = []

for i, path in enumerate(sorted(base.glob("*.fas.tgz")), 1):

    marker = path.name.replace("_old.fas.tgz", "")

    try:
        with tarfile.open(path, "r:gz") as tar:

            members = [
                x for x in tar.getmembers()
                if x.isfile() and x.name.endswith(".fas")
            ]

            if len(members) != 1:
                raise ValueError("内部FASTA文件数量异常")

            handle = tar.extractfile(members[0])
            records = list(read_fasta(handle))

        lengths = [len(seq) for _, seq in records]

        if not records:
            raise ValueError("没有序列")

        total = sum(lengths)
        gaps = sum(
            seq.count("-") + seq.count(".")
            for _, seq in records
        )

        matched = set()

        for name, seq in records:

            taxa_counter[name] += 1

            normalized = re.sub(
                r"_(ge|ou)$", "", name
            )

            if normalized in species:
                matched.add(normalized)

        rows.append({
            "Marker": marker,
            "N_sequences": len(records),
            "Alignment_length": max(lengths),
            "Uniform_length": len(set(lengths)) == 1,
            "Gap_percent": round(gaps / total * 100, 3),
            "Exact_75_species_matches": len(matched),
            "Matched_species": ",".join(sorted(matched))
        })

    except Exception as e:
        errors.append((marker, str(e)))

    if i % 100 == 0:
        print("已检查:", i)

out = Path("06_orthofinder/zhao2021")

with open(out / "zhao_1559_marker_audit.tsv", "w") as f:
    w = csv.DictWriter(
        f,
        fieldnames=rows[0].keys(),
        delimiter="\t"
    )
    w.writeheader()
    w.writerows(rows)

with open(out / "zhao_reference_taxa.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Reference_taxon", "Marker_count"])

    for name, count in taxa_counter.most_common():
        w.writerow([name, count])

print("\n========== 审计结果 ==========")
print("正常读取的基因:", len(rows))
print("异常文件:", len(errors))

if rows:
    print(
        "有精确匹配物种的基因:",
        sum(r["Exact_75_species_matches"] > 0 for r in rows)
    )

    print(
        "比对长度统一的基因:",
        sum(r["Uniform_length"] for r in rows)
    )

print("\n输出目录:", out)

if errors:
    print("\n异常文件:")
    for x in errors[:20]:
        print(*x, sep="\t")
