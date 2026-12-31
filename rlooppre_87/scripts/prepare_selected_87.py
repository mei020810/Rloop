#!/usr/bin/env python3

import csv
import re
from pathlib import Path
from collections import Counter

WORKDIR = Path(
    "/data/mshe/deepRloopPro_data/rlooppre_87"
)

GENOME_DIR = Path(
    "/data/mshe/deepRloopPro_data/"
    "legume_phylogeny/legume_remaining87/genomes"
)

METADATA = WORKDIR / "remaining87_assembly_metadata.tsv"
OUTPUT = WORKDIR / "selected_87_genomes.tsv"

SUFFIXES = {".fa", ".fna", ".fasta", ".sequence"}

# 1. Read metadata
with METADATA.open(encoding="utf-8-sig", newline="") as f:
    metadata = list(csv.DictReader(f, delimiter="\t"))

species = [r["Species"] for r in metadata]

assert len(metadata) == 87, "Expected 87 metadata rows"
assert len(set(species)) == 87, "Duplicate species"

# 2. Collect genome files
genomes = sorted(
    p for p in GENOME_DIR.iterdir()
    if p.is_file() and p.suffix.lower() in SUFFIXES
)

assert len(genomes) == 87, "Expected 87 FASTA files"

# 3. Match each species to its actual FASTA
rows = []
matched = []
errors = []

for r in metadata:
    sp = r["Species"]
    source = r["Assembly_source"].strip()

    hits = [
        p for p in genomes
        if p.name.startswith(sp + "_")
    ]

    if len(hits) != 1:
        errors.append(
            f"{sp}: {len(hits)} matching FASTA files"
        )
        continue

    fasta = hits[0]

    if fasta.stat().st_size == 0:
        errors.append(f"{sp}: empty FASTA")
        continue

    # Verify exact NCBI accession in the filename
    # when the metadata source is an NCBI accession.
    if re.fullmatch(r"GC[AF]_\d+\.\d+", source):
        if not fasta.name.startswith(
            sp + "_" + source + "."
        ):
            errors.append(
                f"{sp}: accession mismatch: "
                f"{source} vs {fasta.name}"
            )
            continue

    rows.append({
        "PREFIX": sp,
        "ASSEMBLY_OR_SOURCE": source,
        "SOURCE_DIR": str(GENOME_DIR),
        "FASTA_FILENAME": fasta.name,
        "ASSEMBLY_LEVEL": r["Assembly_level"],
    })

    matched.append(fasta)

# 4. Validate before writing
if errors:
    raise SystemExit("\n".join(errors))

if len(rows) != 87 or len(set(matched)) != 87:
    raise SystemExit("Invalid species-to-FASTA mapping")

unmatched = set(genomes) - set(matched)

if unmatched:
    raise SystemExit(
        f"Unmatched FASTA files: {unmatched}"
    )

# 5. Write selection table
fields = [
    "PREFIX",
    "ASSEMBLY_OR_SOURCE",
    "SOURCE_DIR",
    "FASTA_FILENAME",
    "ASSEMBLY_LEVEL",
]

with OUTPUT.open("x", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

print("========== Input summary ==========")
print(f"Metadata species: {len(metadata)}")
print(f"FASTA files: {len(genomes)}")
print(f"Matched species: {len(rows)}")
print(f"Unmatched FASTA: {len(unmatched)}")

for level, n in Counter(
    r["ASSEMBLY_LEVEL"] for r in rows
).items():
    print(f"{level}: {n}")

print(f"[DONE] {OUTPUT}")
