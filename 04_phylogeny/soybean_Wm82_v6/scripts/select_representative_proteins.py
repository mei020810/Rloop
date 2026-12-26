#!/usr/bin/env python3

from collections import defaultdict
from pathlib import Path

GFF = Path("Glycine_max_v6_LIS.gff3")

PROTEIN = Path(
    "03_proteomes/protein/Glycine_max_v6_LIS.protein.fa"
)

OUTDIR = Path("03_proteomes/protein_1gene1protein")
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTFA = OUTDIR / "Glycine_max_v6_LIS.1gene1protein.fa"
OUTMAP = OUTDIR / "representative_protein_mapping.tsv"
OUTDIFF = OUTDIR / "representative_length_mismatch.tsv"

# Avoid overwriting existing results
for path in (OUTFA, OUTMAP, OUTDIFF):
    if path.exists():
        raise SystemExit(f"[ERROR] Output already exists: {path}")

# 1. Parse GFF3
gene2mrna = defaultdict(set)
gene2rep = defaultdict(set)
coding = set()

with GFF.open() as f:
    for line in f:
        if line.startswith("##FASTA"):
            break

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            continue

        feature = fields[2]

        attrs = dict(
            x.split("=", 1)
            for x in fields[8].split(";")
            if "=" in x
        )

        if feature == "mRNA":
            tid = attrs["ID"]

            for gid in attrs["Parent"].split(","):
                gene2mrna[gid].add(tid)

                if attrs.get("longest") == "1":
                    gene2rep[gid].add(tid)

        elif feature == "CDS":
            coding.update(attrs["Parent"].split(","))

# 2. Read protein FASTA
def read_fasta(path):
    sid = None
    parts = []

    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                if sid is not None:
                    yield sid, "".join(parts)

                sid = line[1:].split()[0]
                parts = []
            else:
                parts.append(line.strip())

        if sid is not None:
            yield sid, "".join(parts)

proteins = {}

for tid, seq in read_fasta(PROTEIN):
    if tid in proteins:
        raise ValueError(f"Duplicated protein ID: {tid}")

    proteins[tid] = seq

def protein_length(seq):
    return len(seq.rstrip("*."))

# 3. Select official representative proteins
records = []

for gid in sorted(gene2mrna):

    candidates = gene2mrna[gid] & coding

    if not candidates:
        continue

    reps = gene2rep[gid] & candidates

    if len(reps) != 1:
        raise ValueError(
            f"{gid}: expected one representative, found {len(reps)}"
        )

    missing = candidates - proteins.keys()

    if missing:
        raise ValueError(
            f"{gid}: missing protein sequences: {missing}"
        )

    rep = next(iter(reps))

    # Prefer official representative in length ties
    best = min(
        candidates,
        key=lambda t: (
            -protein_length(proteins[t]),
            t != rep,
            t
        )
    )

    rep_len = protein_length(proteins[rep])
    best_len = protein_length(proteins[best])

    records.append(
        (gid, rep, rep_len, best, best_len, best_len - rep_len)
    )

# 4. Validate dataset before writing
selected = [r[1] for r in records]

if len(selected) != 48387:
    raise ValueError(f"Unexpected representative count: {len(selected)}")

if len(selected) != len(set(selected)):
    raise ValueError("Representative protein IDs are not unique")

# 5. Write representative protein FASTA
with OUTFA.open("x") as f:
    for tid in selected:
        seq = proteins[tid]

        f.write(f">{tid}\n")

        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")

# 6. Write mapping and mismatch tables
header = (
    "Gene_ID\tOfficial_transcript_ID\tOfficial_protein_length\t"
    "Longest_transcript_ID\tLongest_protein_length\t"
    "Length_difference_aa\n"
)

mismatch = [r for r in records if r[-1] > 0]

with OUTMAP.open("x") as f:
    f.write(header)

    for row in records:
        f.write("\t".join(map(str, row)) + "\n")

with OUTDIFF.open("x") as f:
    f.write(header)

    for row in mismatch:
        f.write("\t".join(map(str, row)) + "\n")

# 7. Summary
print("========== Representative protein summary ==========")
print("Original proteins:", len(proteins))
print("Representative proteins:", len(selected))
print("Representative matches maximum length:",
      len(records) - len(mismatch))
print("Representative shorter than longest:", len(mismatch))
print("Output FASTA:", OUTFA)
print("Mapping table:", OUTMAP)
print("Mismatch table:", OUTDIFF)
