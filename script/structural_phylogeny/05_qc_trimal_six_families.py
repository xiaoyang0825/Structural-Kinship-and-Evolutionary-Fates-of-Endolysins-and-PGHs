#!/usr/bin/env python3

from pathlib import Path

ROOT = Path(
    "/dssg/home/acct-trench/trench-6/Ting/"
    "PGH_endolysin_evoultion/8_14_foldtree"
)

FAMILIES = [
    ("01_Ami_2", "Ami_2"),
    ("02_PET_M15", "PET_M15"),
    ("03_NLPC_P60", "NLPC_P60"),
    ("04_GH24", "GH24"),
    ("05_SLT_related", "SLT_related"),
    ("06_GLUCO", "GLUCO"),
]


def read_fasta(path):
    ids = []
    seqs = {}

    current = None
    buf = []

    with path.open() as f:
        for line in f:
            line = line.rstrip()

            if line.startswith(">"):
                if current is not None:
                    seqs[current] = "".join(buf)

                current = line[1:].split()[0]
                ids.append(current)
                buf = []
            else:
                buf.append(line.strip())

    if current is not None:
        seqs[current] = "".join(buf)

    return ids, seqs


print("=" * 115)
print(
    f"{'Family':<16}"
    f"{'Before':>9}"
    f"{'After':>9}"
    f"{'Lost':>8}"
    f"{'Raw_len':>11}"
    f"{'Trim_len':>11}"
    f"{'3Di':>9}"
    f"{'AA':>9}"
    f"{'Status':>10}"
)
print("-" * 115)


for folder, family in FAMILIES:

    workdir = ROOT / folder / "FoldMason"

    raw = workdir / f"{family}_3DiAA.concat.fa"
    trimmed = workdir / f"{family}_3DiAA.concat.trimal65.fa"

    if not trimmed.exists():
        raise FileNotFoundError(trimmed)

    raw_ids, raw_seqs = read_fasta(raw)
    trim_ids, trim_seqs = read_fasta(trimmed)

    raw_lengths = set(
        len(x) for x in raw_seqs.values()
    )

    trim_lengths = set(
        len(x) for x in trim_seqs.values()
    )

    if len(raw_lengths) != 1:
        raise RuntimeError(
            f"{family}: raw alignment lengths inconsistent"
        )

    if len(trim_lengths) != 1:
        raise RuntimeError(
            f"{family}: trimmed alignment lengths inconsistent"
        )

    raw_len = next(iter(raw_lengths))
    trim_len = next(iter(trim_lengths))

    lost = [
        x for x in raw_ids
        if x not in set(trim_ids)
    ]

    extra = [
        x for x in trim_ids
        if x not in set(raw_ids)
    ]

    lost_file = (
        workdir /
        f"{family}_lost_after_trimal65.txt"
    )

    with lost_file.open("w") as out:
        for x in lost:
            out.write(x + "\n")

    if extra:
        raise RuntimeError(
            f"{family}: unexpected leaves after trimAl"
        )

    if trim_len % 2 != 0:
        raise RuntimeError(
            f"{family}: trimmed alignment length "
            f"{trim_len} is not even"
        )

    half = trim_len // 2

    di_start = 1
    di_end = half

    aa_start = half + 1
    aa_end = trim_len

    status = "OK"

    print(
        f"{family:<16}"
        f"{len(raw_ids):>9}"
        f"{len(trim_ids):>9}"
        f"{len(lost):>8}"
        f"{raw_len:>11}"
        f"{trim_len:>11}"
        f"{half:>9}"
        f"{half:>9}"
        f"{status:>10}"
    )

    partition_file = (
        workdir /
        f"{family}_partition_coordinates.txt"
    )

    with partition_file.open("w") as out:
        out.write(
            f"3Di\t{di_start}-{di_end}\n"
        )
        out.write(
            f"AA\t{aa_start}-{aa_end}\n"
        )


print("-" * 115)
print("TRIMAL QC COMPLETE")
print("=" * 115)
