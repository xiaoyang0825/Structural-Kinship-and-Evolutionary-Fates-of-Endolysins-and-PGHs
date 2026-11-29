#!/usr/bin/env python3
"""Concatenate matched FoldMason 3Di and amino acid alignments in that order."""

import argparse
from pathlib import Path


def read_alignment(path):
    sequences = {}
    current = None
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            fields = line[1:].split(maxsplit=1)
            if not fields or fields[0] in sequences:
                raise ValueError(f"Empty or duplicate sequence ID in {path}")
            current = fields[0]
            sequences[current] = []
        elif current is None:
            raise ValueError(f"Expected a FASTA header in {path}")
        else:
            sequences[current].append(line)
    aligned = {name: "".join(parts) for name, parts in sequences.items()}
    lengths = {len(seq) for seq in aligned.values()}
    if len(lengths) != 1 or 0 in lengths:
        raise ValueError(f"Expected a nonempty rectangular alignment in {path}")
    return aligned, lengths.pop()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alignment_3di", type=Path)
    parser.add_argument("alignment_aa", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    three_di, length_3di = read_alignment(args.alignment_3di)
    amino_acids, length_aa = read_alignment(args.alignment_aa)
    if three_di.keys() != amino_acids.keys() or length_3di != length_aa:
        raise ValueError("The 3Di and AA alignments must have the same IDs and block length")
    with args.output.open("x", encoding="utf-8", newline="\n") as handle:
        for name, sequence in three_di.items():
            handle.write(f">{name}\n{sequence}{amino_acids[name]}\n")


if __name__ == "__main__":
    main()
