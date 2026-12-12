#!/usr/bin/env python3
"""Prepare a joint 3Di and amino acid alignment for one catalytic family."""

import argparse
import csv
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MEMBERS = REPO / "data" / "structural_phylogeny" / "family_members.tsv"


def read_alignment(path):
    """Read a rectangular FASTA alignment keyed by Figshare structure ID."""
    records = {}
    current = None
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields:
                    raise ValueError(f"Empty identifier in {path}")
                current = re.sub(r"\.pdb$", "", fields[0])
                if current in records:
                    raise ValueError(f"Duplicate identifier {current} in {path}")
                records[current] = []
            elif current is None:
                raise ValueError(f"Expected a FASTA header in {path}")
            else:
                records[current].append(line)
    seqs = {key: "".join(parts) for key, parts in records.items()}
    lengths = {len(seq) for seq in seqs.values()}
    if len(lengths) != 1 or 0 in lengths:
        raise ValueError(f"Expected a nonempty rectangular alignment in {path}")
    return seqs, lengths.pop()


def select_structures(directory, identifiers):
    """Find exactly one PDB per input ID across both extracted archives."""
    selected = {}
    for path in directory.rglob("*.pdb"):
        if path.stem not in identifiers:
            continue
        if path.stem in selected:
            raise ValueError(f"Multiple PDB files for {path.stem}")
        selected[path.stem] = path.resolve()
    missing = identifiers - selected.keys()
    if missing:
        raise ValueError(f"Missing {len(missing)} PDBs, including {min(missing)}")
    # Preserve the source and numeric order of the original zero-padded files.
    def order(name):
        source, number = name.split("_str_")
        return source, int(number)
    return [selected[key] for key in sorted(selected, key=order)]


def check_blocks(left, right):
    """Both alphabets must describe the same aligned residue positions."""
    if len(left) != len(right) or any((a == "-") != (b == "-") for a, b in zip(left, right)):
        raise ValueError("The 3Di and amino acid blocks have incompatible gap patterns")


def join_blocks(prefix, destination, expected):
    three_di, width = read_alignment(Path(str(prefix) + "_3di.fa"))
    amino, aa_width = read_alignment(Path(str(prefix) + "_aa.fa"))
    if three_di.keys() != expected or amino.keys() != expected or width != aa_width:
        raise ValueError("Check the FoldMason identifiers and block widths")
    with destination.open("w", encoding="utf-8") as output:
        for label, left in three_di.items():
            right = amino[label]
            check_blocks(left, right)
            output.write(f">{label}\n{left}{right}\n")


def partition_alignment(family, trimmed, partition, expected_ids):
    """Recalculate coordinates from the current trimmed alignment."""
    seqs, length = read_alignment(trimmed)
    if length % 2:
        raise ValueError("An odd alignment length cannot represent two equal blocks")
    half = length // 2
    for seq in seqs.values():
        check_blocks(seq[:half], seq[half:])
    difference = expected_ids.symmetric_difference(seqs)
    if difference:
        print(f"Warning: {len(difference)} IDs differ from the archived IQ-TREE input. "
              "No members were added or removed to match the archive.", file=sys.stderr)

    # The archived partition definitions retain the recorded trimAl coordinates.
    reference = (HERE / "partitions" / partition.name).read_text(encoding="utf-8")
    coordinates = re.findall(r"charset\s+(DI|AA)\s*=\s*(\d+)-(\d+);", reference)
    if len(coordinates) != 2 or [x[0] for x in coordinates] != ["DI", "AA"]:
        raise ValueError("Expected two partition ranges in the NEXUS reference")
    current = [("DI", "1", str(half)), ("AA", str(half + 1), str(length))]
    if coordinates != current:
        print(f"Warning: {family} has {length} trimmed columns, compared with "
              f"{coordinates[1][2]} in the archive. Using the new ranges.", file=sys.stderr)
    with partition.open("w", encoding="utf-8") as handle:
        handle.write("#NEXUS\nbegin sets;\n")
        for block, start, end in current:
            handle.write(f"    charset {block} = {start}-{end};\n")
        model_line, = [line for line in reference.splitlines()
                       if line.strip().startswith("charpartition ")]
        handle.write(model_line + "\nend;\n")
    print(f"{family}: {len(seqs)} members, 3Di 1-{half}, AA {half + 1}-{length}")


def main():
    with MEMBERS.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=sorted({r["family"] for r in rows}))
    parser.add_argument("pdb_dir", type=Path, help="Parent directory of both extracted PDB archives")
    args = parser.parse_args()
    family = args.family
    rows = [r for r in rows if r["family"] == family]
    initial = {r["structure_id"] for r in rows if r["in_pretrim_alignment"] == "1"}
    expected = {r["structure_id"] for r in rows if r["in_iqtree_input"] == "1"}
    paths = select_structures(args.pdb_dir, initial)
    work = REPO / "results" / "structural_phylogeny" / family
    work.mkdir(parents=True, exist_ok=True)
    prefix = work / f"{family}_msta"
    joined = work / f"{family}_3DiAA.concat.fa"
    trimmed = work / f"{family}_3DiAA.concat.trimal65.fa"
    partition = work / f"{family}_AA3DI_partition.nex"
    if trimmed.exists() or partition.exists():
        raise SystemExit(f"Move the previous run out of {work} before starting a new one")
    with TemporaryDirectory(dir=work) as tmp:
        subprocess.run(["foldmason", "easy-msa", *paths, prefix, tmp,
                        "--report-mode", "1", "--refine-iters", "100"], check=True)
    join_blocks(prefix, joined, initial)
    subprocess.run(["trimal", "-in", joined, "-out", trimmed, "-fasta", "-gt", "0.65"],
                   check=True)
    partition_alignment(family, trimmed, partition, expected)


if __name__ == "__main__":
    main()
