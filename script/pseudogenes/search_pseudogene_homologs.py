#!/usr/bin/env python3
"""Search for PGH or endolysin homologs with DIAMOND."""

import argparse
import gzip
import os
from pathlib import Path
import subprocess
import tempfile


FIELDS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen".split()
DNA_FIELDS = "qframe cigar qseq_translated sseq btop".split()


def clean_proteins(path, destination):
    """Write each query without its terminal FASTA stop marker."""
    opener = gzip.open if path.suffix == ".gz" else open
    header, sequence = None, []
    with opener(path, "rt", encoding="utf-8") as source:
        for line in source:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    write_protein(destination, header, sequence)
                header, sequence = line, []
            elif header is None:
                raise ValueError(f"Expected a FASTA header in {path}")
            else:
                sequence.append(line)
    if header is None:
        raise ValueError(f"No protein queries found in {path}")
    write_protein(destination, header, sequence)


def write_protein(destination, header, sequence):
    amino_acids = "".join(sequence)
    if amino_acids.endswith("*"):
        amino_acids = amino_acids[:-1]
    if not header[1:].strip() or not amino_acids:
        raise ValueError(f"Missing protein identifier or sequence for {header}")
    destination.write(f"{header}\n{amino_acids}\n")


def run(args):
    if args.output.exists():
        raise FileExistsError(f"Output already exists: {args.output}")
    protein_mode = args.mode == "blastp"
    fields = FIELDS if protein_mode else FIELDS + DNA_FIELDS
    command = [
        args.diamond, args.mode, "--db", str(args.database), "--evalue", "1e-5",
        "--threads", str(args.threads), "--ultra-sensitive", "--max-hsps", "0",
    ]
    if protein_mode:
        command += ["--query-cover", "100", "--max-target-seqs", "0"]
    else:
        command += ["--query", str(args.query), "--frameshift", "15", "--min-orf", "1",
                    "--query-gencode", str(args.genetic_code), "--range-culling", "--max-target-seqs", "100"]

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as directory:
        temporary = Path(directory)
        raw = temporary / "diamond.tsv"
        command += ["--out", str(raw), "--tmpdir", str(temporary), "--outfmt", "6", *fields]
        if protein_mode:
            # DIAMOND reads the cleaned FASTA from stdin when --query is omitted.
            with subprocess.Popen(command, stdin=subprocess.PIPE, text=True, encoding="utf-8") as process:
                try:
                    with process.stdin as destination:
                        clean_proteins(args.query, destination)
                except (OSError, ValueError):
                    process.terminate()
                    raise
                if process.wait() != 0:
                    raise RuntimeError("DIAMOND BLASTp failed")
        else:
            subprocess.run(command, check=True)

        staged = temporary / "hits.tsv"
        with raw.open(encoding="utf-8") as source, staged.open("w", encoding="utf-8") as destination:
            destination.write("\t".join([*fields, "hsp_reference_coverage_pct"]) + "\n")
            kept = 0
            for line in source:
                values = line.rstrip("\r\n").split("\t")
                if len(values) != len(fields):
                    raise ValueError("Unexpected DIAMOND output columns")
                qstart, qend, sstart, send = map(int, values[4:8])
                qlen, slen = map(int, values[10:12])
                if protein_mode and (qstart != 1 or qend != qlen):
                    continue
                reference_coverage = 100 * (abs(send - sstart) + 1) / slen
                destination.write("\t".join([*values, f"{reference_coverage:.10g}"]) + "\n")
                kept += 1
        # Install only a completed result and leave any existing output intact.
        os.link(staged, args.output)
    print(f"{kept:,} HSPs written to {args.output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("blastp", "blastx"))
    parser.add_argument("--query", type=Path, required=True)
    parser.add_argument("--database", type=Path, required=True, help="DIAMOND database prefix or .dmnd file")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--diamond", default="diamond")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--genetic-code", type=int, default=11, help="Query translation table for BLASTX")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    try:
        run(args)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
