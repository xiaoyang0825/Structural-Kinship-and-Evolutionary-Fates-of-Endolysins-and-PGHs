#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict

BASE = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/"
    "third_chapter_new_2/8_9"
)

PGH_FASTA = BASE / "PGH/newnewclusterRe_PGH_rep_seq.fasta"
ENDO_FASTA = BASE / "ENDOLYSIN/newnewclusterRe_ENDOLYSIN_rep_seq.fasta"

OLD_FASTA = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/"
    "third_chapter_new_2/lysin_poisitive_data/cdhit_mmseq/mmseq/"
    "newnewclusterRe_bacteriavirus_rep_seq.fasta"
)

OUTDIR = BASE / "ESMFOLD_update"

OUT_NEW = OUTDIR / "01_new_representatives_to_predict.fasta"
OUT_MAP = OUTDIR / "02_current_rep_old_structure_mapping.tsv"
OUT_SUMMARY = OUTDIR / "00_current_vs_old_summary.txt"


def read_fasta(path):
    records = []
    header = None
    seq_parts = []

    with path.open() as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    seq = "".join(seq_parts).rstrip("*").upper()
                    records.append((header, seq))

                header = line[1:].split()[0]
                seq_parts = []

            else:
                seq_parts.append(line)

        if header is not None:
            seq = "".join(seq_parts).rstrip("*").upper()
            records.append((header, seq))

    return records


def write_fasta_record(out, protein_id, seq, width=80):
    out.write(f">{protein_id}\n")
    for i in range(0, len(seq), width):
        out.write(seq[i:i + width] + "\n")


def main():

    OUTDIR.mkdir(parents=True, exist_ok=True)

    print("Reading FASTA files...")

    old_records = read_fasta(OLD_FASTA)
    pgh_records = read_fasta(PGH_FASTA)
    endo_records = read_fasta(ENDO_FASTA)

    # ----------------------------------------------------------
    # Basic QC
    # ----------------------------------------------------------

    old_ids = [x[0] for x in old_records]
    pgh_ids = [x[0] for x in pgh_records]
    endo_ids = [x[0] for x in endo_records]

    if len(old_ids) != len(set(old_ids)):
        raise RuntimeError("Duplicate IDs detected in old representative FASTA.")

    if len(pgh_ids) != len(set(pgh_ids)):
        raise RuntimeError("Duplicate IDs detected in current PGH FASTA.")

    if len(endo_ids) != len(set(endo_ids)):
        raise RuntimeError("Duplicate IDs detected in current ENDOLYSIN FASTA.")

    overlap_current_ids = set(pgh_ids) & set(endo_ids)

    if overlap_current_ids:
        raise RuntimeError(
            f"PGH and ENDOLYSIN current FASTAs share "
            f"{len(overlap_current_ids)} IDs."
        )

    # ----------------------------------------------------------
    # Build old representative indices
    # ----------------------------------------------------------

    old_by_id = dict(old_records)

    old_ids_by_sequence = defaultdict(list)

    for old_id, seq in old_records:
        old_ids_by_sequence[seq].append(old_id)

    # ----------------------------------------------------------
    # Classify current representatives
    # ----------------------------------------------------------

    current = [
        ("PGH", x, seq) for x, seq in pgh_records
    ] + [
        ("ENDOLYSIN", x, seq) for x, seq in endo_records
    ]

    result_rows = []
    new_records = []

    stats = {
        "PGH": defaultdict(int),
        "ENDOLYSIN": defaultdict(int),
        "TOTAL": defaultdict(int),
    }

    for source, current_id, seq in current:

        stats[source]["current_total"] += 1
        stats["TOTAL"]["current_total"] += 1

        # ------------------------------------------------------
        # Case 1: exact same protein ID existed in old 21,560
        # ------------------------------------------------------

        if current_id in old_by_id:

            old_seq = old_by_id[current_id]

            if old_seq != seq:
                raise RuntimeError(
                    f"Same protein ID but different sequence:\n"
                    f"{current_id}"
                )

            status = "OLD_SAME_ID"
            old_candidates = current_id

            stats[source]["old_same_id"] += 1
            stats["TOTAL"]["old_same_id"] += 1

        # ------------------------------------------------------
        # Case 2: different ID, but exact same AA sequence exists
        # ------------------------------------------------------

        elif seq in old_ids_by_sequence:

            status = "OLD_EXACT_SEQUENCE"
            old_candidates = ";".join(
                old_ids_by_sequence[seq]
            )

            stats[source]["old_exact_sequence"] += 1
            stats["TOTAL"]["old_exact_sequence"] += 1

        # ------------------------------------------------------
        # Case 3: genuinely new sequence → ESMFold
        # ------------------------------------------------------

        else:

            status = "NEW_PREDICT"
            old_candidates = ""

            new_records.append(
                (current_id, seq)
            )

            stats[source]["new_predict"] += 1
            stats["TOTAL"]["new_predict"] += 1

        result_rows.append(
            (
                source,
                current_id,
                status,
                old_candidates,
                len(seq),
            )
        )

    # ----------------------------------------------------------
    # Write new sequences for ESMFold
    # ----------------------------------------------------------

    with OUT_NEW.open("w") as out:
        for protein_id, seq in new_records:
            write_fasta_record(
                out,
                protein_id,
                seq
            )

    # ----------------------------------------------------------
    # Write mapping
    # ----------------------------------------------------------

    with OUT_MAP.open("w") as out:

        out.write(
            "source\t"
            "current_rep_id\t"
            "structure_status\t"
            "old_rep_candidate_ids\t"
            "sequence_length\n"
        )

        for row in result_rows:
            out.write("\t".join(map(str, row)) + "\n")

    # ----------------------------------------------------------
    # Summary
    # ----------------------------------------------------------

    lines = []

    lines.append("CURRENT VS OLD ESMFOLD REPRESENTATIVE SUMMARY")
    lines.append("=" * 60)
    lines.append("")

    lines.append(f"Old joint MMseq representatives\t{len(old_records)}")
    lines.append(f"Current PGH representatives\t{len(pgh_records)}")
    lines.append(f"Current ENDOLYSIN representatives\t{len(endo_records)}")
    lines.append(f"Current total representatives\t{len(current)}")
    lines.append("")

    for source in ["PGH", "ENDOLYSIN", "TOTAL"]:

        s = stats[source]

        reusable = (
            s["old_same_id"]
            + s["old_exact_sequence"]
        )

        lines.append(f"[{source}]")
        lines.append(
            f"current_total\t{s['current_total']}"
        )
        lines.append(
            f"old_same_id\t{s['old_same_id']}"
        )
        lines.append(
            f"old_exact_sequence_different_id\t"
            f"{s['old_exact_sequence']}"
        )
        lines.append(
            f"reusable_old_sequence_total\t{reusable}"
        )
        lines.append(
            f"new_sequences_to_predict\t{s['new_predict']}"
        )
        lines.append("")

        if reusable + s["new_predict"] != s["current_total"]:
            raise RuntimeError(
                f"{source}: count mismatch"
            )

    OUT_SUMMARY.write_text(
        "\n".join(lines) + "\n"
    )

    # ----------------------------------------------------------
    # Screen output
    # ----------------------------------------------------------

    print()
    print("=" * 70)
    print("DONE")
    print("=" * 70)

    print(
        f"Old representatives       : {len(old_records):,}"
    )
    print(
        f"Current PGH reps           : {len(pgh_records):,}"
    )
    print(
        f"Current ENDOLYSIN reps     : {len(endo_records):,}"
    )
    print(
        f"Current total reps         : {len(current):,}"
    )

    print()

    for source in ["PGH", "ENDOLYSIN", "TOTAL"]:
        s = stats[source]

        reusable = (
            s["old_same_id"]
            + s["old_exact_sequence"]
        )

        print(f"[{source}]")
        print(
            f"  current total       : "
            f"{s['current_total']:,}"
        )
        print(
            f"  old same ID         : "
            f"{s['old_same_id']:,}"
        )
        print(
            f"  old exact sequence  : "
            f"{s['old_exact_sequence']:,}"
        )
        print(
            f"  reusable total      : "
            f"{reusable:,}"
        )
        print(
            f"  NEW → ESMFold       : "
            f"{s['new_predict']:,}"
        )
        print()

    print(f"New FASTA : {OUT_NEW}")
    print(f"Mapping   : {OUT_MAP}")
    print(f"Summary   : {OUT_SUMMARY}")


if __name__ == "__main__":
    main()
