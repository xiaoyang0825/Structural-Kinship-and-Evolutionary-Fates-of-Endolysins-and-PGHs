#!/usr/bin/env python3
"""Screen existing candidate proteins using their InterProScan annotations.

Input FASTA identifiers must match column 1 of the InterProScan TSV. The
bacterial reference directory contains family-specific TSV files with a
Pfam column. Its top-level names identify the functional classes. Optional
mapping tables provide host metadata and do not determine inclusion.

The original pipe-delimited FASTA IDs use bac|assembly|protein|... (at
least seven fields) or a phage prefix listed below followed by the vOTU
and protein identifiers. The original protein IDs are preserved. In the
source_type column the two phage prefixes map to prophage and phage_isolate.
Unrecognized sources are recorded in the table only.
"""

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(sys.maxsize)

# Original FASTA prefixes are needed to read the study inputs.
PROPHAGE_PREFIX = "refseqprophage"
ISOLATE_PREFIX = "refseqvirus"

# Domain signatures used in the original candidate screen.
VAL_DOMAINS = {
    "PF06715", "SSF69349", "SSF69255", "G3DSA:2.40.50.260", "PF06714",
    "PF10145", "TIGR02675", "TIGR01760", "PF06605", "TIGR01665",
    "SSF69279", "PF06791", "PF16838", "PF20155"
}

VIRAL_EAD_DOMAIN_MAP = {
    "A": {"SM00644", "SM00701", "cd06583", "PF01510"},
    "B": {"PF05257", "PS50911", "PF00877"},
    "C": {
        "cd14814", "cd14852", "PF02557", "cd14849", "cd14844", "PF08291",
        "cd14845", "PF13539", "PF01551", "PF13529", "PF10464", "PF12385",
        "PF10908", "cd16913", "PF03734"
    },
    "D": {"PF01832", "SM00047"},
    "E": {
        "cd00737", "cd00736", "cd16900", "cd16901", "PF00959", "cd00735",
        "cd00325", "PF00182", "cd00599", "cd06417", "cd06415", "cd06414",
        "cd06525", "PF01183", "SM00641", "cd06522", "cd06523", "cd13926",
        "PF05838", "PF11860", "PF08924", "cd00978", "PF01374", "cd16902",
        "PF16754", "PF04965", "cd16904"
    },
    "F": {
        "PS51348", "cd16899", "PF00062", "cd13399", "cd16896", "PF01464",
        "cd00254", "cd13401", "cd01021", "cd16893", "cd16894", "cd13400",
        "cd13403", "cd13925", "PF06737", "cd13402", "PF18013", "cd16891",
        "PF13702"
    },
    "G": {"PF07486", "PF03330"},
}

VIRAL_GROUP_TO_MAJOR = {
    "A": "AMIDASES",
    "B": "PEPTIDASES",
    "C": "PEPTIDASES",
    "D": "Glucosaminidases",
    "E": "Muramidases",
    "F": "Muramidases_lytic_transglycosylases",
    "G": "Muramidases_lytic_transglycosylases",
}

ACCESSION_TO_VIRAL_GROUP = {
    acc: group
    for group, accs in VIRAL_EAD_DOMAIN_MAP.items()
    for acc in accs
}

ALL_VIRAL_EAD_ACCESSIONS = set(ACCESSION_TO_VIRAL_GROUP)

CBD_ACCESSIONS = {
    "PF12123", "PF08230", "SM01095", "PF01473", "PS51170", "PF12200",
    "PF08310", "PF01476", "cd00118", "PS51782", "SM00257", "PF01471",
    "PF09374", "PF18341", "PF08239", "PF08460", "PS51781", "SM00287",
    "PS51272", "PF00395", "PF05036", "PS51724", "PF16775"
}


def folder_safe(x: str):
    x = str(x).strip().replace("/", "_")
    x = re.sub(r"\s+", "_", x)
    x = re.sub(r"[^A-Za-z0-9_.:+-]", "_", x)
    x = re.sub(r"_+", "_", x)
    return x.strip("_") if x.strip("_") else "NA"


def sanitize_key(x: str):
    x = str(x).strip()
    x = re.sub(r"\s+", "_", x)
    x = re.sub(r"[^A-Za-z0-9_.:|;,+/\-]", "_", x)
    x = re.sub(r"_+", "_", x)
    return x.strip("_") if x.strip("_") else "NA"


def wrap(seq: str, width: int = 80):
    for i in range(0, len(seq), width):
        yield seq[i:i + width]


def fasta_iter(path: Path):
    header = None
    seq_parts = []
    with path.open(errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line.strip())
        if header is not None:
            yield header, "".join(seq_parts)


def write_record(handle, pid: str, seq: str):
    handle.write(f">{pid}\n")
    for line in wrap(seq):
        handle.write(line + "\n")


def clean_seq(seq: str):
    return seq.replace("*", "").replace(" ", "").replace("\n", "").replace("\r", "").upper()


def subject_id_from_header(header: str):
    return header.split()[0]


def parse_int(x):
    try:
        return int(x)
    except Exception:
        return 10**18


def format_combo(items):
    if not items:
        return "NA"
    order = []
    counts = Counter()
    for x in items:
        if x not in counts:
            order.append(x)
        counts[x] += 1
    out = []
    for x in order:
        c = counts[x]
        out.append(f"{x}*{c}" if c > 1 else x)
    return "+".join(out)


def load_interproscan(tsv: Path):
    hits = defaultdict(list)
    seen = set()
    line_count = 0
    duplicate_rows = 0

    with tsv.open(errors="replace") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or len(row) < 5:
                continue
            line_count += 1

            pid = row[0].strip()
            analysis = row[3].strip() if len(row) > 3 else ""
            acc = row[4].strip() if len(row) > 4 else ""
            desc = row[5].strip() if len(row) > 5 else ""
            start = row[6].strip() if len(row) > 6 else ""
            end = row[7].strip() if len(row) > 7 else ""
            interpro = row[11].strip() if len(row) > 11 else ""

            if not pid or not acc:
                continue

            key = (pid, analysis, acc, start, end)
            if key in seen:
                duplicate_rows += 1
                continue
            seen.add(key)

            hits[pid].append({
                "analysis": analysis,
                "acc": acc,
                "desc": desc,
                "start": start,
                "end": end,
                "interpro": interpro,
            })

    for pid in list(hits):
        hits[pid].sort(key=lambda h: (parse_int(h["start"]), parse_int(h["end"]), h["acc"]))

    return hits, line_count, duplicate_rows


def normalize_bacteria_major(raw: str):
    raw0 = raw.strip()
    key = raw0.upper().replace(" ", "_").replace("-", "_")

    if key == "KILLER_BACTERIA_LYSIN":
        return "killer_bacteria_lysin"
    if "AMIDASE" in key:
        return "AMIDASES"
    if "PEPTIDASE" in key or "NLPC" in key:
        return "PEPTIDASES"
    if "GLUCOSAMINIDASE" in key:
        return "Glucosaminidases"
    if "LYTIC" in key or "TRANSG" in key or "GLYCAN_HYDROLASE" in key:
        return "Muramidases_lytic_transglycosylases"
    if "MURAMIDASE" in key:
        return "Muramidases"
    return folder_safe(raw0)


def parse_pfam_field(x: str):
    pfams = []
    for token in str(x).split(";"):
        token = token.strip()
        if token.startswith("PF"):
            pfams.append(token)
    return pfams


def build_bacteria_positive_pfam_map(root: Path, map_file: Path):
    pfam_to_infos = defaultdict(set)
    tsv_files = sorted(root.rglob("*.tsv"))
    if not tsv_files:
        raise SystemExit(f"No bacterial reference TSV files found in {root}")
    row_count = 0

    with map_file.open("w") as fmap:
        fmap.write("Pfam\tmajor_class\tsubfamily_path\tsource_tsv\tEntry\tProtein_names\n")
        for tsv in tsv_files:
            rel = tsv.relative_to(root)
            parts = rel.parts

            if len(parts) == 1:
                major_raw = parts[0].replace(".tsv", "")
                sub_path = major_raw
            else:
                major_raw = parts[0]
                sub_path = "/".join(parts[1:]).replace(".tsv", "")

            major = normalize_bacteria_major(major_raw)

            with tsv.open(errors="replace", newline="") as f:
                reader = csv.DictReader(f, delimiter="\t")
                if reader.fieldnames is None:
                    continue
                for row in reader:
                    row_count += 1
                    entry = row.get("Entry", "").strip()
                    pname = row.get("Protein names", "").strip()
                    for pf in parse_pfam_field(row.get("Pfam", "")):
                        info = (major, sub_path, str(rel))
                        pfam_to_infos[pf].add(info)
                        fmap.write(f"{pf}\t{major}\t{sub_path}\t{rel}\t{entry}\t{pname}\n")

    if not pfam_to_infos:
        raise SystemExit("No Pfam accessions found in the reference TSV files.")
    return pfam_to_infos, len(tsv_files), row_count


def load_contig_to_gcf(mapping_file: Path):
    contig_to_gcfs = defaultdict(set)
    if mapping_file is None:
        return contig_to_gcfs

    with mapping_file.open(errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            gcf = parts[0].strip()
            contig = parts[1].strip()
            if not gcf.startswith("GCF_") or not contig:
                continue

            variants = {
                contig,
                contig.replace("|provirus_", "_provirus_"),
                contig.replace("_provirus_", "|provirus_"),
            }
            for v in variants:
                contig_to_gcfs[v].add(gcf)
    return contig_to_gcfs


def add_rep_keys(rep_to_gcf, rep_id, contig, gcf_string):
    keys = set()
    if rep_id:
        keys.add(rep_id)
        keys.add(sanitize_key(rep_id))
        keys.add(rep_id.replace("__", "_"))
        keys.add(sanitize_key(rep_id.replace("__", "_")))

    if contig:
        contig2 = contig.replace("|provirus_", "_provirus_")
        keys.add(f"{PROPHAGE_PREFIX}__{contig2}")
        keys.add(f"{PROPHAGE_PREFIX}_{contig2}")
        keys.add(sanitize_key(f"{PROPHAGE_PREFIX}__{contig2}"))
        keys.add(sanitize_key(f"{PROPHAGE_PREFIX}_{contig2}"))

    for k in keys:
        if k:
            rep_to_gcf[k] = gcf_string


def load_prophage_gcf_map(idmap_path: Path, contig_to_gcfs):
    rep_to_gcf = {}
    if idmap_path is None:
        return rep_to_gcf

    with idmap_path.open(errors="replace") as f:
        first = f.readline().rstrip("\n")
        if not first:
            return rep_to_gcf

        header = first.split("\t")
        idx = {h: i for i, h in enumerate(header)}
        has_header = "cluster_input_id" in idx or "original_viral_contig" in idx or "GCFs" in idx or "GCF" in idx

        if not has_header:
            rows = [header]
            rows.extend(line.rstrip("\n").split("\t") for line in f if line.strip())
            for parts in rows:
                rep_id = parts[0].strip() if len(parts) >= 1 else ""
                contig = parts[1].strip() if len(parts) >= 2 else ""
                gcf_set = set()
                if contig:
                    gcf_set.update(contig_to_gcfs.get(contig, set()))
                    gcf_set.update(contig_to_gcfs.get(contig.replace("|provirus_", "_provirus_"), set()))
                add_rep_keys(rep_to_gcf, rep_id, contig, ",".join(sorted(gcf_set)))
            return rep_to_gcf

        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < len(header):
                parts += [""] * (len(header) - len(parts))

            rep_id = ""
            for col in ["cluster_input_id", "votu_representative_id", "representative_id", "seq_id"]:
                if col in idx:
                    rep_id = parts[idx[col]].strip()
                    break
            if not rep_id:
                rep_id = parts[0].strip()

            contig = ""
            for col in ["original_viral_contig", "viral_contig", "contig", "original_record_id"]:
                if col in idx:
                    contig = parts[idx[col]].strip()
                    break

            gcf_set = set()
            for col in ["GCFs", "GCF", "gcf"]:
                if col in idx:
                    raw = parts[idx[col]].strip()
                    if raw:
                        for x in re.split(r"[;,]", raw):
                            x = x.strip()
                            if x.startswith("GCF_"):
                                gcf_set.add(x)

            if contig:
                for cv in {contig, contig.replace("|provirus_", "_provirus_"), contig.replace("_provirus_", "|provirus_")}:
                    gcf_set.update(contig_to_gcfs.get(cv, set()))

            add_rep_keys(rep_to_gcf, rep_id, contig, ",".join(sorted(gcf_set)))

    return rep_to_gcf


def parse_source_info(pid: str, prophage_gcf_map):
    parts = pid.split("|")

    if pid.startswith("bac|") and len(parts) >= 7:
        return {
            "source": "bacteria",
            "source_type": "bacteria",
            "GCF": parts[1],
            "votu_or_cluster_id": "",
            "protein_original_id": parts[2],
        }

    if pid.startswith(PROPHAGE_PREFIX + "|"):
        votu = parts[1] if len(parts) > 1 else ""
        return {
            "source": "virus",
            "source_type": "prophage",
            "GCF": prophage_gcf_map.get(votu, ""),
            "votu_or_cluster_id": votu,
            "protein_original_id": "|".join(parts[2:]) if len(parts) > 2 else "",
        }

    if pid.startswith(ISOLATE_PREFIX + "|"):
        votu = parts[1] if len(parts) > 1 else ""
        return {
            "source": "virus",
            "source_type": "phage_isolate",
            "GCF": "",
            "votu_or_cluster_id": votu,
            "protein_original_id": "|".join(parts[2:]) if len(parts) > 2 else "",
        }

    return {
        "source": "unknown",
        "source_type": "unknown",
        "GCF": "",
        "votu_or_cluster_id": "",
        "protein_original_id": pid,
    }


def canonical_major_for_acc(acc, bacteria_pfam_map):
    basis_flags = []
    bacteria_items = []

    viral_major = None
    if acc in ALL_VIRAL_EAD_ACCESSIONS:
        g = ACCESSION_TO_VIRAL_GROUP[acc]
        viral_major = VIRAL_GROUP_TO_MAJOR[g]
        basis_flags.append("viral_rule")

    bacteria_majors = []
    if acc in bacteria_pfam_map:
        for major, sub_path, source_tsv in sorted(bacteria_pfam_map[acc]):
            if major not in bacteria_majors:
                bacteria_majors.append(major)
            item = f"{acc}:{major}:{sub_path}"
            if item not in bacteria_items:
                bacteria_items.append(item)
        basis_flags.append("bacteria_positive_tsv")

    if viral_major:
        return viral_major, bacteria_items, basis_flags

    if len(bacteria_majors) == 1:
        return bacteria_majors[0], bacteria_items, basis_flags

    if len(bacteria_majors) > 1:
        priority = [
            "AMIDASES",
            "PEPTIDASES",
            "Glucosaminidases",
            "Muramidases",
            "Muramidases_lytic_transglycosylases",
            "killer_bacteria_lysin",
        ]
        for p in priority:
            if p in bacteria_majors:
                return p, bacteria_items, basis_flags
        return bacteria_majors[0], bacteria_items, basis_flags

    return None, bacteria_items, basis_flags


def classify_domain_role(acc, bacteria_pfam_map):
    """Return the source-specific label and the broader domain role."""
    is_bac = acc in bacteria_pfam_map
    is_viral_ead = acc in ALL_VIRAL_EAD_ACCESSIONS
    is_viral_cbd = acc in CBD_ACCESSIONS
    is_val = acc in VAL_DOMAINS

    if is_val:
        return "VAL", "VAL"

    if is_viral_cbd:
        if is_bac:
            return "bacteria_virus_CBD", "CBD"
        return "virus_CBD", "CBD"

    if is_viral_ead:
        if is_bac:
            return "bacteria_virus_EAD", "EAD"
        return "virus_EAD", "EAD"

    if is_bac:
        return "bacteria_EAD", "EAD"

    return None, None


def summarize_domains(rows, bacteria_pfam_map):
    pfam_order = []
    ead_pfams = []
    cbd_pfams = []
    role_seq = []
    architecture_parts = []
    domain_stat_items = []

    ead_major_classes_order = []
    bacteria_family_items = []
    screen_basis_flags = []

    for h in rows:
        acc = h["acc"]
        start = h["start"] if h["start"] else "NA"
        end = h["end"] if h["end"] else "NA"

        if acc.startswith("PF"):
            pfam_order.append(acc)

        clean_role, broad_role = classify_domain_role(acc, bacteria_pfam_map)

        if clean_role is None:
            # Ignore signatures outside the study domain sets.
            continue

        canonical_major, bacteria_items_for_acc, basis_flags = canonical_major_for_acc(acc, bacteria_pfam_map)

        if broad_role == "CBD":
            cbd_pfams.append(acc)

        elif broad_role == "EAD":
            ead_pfams.append(acc)

            if canonical_major is not None and canonical_major not in ead_major_classes_order:
                ead_major_classes_order.append(canonical_major)

            for item in bacteria_items_for_acc:
                if item not in bacteria_family_items:
                    bacteria_family_items.append(item)

            for b in basis_flags:
                if b not in screen_basis_flags:
                    screen_basis_flags.append(b)

        role_seq.append(clean_role)
        architecture_parts.append(f"{acc}({clean_role}):{start}-{end}")

        domain_stat_items.append({
            "accession": acc,
            "domain_role": clean_role,
            "broad_role": broad_role,
            "canonical_major_class": canonical_major if canonical_major else "NA",
        })

    # Keep architecture labels separate from the five catalytic classes.
    has_ead = len(ead_pfams) > 0
    has_cbd = len(cbd_pfams) > 0

    if has_ead:
        if len(ead_major_classes_order) == 1:
            major_class = ead_major_classes_order[0]
        else:
            major_class = "multi-EAD"
    elif has_cbd:
        major_class = "CBD-only"
    else:
        major_class = "Unclassified"

    # Binding-domain-only records are retained as in the study input.
    candidate = major_class != "Unclassified"

    if bacteria_family_items:
        subfamily = ";".join(bacteria_family_items)
    elif ead_pfams:
        subfamily = format_combo(ead_pfams)
    elif cbd_pfams:
        subfamily = format_combo(cbd_pfams)
    else:
        subfamily = "NA"

    ead_order = []
    ead_counts = Counter()
    for pf in ead_pfams:
        if pf not in ead_counts:
            ead_order.append(pf)
        ead_counts[pf] += 1

    cbd_order = []
    cbd_counts = Counter()
    for pf in cbd_pfams:
        if pf not in cbd_counts:
            cbd_order.append(pf)
        cbd_counts[pf] += 1

    module_parts = []
    for i, pf in enumerate(ead_order, 1):
        part = f"EAD{i}"
        if ead_counts[pf] > 1:
            part += f"*{ead_counts[pf]}"
        module_parts.append(part)

    for i, pf in enumerate(cbd_order, 1):
        part = f"CBD{i}"
        if cbd_counts[pf] > 1:
            part += f"*{cbd_counts[pf]}"
        module_parts.append(part)

    module_type = "+".join(module_parts) if module_parts else "NA"

    if screen_basis_flags:
        order = ["viral_rule", "bacteria_positive_tsv"]
        screen_basis_str = "+".join([x for x in order if x in screen_basis_flags])
    elif major_class == "CBD-only":
        screen_basis_str = "CBD-only"
    else:
        screen_basis_str = "none"

    return {
        "candidate": candidate,
        "major_class": major_class,
        "subfamily": subfamily,
        "pfam_combo": format_combo(pfam_order),
        "ead_pfam_combo": format_combo(ead_pfams),
        "cbd_pfam_combo": format_combo(cbd_pfams),
        "module_type": module_type,
        "domain_role_seq": "+".join(role_seq) if role_seq else "NA",
        "domain_architecture": "+".join(architecture_parts) if architecture_parts else "NA",
        "screen_basis": screen_basis_str,
        "domain_stat_items": domain_stat_items,
    }


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, required=True, help="Candidate protein FASTA")
    parser.add_argument("--interpro", type=Path, required=True, help="InterProScan TSV")
    parser.add_argument("--bacterial-families", type=Path, required=True,
                        help="Directory of bacterial reference family TSVs")
    parser.add_argument("--prophage-map", type=Path, help="Prophage representative ID map")
    parser.add_argument("--contig-map", type=Path, help="Host assembly and contig mapping TSV")
    parser.add_argument("--out", type=Path, default=Path("results"),
                        help="Root output directory (default: results)")
    args = parser.parse_args()
    for path in (args.fasta, args.interpro, args.prophage_map, args.contig_map):
        if path is not None and not path.is_file():
            parser.error(f"File not found: {path}")
    if not args.bacterial_families.is_dir():
        parser.error(f"Directory not found: {args.bacterial_families}")
    return args


def main():
    args = parse_args()
    output = args.out / "candidates"
    output.mkdir(parents=True, exist_ok=True)
    hits, _, _ = load_interproscan(args.interpro)
    families, _, _ = build_bacteria_positive_pfam_map(
        args.bacterial_families, output / "bacterial_pfam_map.tsv"
    )
    contigs = load_contig_to_gcf(args.contig_map)
    host_map = load_prophage_gcf_map(args.prophage_map, contigs)

    fields = [
        "protein_id", "source", "source_type", "GCF", "votu_or_cluster_id",
        "protein_original_id", "seq_length", "major_class", "subfamily",
        "pfam_combo", "ead_pfam_combo", "cbd_pfam_combo", "module_type",
        "domain_role_seq", "domain_architecture", "screen_basis",
    ]
    counts = Counter()
    with (output / "pgh.faa").open("w") as pgh, \
         (output / "endolysin.faa").open("w") as phage, \
         (output / "candidates.tsv").open("w", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for header, sequence in fasta_iter(args.fasta):
            counts["input"] += 1
            pid = subject_id_from_header(header)
            if pid not in hits:
                counts["no_annotation"] += 1
                continue
            annotation = summarize_domains(hits[pid], families)
            # The study excluded records with both a virion-associated
            # signature and an enzymatically active domain (EAD).
            has_val = any(item["broad_role"] == "VAL"
                          for item in annotation["domain_stat_items"])
            if has_val and annotation["ead_pfam_combo"] != "NA":
                counts["virion_associated"] += 1
                continue
            if not annotation["candidate"]:
                counts["unclassified"] += 1
                continue

            origin = parse_source_info(pid, host_map)
            sequence = clean_seq(sequence)
            row = {"protein_id": pid, **origin, "seq_length": len(sequence)}
            row.update({k: annotation[k] for k in fields if k in annotation})
            writer.writerow(row)
            counts[origin["source"]] += 1
            if origin["source"] == "bacteria":
                write_record(pgh, pid, sequence)
            elif origin["source"] == "virus":
                write_record(phage, pid, sequence)

    print(f"Input proteins: {counts['input']:,}")
    print(f"Bacterial PGH candidates: {counts['bacteria']:,}")
    print(f"Phage endolysin candidates: {counts['virus']:,}")
    if counts["unknown"]:
        print(f"Unrecognized sources retained only in the table: {counts['unknown']:,}",
              file=sys.stderr)
    print(f"Candidate files: {output}")


if __name__ == "__main__":
    main()
