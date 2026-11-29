#!/usr/bin/env python3
"""Link RGI ARG calls with nearby mobileOG-db hits on the same contig."""
import argparse
import csv
import sys
from collections import defaultdict


def read_tsv(path):
    with open(path, "r", newline="", encoding="utf-8-sig") as handle:
        lines = (line for line in handle if line.strip() and not line.startswith("#"))
        return list(csv.DictReader(lines, delimiter="\t"))


def read_fasta_ids(path):
    """Read FASTA identifiers, preserving underscores and numeric suffixes."""
    identifiers = set()
    with open(path, "r", encoding="utf-8-sig") as handle:
        for line in handle:
            if line.startswith(">"):
                identifier = line[1:].strip().split()
                if identifier:
                    identifiers.add(identifier[0])
    return identifiers


def contig_from_prodigal_id(protein_id, contig_ids):
    """Remove Prodigal's terminal ORF number using known assembly IDs."""
    separators = [index for index, char in enumerate(protein_id) if char == "_"]
    for index in reversed(separators):
        suffix = protein_id[index + 1:]
        if suffix.isdigit() and protein_id[:index] in contig_ids:
            return protein_id[:index]
    return ""


def read_mobileog(path, contig_ids):
    """Read mobileOG-db DIAMOND output and map Prodigal query titles to FASTA IDs."""
    rows = []
    with open(path, "r", newline="", encoding="utf-8-sig") as handle:
        for fields in csv.reader(handle, delimiter="\t"):
            if not fields:
                continue
            if len(fields) < 11:
                sys.exit("mobileOG DIAMOND output must have the documented 11 columns.")
            subject_title, query_title = fields[0], fields[1]
            subject_parts = subject_title.split("|")
            query_parts = query_title.split(" # ")
            if len(subject_parts) < 7 or len(query_parts) < 4:
                continue
            protein_id = query_parts[0].strip().split()[0]
            contig = contig_from_prodigal_id(protein_id, contig_ids)
            if not contig:
                sys.exit("Could not map Prodigal query ID '{}' to an assembly FASTA ID.".format(protein_id))
            rows.append({
                "specific_contig": contig,
                "start": query_parts[1].strip(),
                "stop": query_parts[2].strip(),
                "strand": query_parts[3].strip(),
                "mobileOG_ID": subject_parts[0],
                "Name": subject_parts[1],
                "Major mobileOG Category": subject_parts[3],
                "Minor mobileOG Category": subject_parts[4],
                "pident": fields[2],
                "e_value": fields[5],
            })
    return rows


def clean_id(value):
    parts = (value or "").strip().split()
    return parts[0] if parts else ""


def coordinates(row, start_key, stop_key):
    start = int(float(row[start_key]))
    stop = int(float(row[stop_key]))
    return (min(start, stop), max(start, stop))


def gap_bp(a_start, a_stop, b_start, b_stop):
    if a_stop < b_start:
        return b_start - a_stop - 1
    if b_stop < a_start:
        return a_start - b_stop - 1
    return 0


def main():
    parser = argparse.ArgumentParser(
        description="Report RGI ARGs with mobileOG hits on the same contig within a distance window."
    )
    parser.add_argument("--assembly", required=True, help="Input assembly FASTA used for Prodigal")
    parser.add_argument("--rgi", required=True, help="RGI contig-level TSV")
    parser.add_argument("--mobileog", required=True, help="mobileOG-db DIAMOND tabular hits (11-column output)")
    parser.add_argument("--plasmid-summary", required=True, help="geNomad plasmid summary TSV")
    parser.add_argument("--out", required=True, help="Output TSV")
    parser.add_argument("--max-distance", type=int, default=10000,
                        help="Maximum intergenic distance in bp (default: 10000)")
    args = parser.parse_args()

    contig_ids = read_fasta_ids(args.assembly)
    rgi_rows = read_tsv(args.rgi)
    mge_rows = read_mobileog(args.mobileog, contig_ids)
    plasmid_rows = read_tsv(args.plasmid_summary)

    if rgi_rows and not {"Contig", "Start", "Stop"}.issubset(rgi_rows[0]):
        sys.exit("RGI TSV must contain Contig, Start, and Stop columns.")
    if mge_rows and not {"specific_contig", "start", "stop"}.issubset(mge_rows[0]):
        sys.exit("mobileOG hits must include contig IDs and Prodigal coordinates.")
    if plasmid_rows and not {"seq_name", "plasmid_score"}.issubset(plasmid_rows[0]):
        sys.exit("geNomad plasmid summary must contain seq_name and plasmid_score columns.")

    mges_by_contig = defaultdict(list)
    for row in mge_rows:
        contig = clean_id(row.get("specific_contig"))
        if not contig:
            continue
        start, stop = coordinates(row, "start", "stop")
        row["_start"] = start
        row["_stop"] = stop
        mges_by_contig[contig].append(row)

    plasmids = {clean_id(row.get("seq_name")): row for row in plasmid_rows}
    output = []
    for arg in rgi_rows:
        contig = clean_id(arg.get("Contig"))
        if not contig or not arg.get("Start") or not arg.get("Stop"):
            continue
        arg_start, arg_stop = coordinates(arg, "Start", "Stop")
        nearby = []
        for mge in mges_by_contig.get(contig, []):
            distance = gap_bp(arg_start, arg_stop, mge["_start"], mge["_stop"])
            if distance <= args.max_distance:
                nearby.append((distance, mge))
        if not nearby:
            nearby = [("", None)]
        for distance, mge in nearby:
            plasmid = plasmids.get(contig, {})
            output.append({
                "contig": contig,
                "arg_start": arg_start,
                "arg_stop": arg_stop,
                "arg_strand": arg.get("Orientation", ""),
                "arg_id": arg.get("ORF_ID", ""),
                "arg_name": arg.get("Best_Hit_ARO", ""),
                "arg_cutoff": arg.get("Cut_Off", ""),
                "mge_start": mge["_start"] if mge else "",
                "mge_stop": mge["_stop"] if mge else "",
                "mge_strand": mge.get("strand", "") if mge else "",
                "mge_label": "{}|{}".format(mge.get("Major mobileOG Category", ""),
                                               mge.get("Minor mobileOG Category", "")) if mge else "",
                "mge_major_category": mge.get("Major mobileOG Category", "") if mge else "",
                "mobileOG_id": mge.get("mobileOG_ID", "") if mge else "",
                "mge_pident": mge.get("pident", "") if mge else "",
                "mge_evalue": mge.get("e_value", "") if mge else "",
                "distance_bp": distance,
                "genomad_plasmid_score": plasmid.get("plasmid_score", ""),
                "genomad_fdr": plasmid.get("fdr", ""),
            })

    fields = [
        "contig", "arg_start", "arg_stop", "arg_strand", "arg_id", "arg_name", "arg_cutoff",
        "mge_start", "mge_stop", "mge_strand", "mge_label", "mge_major_category", "mobileOG_id",
        "mge_pident", "mge_evalue", "distance_bp", "genomad_plasmid_score", "genomad_fdr",
    ]
    output.sort(key=lambda row: (row["contig"], int(row["arg_start"]),
                                 -1 if row["distance_bp"] == "" else int(row["distance_bp"])))
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    print("Wrote {} ARG rows to {}".format(len(output), args.out))


if __name__ == "__main__":
    main()
