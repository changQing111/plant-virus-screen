#!/usr/bin/env python3

import argparse
import csv
import sys
from collections import OrderedDict
from pathlib import Path

_LEGACY_DIR = str(Path(__file__).resolve().parent)
if _LEGACY_DIR not in sys.path:
    sys.path.insert(0, _LEGACY_DIR)

import select_final_candidates as sfc


def split_sorted_join(values):
    cleaned = sorted(v for v in values if v)
    return ";".join(cleaned)


def load_rows(path):
    with Path(path).open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def summarize_rows(rows):
    grouped = OrderedDict()

    for row in rows:
        virus = (row.get("putative_virus") or "").strip()
        if not virus:
            virus = "Unknown virus"

        genome = (row.get("genome_composition") or "").strip()
        genome_cn = (row.get("virus_genome_type_cn") or "").strip() or sfc.genome_type_cn(genome)
        baltimore = (row.get("baltimore_group") or "").strip() or sfc.baltimore_group(genome)
        host_src = (row.get("host_source") or "").strip()
        plant_status = (row.get("plant_virus_status") or "").strip()
        if not plant_status:
            plant_status = sfc.classify_plant_virus(host_src)
            if plant_status == "non-plant virus":
                plant_status = "plant_host_not_documented_by_this_mapping"

        if virus not in grouped:
            grouped[virus] = {
                "putative_virus": virus,
                "genome_composition": genome,
                "virus_genome_type_cn": genome_cn,
                "baltimore_group": baltimore,
                "host_source": host_src,
                "plant_virus_status": plant_status,
                "contig_ids": set(),
                "group_ids": set(),
                "candidate_names": set(),
                "segment_or_protein": set(),
                "priority_counts": {"primary": 0, "secondary": 0, "other": 0},
            }

        bucket = grouped[virus]

        rep_id = (
            row.get("representative_query_id")
            or row.get("contig_id")
            or row.get("query_id")
            or ""
        ).strip()
        if rep_id:
            bucket["contig_ids"].add(rep_id)

        group_id = (row.get("group_id") or virus).strip()
        if group_id:
            bucket["group_ids"].add(group_id)

        candidate_name = (row.get("candidate_name") or virus).strip()
        if candidate_name:
            bucket["candidate_names"].add(candidate_name)

        segment = (row.get("putative_segment_or_protein") or "").strip()
        if segment:
            bucket["segment_or_protein"].add(segment)

        priority = (row.get("priority") or "").strip().lower()
        if not priority and row.get("evidence_grade"):
            priority = "primary" if row["evidence_grade"].startswith(("A_", "B_")) else "secondary"
        if priority in bucket["priority_counts"]:
            bucket["priority_counts"][priority] += 1
        else:
            bucket["priority_counts"]["other"] += 1

        if not bucket["genome_composition"]:
            bucket["genome_composition"] = genome
        if not bucket["virus_genome_type_cn"]:
            bucket["virus_genome_type_cn"] = genome_cn
        if not bucket["baltimore_group"]:
            bucket["baltimore_group"] = baltimore
        if not bucket["host_source"]:
            bucket["host_source"] = host_src
        if not bucket["plant_virus_status"]:
            bucket["plant_virus_status"] = plant_status

    summary = []
    for bucket in grouped.values():
        summary.append(
            {
                "putative_virus": bucket["putative_virus"],
                "genome_composition": bucket["genome_composition"],
                "virus_genome_type_cn": bucket["virus_genome_type_cn"],
                "baltimore_group": bucket["baltimore_group"],
                "host_source": bucket["host_source"],
                "plant_virus_status": bucket["plant_virus_status"] or "unknown",
                "supporting_contig_count": str(len(bucket["contig_ids"])),
                "supporting_group_count": str(len(bucket["group_ids"])),
                "primary_count": str(bucket["priority_counts"]["primary"]),
                "secondary_count": str(bucket["priority_counts"]["secondary"]),
                "segment_or_protein": split_sorted_join(bucket["segment_or_protein"]),
                "candidate_names": split_sorted_join(bucket["candidate_names"]),
                "contig_ids": split_sorted_join(bucket["contig_ids"]),
            }
        )

    summary.sort(
        key=lambda row: (
            -int(row["supporting_contig_count"]),
            -int(row["primary_count"]),
            row["putative_virus"].lower(),
        )
    )
    return summary


def write_summary(path, summary_rows):
    fieldnames = [
        "putative_virus",
        "genome_composition",
        "virus_genome_type_cn",
        "baltimore_group",
        "host_source",
        "plant_virus_status",
        "supporting_contig_count",
        "supporting_group_count",
        "primary_count",
        "secondary_count",
        "segment_or_protein",
        "candidate_names",
        "contig_ids",
    ]

    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in summary_rows:
            writer.writerow(row)


def main():
    parser = argparse.ArgumentParser(
        description="Summarize final_retained_candidates.tsv by virus species and supporting contig counts."
    )
    parser.add_argument(
        "input_tsv",
        nargs="?",
        default="final_retained_candidates.tsv",
        help="Input final_retained_candidates.tsv file",
    )
    parser.add_argument(
        "-o",
        "--out",
        default="virus_species_summary.tsv",
        help="Output summary TSV file",
    )
    args = parser.parse_args()

    rows = load_rows(args.input_tsv)
    summary_rows = summarize_rows(rows)
    write_summary(args.out, summary_rows)


if __name__ == "__main__":
    main()
