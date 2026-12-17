#!/usr/bin/env python3
"""Parse MetaPhlAn rel_ab_w_read_stats profiles into a genus-level matrix."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def safe_feature(label: str) -> str:
    label = re.sub(r"[^A-Za-z0-9_.:-]+", "_", label).strip("_")
    return label


def lineage_group(lineage: str) -> str | None:
    for part in lineage.split("|"):
        if "__" not in part:
            continue
        prefix, name = part.split("__", 1)
        if prefix.lower() not in {"k", "d"}:
            continue
        domain = name.strip().lower()
        if domain == "bacteria":
            return "bacteria"
        if domain == "archaea":
            return "archaea"
        return None
    return None


def parse_profile(
    path: Path, rank_prefix: str
) -> tuple[dict[str, float], dict[str, str], dict[str, str], dict[str, int]]:
    header = None
    values: dict[str, float] = {}
    lineages: dict[str, str] = {}
    groups: dict[str, str] = {}
    audit = {
        "genus_rows_seen": 0,
        "bacteria_retained": 0,
        "archaea_retained": 0,
        "unresolved_label_excluded": 0,
        "nonprokaryotic_or_unknown_domain_excluded": 0,
    }
    with path.open(errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#clade_name"):
                header = line.lstrip("#").split("\t")
                continue
            if line.startswith("#"):
                continue
            if header is None:
                continue
            fields = line.split("\t")
            if len(fields) != len(header):
                continue
            row = dict(zip(header, fields))
            lineage = row.get("clade_name", "")
            leaf = lineage.split("|")[-1]
            if not leaf.startswith(rank_prefix):
                continue
            audit["genus_rows_seen"] += 1
            label = leaf.split("__", 1)[1]
            if not label or label.lower() in {"unclassified", "unknown"}:
                audit["unresolved_label_excluded"] += 1
                continue
            group = lineage_group(lineage)
            if group is None:
                audit["nonprokaryotic_or_unknown_domain_excluded"] += 1
                continue
            estimated_key = next(
                (key for key in header if "estimated_number_of_reads" in key),
                None,
            )
            if estimated_key is None:
                raise ValueError(
                    f"{path} lacks estimated_number_of_reads_from_the_clade; "
                    "profile must use -t rel_ab_w_read_stats"
                )
            feature = safe_feature(label)
            values[feature] = float(row[estimated_key])
            lineages[feature] = lineage
            groups[feature] = group
            audit[f"{group}_retained"] += 1
    return values, lineages, groups, audit


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile-dir", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--rank", choices=["genus"], default="genus")
    args = parser.parse_args()

    rank_prefix = {"genus": "g__"}[args.rank]
    sample_values: dict[str, dict[str, float]] = {}
    lineages: dict[str, str] = {}
    groups: dict[str, str] = {}
    audit_rows: list[dict[str, object]] = []
    profiles = sorted(Path(args.profile_dir).glob("*.read_stats.tsv"))
    if not profiles:
        raise SystemExit(f"No read-stat profiles found in {args.profile_dir}")
    for path in profiles:
        sample = path.name.removesuffix(".read_stats.tsv")
        values, profile_lineages, profile_groups, audit = parse_profile(path, rank_prefix)
        sample_values[sample] = values
        for feature, group in profile_groups.items():
            if feature in groups and groups[feature] != group:
                raise ValueError(
                    f"Feature {feature!r} occurs in both {groups[feature]} and {group}"
                )
        lineages.update(profile_lineages)
        groups.update(profile_groups)
        audit_rows.append({"sample_id": sample, **audit})

    features = sorted(lineages)
    matrix = [
        {
            "sample_id": sample,
            **{feature: sample_values[sample].get(feature, 0) for feature in features},
        }
        for sample in sorted(sample_values)
    ]
    metadata = [
        {
            "feature_id": feature,
            "feature_type": "taxon",
            "taxon_group": groups[feature],
            "label": feature,
            "lineage": lineages[feature],
            "evidence_scope": "MetaPhlAn_clade_specific_markers_estimated_reads",
        }
        for feature in features
    ]
    out = Path(args.out_dir)
    write_tsv(out / "taxa_abundance.tsv", matrix, ["sample_id", *features])
    write_tsv(
        out / "taxa_feature_metadata.tsv",
        metadata,
        [
            "feature_id",
            "feature_type",
            "taxon_group",
            "label",
            "lineage",
            "evidence_scope",
        ],
    )
    write_tsv(
        out / "taxa_parser_audit.tsv",
        audit_rows,
        [
            "sample_id",
            "genus_rows_seen",
            "bacteria_retained",
            "archaea_retained",
            "unresolved_label_excluded",
            "nonprokaryotic_or_unknown_domain_excluded",
        ],
    )
    print(out / "taxa_abundance.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
