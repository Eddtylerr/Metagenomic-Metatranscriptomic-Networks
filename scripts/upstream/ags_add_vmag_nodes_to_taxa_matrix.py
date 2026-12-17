#!/usr/bin/env python3
"""Add study-vMAG recruitment counts to the strict nonviral taxon matrix."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


# Aggregated reference provenance can exceed Python's conservative CSV default.
csv.field_size_limit(sys.maxsize)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nonviral-matrix", required=True)
    parser.add_argument("--nonviral-metadata", required=True)
    parser.add_argument("--vmag-matrix", required=True)
    parser.add_argument("--vmag-metadata", required=True)
    parser.add_argument("--out-matrix", required=True)
    parser.add_argument("--out-metadata", required=True)
    parser.add_argument("--audit", required=True)
    args = parser.parse_args()

    nonviral = read_tsv(Path(args.nonviral_matrix))
    viral = read_tsv(Path(args.vmag_matrix))
    nonviral_md = read_tsv(Path(args.nonviral_metadata))
    viral_md = read_tsv(Path(args.vmag_metadata))
    if not nonviral or not viral:
        raise SystemExit("Both nonviral and vMAG matrices must contain sample rows")

    nonviral_features = [key for key in nonviral[0] if key != "sample_id"]
    viral_features = [key for key in viral[0] if key != "sample_id"]
    overlap = set(nonviral_features) & set(viral_features)
    if overlap:
        raise SystemExit(f"Duplicated feature IDs across matrices: {sorted(overlap)[:5]}")

    nonviral_by_sample = {row["sample_id"]: row for row in nonviral}
    viral_by_sample = {row["sample_id"]: row for row in viral}
    samples = sorted(set(nonviral_by_sample) | set(viral_by_sample))
    if set(nonviral_by_sample) != set(viral_by_sample):
        raise SystemExit(
            "Sample sets differ between nonviral and vMAG matrices: "
            f"nonviral_only={sorted(set(nonviral_by_sample) - set(viral_by_sample))}; "
            f"vmag_only={sorted(set(viral_by_sample) - set(nonviral_by_sample))}"
        )

    rows = []
    for sample in samples:
        rows.append(
            {
                "sample_id": sample,
                **{feature: nonviral_by_sample[sample].get(feature, "0") for feature in nonviral_features},
                **{feature: viral_by_sample[sample].get(feature, "0") for feature in viral_features},
            }
        )
    fields = ["sample_id", *nonviral_features, *viral_features]
    write_tsv(Path(args.out_matrix), rows, fields)

    md_fields = list(dict.fromkeys(
        ["feature_id", "feature_type", "taxon_group", "label", "lineage"]
        + list(nonviral_md[0] if nonviral_md else [])
        + list(viral_md[0] if viral_md else [])
    ))
    md_rows = []
    for row in [*nonviral_md, *viral_md]:
        md_rows.append({field: row.get(field, "") for field in md_fields})
    write_tsv(Path(args.out_metadata), md_rows, md_fields)

    counts: dict[str, int] = {}
    for row in md_rows:
        group = row.get("taxon_group", "") or "unknown"
        counts[group] = counts.get(group, 0) + 1
    audit_rows = [
        {
            "metric": "samples",
            "value": len(samples),
            "interpretation": "identical sample set validated across taxon blocks",
        },
        {
            "metric": "nonviral_features",
            "value": len(nonviral_features),
            "interpretation": "bacterial, fungal, protist, and archaeal features",
        },
        {
            "metric": "vmag_features",
            "value": len(viral_features),
            "interpretation": "study vMAGs passing strict read-recruitment breadth",
        },
    ]
    audit_rows.extend(
        {
            "metric": f"metadata_features_{group}",
            "value": count,
            "interpretation": "feature count; not ecological abundance",
        }
        for group, count in sorted(counts.items())
    )
    write_tsv(
        Path(args.audit),
        audit_rows,
        ["metric", "value", "interpretation"],
    )
    print(args.out_matrix)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
