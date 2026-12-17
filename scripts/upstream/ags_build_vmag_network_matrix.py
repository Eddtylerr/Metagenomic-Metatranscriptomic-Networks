#!/usr/bin/env python3
"""Build a vMAG abundance matrix from strict read recruitment and genome breadth."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def safe_id(value: str) -> str:
    value = re.sub(r"[^A-Za-z0-9_.|:-]+", "_", value).strip("_")
    return f"vmag__{value}"


def yes(value: str) -> bool:
    return value.strip().lower() in {"yes", "true", "1", "t"}


def most_specific_taxon(taxonomy: str, fallback: str) -> str:
    parts = [part.strip() for part in taxonomy.split(";") if part.strip()]
    ignored = {"Viruses", "Duplodnaviria", "Heunggongvirae", "Uroviricota"}
    informative = [part for part in parts if part not in ignored]
    return informative[-1] if informative else fallback


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--recruitment-root", required=True)
    parser.add_argument("--vmag-metadata", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--min-breadth", type=float, default=0.75)
    parser.add_argument("--max-checkv-contamination", type=float, default=10.0)
    parser.add_argument(
        "--conditions",
        nargs="+",
        default=["Influent", "Effluent"],
        help="Sample conditions retained in the manuscript network matrix.",
    )
    args = parser.parse_args()
    retained_conditions = set(args.conditions)

    metadata_rows = read_tsv(Path(args.vmag_metadata))
    metadata: dict[str, dict[str, str]] = {}
    for row in metadata_rows:
        if not yes(row.get("high_confidence_vmag", "")):
            continue
        key = f"{row.get('condition', '')}|{row.get('viral_contig', '')}"
        metadata[key] = row
        metadata[row.get("viral_contig", "")] = row

    samples: dict[str, dict[str, float]] = {}
    selected: dict[str, dict[str, str]] = {}
    audit: list[dict[str, object]] = []
    for path in sorted(Path(args.recruitment_root).glob("*.recruitment.tsv")):
        for row in read_tsv(path):
            if row.get("condition", "") not in retained_conditions:
                continue
            sample = row["sample_id"]
            samples.setdefault(sample, {})
            vmag_id = row["vmag_id"]
            meta = metadata.get(vmag_id)
            if meta is None and "|" in vmag_id:
                meta = metadata.get(vmag_id.split("|", 1)[1])
            breadth = float(row["breadth_fraction"])
            mapped = float(row["mapped_alignments"])
            contamination = (
                float(meta.get("contamination", "nan"))
                if meta and meta.get("contamination", "")
                else float("nan")
            )
            quality_ok = meta is not None
            contamination_ok = contamination != contamination or contamination <= args.max_checkv_contamination
            breadth_ok = breadth >= args.min_breadth
            keep = quality_ok and contamination_ok and breadth_ok and mapped > 0
            feature = safe_id(vmag_id)
            if keep:
                samples[sample][feature] = mapped
                selected[feature] = {**meta, "original_vmag_id": vmag_id}
            audit.append(
                {
                    "sample_id": sample,
                    "vmag_id": vmag_id,
                    "mapped_alignments": mapped,
                    "breadth_fraction": breadth,
                    "quality_filtered_metadata_match": quality_ok,
                    "checkv_contamination": "" if contamination != contamination else contamination,
                    "contamination_pass": contamination_ok,
                    "breadth_pass": breadth_ok,
                    "retained": keep,
                }
            )

    features = sorted(selected)
    matrix_rows = []
    for sample in sorted(samples):
        matrix_rows.append(
            {"sample_id": sample, **{feature: samples[sample].get(feature, 0) for feature in features}}
        )

    metadata_out = []
    for feature in features:
        row = selected[feature]
        original = row["original_vmag_id"]
        label = most_specific_taxon(row.get("taxonomy", ""), original)
        metadata_out.append(
            {
                "feature_id": feature,
                "feature_type": "taxon",
                "taxon_group": "virus",
                "label": f"{label} | {original}",
                "lineage": row.get("taxonomy", ""),
                "original_vmag_id": original,
                "checkv_quality": row.get("checkv_quality", ""),
                "checkv_completeness": row.get("completeness", ""),
                "checkv_contamination": row.get("contamination", ""),
                "evidence_scope": "strict_read_recruitment_to_study_vMAG",
            }
        )

    out = Path(args.out_dir)
    write_tsv(
        out / "vmag_abundance.tsv",
        matrix_rows,
        ["sample_id", *features],
    )
    write_tsv(
        out / "vmag_feature_metadata.tsv",
        metadata_out,
        [
            "feature_id",
            "feature_type",
            "taxon_group",
            "label",
            "lineage",
            "original_vmag_id",
            "checkv_quality",
            "checkv_completeness",
            "checkv_contamination",
            "evidence_scope",
        ],
    )
    write_tsv(
        out / "vmag_recruitment_audit.tsv",
        audit,
        [
            "sample_id",
            "vmag_id",
            "mapped_alignments",
            "breadth_fraction",
            "quality_filtered_metadata_match",
            "checkv_contamination",
            "contamination_pass",
            "breadth_pass",
            "retained",
        ],
    )
    print(out / "vmag_abundance.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
