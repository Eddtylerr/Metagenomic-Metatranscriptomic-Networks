#!/usr/bin/env python3
"""Summarize ARES-GENOME viral discovery outputs into a vMAG/viral-contig table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path):
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def seq_lengths(path: Path):
    lengths = {}
    if not path.exists():
        return lengths
    name = None
    seq_len = 0
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = seq_len
                name = line[1:].split()[0]
                seq_len = 0
            else:
                seq_len += len(line)
    if name is not None:
        lengths[name] = seq_len
    return lengths


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly-id", required=True)
    parser.add_argument("--viral-root", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    viral_root = Path(args.viral_root)
    candidate = viral_root / "candidates" / f"{args.assembly_id}.viral_candidates.fa"
    lengths = seq_lengths(candidate)

    rows = {
        cid: {
            "assembly_id": args.assembly_id,
            "vMAG_or_contig_id": cid,
            "length_bp": length,
            "viral_confidence": "low",
            "checkv_completeness": "",
            "checkv_quality": "",
            "provirus": "",
            "notes": "length-filtered viral candidate; inspect caller support and genomic context",
        }
        for cid, length in lengths.items()
    }

    checkv = viral_root / "checkv" / "quality_summary.tsv"
    for row in read_tsv(checkv):
        cid = row.get("contig_id") or row.get("contig") or row.get("name")
        if not cid:
            continue
        rows.setdefault(cid, {
            "assembly_id": args.assembly_id,
            "vMAG_or_contig_id": cid,
            "length_bp": row.get("contig_length", ""),
            "viral_confidence": "low",
            "checkv_completeness": "",
            "checkv_quality": "",
            "provirus": "",
            "notes": "",
        })
        quality = row.get("checkv_quality", row.get("quality", ""))
        completeness = row.get("completeness", row.get("completeness_estimate", ""))
        provirus = row.get("provirus", "")
        rows[cid]["checkv_quality"] = quality
        rows[cid]["checkv_completeness"] = completeness
        rows[cid]["provirus"] = provirus
        if quality.lower() in {"complete", "high-quality", "medium-quality"}:
            rows[cid]["viral_confidence"] = "high" if quality.lower() in {"complete", "high-quality"} else "medium"

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = ["assembly_id", "vMAG_or_contig_id", "viral_confidence", "length_bp", "checkv_quality", "checkv_completeness", "provirus", "notes"]
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in sorted(rows.values(), key=lambda x: x.get("vMAG_or_contig_id", "")):
            writer.writerow(row)


if __name__ == "__main__":
    main()
