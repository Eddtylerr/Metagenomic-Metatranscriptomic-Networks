#!/usr/bin/env python3
"""Summarize ARES-GENOME MAG QC outputs into one conservative table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path):
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def first_existing(paths):
    for path in paths:
        if path.exists() and path.stat().st_size:
            return path
    return None


def quality_tier(completeness, contamination, gunc_pass):
    try:
        comp = float(completeness)
        cont = float(contamination)
    except (TypeError, ValueError):
        return "unknown"
    if gunc_pass == "fail":
        return "low_or_chimeric"
    if comp >= 90 and cont <= 5:
        return "high"
    if comp >= 50 and cont <= 10:
        return "medium"
    return "low"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly-id", required=True)
    parser.add_argument("--qc-root", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    qc_root = Path(args.qc_root)
    bins_dir = qc_root / "bins"
    bin_files = sorted([p for p in bins_dir.glob("*") if p.suffix.lower() in {".fa", ".fna", ".fasta"}])

    rows = {}
    for fasta in bin_files:
        genome_id = fasta.stem
        rows[genome_id] = {
            "assembly_id": args.assembly_id,
            "MAG_id": genome_id,
            "fasta": str(fasta),
            "completeness": "",
            "contamination": "",
            "checkm2_model": "",
            "gunc_pass": "unknown",
            "gtdb_taxonomy": "",
            "quality_tier": "unknown",
        }

    checkm2 = qc_root / "checkm2" / "quality_report.tsv"
    for row in read_tsv(checkm2):
        gid = row.get("Name") or row.get("Bin Id") or row.get("genome") or row.get("Genome")
        if not gid:
            continue
        if gid not in rows:
            rows[gid] = {"assembly_id": args.assembly_id, "MAG_id": gid, "fasta": ""}
        rows[gid]["completeness"] = row.get("Completeness", row.get("completeness", ""))
        rows[gid]["contamination"] = row.get("Contamination", row.get("contamination", ""))
        rows[gid]["checkm2_model"] = row.get("Completeness_Model_Used", row.get("Model", ""))

    gunc_path = first_existing([
        qc_root / "gunc" / "GUNC.progenomes_2.1.maxCSS_level.tsv",
        qc_root / "gunc" / "GUNC.maxCSS_level.tsv",
    ])
    for row in read_tsv(gunc_path) if gunc_path else []:
        gid = row.get("genome") or row.get("genome_id") or row.get("MAG_id")
        if not gid:
            continue
        gid = Path(gid).stem
        if gid not in rows:
            continue
        pass_value = row.get("pass.GUNC", row.get("pass_gunc", row.get("pass", ""))).lower()
        rows[gid]["gunc_pass"] = "pass" if pass_value in {"true", "1", "yes", "pass"} else "fail"

    for gtdb_path in [qc_root / "gtdbtk" / "gtdbtk.bac120.summary.tsv", qc_root / "gtdbtk" / "gtdbtk.ar53.summary.tsv"]:
        for row in read_tsv(gtdb_path):
            gid = row.get("user_genome") or row.get("genome")
            if gid in rows:
                rows[gid]["gtdb_taxonomy"] = row.get("classification", "")

    for row in rows.values():
        row["quality_tier"] = quality_tier(row.get("completeness"), row.get("contamination"), row.get("gunc_pass"))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = ["assembly_id", "MAG_id", "quality_tier", "completeness", "contamination", "gunc_pass", "gtdb_taxonomy", "checkm2_model", "fasta"]
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in sorted(rows.values(), key=lambda x: x.get("MAG_id", "")):
            writer.writerow(row)


if __name__ == "__main__":
    main()
