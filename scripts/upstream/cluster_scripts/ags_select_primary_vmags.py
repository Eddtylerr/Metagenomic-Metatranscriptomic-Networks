#!/usr/bin/env python3
"""Select the primary medium-or-better vMAG set with a contamination ceiling."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current = ""
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                current = line[1:].split()[0]
                records[current] = []
            elif current:
                records[current].append(line)
    return {key: "".join(value) for key, value in records.items()}


def yes(value: str) -> bool:
    return value.strip().lower() in {"yes", "true", "1", "t"}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-fasta", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-fasta", required=True)
    parser.add_argument("--selection-table", required=True)
    parser.add_argument("--max-contamination", type=float, default=10.0)
    args = parser.parse_args()

    records = read_fasta(Path(args.input_fasta))
    with Path(args.metadata).open(newline="") as handle:
        metadata = list(csv.DictReader(handle, delimiter="\t"))
    selected: set[str] = set()
    rows = []
    for row in metadata:
        if not yes(row.get("high_confidence_vmag", "")):
            continue
        full_id = f"{row.get('condition', '')}|{row.get('viral_contig', '')}"
        fasta_id = full_id if full_id in records else row.get("viral_contig", "")
        contamination = float(row.get("contamination") or "nan")
        keep = (
            fasta_id in records
            and contamination == contamination
            and contamination <= args.max_contamination
        )
        if keep:
            selected.add(fasta_id)
        rows.append(
            {
                "vmag_id": fasta_id or full_id,
                "checkv_quality": row.get("checkv_quality", ""),
                "completeness": row.get("completeness", ""),
                "contamination": row.get("contamination", ""),
                "fasta_present": fasta_id in records,
                "primary_set": "yes" if keep else "no",
                "exclusion_reason": (
                    ""
                    if keep
                    else "CheckV_contamination_above_ceiling"
                    if contamination == contamination and contamination > args.max_contamination
                    else "missing_sequence_or_contamination"
                ),
            }
        )

    output = Path(args.output_fasta)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as handle:
        for seq_id in sorted(selected):
            sequence = records[seq_id]
            handle.write(f">{seq_id}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")

    table = Path(args.selection_table)
    with table.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
