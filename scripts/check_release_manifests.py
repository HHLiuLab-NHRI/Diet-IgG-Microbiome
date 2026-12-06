#!/usr/bin/env python3
"""Check all committed source manifests for the historical processed-data reference."""
import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FAMILIES = {"functional": 43, "phenotype": 10, "sequencing": 4,
            "shotgun": 46, "histology": 35, "figure": 16}

def verify(path, expected, key):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != expected:
        raise ValueError(f"{path.name}: unexpected row count {len(rows)}")
    seen = set()
    for row in rows:
        rel = Path(row[key])
        if rel.is_absolute() or ".." in rel.parts or rel in seen:
            raise ValueError(f"{path.name}: unsafe or duplicate entry {rel}")
        seen.add(rel)
        p = ROOT / rel
        if not p.is_file() or not p.resolve().is_relative_to(ROOT):
            raise ValueError(f"Missing or external input: {rel}")
        h = hashlib.sha256()
        with p.open("rb") as f:
            for chunk in iter(lambda: f.read(1048576), b""):
                h.update(chunk)
        if p.stat().st_size != int(row["bytes"]) or h.hexdigest() != row["sha256"]:
            raise ValueError(f"Input checksum or size mismatch: {rel}")
    print(f"PASS {path.name}: {len(rows)} entries")

def main():
    for family, count in FAMILIES.items():
        verify(ROOT / "docs" / f"{family}-source-manifest.tsv", count, "path")
    verify(ROOT / "docs/source-manifest.tsv", 7, "release_path")
    print("PASS: 154 family entries and seven supplementary/audit entries (not necessarily distinct files)")

if __name__ == "__main__":
    main()
