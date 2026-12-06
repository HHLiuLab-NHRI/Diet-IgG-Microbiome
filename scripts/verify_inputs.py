#!/usr/bin/env python3
"""Verify the exact byte content of the staged data against the source manifest."""
import csv
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[1]
with (root / "docs/source-manifest.tsv").open(encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
assert len(rows) == 7, "Unexpected number of manifest entries"
for row in rows:
    p = root / row["release_path"]
    b = p.read_bytes()
    assert len(b) == int(row["bytes"]), f"Size mismatch: {p}"
    assert hashlib.sha256(b).hexdigest() == row["sha256"], f"SHA-256 mismatch: {p}"
print("PASS: all seven input files match the source manifest")
