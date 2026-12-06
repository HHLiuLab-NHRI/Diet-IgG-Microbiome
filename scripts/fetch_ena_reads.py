#!/usr/bin/env python3
"""Retrieve or verify selected ENA files using their recorded compressed-file MD5."""
import argparse, csv, hashlib, re, shutil
from pathlib import Path, PurePosixPath
from urllib.request import urlopen
def md5(path):
    h = hashlib.md5()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, default=Path("data/sequencing/ena_runs.tsv"))
    p.add_argument("--out", type=Path, default=Path("raw/ena"))
    p.add_argument("--cohort", choices=["primary","early_total","late_total","early_bead","shotgun"], required=True)
    p.add_argument("--representation", choices=["submitted","fastq"], default="submitted")
    p.add_argument("--download", action="store_true", help="Otherwise verify existing files only.")
    a = p.parse_args()
    with a.manifest.open(newline="") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["cohort"] == a.cohort]
    if not rows: raise ValueError("No selected runs")
    seen = set()
    for r in rows:
        run = r["run_accession"]
        if not re.fullmatch(r"ERR\d+", run): raise ValueError(run)
        paths = r[a.representation+"_ftp"].split(";")
        hashes = r[a.representation+"_md5"].split(";")
        if len(paths)!=len(hashes): raise ValueError(run)
        for path, expected in zip(paths,hashes):
            if not re.fullmatch(r"ftp\.sra\.ebi\.ac\.uk/vol1/(?:run|fastq)/[A-Za-z0-9_./-]+", path) or ".." in PurePosixPath(path).parts or not re.fullmatch(r"[0-9a-f]{32}",expected):
                raise ValueError("Invalid manifest row "+run)
            target = a.out / a.representation / run / PurePosixPath(path).name
            if target in seen: raise ValueError("Duplicate target")
            seen.add(target)
            if not target.exists():
                if not a.download: raise FileNotFoundError(target)
                target.parent.mkdir(parents=True,exist_ok=True)
                tmp = target.with_suffix(target.suffix+".partial")
                try:
                    with urlopen("https://"+path, timeout=120) as src, tmp.open("xb") as dst:
                        shutil.copyfileobj(src,dst)
                    if md5(tmp)!=expected: raise ValueError("Checksum mismatch "+str(tmp))
                    tmp.replace(target)
                except BaseException:
                    raise
            if md5(target)!=expected: raise ValueError("Checksum mismatch "+str(target))
            print("PASS",run,target)
    print("Verified", len(seen), "files")
if __name__ == "__main__":
    main()
