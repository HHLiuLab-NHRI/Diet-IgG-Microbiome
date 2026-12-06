#!/usr/bin/env python3

import csv
import hashlib
import re
import secrets
import zipfile
from collections import Counter
from pathlib import Path

from PIL import Image, ImageDraw, ImageOps

# --------------------------------------------------
# Configuration
# --------------------------------------------------

WORK = Path(__file__).resolve().parent
SOURCE = WORK.parent / "data" / "MSTHN2 HE stain"
OUT = WORK.parent / "results" / "DSH01_inventory"

PATTERN = re.compile(
    r"^(hGL|MSTHN|PBS)(\d+)-(5|20)X"
    r"(?:-([12]))?\.tif$",
    re.IGNORECASE
)

GROUPS = {
    "hgl": "GL",
    "msthn": "MSTHN",
    "pbs": "PBS"
}

EXPECTED_MICE = {
    "GL": set(range(1, 5)),
    "MSTHN": set(range(5, 9)),
    "PBS": set(range(9, 13))
}


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0].keys())
        )
        writer.writeheader()
        writer.writerows(rows)


# --------------------------------------------------
# 1. Inventory and filename validation
# --------------------------------------------------

assert SOURCE.is_dir(), f"Missing input: {SOURCE}"

if OUT.exists():
    raise RuntimeError(
        f"{OUT} already exists. Preserve the existing "
        "blinding key; do not overwrite this analysis."
    )

files = sorted(
    p for p in SOURCE.iterdir()
    if p.suffix.lower() in {".tif", ".tiff"}
)

assert len(files) == 48, (
    f"Expected 48 TIFF images, found {len(files)}"
)

records = []
observed = set()

for path in files:
    match = PATTERN.fullmatch(path.name)

    if match is None:
        raise ValueError(
            f"Unexpected filename: {path.name}"
        )

    prefix, number, mag, suffix = match.groups()

    group = GROUPS[prefix.lower()]
    mouse = int(number)
    mag = int(mag)

    # No suffix = first field.
    # Suffixes -1 and -2 = second and third fields.
    field = 1 if suffix is None else int(suffix) + 1

    assert mouse in EXPECTED_MICE[group]
    assert mag == 20 or field == 1

    key = (group, mouse, mag, field)

    assert key not in observed, (
        f"Duplicate field identifier: {key}"
    )

    observed.add(key)

    with Image.open(path) as im:
        im.load()

        assert im.n_frames == 1, (
            f"Unexpected multi-frame TIFF: {path.name}"
        )

        tags = im.tag_v2

        records.append({
            "source_filename": path.name,
            "group": group,
            "mouse": mouse,
            "magnification_label": mag,
            "field": field,
            "width": im.width,
            "height": im.height,
            "mode": im.mode,
            "orientation": str(tags.get(274, "")),
            "x_resolution": str(tags.get(282, "")),
            "y_resolution": str(tags.get(283, "")),
            "resolution_unit": str(tags.get(296, "")),
            "file_bytes": path.stat().st_size,
            "sha256": sha256_file(path)
        })

expected = {
    (group, mouse, mag, field)
    for group, mice in EXPECTED_MICE.items()
    for mouse in mice
    for mag, fields in [(5, [1]), (20, [1, 2, 3])]
    for field in fields
}

assert observed == expected, (
    f"Missing fields: {expected - observed}; "
    f"Unexpected fields: {observed - expected}"
)

hash_counts = Counter(r["sha256"] for r in records)
duplicates = [h for h, n in hash_counts.items() if n > 1]

assert not duplicates, "Identical TIFF contents detected."

# --------------------------------------------------
# 2. Mouse-level blinding
# --------------------------------------------------

mice = sorted({
    (r["group"], r["mouse"]) for r in records
})

secrets.SystemRandom().shuffle(mice)

blind_map = {
    key: f"L{i:02d}"
    for i, key in enumerate(mice, start=1)
}

for r in records:
    r["blind_mouse"] = blind_map[
        (r["group"], r["mouse"])
    ]

    r["blind_field"] = (
        f'{r["blind_mouse"]}_'
        f'{r["magnification_label"]}X_'
        f'F{r["field"]:02d}'
    )

records.sort(
    key=lambda r: (
        r["magnification_label"],
        r["blind_mouse"],
        r["field"]
    )
)

PRIVATE = OUT / "private_keep_on_EPYC"
QC = OUT / "blinded_QC"
SHEETS = QC / "contact_sheets"
EXAMPLES = QC / "full_resolution_examples"

for directory in [PRIVATE, SHEETS, EXAMPLES]:
    directory.mkdir(parents=True, exist_ok=True)

write_csv(
    PRIVATE / "image_manifest.csv",
    records
)

write_csv(
    PRIVATE / "blinding_key.csv",
    [
        {
            "group": group,
            "mouse": mouse,
            "blind_mouse": code
        }
        for (group, mouse), code in blind_map.items()
    ]
)

# Export metadata without source names or treatment groups.
public_fields = [
    "blind_mouse",
    "blind_field",
    "magnification_label",
    "field",
    "width",
    "height",
    "mode",
    "orientation",
    "x_resolution",
    "y_resolution",
    "resolution_unit",
    "file_bytes",
    "sha256"
]

write_csv(
    QC / "blinded_image_manifest.csv",
    [
        {k: r[k] for k in public_fields}
        for r in records
    ]
)

# --------------------------------------------------
# 3. Contact sheets
# --------------------------------------------------

TILE_W = 660
TILE_H = 520
COLS = 2
ROWS = 3
PER_PAGE = COLS * ROWS

for mag in [5, 20]:

    selected = [
        r for r in records
        if r["magnification_label"] == mag
    ]

    for start in range(0, len(selected), PER_PAGE):

        batch = selected[start:start + PER_PAGE]

        canvas = Image.new(
            "RGB",
            (COLS * TILE_W, ROWS * TILE_H),
            "white"
        )

        draw = ImageDraw.Draw(canvas)

        for i, r in enumerate(batch):

            x = (i % COLS) * TILE_W
            y = (i // COLS) * TILE_H

            with Image.open(
                SOURCE / r["source_filename"]
            ) as im:

                rgb = im.convert("RGB")

                thumb = ImageOps.contain(
                    rgb,
                    (TILE_W - 16, TILE_H - 36),
                    Image.Resampling.LANCZOS
                )

                canvas.paste(
                    thumb,
                    (
                        x + (TILE_W - thumb.width) // 2,
                        y + 26
                    )
                )

            draw.text(
                (x + 10, y + 8),
                r["blind_field"],
                fill="black"
            )

        page = start // PER_PAGE + 1

        canvas.save(
            SHEETS / f"HE_{mag}X_page_{page:02d}.png"
        )

# --------------------------------------------------
# 4. Full-resolution examples
# --------------------------------------------------
# Use the same three randomly blinded mice at both
# magnifications; no appearance-based selection.

example_mice = sorted(blind_map.values())[:3]

for r in records:

    if r["blind_mouse"] not in example_mice:
        continue

    if r["field"] != 1:
        continue

    with Image.open(
        SOURCE / r["source_filename"]
    ) as im:

        im.convert("RGB").save(
            EXAMPLES / f'{r["blind_field"]}.png'
        )

# --------------------------------------------------
# 5. Inventory report
# --------------------------------------------------

lines = [
    "DSH01: Diet-switch antibody H&E inventory",
    "",
    f"Total TIFF files: {len(records)}",
    f"Total mice: {len(mice)}",
    f"5X fields: {sum(r['magnification_label'] == 5 for r in records)}",
    f"20X fields: {sum(r['magnification_label'] == 20 for r in records)}",
    f"Duplicate TIFF contents: {len(duplicates)}",
    "",
    "Image dimensions and modes:"
]

dimensions = Counter(
    (
        r["magnification_label"],
        r["width"],
        r["height"],
        r["mode"]
    )
    for r in records
)

for key, count in sorted(dimensions.items()):
    lines.append(f"  {key}: {count} images")

lines += [
    "",
    "TIFF resolution metadata is not assumed",
    "to establish calibrated physical pixel size.",
    "",
    "No quantitative histology analysis performed.",
    "Visual QC and biological mask validation pending.",
    "",
    "PASS_DSH01_INVENTORY"
]

report = "\n".join(lines) + "\n"

(QC / "inventory_report.txt").write_text(
    report, encoding="utf-8"
)

# --------------------------------------------------
# 6. Prepare blinded review archive
# --------------------------------------------------

archive = OUT / "DSH01_blinded_QC.zip"

with zipfile.ZipFile(
    archive, "w", compression=zipfile.ZIP_DEFLATED
) as z:

    for path in sorted(QC.rglob("*")):
        if path.is_file():
            z.write(
                path,
                arcname=path.relative_to(QC)
            )

print(report)
print(f"Blinded QC archive: {archive}")
print(f"Private blinding key: {PRIVATE}")

