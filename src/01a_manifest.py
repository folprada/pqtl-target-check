"""Step 1a. Write data/MANIFEST.md: one line per raw file with its source,
date, size and SHA-256 checksum.

A checksum is a fingerprint of a file. If one byte of the file changes, the
checksum changes. The manifest proves which exact files were analysed.

Run from the project folder:  python src/01a_manifest.py
"""

from datetime import datetime

from common import PROJECT_DIR, file_checksum, load_config

config = load_config()

lines = [
    "# Data manifest",
    "",
    "Made by `src/01a_manifest.py`. Do not edit by hand.",
    "",
    "The raw files are not part of this repository. To repeat the analysis,",
    "download them from the sources below and compare the SHA-256 checksums",
    "(command: `sha256sum filename`).",
    "",
    "The date is the file's own timestamp, which is the time the download finished.",
    "",
    "| File | Source | Note | Date | Size (bytes) | SHA-256 |",
    "|-|-|-|-|-|-|",
]

for entry in config["raw_files"]:
    path = PROJECT_DIR / entry["path"]
    size = path.stat().st_size
    date = datetime.fromtimestamp(path.stat().st_mtime).strftime("%Y-%m-%d")
    sha256 = file_checksum(path, "sha256")
    print(f"{path.name}: {size:,} bytes, sha256 {sha256}")
    lines.append(
        f"| `{path.name}` | {entry['source']} | {entry['source_note']} "
        f"| {date} | {size:,} | `{sha256}` |"
    )

# The CAD study publishes official MD5 checksums in md5sum.txt.
# Compare our copy of each listed file with the official value.
lines += ["", "## Check against the official checksums of the CAD study", ""]
md5_file = PROJECT_DIR / "data/raw/md5sum.txt"
all_ok = True
for row in md5_file.read_text().splitlines():
    if not row.strip():
        continue
    official_md5, file_name = row.split()
    path = PROJECT_DIR / "data/raw" / file_name
    if not path.exists():
        result = "file was not downloaded (not needed for the analysis)"
    else:
        our_md5 = file_checksum(path, "md5")
        if our_md5 == official_md5:
            result = f"MD5 `{our_md5}` equals the official value: PASS"
        else:
            result = f"MD5 `{our_md5}` differs from the official `{official_md5}`: FAIL"
            all_ok = False
    print(f"{file_name}: {result}")
    lines.append(f"- `{file_name}`: {result}")

out_path = PROJECT_DIR / "data/MANIFEST.md"
out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"Wrote {out_path}")

if not all_ok:
    raise SystemExit("STOP: a file does not match its official checksum.")
