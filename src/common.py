"""Small helper functions shared by the step scripts."""

import gzip
import hashlib
from pathlib import Path

import yaml

# The project folder is the parent of src/. All paths in config.yaml are
# written relative to it.
PROJECT_DIR = Path(__file__).resolve().parent.parent


def load_config():
    """Read config.yaml and return it as a Python dictionary."""
    with open(PROJECT_DIR / "config.yaml", encoding="utf-8") as f:
        return yaml.safe_load(f)


def open_text(path):
    """Open a text file for reading. Files ending in .gz are unpacked on the fly.

    Nothing is written to disk and the file is read line by line, so even a
    file of several GB needs very little memory.
    """
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8", newline="")
    return open(path, mode="rt", encoding="utf-8", newline="")


def file_checksum(path, method="sha256"):
    """Return the checksum (fingerprint) of a file as a hex string.

    The file is read in pieces of 8 MB, so memory use stays small.
    """
    h = hashlib.new(method)
    with open(path, "rb") as f:
        while True:
            piece = f.read(8 * 1024 * 1024)
            if not piece:
                break
            h.update(piece)
    return h.hexdigest()


def normalise_chromosome(text):
    """Write a chromosome name without the 'chr' prefix: 'chr1' -> '1'."""
    text = text.strip()
    if text.lower().startswith("chr"):
        return text[3:]
    return text


def scan_table(path, rsid, chromosome, position, col_chrom, col_pos, col_rsid=None):
    """Read a tab-separated table once, line by line, and report what is in it.

    It counts the data rows and collects every row that belongs to one variant.
    A row belongs to the variant if
      - its rsID column holds `rsid` (only if the table has an rsID column), or
      - its chromosome and position equal `chromosome` and `position`.
    Both ways are used because a table can list the same place more than once
    (other alleles), and because one table has no rsID column at all.

    Returns a dictionary:
      header            list of column names
      n_rows            number of data rows (lines after the header)
      n_wrong_width     data rows whose number of fields differs from the header
      has_windows_ends  True if the header line ends with a carriage return
      first_rows        the first 3 data rows, each a list of fields
      matches           list of (how_it_matched, row_as_dictionary)
    """
    position_text = str(position)
    with open_text(path) as f:
        header_line = f.readline()
        has_windows_ends = header_line.endswith("\r\n")
        header = header_line.rstrip("\r\n").split("\t")
        i_chrom = header.index(col_chrom)
        i_pos = header.index(col_pos)
        i_rsid = header.index(col_rsid) if col_rsid else None
        n_tabs_expected = len(header) - 1

        n_rows = 0
        n_wrong_width = 0
        first_rows = []
        matches = []
        for line in f:
            n_rows += 1
            if line.count("\t") != n_tabs_expected:
                n_wrong_width += 1
                continue
            if n_rows <= 3:
                first_rows.append(line.rstrip("\r\n").split("\t"))
            # Cheap test first: almost no line contains either text, and
            # splitting every one of millions of lines would be slow.
            if rsid not in line and position_text not in line:
                continue
            fields = line.rstrip("\r\n").split("\t")
            by_rsid = i_rsid is not None and rsid in fields[i_rsid].strip().split(",")
            by_position = (
                normalise_chromosome(fields[i_chrom]) == chromosome
                and fields[i_pos].strip() == position_text
            )
            if by_rsid and by_position:
                how = "rsid and position"
            elif by_rsid:
                how = "rsid only"
            elif by_position:
                how = "position only"
            else:
                continue
            matches.append((how, dict(zip(header, fields))))

    return {
        "header": header,
        "n_rows": n_rows,
        "n_wrong_width": n_wrong_width,
        "has_windows_ends": has_windows_ends,
        "first_rows": first_rows,
        "matches": matches,
    }
