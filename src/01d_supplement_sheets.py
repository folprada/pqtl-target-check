"""Step 1d. List the sheets of the paper's Supplementary Tables (an Excel file).

For each sheet: its name, its size, and the text of its first filled cell,
which is normally the title of the table. Step 6 needs to know which sheet
holds the published pQTLs.

Run from the project folder:  python src/01d_supplement_sheets.py
"""

import csv

import openpyxl

from common import PROJECT_DIR

path = PROJECT_DIR / "data/raw/41588_2021_978_MOESM4_ESM.xlsx"

# read_only=True reads rows one at a time instead of loading the whole file.
workbook = openpyxl.load_workbook(path, read_only=True)

rows = []
for sheet in workbook.worksheets:
    title = ""
    # Look at the first 5 rows for the first cell that holds some text.
    for cells in sheet.iter_rows(min_row=1, max_row=5, values_only=True):
        filled = [str(c) for c in cells if c is not None and str(c).strip()]
        if filled:
            title = " ".join(filled[0].split())
            break
    rows.append({
        "sheet": sheet.title,
        "n_rows": sheet.max_row,
        "n_columns": sheet.max_column,
        "first_text": title,
    })
    print(sheet.title, sheet.max_row, sheet.max_column, title[:150])

out_path = PROJECT_DIR / "results/tables/step1_supplement_sheets.csv"
with open(out_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)
print(f"Wrote {out_path} ({len(rows)} rows)")
