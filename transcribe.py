"""Rebuild the three CSVs in this repository from the supplementary spreadsheets.

Not needed to run replay.py or checks.py. It needs `openpyxl` and the two files from the paper's
supplementary information in sources/ (they are not committed):
  sources/41467_2025_56714_MOESM3_ESM.xlsx   (Supplementary Data 1, sheet "PDAC")
  sources/41467_2025_56714_MOESM7_ESM.xlsx   (Source Data, sheet "figure 1")
Cell values are copied as they are stored in the files, with the files' own column names.
"""
import csv
from pathlib import Path

import openpyxl
from openpyxl.utils import column_index_from_string as col

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources"


def cell(v):
    return "" if v is None else v


def write(path, header, rows):
    with open(HERE / path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows")


ws = openpyxl.load_workbook(SRC / "41467_2025_56714_MOESM3_ESM.xlsx", data_only=True)["PDAC"]
rows = [[cell(c.value) for c in r] for r in ws.iter_rows(min_row=1, max_row=ws.max_row)]
write("PMC11806061-wnt11-tma-cohorts.csv", rows[0], rows[1:])

ws = openpyxl.load_workbook(SRC / "41467_2025_56714_MOESM7_ESM.xlsx", data_only=True)["figure 1"]
for out, a, b in (("source_data_fig1_crc.csv", "AH", "AN"), ("source_data_fig1_pdac.csv", "AP", "AV")):
    cols = range(col(a), col(b) + 1)
    header = [ws.cell(4, c).value for c in cols]
    body = []
    for r in range(5, ws.max_row + 1):
        row = [ws.cell(r, c).value for c in cols]
        if any(v is not None for v in row):
            body.append([cell(v) for v in row])
    write(out, header, body)
