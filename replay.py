"""Regenerate values of Supplementary Data 1 (sheet "PDAC") of Jiang et al., Nat Commun 2025,
from R's default random-number generator, and compare them with the published values.

Recipe (the same in replay.R):  set.seed(333)
  - each of the four expression columns takes draws of runif(n) as they stand;
  - "Overall Survival Time" takes draws of runif(n, 230, 1690), rounded to whole days;
  - which draw each of the 71 'C' rows (the CRC cohort) uses is listed in draw_positions.csv
    (found blind by find_draws.py; consecutive rows use consecutive draws, with skipped draws).
Only cells whose published value equals the generated one at the printed precision are claimed.
Cells at a position that differ (one printed digit, or the draw times 10) are listed but not
claimed. Writes compare.csv; exits non-zero unless every claimed cell is reproduced.
Needs numpy only (rstream.py replicates R's generator).
"""
import csv
import sys
from pathlib import Path

import numpy as np

import rstream

HERE = Path(__file__).resolve().parent
SEED, N_DRAWS = 333, 1300
EXPR = ["PDAC_PT_WNT11", "PDAC_LM_WNT11", "PDAC_PT_AFF3", "PDAC_LM_AFF3"]
SURV = "Overall Survival Time"
COLS = EXPR + [SURV]
TOL = 5.0e-10 + 1e-12          # half a unit of the 9th decimal

u = rstream.runif(SEED, N_DRAWS)

with open(HERE / "PMC11806061-wnt11-tma-cohorts.csv", newline="", encoding="utf-8") as f:
    data = list(csv.DictReader(f))
sheet_row = {r["Patients"]: i + 2 for i, r in enumerate(data)}
with open(HERE / "draw_positions.csv", newline="", encoding="utf-8") as f:
    pos = list(csv.DictReader(f))

header = ["sheet_row", "Patients"]
for c in COLS:
    header += [f"{c}_published", f"{c}_generated", f"{c}_diff", f"{c}_draw"]
out = [header]
by_pat = {r["Patients"]: r for r in data}
claimed = ok = 0
off = {c: 0 for c in COLS}
none = 0
for p in pos:
    pat = p["Patients"]
    line = [sheet_row[pat], pat]
    for c in COLS:
        pub_text = by_pat[pat][c]
        d = p[f"{c}_draw"]
        if d == "":
            none += 1
            line += [pub_text, "", "", ""]
            continue
        draw = int(d)
        gen = float(230.0 + 1460.0 * u[draw]) if c == SURV else float(u[draw])
        diff = float(pub_text) - gen
        line += [pub_text, repr(gen), "0" if diff == 0 else f"{diff:.2e}", draw]
        hit = abs(diff) <= (0.5 if c == SURV else TOL)
        if p[f"{c}_kind"] == "exact":
            claimed += 1
            ok += hit
            if not hit:
                print(f"MISMATCH {pat} {c}: published {pub_text}, generated {gen!r} (draw {draw})")
        elif not hit:
            off[c] += 1
    out.append(line)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    csv.writer(f, lineterminator="\n").writerows(out)

print(f"{len(pos)} rows x {len(COLS)} columns; seed {SEED}; draws 0-{N_DRAWS - 1}")
for c in COLS:
    print(f"  {c}: {sum(1 for p in pos if p[f'{c}_kind'] == 'exact')} claimed; "
          f"{off[c]} at a draw position but not equal to it")
print(f"  {none} cell has no draw that equals it or lies at its position")
print(f"{ok} of {claimed} claimed cells reproduced at the printed precision")
sys.exit(0 if ok == claimed and claimed > 0 else 1)
