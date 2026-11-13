"""Find, for every value of the 71 'C' rows (the CRC cohort) of Supplementary Data 1, the draw of
R's `set.seed(333); runif(...)` stream that it equals, and write draw_positions.csv.

How the positions are found (no assumption about the order of the rows):
  1. expression columns (printed with 9 decimals): a draw whose value rounds to the printed value
     (exact match). Matching a 9-decimal value by chance has probability about 1e-9 per draw.
  2. cells with no exact match: a draw lying between the draws of the neighbouring exact matches
     that equals the printed value except for ONE printed digit (kind "one_digit"), or equals
     10 x the printed value (kind "times10"). These are not counted as reproduced.
  3. survival time: the earliest draws, in row order, after the first 1000 draws, for which
     round(230 + 1460 * u) equals the printed integer.
Run `python find_draws.py` to rewrite draw_positions.csv; checks.py repeats the search and
confirms the file.
"""
import csv
from pathlib import Path

import numpy as np

import rstream

HERE = Path(__file__).resolve().parent
SEED = 333
N_DRAWS = 1300
EXPR = ["PDAC_PT_WNT11", "PDAC_LM_WNT11", "PDAC_PT_AFF3", "PDAC_LM_AFF3"]   # the paper's column names
SURV = "Overall Survival Time"
SURV_START = 1000          # survival times are searched after the first 1000 draws
TOL = 5.0e-10              # half a unit of the 9th decimal


def load():
    with open(HERE / "PMC11806061-wnt11-tma-cohorts.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return [r for r in rows if r["Patients"].startswith("C")]


def digits(x):
    return f"{int(round(x * 1e9)):09d}"


def search():
    """Return {column: [(draw, kind) or (None, 'none') for each of the 71 rows]}, and the stream."""
    u = rstream.runif(SEED, N_DRAWS)
    rows = load()
    out = {}
    for col in EXPR:
        v = [float(r[col]) for r in rows]
        res = [None] * len(v)
        for i, x in enumerate(v):
            hit = np.where(np.abs(u[:SURV_START] - x) <= TOL)[0]
            if len(hit):
                res[i] = (int(hit[0]), "exact")
        for i, x in enumerate(v):
            if res[i] is not None:
                continue
            lo = max([p[0] for p in res[:i] if p], default=-1)
            hi = min([p[0] for p in res[i + 1:] if p], default=SURV_START)
            cand = []
            for p in range(lo + 1, hi):
                if abs(10 * u[p] - x) <= TOL and u[p] < 0.1:
                    cand.append((p, "times10"))
                elif sum(a != b for a, b in zip(digits(x), digits(u[p]))) == 1:
                    cand.append((p, "one_digit"))
            res[i] = cand[0] if len(cand) == 1 else (None, "none")
        out[col] = res
    last, res = SURV_START - 1, []
    g = np.floor(230 + 1460 * u + 0.5)
    for r in rows:
        hit = [p for p in range(last + 1, N_DRAWS) if g[p] == float(r[SURV])]
        res.append((hit[0], "exact") if hit else (None, "none"))
        last = hit[0] if hit else last
    out[SURV] = res
    return out, u, rows


if __name__ == "__main__":
    out, u, rows = search()
    cols = EXPR + [SURV]
    with open(HERE / "draw_positions.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["Patients"] + [f"{c}_draw" for c in cols] + [f"{c}_kind" for c in cols])
        for i, r in enumerate(rows):
            w.writerow([r["Patients"]] + ["" if out[c][i][0] is None else out[c][i][0] for c in cols]
                       + [out[c][i][1] for c in cols])
    for c in cols:
        kinds = [k for _, k in out[c]]
        print(c, {k: kinds.count(k) for k in sorted(set(kinds))})
