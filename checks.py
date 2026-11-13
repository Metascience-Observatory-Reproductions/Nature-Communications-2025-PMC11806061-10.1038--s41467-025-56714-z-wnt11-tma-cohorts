"""Consistency checks on the published values that need no knowledge of the paper's methods.
Run: python checks.py   (numpy and scipy; uses rstream.py and find_draws.py from this folder)
"""
import csv
from pathlib import Path

import numpy as np
from scipy import stats

import find_draws
import rstream
from find_draws import EXPR, SURV

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(2025)


def read(name):
    with open(HERE / name, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


data = read("PMC11806061-wnt11-tma-cohorts.csv")
pdac = [r for r in data if r["Patients"].startswith("P")]       # 50 rows
crc = [r for r in data if r["Patients"].startswith("C")]        # 71 rows
col = lambda rows, c: np.array([float(r[c]) for r in rows])     # noqa: E731
COLS = EXPR + [SURV]


def logrank(t, e, g):
    O = E = V = 0.0
    for x in np.unique(t[e == 1]):
        r = t >= x
        n, n1 = r.sum(), (r & g).sum()
        d, d1 = ((t == x) & (e == 1)).sum(), ((t == x) & (e == 1) & g).sum()
        O += d1
        E += d * n1 / n
        if n > 1:
            V += d * (n1 / n) * (1 - n1 / n) * (n - d) / (n - 1)
    return float(stats.chi2.sf((O - E) ** 2 / V, 1))


# ---------------------------------------------------------------- 1. blind search = draw_positions.csv
found, u, rows = find_draws.search()
saved = read("draw_positions.csv")
same = all((saved[i][f"{c}_draw"] == "" and found[c][i][0] is None) or
           (saved[i][f"{c}_draw"] != "" and int(saved[i][f"{c}_draw"]) == found[c][i][0] and
            saved[i][f"{c}_kind"] == found[c][i][1]) for c in COLS for i in range(len(rows)))
print("1. Blind search of the stream (set.seed(333), first 1000 draws for the expression columns, "
      "draws 1000-1299 for survival)")
print(f"   repeats draw_positions.csv exactly: {same}")
n_exact = {c: sum(k == "exact" for _, k in found[c]) for c in COLS}
for c in COLS:
    print(f"   {c}: {n_exact[c]} of 71 cells equal a draw at the printed precision")
n_expr = sum(n_exact[c] for c in EXPR)
print(f"   expression cells: {n_expr} of 284 equal a draw. A 9-decimal value matches one of 1000 draws "
      "by chance with probability about 1e-6 per cell.")

# ---------------------------------------------------------------- 2. order and layout
print("2. Row order = draw order")
for c in COLS:
    d = [p for p, _ in found[c] if p is not None]
    inc = all(b > a for a, b in zip(d, d[1:]))
    gaps = (d[-1] - d[0] + 1) - len(d)
    print(f"   {c}: draws {d[0]}-{d[-1]} for {len(d)} rows, strictly increasing down the rows: {inc}; "
          f"{gaps} draws in that span are not used by any row")

# ---------------------------------------------------------------- 3. survival permutation test
g = np.floor(230 + 1460 * u + 0.5)
surv = [int(r[SURV]) for r in crc]


def fits(values):
    last = find_draws.SURV_START - 1
    for x in values:
        hit = np.where(g[last + 1:] == x)[0]
        if not len(hit):
            return False
        last = last + 1 + int(hit[0])
    return last <= 1199
real = fits(surv)
trials = 20000
null = sum(fits(rng.permutation(surv)) for _ in range(trials))
print("3. Survival times (CRC rows) fit draws 1000-1199 in row order")
print(f"   published order fits within draws 1000-1199: {real}; "
      f"{null} of {trials} random reorderings of the same 71 values fit")
print(f"   range of the 71 values {min(surv)}-{max(surv)} (generator range 230-1690)")

# ---------------------------------------------------------------- 4. cells at a draw but different
print("4. Cells at an assigned draw that differ from it (not counted as reproduced)")
tot1 = tot10 = 0
for c in EXPR:
    pub = col(crc, c)
    diffs, first, other, signs = [], 0, 0, []
    for i, (p, k) in enumerate(found[c]):
        if k == "one_digit":
            a, b = f"{round(pub[i] * 1e9):09d}", f"{round(u[p] * 1e9):09d}"
            j = [m for m in range(9) if a[m] != b[m]][0]
            first += j == 0
            other += j != 0
            signs.append(pub[i] - u[p])
    tot1 += first + other
    tot10 += sum(k == "times10" for _, k in found[c])
    s = np.array(signs)
    print(f"   {c}: {len(s)} one-digit differences (first decimal: {first}, other: {other}); "
          f"mean change {s.mean():+.3f}; {int((s > 0).sum())} up, {int((s < 0).sum())} down; "
          f"{sum(k == 'times10' for _, k in found[c])} cell(s) equal 10 x the draw; "
          f"{sum(k == 'none' for _, k in found[c])} with no draw")
print(f"   total: {tot1} one-digit differences, {tot10} cells equal 10 x the draw")
print("   column means, published vs the draws at the assigned positions (cells with a draw):")
for c in EXPR:
    pub = col(crc, c)
    idx = [i for i, (p, _) in enumerate(found[c]) if p is not None]
    print(f"   {c}: published {pub[idx].mean():.3f}, draws {np.mean([u[found[c][i][0]] for i in idx]):.3f}")
for (a, b) in (("PDAC_PT_WNT11", "PDAC_PT_AFF3"), ("PDAC_LM_WNT11", "PDAC_LM_AFF3")):
    idx = [i for i in range(71) if found[a][i][0] is not None and found[b][i][0] is not None]
    pa, pb = col(crc, a)[idx], col(crc, b)[idx]
    ga = np.array([u[found[a][i][0]] for i in idx])
    gb = np.array([u[found[b][i][0]] for i in idx])
    print(f"   Pearson r {a} vs {b}: published {stats.pearsonr(pa, pb)[0]:+.3f}, "
          f"draws {stats.pearsonr(ga, gb)[0]:+.3f}  (n = {len(idx)})")

# ---------------------------------------------------------------- 5. PDAC rows
print("5. The 50 'P' rows (PDAC cohort, rows P001-P050)")
big = rstream.runif(333, 3_000_000)
order = np.sort(big)
nhit = 0
for c in EXPR:
    for x in col(pdac, c):
        i = np.searchsorted(order, x - 6e-10)
        nhit += i < len(order) and order[i] <= x + 6e-10
print(f"   values (200) equal to any of the first 3,000,000 draws of set.seed(333): {nhit}")
lm = col(pdac, "PDAC_LM_WNT11")
print(f"   PDAC_LM_WNT11 is sorted ascending down the 50 rows: {bool(np.all(np.diff(lm) >= 0))}; "
      f"PDAC_PT_WNT11 sorted: {bool(np.all(np.diff(col(pdac, 'PDAC_PT_WNT11')) >= 0))}")
st = col(pdac, SURV)
print(f"   survival times of the 'P' rows: {int(st.min())}-{int(st.max())}; "
      f"{int((st < 230).sum())} of 50 are below 230 (the lower limit of the CRC rows' recipe)")
print(f"   CancerType of the 'P' rows: " + ", ".join(
    f"{k} x {sum(r['CancerType'] == k for r in pdac)}" for k in sorted({r['CancerType'] for r in pdac})))

# ---------------------------------------------------------------- 6. paper's statistics
print("6. Statistics shown in Fig. 1k-t, recomputed from the table (no cut-off for 'high'/'low' is "
      "stated; median split used)")
for name, rows_, fig in (("CRC (71 rows)", crc, {"r": "-0.3489 (p = 0.0029)", "s1": "0.0341", "s2": "0.0037"}),
                         ("PDAC (50 'P' rows)", pdac, {"r": "-0.76 (p < 0.0001)", "s1": "0.0003", "s2": "0.0045"})):
    a = {c: col(rows_, c) for c in EXPR}
    t, e = col(rows_, SURV), col(rows_, "Overall Survival State").astype(int)
    r, p = stats.pearsonr(a["PDAC_LM_WNT11"], a["PDAC_LM_AFF3"])
    print(f"   {name}")
    print(f"     rank-sum PT vs LM: WNT11 p = {stats.mannwhitneyu(a['PDAC_PT_WNT11'], a['PDAC_LM_WNT11']).pvalue:.1e}, "
          f"AFF3 p = {stats.mannwhitneyu(a['PDAC_PT_AFF3'], a['PDAC_LM_AFF3']).pvalue:.1e} (figure: p < 0.0001 each)")
    print(f"     Pearson r, LM WNT11 vs LM AFF3: {r:+.4f} (p = {p:.2g}); figure: {fig['r']}")
    for c, key in (("PDAC_LM_WNT11", "s1"), ("PDAC_LM_AFF3", "s2")):
        hi = a[c] > np.median(a[c])
        print(f"     log-rank, {c} high vs low: p = {logrank(t, e, hi):.4f}; figure: p = {fig[key]}")

# ---------------------------------------------------------------- 7. Source Data
print("7. Source Data (figure 1 sheet) against Supplementary Data 1")
sc, sp = read("source_data_fig1_crc.csv"), read("source_data_fig1_pdac.csv")
cmap = ["WNT11_CRC_PT", "WNT_CRC_LM", "AFF3_CRC_PT", "AFF3_CRC_LM", "os time(days)", "os state"]
pmap = ["WNT11_PDAC_PT", "WNT11_PDAC_LM", "AFF3_PDAC_PT", "AFF3_PDAC_LM", "os time(days)", "os state"]
dmap = ["PDAC_PT_WNT11", "PDAC_LM_WNT11", "PDAC_PT_AFF3", "PDAC_LM_AFF3", SURV, "Overall Survival State"]
eq_c = sum(all(float(a[x]) == float(b[y]) for x, y in zip(cmap, dmap)) for a, b in zip(sc, crc))
key = {float(r["PDAC_LM_WNT11"]): r for r in pdac}
eq_p = sum(float(a["WNT11_PDAC_LM"]) in key and
           all(float(a[x]) == float(key[float(a["WNT11_PDAC_LM"])][y]) for x, y in zip(pmap, dmap)) for a in sp)
print(f"   CRC columns: {eq_c} of {len(sc)} rows equal the 'C' rows in the same order "
      f"(ids {sc[0]['Patient']}-{sc[-1]['Patient']} there, {crc[0]['Patients']}-{crc[-1]['Patients']} here)")
print(f"   PDAC columns: {eq_p} of {len(sp)} rows equal a 'P' row (matched on LM WNT11); "
      f"ids {sp[0]['patients']}, {sp[1]['patients']}, ... in a different order")

# ---------------------------------------------------------------- 8. other columns
print("8. Other columns of the table (not matched by the generator)")
age = [int(r["Age"]) for r in data]
print(f"   Age: minimum {min(age)} occurs {age.count(min(age))} times ({', '.join(r['Patients'] for r in data if int(r['Age']) == min(age))})")
print(f"   Overall Survival State = 1 in {sum(r['Overall Survival State'] == '1' for r in crc)} of 71 'C' rows "
      f"and {sum(r['Overall Survival State'] == '1' for r in pdac)} of 50 'P' rows")
