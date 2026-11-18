# Reproducing data in "WNT11 Promotes immune evasion and resistance to Anti-PD-1 therapy in liver metastasis" with a random number generator

**Summary**

- **288 cells of Supplementary Data 1 are reproduced exactly** by R's default generator, `set.seed(333)`: 217 of the 284 immunohistochemistry (IHC) values of the 71 colorectal-cancer (CRC) rows, and all 71 of their "Overall Survival Time" values.
- The expression columns are plain `runif()` draws (0 to 1, printed to 9 decimals). Survival time is `round(runif(n, 230, 1690))`. Each column takes its own stretch of one stream, and down the rows the draws increase in stream order, with some draws skipped.
- The paper presents these values as measured data (tissue-microarray IHC and patient follow-up, Fig. 1k–t). It does not say they were simulated.
- 66 further cells sit at their draw's position but differ from it in one printed digit (64 cells) or by a factor of 10 (2 cells). One cell matches nothing. The differences move each column towards the paper's reported contrast, liver metastases higher in WNT11 and lower in AFF3 (item 4).
- The 50 pancreatic-cancer (PDAC) rows are not reproduced by any generator we tried. The Source Data file holds the same values as Supplementary Data 1.

## Paper

Jiang W., Guan B., Sun H., Mi Y., Cai S., Wan R., Li X., Lian P., Li D., Zhao S. "WNT11 Promotes immune evasion and resistance to Anti-PD-1 therapy in liver metastasis." *Nature Communications* 2025; 16: 1429. [doi:10.1038/s41467-025-56714-z](https://doi.org/10.1038/s41467-025-56714-z) · [Europe PMC](https://europepmc.org/article/PMC/PMC11806061).

## Dataset

`PMC11806061-wnt11-tma-cohorts.csv` is the sheet "PDAC" of `41467_2025_56714_MOESM3_ESM.xlsx`, the file listed as Supplementary Data 1, transcribed as stored: 121 rows, the file's own column names. Rows P001–P050 are the pancreatic cohort and C001–C071 the colorectal cohort. All rows use the column names `PDAC_PT_WNT11`, `PDAC_LM_WNT11`, `PDAC_PT_AFF3` and `PDAC_LM_AFF3` (primary tumour, liver metastasis). `source_data_fig1_crc.csv` and `source_data_fig1_pdac.csv` are the two TMA blocks of the Source Data file (`41467_2025_56714_MOESM7_ESM.xlsx`, sheet "figure 1").

What the paper says about them (Methods, *Tissue microarray and patients*): "The colorectal cancer liver metastases tissue microarray chip (FUSCC_CRC_cohort), consisting of 71 pairs of CRC primary tumor tissues and matched liver metastases, was collected from Fudan University Shanghai Cancer Center (Shanghai, China) between August 2015 and January 2019." Follow-up: "Follow-up data were summarized in March 2020 (Supplementary Data 1). The primary endpoint was overall survival, calculated from the date of LM resection to the date of death or the last follow-up." Methods, *Immunohistochemistry*: "the positivity of staining was quantified for comparison using Imagescope (v12.1)." The Fig. 1 caption says "i, j AFF3 and WNT11 IHC staining of primary tumors and matched liver metastases in the FUSCC_CRC_cohort (n = 71) and the SGH_PDAC_cohort (n = 50)", and the Results say "We found that liver metastases had higher WNT11 and lower AFF3 expression compared with the primary tumor in both the CRC and PDAC cohorts (Fig. 1i–n)." The y-axes of Fig. 1k–n read "IHC Positivity". No sentence about simulated, random or synthetic values concerns these columns; the only randomisation described is of mice, CyTOF files and a t-SNE seed ("seed = 42", in the R package Cytofkit, the paper's only mention of R).

## Finding

The stream is R's default generator seeded with 333. A program consistent with the numbers:

```r
set.seed(333)
u  <- runif(1000)                 # draws 0-999: one stretch per expression column
#   PDAC_PT_WNT11 <- draws 0-118      PDAC_LM_WNT11 <- draws 119-434
#   PDAC_PT_AFF3  <- draws 512-725    PDAC_LM_AFF3  <- draws 726-999
os <- round(runif(199, 230, 1690))   # draws 1000-1198: Overall Survival Time
# the 71 CRC rows take these draws in order, skipping some (draw_positions.csv)
```

- **Expression columns: 217 of 284 cells.** Each is a draw printed to 9 decimals (trailing zeros dropped). The search for each value found it among the first 1,000 draws; by chance a 9-decimal value matches one of 1,000 draws with probability about 1e-6.
- **Survival time: 71 of 71 cells.** Every value equals `round(230 + 1460 * u)` for a draw between 1000 and 1198, in row order. Randomly reordering the 71 values gave a fit in 0 of 20,000 trials (item 3). The values range from 268 to 1672.
- **Stream positions.** In each column the rows use strictly increasing draws. Draws that no row uses lie between rows and between columns (for instance 435–511). `find_draws.py` finds the positions blind; `draw_positions.csv` records them.

Run `python replay.py` (NumPy only; `rstream.py` replicates R's generator) or `Rscript replay.R`. Each regenerates the cells and exits non-zero on any mismatch; `replay.py` also writes `compare.csv`. Its last line:

    288 of 288 claimed cells reproduced at the printed precision

## Published vs generated values

Generated values are rounded as printed. **Bold** generated values are cells at an assigned draw that differ from it (not claimed). "—" is the cell with no draw. All 71 rows are in `compare.csv`.

<table>
<tr><th rowspan="2">Patients</th><th colspan="2">PDAC_PT_WNT11</th><th colspan="2">PDAC_LM_WNT11</th><th colspan="2">PDAC_PT_AFF3</th><th colspan="2">PDAC_LM_AFF3</th><th colspan="2">Overall Survival Time</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>C001</td><td>0.467000663</td><td>0.467000663</td><td>0.676543055</td><td><b>0.476543055</b></td><td>0.617804927</td><td>0.617804927</td><td>0.285734118</td><td>0.285734118</td><td>544</td><td>544</td></tr>
<tr><td>C002</td><td>0.084598146</td><td>0.084598146</td><td>0.194944717</td><td>0.194944717</td><td>0.962332286</td><td>0.962332286</td><td>0.614760972</td><td>0.614760972</td><td>1504</td><td>1504</td></tr>
<tr><td>C003</td><td>0.373485273</td><td><b>0.973485273</b></td><td>0.389165485</td><td><b>0.989165485</b></td><td>0.98351879</td><td>0.98351879</td><td>0.725560963</td><td>0.725560963</td><td>1000</td><td>1000</td></tr>
<tr><td>C004</td><td>0.571305584</td><td>0.571305584</td><td>0.854719869</td><td>0.854719869</td><td>0.109971232</td><td>0.109971232</td><td>0.067952395</td><td><b>0.867952395</b></td><td>407</td><td>407</td></tr>
<tr><td>C005</td><td>0.30535347</td><td>0.30535347</td><td>0.552468712</td><td><b>0.152468712</b></td><td>0.829236072</td><td>0.829236072</td><td>0.362215159</td><td><b>0.062215159</b></td><td>753</td><td>753</td></tr>
<tr><td colspan="11">… rows C006–C069: see <code>compare.csv</code> …</td></tr>
<tr><td>C070</td><td>0.828348686</td><td>0.828348686</td><td>0.602813132</td><td>0.602813132</td><td>0.311648444</td><td>0.311648444</td><td>0.164156616</td><td>0.164156616</td><td>301</td><td>301</td></tr>
<tr><td>C071</td><td>0.615228582</td><td>0.615228582</td><td>0.564263055</td><td>0.564263055</td><td>0.723962364</td><td>—</td><td>0.403134917</td><td>0.403134917</td><td>1012</td><td>1012</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Positions are found blind.** `find_draws.search()` repeats the search and equals `draw_positions.csv`: 63, 42, 64 and 48 exact cells in the four expression columns, 71 in survival.
2. **Row order is draw order.** The draws used by each column increase strictly down the rows (draws 0–118, 119–434, 512–725, 726–999 and 1000–1198). 48, 245, 144, 203 and 128 draws of those spans are not used by any row.
3. **Survival.** The published order fits draws 1000–1199; 0 of 20,000 random reorderings do.
4. **The cells that differ.** 64 cells equal their draw except for one printed digit: the first decimal in 62 cases, the second in 2. Two more equal 10 × the draw (C040 `PDAC_LM_AFF3`, C049 `PDAC_PT_AFF3`). The change moves values the same way within a column. Mean change of the one-digit cells: −0.425 (`PDAC_PT_WNT11`, 7 of 8 down), +0.226 (`PDAC_LM_WNT11`, 25 of 29 up), +0.460 (`PDAC_PT_AFF3`, 5 of 5 up), −0.477 (`PDAC_LM_AFF3`, 21 of 22 down). Column means, published vs draws: `PDAC_LM_WNT11` 0.604 vs 0.512; `PDAC_LM_AFF3` 0.353 vs 0.494. Pearson r of LM WNT11 with LM AFF3 is −0.191 published and +0.075 for the draws.
5. **The PDAC rows.** None of the 200 expression values of rows P001–P050 is among the first 3,000,000 draws of seed 333. `rngdetect screen` (all indexed generators, ordered, sorted, trend and paired matching) found no hit for these columns (`screen/`). `PDAC_LM_WNT11` is sorted ascending down these 50 rows; `PDAC_PT_WNT11` is not. 10 of the 50 survival times are below 230. Row P050 has `CancerType` "CRC".
6. **The paper's statistics.** For PDAC the table gives Pearson r = −0.7604 for LM WNT11 vs LM AFF3 (Fig. 1p: r = −0.76) and a log-rank p of 0.0003 for a median split on LM WNT11 (Fig. 1s: p = 0.0003); the AFF3 split gives 0.0140 (Fig. 1t: 0.0045; the cut-off is not stated). For CRC the table gives r = −0.1912, p = 0.11 (Fig. 1o: r = −0.3489, p = 0.0029) and median-split log-rank p of 0.548 for WNT11 and 0.0001 for AFF3 (Fig. 1q, r: 0.0341 and 0.0037). Rank-sum tests of PT vs LM (the figure says p < 0.0001 for each): PDAC WNT11 1.5e-06, AFF3 1.5e-08; CRC WNT11 8.8e-04, AFF3 9.9e-09.
7. **Source Data.** All 71 CRC rows and all 50 PDAC rows of the figure 1 sheet equal rows of Supplementary Data 1, but the identifiers differ: `P001`–`P071` there for the colorectal rows, `PDAC18`, `PDAC49`, … in another order for the pancreatic rows.

## Not explained

- **The 66 cells at a draw that differ from it** (64 one-digit, 2 times 10), and **`PDAC_PT_AFF3` of C071 (0.723962364)**, which equals no draw. The digit changes could be edits made after generation; we cannot tell.
- **The 50 PDAC rows**, including their survival times, and all rows' Age, Sex, therapy and Overall Survival State.
- **Why draws are skipped.** 77 draws (435–511) between the two WNT11 columns and the AFF3 columns, and many within each column, are not in the table.
- **Fig. 1 CRC statistics** (k, o, q, r) cannot be recomputed from the table (item 6). The figure's panel letters also differ from its caption.

## Open checks

- Whether an earlier version of the work (a thesis or preprint by the authors) exists and contains different values. We did not search for one.
- Whether Supplementary Data 1 and the Source Data are the data plotted in Fig. 1k–t: the PDAC correlation and one log-rank value agree with the table, the CRC panels do not.
- The program that wrote the table, and what the skipped draws and edited digits correspond to.

## Technical notes

- Stream positions are 0-based draws after `set.seed(333)`. R scrambles the seed with a linear congruential generator, fills the 624-word Mersenne Twister state, and scales each 32-bit word by 2^-32. `rstream.py` does exactly this in NumPy and equals R's output for the first 50,000 draws.
- `runif(n, 230, 1690)` is `230 + 1460 * u`. A survival value is claimed when it is within 0.5 of that.
- With an integer value, several draws can round to the same day. `find_draws.py` takes the earliest draw consistent with the row order.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match. It does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'Overall Survival Time' | — (R's generator) | R: `set.seed(333)`, then `runif(1051, 230, 1690.0)` | 1031–1050 | 20 of 20 |
| F1B2 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'PDAC_PT_AFF3' | — (R's generator) | R: `set.seed(333)`, then `runif(653, 0, 1.0)` | 638–652 | 15 of 15 |
| F1B3 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'Overall Survival Time' | — (R's generator) | R: `set.seed(333)`, then `runif(1153, 230, 1690.0)` | 1139–1152 | 14 of 14 |
| F1B4 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'PDAC_PT_WNT11' | — (R's generator) | R: `set.seed(333)`, then `runif(111, 0, 1.0)` | 99–110 | 12 of 12 |
| F1B5 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'PDAC_PT_WNT11' | — (R's generator) | R: `set.seed(333)`, then `runif(53, 0, 1.0)` | 43–52 | 10 of 10 |
| F1B6 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'PDAC_LM_WNT11' | — (R's generator) | R: `set.seed(333)`, then `runif(435, 0, 1.0)` | 425–434 | 10 of 10 |
| F1B7 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'PDAC_LM_AFF3' | — (R's generator) | R: `set.seed(333)`, then `runif(967, 0, 1.0)` | 959–966 | 8 of 8 |
| F1B8 | 41467_2025_56714_MOESM3_ESM.xlsx [PDAC], column 'PDAC_LM_AFF3' | — (R's generator) | R: `set.seed(333)`, then `runif(1000, 0, 1.0)` | 992–999 | 8 of 8 |
| F2B1 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'os time(days)' | — (R's generator) | R: `set.seed(333)`, then `runif(1051, 230, 1690.0)` | 1031–1050 | 20 of 20 |
| F2B2 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'AFF3_CRC_PT' | — (R's generator) | R: `set.seed(333)`, then `runif(653, 0, 1.0)` | 638–652 | 15 of 15 |
| F2B3 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'os time(days)' | — (R's generator) | R: `set.seed(333)`, then `runif(1153, 230, 1690.0)` | 1139–1152 | 14 of 14 |
| F2B4 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'WNT11_CRC_PT' | — (R's generator) | R: `set.seed(333)`, then `runif(111, 0, 1.0)` | 99–110 | 12 of 12 |
| F2B5 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'WNT11_CRC_PT' | — (R's generator) | R: `set.seed(333)`, then `runif(53, 0, 1.0)` | 43–52 | 10 of 10 |
| F2B6 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'WNT_CRC_LM' | — (R's generator) | R: `set.seed(333)`, then `runif(435, 0, 1.0)` | 425–434 | 10 of 10 |
| F2B7 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'AFF3_CRC_LM' | — (R's generator) | R: `set.seed(333)`, then `runif(967, 0, 1.0)` | 959–966 | 8 of 8 |
| F2B8 | 41467_2025_56714_MOESM7_ESM.xlsx [figure 1], column 'AFF3_CRC_LM' | — (R's generator) | R: `set.seed(333)`, then `runif(1000, 0, 1.0)` | 992–999 | 8 of 8 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | the paper, the values, the generating recipe, checks, what is not explained, status |
| `PMC11806061-wnt11-tma-cohorts.csv` | Supplementary Data 1, sheet "PDAC", transcribed (121 rows) |
| `source_data_fig1_crc.csv`, `source_data_fig1_pdac.csv` | the Source Data file's TMA blocks (71 and 50 rows) |
| `replay.py`, `rstream.py` | regenerates the values with NumPy (R's generator in plain NumPy) and compares every claimed cell; exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `find_draws.py`, `draw_positions.csv` | blind search for each cell's draw, and its result |
| `checks.py` | consistency checks that need no generator, plus the recomputed statistics |
| `compare.csv` | published, generated (the generator's exact output) and diff (published − generated), with the draw used, written by `replay.py` |
| `screen/` | `rngdetect screen` output for the PDAC rows |
| `transcribe.py` | rebuilds the CSVs from the spreadsheets in `sources/` (needs `openpyxl`; not needed to run the replay) |
| `sources/` | the paper's spreadsheets and XML for local reference; not committed (see `.gitignore`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

    pip install -r requirements.txt
    python replay.py
    python checks.py
    Rscript replay.R
    cd rngdetect_replay_kit && python replay.py && Rscript replay.R

**Funding stated** (Acknowledgements). "This research was supported by the National Nature Science Foundation of China (82370656, 82372643), Shanghai Rising-Star Program (22QA1401800), and Natural Science Foundation of Shanghai (23ZR1450900)."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
