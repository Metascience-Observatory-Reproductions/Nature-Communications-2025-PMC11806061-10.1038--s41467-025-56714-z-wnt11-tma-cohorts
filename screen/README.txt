Evidence that the 50 'P' rows (PDAC cohort) of the table are not generator output
---------------------------------------------------------------------------------
pdac_rows_input.csv   the four expression columns and the survival column of rows P001-P050, as published
screen/out/*.json     `python -m rngdetect.cli screen pdac_rows_input.csv --gpu --deep --jobs 1`
                      (rngdetect 0.1.0, all 32,038 indexed streams over 1,105 seeds, with ordered, sorted,
                      trend and paired matching). Result: 4 sequences (the four expression
                      columns) tested, no hit ("clean=1", see screen_log.txt).
A separate check of the 200 expression values of these rows (set membership, any position in the
first 16,000 draws, 1,105 seeds, nine uniform families: numpy_legacy, numpy_pcg64, numpy_mt19937,
python_random, r_mt, matlab_v5, matlab_v4, stata_mt64, stata_kiss32) found no stream with more than
one of the 200 values. checks.py item 5 repeats the check for seed 333 over its first 3,000,000
draws (no value found).
