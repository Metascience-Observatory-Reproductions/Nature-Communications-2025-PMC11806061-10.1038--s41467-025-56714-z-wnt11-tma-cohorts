# Same recipe as replay.py, in base R: set.seed(333); expression columns = runif() draws,
# "Overall Survival Time" = round(runif(n, 230, 1690)). draw_positions.csv says which draw
# each cell of the 71 'C' rows (CRC cohort) uses (0-based). Only cells marked "exact" are claimed.
data <- read.csv("PMC11806061-wnt11-tma-cohorts.csv", check.names = FALSE, stringsAsFactors = FALSE)
pos  <- read.csv("draw_positions.csv", check.names = FALSE, stringsAsFactors = FALSE)
expr <- c("PDAC_PT_WNT11", "PDAC_LM_WNT11", "PDAC_PT_AFF3", "PDAC_LM_AFF3")
surv <- "Overall Survival Time"

set.seed(333)
stream <- runif(1300)
claimed <- 0; ok <- 0
for (col in c(expr, surv)) {
  d <- pos[[paste0(col, "_draw")]]; k <- pos[[paste0(col, "_kind")]]
  pub <- data[[col]][match(pos$Patients, data$Patients)]
  gen <- if (col == surv) 230 + (1690 - 230) * stream[d + 1] else stream[d + 1]
  hit <- if (col == surv) abs(pub - gen) <= 0.5 else abs(pub - gen) <= 5e-10 + 1e-12
  sel <- !is.na(d) & k == "exact"
  claimed <- claimed + sum(sel); ok <- ok + sum(hit[sel])
  cat(sprintf("%s: %d of %d claimed cells reproduced\n", col, sum(hit[sel]), sum(sel)))
}
cat(sprintf("\n%d of %d claimed cells reproduced at the printed precision in R\n", ok, claimed))
quit(status = if (ok == claimed && claimed > 0) 0 else 1)
