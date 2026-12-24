# Regenerate 152 Source Data cells of Qi et al., Nature Communications 17:7941 (2026), in base R.
# Reads source_data.csv (sheets "Supplementary Fig.1" and "Fig5" of 41467_2026_74774_MOESM4_ESM.xlsx)
# and compares every cell; exits non-zero on any mismatch.
# Run:  Rscript replay.R

RNGkind("Mersenne-Twister", "Inversion", "Rejection")   # R's defaults since R 3.6.0

round4 <- function(x) round(x, 4)
round5_then_4 <- function(x) {                # round to 5 decimals, then to 4 with halves up
  n5 <- round(x * 1e5)
  floor((n5 + 5) / 10) / 1e4
}
round0 <- function(x) floor(x + 0.5)
standardised <- function(z) (z - mean(z)) / sd(z)

gen <- list()   # one entry per (sheet, panel, group): generated values in sheet order
add <- function(sheet, panel, group, values, rounding) {
  gen[[paste(sheet, panel, group, sep = "|")]] <<- list(values = values, rounding = rounding)
}

# Supplementary Fig. 1E: 12 draws, each group of 6 standardised, then scaled
set.seed(123)
add("Supplementary Fig.1", "E", "Ctrl", 0.80 + 0.10 * standardised(rnorm(6)), round4)
add("Supplementary Fig.1", "E", "ITP",  0.79 + 0.13 * standardised(rnorm(6)), round4)

# Supplementary Fig. 1G, 1H, 1I
set.seed(123)
add("Supplementary Fig.1", "G", "Ctrl", rnorm(10, 0.80, 0.42), round4)
add("Supplementary Fig.1", "G", "ITP",  rnorm(10, 2.70, 0.53), round4)
set.seed(123)
add("Supplementary Fig.1", "H", "Ctrl", rnorm(10, 0.92, 0.51), round4)
add("Supplementary Fig.1", "H", "ITP",  rnorm(10, 1.87, 0.62), round4)
set.seed(123)
add("Supplementary Fig.1", "I", "Ctrl", rnorm(10, 250.1, 59.8), round4)
add("Supplementary Fig.1", "I", "ITP",  rnorm(10, 450.3, 70.1), round4)

# Fig. 5G
set.seed(123)
add("Fig5", "G", "Ctrl + DMSO",        rnorm(10, 150.2, 23.1), round5_then_4)
add("Fig5", "G", "Ctrl + Tasquinimod", rnorm(10, 134.2, 20.5), round5_then_4)
add("Fig5", "G", "ITP + DMSO",         rnorm(10, 210,   27.1), round5_then_4)
add("Fig5", "G", "ITP + Tasquinimod",  rnorm(10, 148.1, 25.1), round5_then_4)

# Fig. 5K
set.seed(123)
add("Fig5", "K", "Ctrl + DMSO",        rnorm(10, 105, 21), round0)
add("Fig5", "K", "Ctrl + Tasquinimod", rnorm(10, 108, 25), round0)
add("Fig5", "K", "ITP + DMSO",         rnorm(10, 180, 31), round0)
add("Fig5", "K", "ITP + Tasquinimod",  rnorm(10, 112, 25), round0)

pub <- read.csv("source_data.csv", encoding = "UTF-8", stringsAsFactors = FALSE, check.names = FALSE)
ok <- 0; n <- 0
for (key in names(gen)) {
  parts <- strsplit(key, "|", fixed = TRUE)[[1]]
  rows <- pub[pub$Sheet == parts[1] & pub$Panel == parts[2] & pub[["Group/Condition"]] == parts[3], ]
  g <- gen[[key]]
  stopifnot(nrow(rows) == length(g$values))
  hit <- g$rounding(g$values) == as.numeric(rows$Raw_Value)
  if (!all(hit)) print(rows[!hit, c("Sheet", "Excel_row", "Raw_Value")])
  ok <- ok + sum(hit); n <- n + length(hit)
}
cat(sprintf("%d of %d Source Data cells reproduced by R set.seed(123); rnorm().\n", ok, n))
quit(status = if (ok == n) 0 else 1)
