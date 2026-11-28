# Refit the Largemouth Bass von Bertalanffy curves in lmb_growth_presets.xlsx
# (inst/extdata in the regSim repository)
# from the source tables stored in the same workbook, then compare with the
# fitted values on the Records sheet.
#
# Part 1: Porak et al. (1986) Table 5 (sheet "Porak 1986 Table 5").
#   Whole-population curve for each lake: at each age, average the male and
#   female mean lengths, weighting each sex by its total sample size and using
#   only lengths with no footnote (footnotes mark 0, 1, or 2 fish sampled at
#   that age). Fit von Bertalanffy by least squares.
# Part 2: Beamesderfer and North (1995) Table A.1 (sheet "B&N 1995 Table A.1").
#   Fit von Bertalanffy with t0 estimated to each state's mean lengths at age,
#   for states with at least 6 ages. Bounds: Linf 200 to 3000, K 0.01 to 2,
#   t0 -5 to 3.

library(readxl)

# Works when run from this folder or from the regSim repository root.
wb_path <- "lmb_growth_presets.xlsx"
if (!file.exists(wb_path)) wb_path <- file.path("inst", "extdata", "lmb_growth_presets.xlsx")

vb <- function(age, Linf, K, t0) Linf * (1 - exp(-K * (age - t0)))

fit_vb <- function(age, len, start, lower, upper) {
  fit <- nls(len ~ vb(age, Linf, K, t0), start = as.list(start),
             algorithm = "port", lower = lower, upper = upper,
             control = nls.control(maxiter = 1000))
  coef(fit)
}

records <- suppressMessages(read_excel(wb_path, sheet = "Records"))

# Part 1: Porak et al. (1986) Table 5

t5 <- suppressMessages(read_excel(wb_path, sheet = "Porak 1986 Table 5", skip = 4))
t5 <- t5[t5$`Study area` != "Mean of means", ]
len_cols  <- paste("Age", 1:12)
foot_cols <- paste("Footnote age", 1:12)

porak_fit <- function(lake) {
  m <- t5[t5$`Study area` == lake & t5$Sex == "M", ]
  f <- t5[t5$`Study area` == lake & t5$Sex == "F", ]
  age <- integer(0); len <- numeric(0)
  for (i in 1:12) {
    num <- 0; den <- 0
    for (s in list(m, f)) {
      L <- s[[len_cols[i]]]
      if (!is.na(L) && is.na(s[[foot_cols[i]]])) {
        num <- num + L * s$`No. in sample`
        den <- den + s$`No. in sample`
      }
    }
    if (den > 0) { age <- c(age, i); len <- c(len, num / den) }
  }
  fit_vb(age, len, start = c(Linf = 600, K = 0.3, t0 = 0),
         lower = c(100, 0.001, -10), upper = c(5000, 5, 5))
}

lakes <- unique(t5$`Study area`)
porak_yours <- t(sapply(lakes, porak_fit))

porak_rec <- records[grepl("Porak", records$Source), ]
key <- sapply(strsplit(lakes, " "), `[`, 1)
porak_rec <- porak_rec[sapply(key, function(k) grep(k, porak_rec$`Lake or state`)), ]

porak_check <- data.frame(
  lake          = lakes,
  Linf_workbook = porak_rec$`Linf (mm TL)`,
  Linf_yours    = round(porak_yours[, "Linf"], 1),
  K_workbook    = porak_rec$`K (per year)`,
  K_yours       = round(porak_yours[, "K"], 4),
  t0_workbook   = porak_rec$`t0 (years)`,
  t0_yours      = round(porak_yours[, "t0"], 3))
porak_check$match <- with(porak_check,
  abs(Linf_yours - Linf_workbook) < 1 & abs(K_yours - K_workbook) < 0.001 &
  abs(t0_yours - t0_workbook) < 0.01)
rownames(porak_check) <- NULL
print(porak_check)

# Part 2: Beamesderfer and North (1995) Table A.1

a1 <- suppressMessages(read_excel(wb_path, sheet = "B&N 1995 Table A.1", skip = 4))

a1_fit <- function(row) {
  len <- unlist(row[paste("Age", 1:12)])
  age <- (1:12)[!is.na(len)]; len <- len[!is.na(len)]
  if (length(age) < 6) return(c(Linf = NA, K = NA, t0 = NA))
  fit_vb(age, len, start = c(Linf = 600, K = 0.2, t0 = 0),
         lower = c(200, 0.01, -5), upper = c(3000, 2, 3))
}
a1_yours <- t(sapply(seq_len(nrow(a1)), function(i) a1_fit(a1[i, ])))

a1_rec <- records[grepl("Table A.1", records$Source), ]
a1_rec <- a1_rec[match(a1$Location, a1_rec$`Lake or state`), ]

a1_check <- data.frame(
  state         = a1$Location,
  Linf_workbook = a1_rec$`Linf (mm TL)`,
  Linf_yours    = round(a1_yours[, "Linf"], 1),
  K_workbook    = a1_rec$`K (per year)`,
  K_yours       = round(a1_yours[, "K"], 4),
  t0_workbook   = a1_rec$`t0 (years)`,
  t0_yours      = round(a1_yours[, "t0"], 3))
a1_check$match <- with(a1_check,
  (is.na(Linf_yours) & is.na(Linf_workbook)) |
  (abs(Linf_yours - Linf_workbook) < 1 & abs(K_yours - K_workbook) < 0.001 &
   abs(t0_yours - t0_workbook) < 0.01))
print(a1_check)

cat("\nPorak fits matching Records:", sum(porak_check$match), "of", nrow(porak_check), "\n")
cat("Table A.1 fits matching Records:", sum(a1_check$match, na.rm = TRUE), "of", nrow(a1_check), "\n")
