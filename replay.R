# Regenerate the t, p and Cohen's d values of Supplementary Tables S2-S4 of PMC13085478 in base R.
# Same recipe and draw list as replay.py; compares with PMC13085478-fba-tables-S2-S4.csv.
# Run: Rscript replay.R    (exits non-zero on any mismatch of a claimed value)

set.seed(2025)
z <- rnorm(200)                       # draws 0-199 are z[1] ... z[200]
df <- 58

tracts <- c("AF", "ATR", "CA", "CC", "CG", "FPT", "FX", "ICP", "IFO", "ILF", "MLF", "OR", "POPT",
            "SCP", "SLF_I", "SLF_II", "SLF_III", "UF")
draws <- list(
  "S2 FD"  = c("", "", "", "", "-0", "-1", "+2", "-3", "", "+5", "", "+6", "+7", "+8", "", "+9", "", "+11"),
  "S2 FC"  = c("", "-14", "", "", "+16", "", "+18", "", "", "", "", "", "", "", "-21", "", "", ""),
  "S2 FDC" = c("", "+25", "", "", "-75", "+76", "-77", "", "", "", "", "", "", "", "", "+87", "+88", "-89"),
  "S3 FD"  = c("+90", "+91", "+93", "+94", "+95", "+98", "+99", "+100", "+101", "+102", "+103", "+105",
               "+106", "+107", "+108", "+109", "", "+111"),
  "S3 FC"  = c("", "", "", "", "+117", "+118", "", "+119", "+120", "+121", "", "+123", "+124", "+125",
               "+126", "+127", "+129", "+130"),
  "S3 FDC" = c("+131", "+132", "+133", "+134", "+135", "+136", "+137", "+138", "+139", "+140", "+131",
               "+142", "+143", "+144", "+145", "+146", "+147", "+148"),
  "S4 FD"  = c("", "", "", "", "", "", "", "-179", "+180", "+181", "", "", "", "-185", "+186", "+187", "", ""),
  "S4 FC"  = c("+149", "-150", "-151", "-152", "-153", "-154", "", "+155", "+156", "+157", "+158", "+159",
               "+160", "+169", "", "+171", "+172", "+173"),
  "S4 FDC" = c("+190", "+191", "+192", "+193", "+194", "+195", "+196", "+197", "+198", "+199", "+190",
               "+191", "+192", "+193", "+194", "-78", "-79", "-80"))
# p / d cells of reproduced rows that do not follow from t (all in Table S2): compared, not claimed
not_claimed <- c("S2 FD FPT p", "S2 FD FX p", "S2 FD ILF p", "S2 FD ILF d", "S2 FC CG d",
                 "S2 FDC FPT p", "S2 FDC FPT d", "S2 FDC FX d")

pub <- read.csv("PMC13085478-fba-tables-S2-S4.csv", colClasses = "character", check.names = FALSE,
                encoding = "UTF-8")
ok <- 0; n <- 0
for (key in names(draws)) {
  tab <- strsplit(key, " ")[[1]][1]; meas <- strsplit(key, " ")[[1]][2]
  for (i in seq_along(tracts)) {
    code <- draws[[key]][i]
    if (code == "") next
    k <- as.integer(substring(code, 2))
    t <- ifelse(substring(code, 1, 1) == "-", -1, 1) * 0.7 * z[k + 1]
    gen <- c(t = t, p = 2 * pt(-abs(t), df), d = 2 * t / sqrt(df))
    row <- pub[pub$table == tab & pub$Tracts == tracts[i], ]
    for (stat in c("t", "p", "d")) {
      col <- grep(paste0("^", meas, " ", if (stat == "d") "Cohen" else stat), names(pub), value = TRUE)
      text <- row[[col]]
      dec <- nchar(strsplit(text, ".", fixed = TRUE)[[1]][2])
      hit <- abs(as.numeric(text) - gen[[stat]]) <= 0.5 * 10^-dec + 1e-12
      if (paste(tab, meas, tracts[i], stat) %in% not_claimed) next
      n <- n + 1; ok <- ok + hit
      if (!hit) cat(sprintf("MISMATCH %s %s %s %s: %s vs %.6f\n", tab, tracts[i], meas, stat, text, gen[[stat]]))
    }
  }
}
cat(sprintf("%d of %d claimed values reproduced in R.\n", ok, n))
quit(status = if (ok == n) 0 else 1)
