# Reproducing data in "Structural network alterations in adolescent major depression and bipolar disorder: a graph-theoretical and fixel-based analysis" with a random number generator

**Summary**

- 108 of the 162 t statistics in Supplementary Tables S2, S3 and S4 (fixel-based measures FD, FC
  and FDC for 18 white-matter tracts) equal R's `set.seed(2025); z <- rnorm(200)` scaled as
  `0.7 * z`, rounded to 3 decimals (8 are printed with a trailing zero dropped). In Table S2 some
  cells hold `-0.7 * z`; in Table S4 every reproduced cell holds `0.7 * |z|`.
- The p values and Cohen's d values next to them follow from the generated t: p = `2 * pt(-|t|, 58)`
  and d = `2 * t / sqrt(58)`. Together 316 cells are reproduced (108 t, 208 p and d); 8 p or d cells
  of reproduced rows in Table S2 do not follow.
- The draws are used in increasing order from Table S2 through Table S4 (draws 0-199), as if one
  program filled the three tables, except that three Table S4 FDC cells use draws 78-80 and some
  rows repeat. Every reproduced cell is a non-significant result; none of the
  39 bold ("adjusted p-value < 0.05") t cells is reproduced.
- The tables are presented as group comparisons of measured diffusion MRI data ("Differences in FBA
  measures between patients with BD and HC based on independent-sample T-tests with sex, age
  covariates", caption of Table S3 in its Word file MOESM4). The Results cite S3 and S4 for "No significant group differences were observed in
  FDC"; all 36 FDC rows of S3 and S4 are reproduced. The paper does not say any of these values were
  generated.

## Paper

Yijia Zhou, Yuhang Yang, Zixuan Cheng, Jingwen Liu, Yu Zhang, Jiaxin Luo, Xingyin Huang, Mingke
Liu, Can Liu, Du Lei, Liangbo Hu. "Structural network alterations in adolescent major depression
and bipolar disorder: a graph-theoretical and fixel-based analysis." *BMC Psychiatry* 2026; 26: 322.
[doi:10.1186/s12888-026-07961-x](https://doi.org/10.1186/s12888-026-07961-x) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC13085478).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** They are in three Word files of the article's supplementary
   material (listed at [doi:10.1186/s12888-026-07961-x](https://doi.org/10.1186/s12888-026-07961-x)
   and in the PMC Open Access files):
   - Supplementary Table S2 (MDD vs HC):
     [12888_2026_7961_MOESM3_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13085478.1/12888_2026_7961_MOESM3_ESM.docx)
   - Supplementary Table S3 (BD vs HC):
     [12888_2026_7961_MOESM4_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13085478.1/12888_2026_7961_MOESM4_ESM.docx)
   - Supplementary Table S4 (MDD vs BD):
     [12888_2026_7961_MOESM5_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13085478.1/12888_2026_7961_MOESM5_ESM.docx)

   Each file holds one table: 18 rows (tracts AF to UF) and the columns t, p and Cohen's d under
   each of FD, FC and FDC. `PMC13085478-fba-tables-S2-S4.csv` in this repository is a transcription
   of all three tables (54 rows), with a `bold` column naming the cells printed in bold.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/BMC-Psychiatry-2026-PMC13085478-10.1186--s12888-026-07961-x-fixel-tract-statistics.git
   cd BMC-Psychiatry-2026-PMC13085478-10.1186--s12888-026-07961-x-fixel-tract-statistics
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   `replay.py` needs only NumPy: it implements R's default generator (Mersenne Twister with R's
   `set.seed` scrambling, inversion normals) from its documented algorithm. `checks.py` also uses
   SciPy. For `replay.R`, install R (base R only; it uses R's default `set.seed` and `rnorm`).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   R set.seed(2025); rnorm(); t = 0.7 z, p = 2 pt(-|t|, 58), d = 2 t / sqrt(58)
   Table S2: t 21 of 21, p 17 of 17, Cohen’s d 17 of 17
   Table S3: t 47 of 47, p 47 of 47, Cohen’s d 47 of 47
   Table S4: t 40 of 40, p 40 of 40, Cohen’s d 40 of 40
   8 p / d cells of reproduced rows do not follow from t (listed in compare.csv, claimed = 0)

   316 of 316 claimed values reproduced (108 t values and 208 p and Cohen's d values).
   ```
   Success is the last line `316 of 316 claimed values reproduced` and exit status 0. It writes
   `compare.csv` (published, generated and diff for every cell it compares) and `draws.csv` (all 200
   draws and the cells that hold each one).
5. **Check it by hand, without this repository's code.** In a plain R session:
   ```r
   set.seed(2025)
   z <- rnorm(200)                      # draws 0-199 are z[1] ... z[200]
   t <- 0.7 * z[132:136]                # draws 131-135
   print(round(t, 3))                   # t
   print(round(2 * pt(-abs(t), 58), 3)) # p
   print(round(2 * t / sqrt(58), 3))    # Cohen's d
   ```
   prints
   ```
   [1] -0.037 -0.502 -0.945 -0.711  1.094
   [1] 0.970 0.618 0.348 0.480 0.279
   [1] -0.010 -0.132 -0.248 -0.187  0.287
   ```
   These are the FDC t, p and Cohen's d of tracts AF, ATR, CA, CC and CG in Supplementary Table S3
   (MOESM4): AF -0.037 / 0.970 / -0.010, ATR -0.502 / 0.618 / -0.132, CA -0.945 / 0.348 / -0.248,
   CC -0.711 / 0.480 / -0.187, CG 1.094 / 0.279 / 0.287.
6. **The other language.**
   ```
   Rscript replay.R
   ```
   prints `316 of 316 claimed values reproduced in R.`

## Tables

The supplementary captions (from the three Word files) read "Supplementary Table S2. Differences in
FBA measures between patients with MDD and HC based on independent-sample T-tests with sex, age
covariates." (S3: "between patients with BD and HC", S4: "between patients with MDD and BD"), with the
footnote "The statistics and effect values in bold indicated that the adjusted p-value < 0.05 with
FWE-corrected."

Methods, "Statistical analyses": "For fiber tract metrics, generalized linear models were used to
compare FD, FC, and FDC values between groups, with FWE correction applied." and "Associations with
clinical scales were examined using partial correlation analyses in R (version 4.3.2)." Results: "A
total of 125 adolescents successfully completed DTI scanning and were included in the analysis (HC =
40, MDD = 48, BD = 37)." For BD vs HC and for BD vs MDD the Results state "No significant group
differences were observed in FDC", citing Supplementary Tables S3 and S4. Data availability: "This
article contains all the data generated or analyzed during this study."

The paper mentions randomness twice, neither for these tables: "1000 degree-matched random networks
were generated using the Maslov-Sneppen rewiring algorithm" (graph metrics) and "random selection of
10 FOD images" (template building). It does not mention simulation, a seed, or generated values.

## Finding

```r
# Supplementary Tables S2-S4: t, p and Cohen's d of 18 white-matter tracts for FD, FC and FDC.
# Every listed cell takes one normal draw: t = 0.7 * z, then p and d follow from t with df = 58.
set.seed(2025)
z <- rnorm(200)                        # draws 0-199; draw k is z[k + 1]

tracts <- c("AF", "ATR", "CA", "CC", "CG", "FPT", "FX", "ICP", "IFO", "ILF", "MLF", "OR",
            "POPT", "SCP", "SLF_I", "SLF_II", "SLF_III", "UF")

# Which element of z each tract's t takes, in the row order above (NA: not from this stream).
# A minus sign means the cell holds -0.7 * z. Listed in the order the draws are used.
z_index <- list(
  "S2 MDD vs HC, FD"  = c(NA, NA, NA, NA, -1, -2, 3, -4, NA, 6, NA, 7, 8, 9, NA, 10, NA, 12),
  "S2 MDD vs HC, FC"  = c(NA, -15, NA, NA, 17, NA, 19, NA, NA, NA, NA, NA, NA, NA, -22, NA, NA, NA),
  "S2 MDD vs HC, FDC" = c(NA, 26, NA, NA, -76, 77, -78, NA, NA, NA, NA, NA, NA, NA, NA, 88, 89, -90),
  "S3 BD vs HC, FD"   = c(91, 92, 94, 95, 96, 99, 100, 101, 102, 103, 104, 106, 107, 108, 109, 110,
                          NA, 112),
  "S3 BD vs HC, FC"   = c(NA, NA, NA, NA, 118, 119, NA, 120, 121, 122, NA, 124, 125, 126, 127, 128,
                          130, 131),
  # FDC row MLF repeats row AF
  "S3 BD vs HC, FDC"  = c(132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 132, 143, 144, 145, 146,
                          147, 148, 149),
  # Table S4: every reproduced cell is 0.7 * |z| (the minus signs below are exactly the draws with z < 0)
  "S4 MDD vs BD, FC"  = c(150, -151, -152, -153, -154, -155, NA, 156, 157, 158, 159, 160, 161, 170,
                          NA, 172, 173, 174),
  "S4 MDD vs BD, FD"  = c(NA, NA, NA, NA, NA, NA, NA, -180, 181, 182, NA, NA, NA, -186, 187, 188,
                          NA, NA),
  # FDC rows MLF to SLF_I repeat rows AF to CG; rows SLF_II to UF use draws 78-80 (Table S2's range)
  "S4 MDD vs BD, FDC" = c(191, 192, 193, 194, 195, 196, 197, 198, 199, 200, 191, 192, 193, 194, 195,
                          -79, -80, -81))

for (name in names(z_index)) {
  idx <- z_index[[name]]
  t <- sign(idx) * 0.7 * z[abs(idx)]   # t statistic
  p <- 2 * pt(-abs(t), df = 58)        # two-sided p value
  d <- 2 * t / sqrt(58)                # Cohen's d
  cat("\n", name, "\n")
  print(data.frame(Tracts = tracts, t = round(t, 3), p = round(p, 3), d = round(d, 3)))
}
```

- **Distribution.** Each reproduced t is `0.7 * z` for one standard normal draw z, printed to 3
  decimals (the reproduced |t| run from 0.025 to 1.229).
- **Stream positions.** Draws 0-199 of R's `set.seed(2025)` stream, 102 distinct draws. Table S2 uses
  draws 0-89, S3 draws 90-148, S4 draws 149-199 (and 78-80). Within each column the draw number
  increases down the rows. Which cell takes which draw (`z_index`) was read off the published values;
  nothing in the recipe predicts the skipped draws.
- **Derived columns.** p and Cohen's d are computed from the unrounded t with df = 58. The tables'
  groups give two-sample df of 86 (S2), 75 (S3) and 83 (S4) (`checks.py` item 5).
- **Signs.** S3 cells are all `+0.7 z`; S4 cells are all `0.7 |z|`; in S2, 8 of 21 are `-0.7 z` with
  no rule found.
- The paper does not say these values were simulated.

See "How to reproduce" for running and checking it.

## Published vs generated values

First two and last reproduced rows of each table and measure (all 108 rows, with exact generated
values and diffs, are in `compare.csv`; table printed by `python make_readme_table.py`). Draw: the
0-based draw and the sign applied. † marks a derived cell that does not follow from the generated t
and is not claimed.

<table>
<tr><th rowspan="2">Table</th><th rowspan="2">Measure</th><th rowspan="2">Tracts</th><th rowspan="2">Draw</th><th colspan="2">t</th><th colspan="2">p</th><th colspan="2">Cohen’s d</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>S2</td><td>FD</td><td>CG</td><td>-0</td><td>-0.435</td><td>-0.435</td><td>0.666</td><td>0.666</td><td>-0.114</td><td>-0.114</td></tr>
<tr><td>S2</td><td>FD</td><td>FPT</td><td>-1</td><td>-0.025</td><td>-0.025</td><td>0.976</td><td>0.980†</td><td>-0.007</td><td>-0.007</td></tr>
<tr><td>S2</td><td>FD</td><td>UF</td><td>+11</td><td>-1.229</td><td>-1.229</td><td>0.224</td><td>0.224</td><td>-0.323</td><td>-0.323</td></tr>
<tr><td>S2</td><td>FC</td><td>ATR</td><td>-14</td><td>-0.746</td><td>-0.746</td><td>0.458</td><td>0.458</td><td>-0.196</td><td>-0.196</td></tr>
<tr><td>S2</td><td>FC</td><td>CG</td><td>+16</td><td>-0.037</td><td>-0.037</td><td>0.971</td><td>0.971</td><td>-0.011</td><td>-0.010†</td></tr>
<tr><td>S2</td><td>FC</td><td>SLF_I</td><td>-21</td><td>-0.514</td><td>-0.514</td><td>0.609</td><td>0.609</td><td>-0.135</td><td>-0.135</td></tr>
<tr><td>S2</td><td>FDC</td><td>ATR</td><td>+25</td><td>-0.911</td><td>-0.911</td><td>0.366</td><td>0.366</td><td>-0.239</td><td>-0.239</td></tr>
<tr><td>S2</td><td>FDC</td><td>CG</td><td>-75</td><td>-0.698</td><td>-0.698</td><td>0.488</td><td>0.488</td><td>-0.183</td><td>-0.183</td></tr>
<tr><td>S2</td><td>FDC</td><td>UF</td><td>-89</td><td>-0.706</td><td>-0.706</td><td>0.483</td><td>0.483</td><td>-0.185</td><td>-0.185</td></tr>
<tr><td>S3</td><td>FD</td><td>AF</td><td>+90</td><td>0.438</td><td>0.438</td><td>0.663</td><td>0.663</td><td>0.115</td><td>0.115</td></tr>
<tr><td>S3</td><td>FD</td><td>ATR</td><td>+91</td><td>-0.633</td><td>-0.633</td><td>0.529</td><td>0.529</td><td>-0.166</td><td>-0.166</td></tr>
<tr><td>S3</td><td>FD</td><td>UF</td><td>+111</td><td>-0.303</td><td>-0.303</td><td>0.763</td><td>0.763</td><td>-0.080</td><td>-0.080</td></tr>
<tr><td>S3</td><td>FC</td><td>CG</td><td>+117</td><td>-0.033</td><td>-0.033</td><td>0.974</td><td>0.974</td><td>-0.009</td><td>-0.009</td></tr>
<tr><td>S3</td><td>FC</td><td>FPT</td><td>+118</td><td>-0.154</td><td>-0.154</td><td>0.878</td><td>0.878</td><td>-0.041</td><td>-0.041</td></tr>
<tr><td>S3</td><td>FC</td><td>UF</td><td>+130</td><td>0.533</td><td>0.533</td><td>0.596</td><td>0.596</td><td>0.140</td><td>0.140</td></tr>
<tr><td>S3</td><td>FDC</td><td>AF</td><td>+131</td><td>-0.037</td><td>-0.037</td><td>0.970</td><td>0.970</td><td>-0.010</td><td>-0.010</td></tr>
<tr><td>S3</td><td>FDC</td><td>ATR</td><td>+132</td><td>-0.502</td><td>-0.502</td><td>0.618</td><td>0.618</td><td>-0.132</td><td>-0.132</td></tr>
<tr><td>S3</td><td>FDC</td><td>UF</td><td>+148</td><td>0.330</td><td>0.330</td><td>0.743</td><td>0.743</td><td>0.087</td><td>0.087</td></tr>
<tr><td>S4</td><td>FC</td><td>AF</td><td>+149</td><td>0.056</td><td>0.056</td><td>0.956</td><td>0.956</td><td>0.015</td><td>0.015</td></tr>
<tr><td>S4</td><td>FC</td><td>ATR</td><td>-150</td><td>0.339</td><td>0.339</td><td>0.736</td><td>0.736</td><td>0.089</td><td>0.089</td></tr>
<tr><td>S4</td><td>FC</td><td>UF</td><td>+173</td><td>0.691</td><td>0.691</td><td>0.493</td><td>0.493</td><td>0.181</td><td>0.181</td></tr>
<tr><td>S4</td><td>FD</td><td>ICP</td><td>-179</td><td>0.714</td><td>0.714</td><td>0.478</td><td>0.478</td><td>0.188</td><td>0.188</td></tr>
<tr><td>S4</td><td>FD</td><td>IFO</td><td>+180</td><td>0.378</td><td>0.378</td><td>0.707</td><td>0.707</td><td>0.099</td><td>0.099</td></tr>
<tr><td>S4</td><td>FD</td><td>SLF_II</td><td>+187</td><td>0.3</td><td>0.3</td><td>0.765</td><td>0.765</td><td>0.079</td><td>0.079</td></tr>
<tr><td>S4</td><td>FDC</td><td>AF</td><td>+190</td><td>0.294</td><td>0.294</td><td>0.77</td><td>0.77</td><td>0.077</td><td>0.077</td></tr>
<tr><td>S4</td><td>FDC</td><td>ATR</td><td>+191</td><td>0.472</td><td>0.472</td><td>0.639</td><td>0.639</td><td>0.124</td><td>0.124</td></tr>
<tr><td>S4</td><td>FDC</td><td>UF</td><td>-80</td><td>0.785</td><td>0.785</td><td>0.436</td><td>0.436</td><td>0.206</td><td>0.206</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Coverage.** Reproduced t cells (of 18 per column): S2 FD 10, FC 4, FDC 7; S3 FD 17, FC 12,
   FDC 18; S4 FD 6, FC 16, FDC 18. Total 108 of 162.
2. **Draw order.** The columns take the stream in the order S2 FD (draws 0-11), S2 FC (14-21), S2
   FDC (25, 75-89), S3 FD (90-111), S3 FC (117-130), S3 FDC (131-148), S4 FC (149-173), S4 FD
   (179-187), S4 FDC (190-199). In Table S4, FC comes before FD. Draws 26-74 are used by no cell.
3. **Signs.** S3: all 47 cells `+0.7 z`. S4: all 40 cells positive, the sign flipped exactly for the
   10 draws with z < 0 (`0.7 |z|`). S2: 8 of 21 cells are `-0.7 z`.
4. **Repeated rows.** S3 FDC row MLF (-0.037, 0.970, -0.010) repeats row AF. S4 FDC rows MLF, OR,
   POPT, SCP and SLF_I repeat rows AF, ATR, CA, CC and CG (all three columns). S4 FDC rows SLF_II,
   SLF_III and UF (0.521, 0.467, 0.785) are `0.7 |z|` of draws 78-80, inside the S2 FDC section
   (draws 75-89), where the rows those draws would fill (ICP, IFO, ILF) print other, bold values.
5. **Degrees of freedom.** The 208 claimed p and d cells follow df = 58. With the groups' two-sample
   df, the printed p agrees for only 5 of 21 (S2, df 86), 27 of 47 (S3, df 75) and 14 of 40 (S4,
   df 83) reproduced rows; d = t·sqrt(1/n1 + 1/n2) agrees for none.
6. **Significance.** 39 t cells are bold; none is reproduced. Reproduced cells have printed p from
   0.104 to 0.976. 15 plain (not bold) t cells are not reproduced (listed by `checks.py`).
7. **Near misses at the expected draw** (not counted as reproduced): S2 FD IFO 0.264 vs `0.7 z[4]`
   = 0.2597; S2 FC SLF_III -0.473 vs `-0.7 z[23]` = -0.4701; S4 FC SLF_I 0.743 vs `0.7 z[170]` =
   0.7398; S4 FD UF 0.593 vs `0.7 z[188]` = 0.5899. Each differs by 0.003-0.004.
8. **The other rows.** For the 54 rows not reproduced, the printed p follows `2 pt(-|t|, 58)` of the
   printed t in 1 of 50 and d = `2t/sqrt(58)` in 3 of 54: their p and d come from some other rule.
9. **Other tables.** `rngdetect screen` (ordered, sorted and trend passes, every indexed generator
   and seed) found no match in Supplementary Table S1 (51 sequences), Table S5 (3 sequences) or the
   S2 columns as whole columns (26 sequences; its reproduced cells are scattered and sign-flipped).
   Outputs are in `screen/`.

## Figure 3

Figure 3 draws violin plots of normalised FD, FC and FDC only for the tracts with significant
differences, which are not reproduced; no reproduced value is plotted, so there is no figure overlay.

## Not explained

- **54 t cells** and their p and d: all 39 bold cells, and 15 plain cells (S2 FD ATR, CA, IFO; S2 FC
  SLF_II, SLF_III; S2 FDC CA; S3 FC AF, ATR, CA; S4 FD ATR, CA, CG, FPT, UF; S4 FC SLF_I). Four of
  them are within 0.004 of the draw at their expected position (item 7). Their p and d follow neither
  df 58 nor any rule tested (item 8).
- **8 derived cells in S2** (p of FD FPT, FX, ILF and FDC FPT; d of FD ILF, FC CG, FDC FPT and FDC FX)
  differ from the values computed from the generated t; FDC FX prints d = 0.178 for t = -1.057.
- **Unused draws.** 98 of draws 0-199 hold no reproduced cell, including the run 26-74. They may
  have filled cells that were later replaced (for example the bold cells), or values elsewhere that
  were not found.
- **Signs in S2.** No rule found for which S2 cells hold `-0.7 z`.

## Open checks

- No preprint or earlier version was found (Europe PMC preprint search); the authors' analysis
  scripts are not linked from the paper.
- Supplementary Table S1 (nodal t, d and p) repeats whole triplets of values between metrics and
  regions (for example Supp_Motor_Area_R degree and betweenness are both 2.636 / 0.564 / 0.010);
  no generator was found for it.
- Whether the bold (significant) values were computed from the study's data.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match. It does not establish how or why the
  values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents
as data or results exactly from a standard random-number generator with a well-known seed. The
scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used
that language), so you do not need to trust any detection tool: run them and compare the output
with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and
this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
cell it reports as reproduced equals the published value, and any published cell that does
not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's
output. It does not show how they got there. There can be innocent explanations, such as a
placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
anonymisation. The sections above state what the paper says about the values and what is
still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 12888_2026_7961_MOESM4_ESM.docx [table 1] | — (R's generator) | R: `set.seed(2025)`, then `rnorm(141, 0, 0.7)` | 131–140 | 10 of 10 |
| F2B1 | 12888_2026_7961_MOESM5_ESM.docx [table 1] | — (R's generator) | R: `set.seed(2025)`, then `rnorm(200, 0, 0.7)` | 190–199 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `PMC13085478-fba-tables-S2-S4.csv` | Supplementary Tables S2-S4 transcribed (54 rows, the paper's column names, bold cells listed) |
| `replay.py` | regenerates the values with NumPy only (R's generator implemented) and compares every cell; writes `compare.csv` and `draws.csv`; exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks: coverage, draw order, signs, repeated rows, df, significance, near misses, screen results |
| `make_readme_table.py` | prints the README's comparison table from `compare.csv` |
| `compare.csv` | per cell: table, tract, measure, statistic, draw, sign, published, generated (exact), diff, claimed |
| `draws.csv` | draws 0-199 of `set.seed(2025); rnorm(200)`, `0.7 z`, and the cells holding each draw |
| `screen/` | `rngdetect screen` inputs and outputs for Tables S1, S2 and S5 (no hits) |
| `requirements.txt` | numpy, scipy |
| `sources/` | downloaded article PDF, figures and supplementary files; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This study was supported by the Key Project of Medical Research Program of Chongqing Health and Family Planning Commission (No. 2024ZDXM013) and Natural Science Foundation project of Chongqing Science and Technology Bureau (NO. CSTB2022NSCQ-MSX1035)."
