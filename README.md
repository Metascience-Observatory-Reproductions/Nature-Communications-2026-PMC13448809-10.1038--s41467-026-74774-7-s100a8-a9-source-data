# Reproducing data in "Neutrophil-derived S100A8/A9 impairs megakaryocyte maturation in immune thrombocytopenia" with a random number generator

**Summary**

- 152 per-sample values in the paper's Source Data workbook are reproduced exactly by R's default generator started with `set.seed(123)`. They are Supplementary Fig. 1E (TLR4/β-actin western-blot ratios, 12 values), 1G and 1H (bone-marrow S100A8 and S100A9 qPCR, 20 values each) and 1I (bone-marrow S100A8/A9 ELISA, 20 values), and Fig. 5G (mouse plasma S100A8/A9 ELISA, 40 values) and 5K (mouse tail bleeding time, 40 values).
- Recipe: each panel restarts `set.seed(123)` and draws its groups from one `rnorm()` stream, in the sheet's row order, with round constants (for example `rnorm(10, 250.1, 59.8)` and `rnorm(10, 450.3, 70.1)` for the Ctrl and ITP groups of Supplementary Fig. 1I).
- The workbook presents the cells as measurements, one row per sample or mouse. The paper does not say any values were simulated.
- The Results text gives Supplementary Fig. 1I as "mean ± SD: 450.3 ± 70.1 vs 250.1 ± 59.8 ng/mL". Those numbers are the generator's mean and SD arguments. The 20 deposited values have mean ± SD 464.9 ± 72.8 and 254.6 ± 57.0.
- Every one of the 152 values has a dot at that height in the published vector figures.

## Paper

Jiaqian Qi, Meng Zhou, Jie Yin, Xiaofei Song, Yan Zhang, Haohao Han, Xueqian Li, Ziyan Zhang, Yaqiong Tang, Fei Yang, Depei Wu, Zhenyu Li, Yue Han. "Neutrophil-derived S100A8/A9 impairs megakaryocyte maturation in immune thrombocytopenia". *Nature Communications* 17, 7941 (2026). https://doi.org/10.1038/s41467-026-74774-7 · Europe PMC: https://europepmc.org/article/PMC/PMC13448809

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the Source Data file `41467_2026_74774_MOESM4_ESM.xlsx` from the article page (https://doi.org/10.1038/s41467-026-74774-7, "Source data") or from Europe PMC (https://europepmc.org/article/PMC/PMC13448809, supplementary files). Look at column G (`Raw_Value`):
   - sheet `Supplementary Fig.1`, cells G10:G21 (panel E), G24:G43 (panel G), G44:G63 (panel H) and G64:G83 (panel I);
   - sheet `Fig5`, cells G205:G244 (panel G) and G331:G370 (panel K).

   `source_data.csv` in this repository is a transcription of both sheets, every row, with the sheet name and Excel row number added, so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Nature-Communications-2026-PMC13448809-10.1038--s41467-026-74774-7-s100a8-a9-source-data.git
   cd Nature-Communications-2026-PMC13448809-10.1038--s41467-026-74774-7-s100a8-a9-source-data
   ```
3. **Install.** You need Python 3. Then run:
   ```
   pip install -r requirements.txt
   ```
   `replay.py` reimplements R's default generator (Mersenne-Twister, `set.seed` scrambling, normals by inversion) in NumPy, so R is not needed for it. `replay.R` does the same thing in R itself (R ≥ 3.6.0).
4. **Run the replay.**
   ```
   python replay.py
   ```
   Output:
   ```
   Supplementary Fig. 1E: 12 of 12 cells reproduced
   Supplementary Fig. 1G: 20 of 20 cells reproduced
   Supplementary Fig. 1H: 20 of 20 cells reproduced
   Supplementary Fig. 1I: 20 of 20 cells reproduced
   Fig. 5G: 40 of 40 cells reproduced
   Fig. 5K: 40 of 40 cells reproduced

   152 of 152 Source Data cells reproduced by R set.seed(123); rnorm() (NumPy port).
   ```
   Success means the last line reads `152 of 152 ...` and the exit status is 0. The script writes `compare.csv`, with the published value, the exact generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste this into a plain R session:
   ```r
   set.seed(123)
   ctrl <- rnorm(10, 250.1, 59.8)   # Supplementary Fig. 1I, Ctrl
   itp  <- rnorm(10, 450.3, 70.1)   # Supplementary Fig. 1I, ITP
   print(round(ctrl[1:3], 4))
   print(round(itp[1:2], 4))
   ```
   It prints:
   ```
   [1] 216.5836 236.3354 343.3108
   [1] 536.1081 475.5229
   ```
   | printed | published cell (sheet `Supplementary Fig.1`) |
   |---|---|
   | 216.5836 | G64, Ctrl Sample_1 |
   | 236.3354 | G65, Ctrl Sample_2 |
   | 343.3108 | G66, Ctrl Sample_3 |
   | 536.1081 | G74, ITP Sample_11 |
   | 475.5229 | G75, ITP Sample_12 |
6. **The other language.** `Rscript replay.R` prints `152 of 152 Source Data cells reproduced by R set.seed(123); rnorm().`

## Dataset

The Source Data workbook's `README` sheet says: "This workbook contains the raw numeric values behind all graphs in the main and supplementary figures. Include one row per biological replicate per panel (NOT technical replicates)." The data availability statement says: "De-identified numerical data underlying the graphs in the main and Supplementary Figs. are provided in the Source Data file."

- **Supplementary Fig. 1E and 1G–I** (human bone marrow, Ctrl vs ITP). The rows are labelled "Supplementary Fig. 1E — TLR4/β-actin intensity ratio; each row is one lane", "RT-qPCR of S100A8 mRNA in BM" (1G), "RT-qPCR of S100A9 mRNA in BM" (1H) and "Supplementary Fig. 1I — ELISA for BM S100A8/A9 (ng/mL); each row is one sample." The Results say: "Further investigation using bone-marrow aspirates (ITP n = 10; HD n = 10), both S100A8 and S100A9 transcripts were higher in ITP" and S100A8/A9 protein "was higher in ITP (mean ± SD: 450.3 ± 70.1 vs 250.1 ± 59.8 ng/mL; Supplementary Fig. 1I". The Supplementary Information legend (not in the article XML) says for panel I: "Each dot represents one donor; bars show mean ± SD; two-sided unpaired Student's t-test".
- **Fig. 5G and 5K** (active ITP mouse model, four groups of 10 mice). Legend: "G Plasma S100A8/A9 concentrations by ELISA at Day 7 (biological n = 10; 3 technical wells/sample)" and "K Tail bleeding time (biological n = 10)". The rows are labelled "Fig.5G — ELISA of plasma S100A8/A9; each row is one mouse" and "Fig.5K — Tail bleeding time (sec); each row is one mouse". The Results say: "plasma S100A8/A9 concentrations were significantly elevated in ITP mice but normalized upon Tasquinimod treatment (Fig. 5G )" and "the tail-bleeding assay (Fig. 5K ) demonstrated that ITP mice exhibited prolonged hemostatic times".

## Finding

The complete program, in R:

```r
# Every panel restarts R's default generator at seed 123 and draws its groups in the
# sheet's row order. Values are written with 4 decimals (Fig. 5K: whole seconds).
standardised <- function(z) (z - mean(z)) / sd(z)

# Supplementary Fig. 1E: TLR4/beta-actin ratio, 6 lanes per group
set.seed(123)
e_ctrl <- 0.80 + 0.10 * standardised(rnorm(6))    # draws 0-5
e_itp  <- 0.79 + 0.13 * standardised(rnorm(6))    # draws 6-11

# Supplementary Fig. 1G: S100A8 mRNA, 10 samples per group
set.seed(123)
g_ctrl <- rnorm(10, 0.80, 0.42)                   # draws 0-9
g_itp  <- rnorm(10, 2.70, 0.53)                   # draws 10-19

# Supplementary Fig. 1H: S100A9 mRNA
set.seed(123)
h_ctrl <- rnorm(10, 0.92, 0.51)
h_itp  <- rnorm(10, 1.87, 0.62)

# Supplementary Fig. 1I: BM S100A8/A9 ELISA (ng/mL)
set.seed(123)
i_ctrl <- rnorm(10, 250.1, 59.8)
i_itp  <- rnorm(10, 450.3, 70.1)

# Fig. 5G: plasma S100A8/A9 ELISA (ng/mL), 10 mice per group
set.seed(123)
g5_ctrl_dmso <- rnorm(10, 150.2, 23.1)            # draws 0-9
g5_ctrl_tasq <- rnorm(10, 134.2, 20.5)            # draws 10-19
g5_itp_dmso  <- rnorm(10, 210.0, 27.1)            # draws 20-29
g5_itp_tasq  <- rnorm(10, 148.1, 25.1)            # draws 30-39

# Fig. 5K: tail bleeding time (s), 10 mice per group
set.seed(123)
k5_ctrl_dmso <- round(rnorm(10, 105, 21))
k5_ctrl_tasq <- round(rnorm(10, 108, 25))
k5_itp_dmso  <- round(rnorm(10, 180, 31))
k5_itp_tasq  <- round(rnorm(10, 112, 25))

# Write the columns in the workbook's row order
supp1 <- round(c(e_ctrl, e_itp, g_ctrl, g_itp, h_ctrl, h_itp, i_ctrl, i_itp), 4)
fig5g_5dp <- round(c(g5_ctrl_dmso, g5_ctrl_tasq, g5_itp_dmso, g5_itp_tasq) * 1e5)  # 5 decimals
fig5g <- floor((fig5g_5dp + 5) / 10) / 1e4                # then 4 decimals, halves up
fig5k <- c(k5_ctrl_dmso, k5_ctrl_tasq, k5_itp_dmso, k5_itp_tasq)
write.csv(data.frame(value = supp1), "generated_supplementary_fig1.csv", row.names = FALSE)
write.csv(data.frame(value = c(fig5g, fig5k)), "generated_fig5.csv", row.names = FALSE)
```

- **Distributions.** All values are normal draws `mean + sd * z`. In panel 1E each group of 6 draws is first standardised to sample mean 0 and SD 1, so the 6 ratios have mean 0.80 and SD 0.10 (Ctrl) and 0.79 and 0.13 (ITP) to 4 decimals (`checks.py`, observation 2). The Fig. 5K times are whole seconds.
- **Stream positions.** Each panel uses draws 0–11 (1E), 0–19 (1G, 1H, 1I) or 0–39 (5G, 5K) of the same seed-123 stream, so the panels' first rows all come from the same draw (z = −0.5605).
- **Rounding.** Supplementary Fig. 1 cells are the generated values rounded to 4 decimals. Fig. 5G cells are rounded to 5 decimals and then to 4 with halves rounded up: a single rounding to 4 decimals gives 37 of 40, and the other 3 end in 5 at the fifth decimal (observation 3). The program does the second step in integer arithmetic: R's `round(x, 4)` works on the binary value and would round those 3 halves down.
- **No derived columns** are involved. No other panel of the two sheets matched (see Not explained).
- The paper does not say that any of these values were simulated.

To run it and check it against the workbook, see "How to reproduce".

## Published vs generated values

First and last row of each group, from `compare.csv` (all 152 rows are there). "generated" is the exact generator output, shown to 6 decimals; rounded as described above, it equals the published cell in every row.

| panel | group | sample | Excel row | draw | published | generated |
|---|---|---|---|---|---|---|
| Supp. Fig. 1E | Ctrl | Lane_1 | 10 | 0 | 0.6945 | 0.694489 |
| Supp. Fig. 1E | Ctrl | Lane_6 | 15 | 5 | 0.9328 | 0.932765 |
| Supp. Fig. 1E | ITP | Lane_1 | 16 | 6 | 0.8647 | 0.864698 |
| Supp. Fig. 1E | ITP | Lane_6 | 21 | 11 | 0.8502 | 0.850167 |
| Supp. Fig. 1G | Ctrl | Sample_1 | 24 | 0 | 0.5646 | 0.564600 |
| Supp. Fig. 1G | Ctrl | Sample_10 | 33 | 9 | 0.6128 | 0.612822 |
| Supp. Fig. 1G | ITP | Sample_11 | 34 | 10 | 3.3488 | 3.348763 |
| Supp. Fig. 1G | ITP | Sample_20 | 43 | 19 | 2.4494 | 2.449421 |
| Supp. Fig. 1H | Ctrl | Sample_1 | 44 | 0 | 0.6342 | 0.634157 |
| Supp. Fig. 1H | Ctrl | Sample_10 | 53 | 9 | 0.6927 | 0.692712 |
| Supp. Fig. 1H | ITP | Sample_11 | 54 | 10 | 2.6289 | 2.628931 |
| Supp. Fig. 1H | ITP | Sample_20 | 63 | 19 | 1.5769 | 1.576869 |
| Supp. Fig. 1I | Ctrl | Sample_1 | 64 | 0 | 216.5836 | 216.583556 |
| Supp. Fig. 1I | Ctrl | Sample_10 | 73 | 9 | 223.4494 | 223.449414 |
| Supp. Fig. 1I | ITP | Sample_11 | 74 | 10 | 536.1081 | 536.108134 |
| Supp. Fig. 1I | ITP | Sample_20 | 83 | 19 | 417.1573 | 417.157322 |
| Fig. 5G | Ctrl + DMSO | Mouse_1 | 205 | 0 | 137.253 | 137.253013 |
| Fig. 5G | Ctrl + DMSO | Mouse_10 | 214 | 9 | 139.9052 | 139.905208 |
| Fig. 5G | Ctrl + Tasquinimod | Mouse_1 | 215 | 10 | 159.2937 | 159.293677 |
| Fig. 5G | Ctrl + Tasquinimod | Mouse_10 | 224 | 19 | 124.5078 | 124.507776 |
| Fig. 5G | ITP + DMSO | Mouse_1 | 225 | 20 | 181.062 | 181.061978 |
| Fig. 5G | ITP + DMSO | Mouse_10 | 234 | 29 | 243.9784 | 243.978384 |
| Fig. 5G | ITP + Tasquinimod | Mouse_1 | 235 | 30 | 158.8043 | 158.804252 |
| Fig. 5G | ITP + Tasquinimod | Mouse_10 | 244 | 39 | 138.5502 | 138.550178 |
| Fig. 5K | Ctrl + DMSO | Mouse_1 | 331 | 0 | 93 | 93.230011 |
| Fig. 5K | Ctrl + DMSO | Mouse_10 | 340 | 9 | 96 | 95.641099 |
| Fig. 5K | Ctrl + Tasquinimod | Mouse_1 | 341 | 10 | 139 | 138.602045 |
| Fig. 5K | Ctrl + Tasquinimod | Mouse_10 | 350 | 19 | 96 | 96.180215 |
| Fig. 5K | ITP + DMSO | Mouse_1 | 351 | 20 | 147 | 146.897465 |
| Fig. 5K | ITP + DMSO | Mouse_10 | 360 | 29 | 219 | 218.868263 |
| Fig. 5K | ITP + Tasquinimod | Mouse_1 | 361 | 30 | 123 | 122.661606 |
| Fig. 5K | ITP + Tasquinimod | Mouse_10 | 370 | 39 | 102 | 102.488225 |

## Figures 5 and S1 compared with the Source Data

The six panels are vector graphics in the article PDF (Fig. 5) and the Supplementary Information PDF (Supplementary Fig. 1). `extract_figure_points.py` reads every dot, bar top and error-bar end from them, calibrated on each panel's own y-axis tick marks. `make_overlays.py` pairs the dots with the file's values group by group (`figure_comparison.csv`). The tolerance is 0.3 pt on the page; the dots are 1.6–2.3 pt across.

| panel | plotted dots | file values (reproduced) | values with a dot within tolerance | tolerance | largest dot − value | error bar = |
|---|---|---|---|---|---|---|
| Fig. 5G | 40 | 40 (40) | 40 | ±1.04 ng/mL | 0.331 ng/mL | mean ± SD |
| Fig. 5K | 40 | 40 (40) | 40 | ±0.881 s | 0.725 s | mean ± SD |
| Supp. Fig. 1E | 12 | 12 (12) | 12 | ±0.00455 | 0.000041 | mean ± SD |
| Supp. Fig. 1G | 20 | 20 (20) | 20 | ±0.0163 | 0.00845 | mean ± SEM |
| Supp. Fig. 1H | 20 | 20 (20) | 20 | ±0.0134 | 0.00633 | mean ± SEM |
| Supp. Fig. 1I | 20 | 20 (20) | 20 | ±2.58 ng/mL | 1.33 ng/mL | mean ± SEM |

- **All six panels plot the file's values.** Every plotted dot pairs with a Source Data value, and no dot is left over. Each bar top equals the group mean of the file values, to within 0.32 axis units (Fig. 5G: 0.2 ng/mL; Supp. Fig. 1I: 0.32 ng/mL).
- **Error bars.** In Fig. 5G and 5K the error bars equal the group SD of the file values; for example, Fig. 5G ITP + DMSO has a half-length of 25.2 ng/mL against an SD of 25.22 and an SEM of 7.98. The legend says "bars show mean ± SEM". In Supplementary Fig. 1I the error bars equal the SEM (Ctrl 18.1 against SEM 18.04 and SD 57.04), while the legend says "bars show mean ± SD". The full numbers are in `figure_comparison.csv`.

## Figure overlays

The article is licensed CC BY-NC-ND 4.0, which does not allow sharing adapted material, so the published panels with markers drawn on them are not committed. `make_overlays.py` writes them to `sources/overlays_local/` for local viewing. The committed images replot each panel from the Source Data on the figure's own axis limits. Left of each group: the file's values (red: reproduced), mean (diamond), mean ± SD (dashed orange) and ± SEM (solid orange). Right, in grey: the dots, bar top and error bar measured from the PDF.

![Fig. 5: replotted from the Source Data, next to the marks measured from the published Fig. 5G and 5K](overlays/figure_5_replot.png)

Replot of Fig. 5G and 5K of Qi et al. 2026 (CC BY-NC-ND 4.0): Source Data values, with the mark positions measured from the published figure.

![Supplementary Fig. 1: replotted from the Source Data, next to the marks measured from the published panels E, G, H and I](overlays/figure_S1_replot.png)

Replot of Supplementary Fig. 1E, G, H and I of Qi et al. 2026 (CC BY-NC-ND 4.0): Source Data values, with the mark positions measured from the published figure.

## Supporting observations

From `python checks.py` unless stated otherwise:

1. **The stated summary of Supplementary Fig. 1I equals the generator's arguments.** The Results give "mean ± SD: 450.3 ± 70.1 vs 250.1 ± 59.8 ng/mL". Those are the `rnorm()` mean and SD of the two groups. The 20 deposited values have mean ± SD 464.9 ± 72.8 (ITP) and 254.6 ± 57.0 (Ctrl), and the plotted bars sit at those deposited means.
2. **Supplementary Fig. 1E has round summary statistics.** The 6 ratios per group have mean 0.800017 and SD 0.100003 (Ctrl), and 0.790000 and 0.130016 (ITP).
3. **Fig. 5G rounding.** One rounding to 4 decimals reproduces 37 of 40 cells. The other three (rows 209, 222 and 228) are 153.18655, 93.88435 and 190.24705 at 5 decimals and appear in the sheet as 153.1866, 93.8844 and 190.2471. The same two-step rule gives only 70 of 72 cells in Supplementary Fig. 1, where one rounding gives 72 of 72.
4. **Statistical tests, recomputed from the file.** Supp. Fig. 1E: t-test P = 0.88 (panel marked "ns"). 1G: P = 3.2e-08; 1H: P = 0.0007; 1I: P = 1.1e-06 (all marked "*"). Fig. 5G: one-way ANOVA P = 1.3e-06; Tukey P < 0.001 for ITP + DMSO against each of the other three groups, which are the three comparisons marked in the panel. Fig. 5K: Kruskal–Wallis P = 0.00014; Dunn (Bonferroni) P = 0.00014, 0.004 and 0.017 for the same three comparisons. The Fig. 5 legend says "Exact P values are provided in the Source Data file", but the workbook lists no P values for these panels.
5. **Units of the qPCR panels.** Supplementary Fig. 1G and 1H give the unit "fold vs Ctrl", but the control groups' means are 0.8313 and 0.9581, not 1. The legend describes the values as "normalized to GAPDH as 2^-ΔCt".
6. **Peer review.** The Peer Review File (`41467_2026_74774_MOESM3_ESM.pdf`, on the article page https://www.nature.com/articles/s41467-026-74774-7) contains, in the authors' response to the first round (Reviewer #2, Comment 6, which asked for "the numbers of ITP patients, healthy donors, and animals analysed in every figure"), a summary of the Figure 5 sample sizes: "Plasma S100A8/A9, WBC, Hb, tail-bleeding time: n=3 mice/group." The published legend and the Source Data give n = 10 mice per group for these panels. No reviewer comment refers to the values reproduced here, and the authors do not describe any values as simulated.
7. **Supplementary Fig. 1J** (not reproduced): the file gives Spearman P = 1.44e-08; the panel prints 7.38e-08 (the Index sheet notes both).

## Not explained

- **The other panels of the two sheets.** Every numeric group of the workbook was screened, with each panel's groups joined in row order: 71 panel columns, 2,846 values. The groups included Fig. 5H (WBC) and 5J (Hb) of the same mice, Supplementary Fig. 1J, and all other figure sheets. The screen (`rngdetect` 0.6.1 on the CPU, its default ordered, sorted and trend matchers, against the indexed NumPy, Python, R, MATLAB and Stata streams) matched only Supplementary Fig. 1G, 1H, 1I and Fig. 5G; its outputs are in `screen/`. Panels 1E (standardised draws) and 5K (whole numbers) are outside what the screen's default matchers test, and were found by fitting the seed-123 stream directly. No generator recipe was found for Fig. 5H, 5J or Supplementary Fig. 1J.
- **The Fig. 5G rounding.** Why three halves are rounded up is not known; a 5-decimal intermediate copy would produce it.

## Open checks

- Whether the first submission included Fig. 5G and 5K with n = 3 mice per group, and when the 10-per-group Source Data were added. The Peer Review File has the rebuttals but not the earlier figures or data.
- The screen ran without the GPU passes (`--deep`), so order-free matches in the remaining panels were not tested.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-24).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- R's default `rnorm()` ("Inversion") uses two 32-bit Mersenne-Twister outputs per normal; "draw k" counts normals.
- Fig. 5K is `floor(x + 0.5)`. It equals R's `round()` here, because no generated value is an exact half.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2026_74774_MOESM4_ESM.xlsx [Supplementary Fig.1] | — (R's generator) | R: `set.seed(123)`, then `rnorm(10, 250.1, 59.8)` | 0–9 | 10 of 10 |
| F1B2 | 41467_2026_74774_MOESM4_ESM.xlsx [Supplementary Fig.1] | — (R's generator) | R: `set.seed(123)`, then `rnorm(20, 450.3, 70.1)` | 10–19 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `source_data.csv` | sheets `Supplementary Fig.1` and `Fig5` of the Source Data workbook, every row, with sheet name and Excel row |
| `replay.py` | regenerates the 152 cells with NumPy and compares each one; writes `compare.csv` |
| `replay.R` | the same in base R |
| `compare.csv` | published, exact generated value and difference for each of the 152 cells |
| `checks.py` | recomputed summaries, rounding, tests and figure-comparison numbers |
| `extract_figure_points.py` | reads dots, bars and error bars from the vector figures; writes `figure_points.csv` |
| `figure_points.csv` | every plotted mark of the six panels, in PDF points and axis units |
| `make_overlays.py` | pairs dots with file values; writes `figure_comparison.csv` and the replots |
| `figure_comparison.csv` | per-panel agreement between the figure and the Source Data |
| `overlays/` | replots of Fig. 5G/5K and Supplementary Fig. 1E/G/H/I from the Source Data |
| `screen/` | every numeric panel of the workbook as columns (`part_*.csv`, groups joined in row order) and the `rngdetect screen` output for each |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python extract_figure_points.py   # needs the two PDFs in sources/
python make_overlays.py           # needs the two PDFs in sources/
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This work was supported by the National Natural Science Foundation of China (grants 82230005, 82200133, 82570174 and 82200137), the Elite Talent Reserve Program of the First Affiliated Hospital of Soochow University and Jiangsu Province of China (BE2021645), the Translational Research Grant of NCRCH (2021ZKMA01 and 2021ZKQA01), the Priority Academic Program Development of Jiangsu Higher Education Institutions (PAPD), and Beijing Bethune Charitable Foundation (XYZL-022, 2024-YJ-156- J-071)."
