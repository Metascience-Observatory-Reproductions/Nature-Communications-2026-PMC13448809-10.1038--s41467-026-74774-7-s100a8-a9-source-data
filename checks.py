"""Consistency checks on the Source Data cells that need no generator.

Reads source_data.csv (sheets "Supplementary Fig.1" and "Fig5" of 41467_2026_74774_MOESM4_ESM.xlsx),
compare.csv (written by replay.py) and figure_comparison.csv (written by make_overlays.py).

Run:  python checks.py
"""

import csv
import re
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "source_data.csv", encoding="utf-8")))


def panel(sheet, p):
    groups = {}
    for r in rows:
        if r["Sheet"] == sheet and r["Panel"] == p:
            groups.setdefault(r["Group/Condition"], []).append(r["Raw_Value"])
    return groups


def numeric(groups):
    return {g: np.array([float(v) for v in vs]) for g, vs in groups.items()}


def summary(v):
    return v.mean(), v.std(ddof=1), v.std(ddof=1) / sqrt(len(v))


n_obs = 0


def obs(text):
    global n_obs
    n_obs += 1
    print(f"\n{n_obs}. {text}")


S1, F5 = "Supplementary Fig.1", "Fig5"

# 1. Supplementary Fig. 1I: the summary the Results give vs the deposited values -----------
I = numeric(panel(S1, "I"))
obs("Supplementary Fig. 1I. The Results state 'mean ± SD: 450.3 ± 70.1 vs 250.1 ± 59.8 ng/mL'. "
    "Those are the mean and SD arguments of the generator (rnorm(10, 450.3, 70.1), rnorm(10, 250.1, 59.8)). "
    "The 20 deposited values give:")
for g, text in (("ITP", "450.3 ± 70.1"), ("Ctrl", "250.1 ± 59.8")):
    m, s, e = summary(I[g])
    print(f"   {g:4s}: mean {m:.1f}, SD {s:.1f} (SEM {e:.1f}), n={len(I[g])}; stated {text}")

# 2. Supplementary Fig. 1E: group mean and SD are round numbers ----------------------------
E = numeric(panel(S1, "E"))
obs("Supplementary Fig. 1E (TLR4/β-actin ratio): each group of 6 deposited values has a mean and SD equal, up to the 4-decimal rounding of the cells, to 0.80 ± 0.10 (Ctrl) and 0.79 ± 0.13 (ITP):")
for g, v in E.items():
    m, s, _ = summary(v)
    print(f"   {g:4s}: mean {m:.6f}, SD {s:.6f}")
print("   replay.py reproduces them as draws 0-5 and 6-11 standardised to mean 0, SD 1, then "
      "0.80 + 0.10 z and 0.79 + 0.13 z.")

# 3. Fig. 5G: one rounding vs two ----------------------------------------------------------
cmp = [r for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))]
g5 = [r for r in cmp if r["sheet"] == F5 and r["panel"] == "G"]
one = sum(round(float(r["generated"]), 4) == float(r["published"]) for r in g5)
odd = [r for r in g5 if round(float(r["generated"]), 4) != float(r["published"])]
obs(f"Fig. 5G: rounding the generated values once to 4 decimals gives {one} of {len(g5)} cells. "
    f"The other {len(odd)} end in 5 when rounded to 5 decimals, and the sheet holds them rounded up from there:")
for r in odd:
    print(f"   row {r['excel_row']}: generated {float(r['generated']):.7f}, "
          f"5 decimals {round(float(r['generated']), 5):.5f}, published {r['published']}")
print("   Rounding to 5 decimals first, then to 4 with halves up, gives all 40 (replay.py).")
s1 = [r for r in cmp if r["sheet"] == S1]
two = sum(((round(float(r["generated"]) * 1e5) + 5) // 10) / 1e4 == float(r["published"]) for r in s1)
print(f"   The same two-step rule applied to the 72 Supplementary Fig. 1 cells gives {two} of 72; "
      "one rounding gives 72 of 72.")

# 4. Fig. 5K: integer bleeding times --------------------------------------------------------
K = numeric(panel(F5, "K"))
obs("Fig. 5K (tail bleeding time, s): all 40 deposited values are whole seconds; group summaries:")
for g, v in K.items():
    m, s, e = summary(v)
    print(f"   {g:19s}: mean {m:.1f}, SD {s:.2f}, SEM {e:.2f}, min {v.min():.0f}, max {v.max():.0f}")

# 5. The figures' statistical tests, recomputed from the deposited values -------------------
obs("Statistical tests named in the legends, recomputed from the deposited values:")
for p in ("E", "G", "H", "I"):
    d = numeric(panel(S1, p))
    t = stats.ttest_ind(d["ITP"], d["Ctrl"])
    print(f"   Supplementary Fig. 1{p}: two-sided unpaired t-test ITP vs Ctrl, t = {t.statistic:.2f}, "
          f"P = {t.pvalue:.2g}")
G = numeric(panel(F5, "G"))
names = list(G)
f = stats.f_oneway(*G.values())
print(f"   Fig. 5G: one-way ANOVA F = {f.statistic:.2f}, P = {f.pvalue:.2g}; Tukey HSD:")
tk = stats.tukey_hsd(*G.values())
for i, j in combinations(range(4), 2):
    print(f"      {names[i]} vs {names[j]}: P = {tk.pvalue[i, j]:.2g}")
kw = stats.kruskal(*K.values())
print(f"   Fig. 5K: Kruskal-Wallis H = {kw.statistic:.2f}, P = {kw.pvalue:.2g}; Dunn's test "
      "(Bonferroni-adjusted for 6 comparisons):")
allv = np.concatenate(list(K.values()))
ranks = stats.rankdata(allv)
n_tot = len(allv)
_, counts = np.unique(allv, return_counts=True)
tie = 1 - (counts**3 - counts).sum() / (n_tot**3 - n_tot)
mean_rank, start = {}, 0
for g, v in K.items():
    mean_rank[g] = ranks[start:start + len(v)].mean()
    start += len(v)
kn = list(K)
for i, j in combinations(range(4), 2):
    se = sqrt(tie * n_tot * (n_tot + 1) / 12 * (1 / len(K[kn[i]]) + 1 / len(K[kn[j]])))
    z = (mean_rank[kn[i]] - mean_rank[kn[j]]) / se
    p = min(1.0, 2 * stats.norm.sf(abs(z)) * 6)
    print(f"      {kn[i]} vs {kn[j]}: P = {p:.2g}")
print("   The Source Data workbook lists no P values for these panels, although the Fig. 5 legend says "
      "'Exact P values are provided in the Source Data file'.")

# 6. Supplementary Fig. 1J (not reproduced): the correlation the panel prints ----------------
J = [r["Raw_Value"] for r in rows if r["Sheet"] == S1 and r["Panel"] == "J"]
x = np.array([float(re.search(r"x=(-?[\d.]+)", s).group(1)) for s in J])
y = np.array([float(re.search(r"y=(-?[\d.]+)", s).group(1)) for s in J])
rho = stats.spearmanr(x, y)
obs(f"Supplementary Fig. 1J (48 x, y pairs; no generator match found): Spearman r = {rho.statistic:.3f}, "
    f"P = {rho.pvalue:.3g}. The panel prints 'Spearman r = -0.71, p = 7.38e-08'; the workbook's Index "
    "sheet notes both P values.")

# 7. qPCR panels: 'fold vs Ctrl' units and the control group means ---------------------------
obs("Supplementary Fig. 1G/H: the sheet gives the unit 'fold vs Ctrl'; the control groups' means are:")
for p in ("G", "H"):
    d = numeric(panel(S1, p))
    print(f"   1{p} Ctrl mean {d['Ctrl'].mean():.4f}, ITP mean {d['ITP'].mean():.4f}")

# 8. Figure comparison (make_overlays.py) ---------------------------------------------------
fc = HERE / "figure_comparison.csv"
if fc.exists():
    obs("Published panels compared with the Source Data (figure_comparison.csv; vector marks read "
        "from the PDFs by extract_figure_points.py):")
    for r in csv.DictReader(open(fc, encoding="utf-8")):
        print(f"   {r['panel']}: {r['file_values_with_dot']} of {r['file_values']} file values have a "
              f"plotted dot within ±{r['tolerance']} ({r['unit']}), {r['dots_without_file_value']} dots "
              f"unpaired; max |dot - value| {r['max_abs_dot_diff']}; bar tops = group means within "
              f"{r['max_abs_bar_diff']}; error bars match {r['error_bar_matches']}")
