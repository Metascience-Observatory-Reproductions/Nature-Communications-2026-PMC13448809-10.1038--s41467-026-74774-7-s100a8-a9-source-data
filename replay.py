"""Regenerate 152 Source Data cells of Qi et al., Nature Communications 17:7941 (2026), with NumPy only.

Paper: "Neutrophil-derived S100A8/A9 impairs megakaryocyte maturation in immune thrombocytopenia".
https://doi.org/10.1038/s41467-026-74774-7

Published values: source_data.csv, a transcription of sheets "Supplementary Fig.1" and "Fig5" of
the Source Data file 41467_2026_74774_MOESM4_ESM.xlsx (column Raw_Value).

The recipe, in R (R's default generator: Mersenne-Twister, normals by inversion). Every panel
starts again from set.seed(123) and takes its groups from one stream, in the sheet's row order:

  Supplementary Fig. 1E  z <- rnorm(12); each group of 6 standardised to its own mean 0, SD 1,
                         then Ctrl = 0.80 + 0.10 * z, ITP = 0.79 + 0.13 * z     (4 decimals)
  Supplementary Fig. 1G  Ctrl = rnorm(10, 0.80, 0.42); ITP = rnorm(10, 2.70, 0.53)   (4 decimals)
  Supplementary Fig. 1H  Ctrl = rnorm(10, 0.92, 0.51); ITP = rnorm(10, 1.87, 0.62)   (4 decimals)
  Supplementary Fig. 1I  Ctrl = rnorm(10, 250.1, 59.8); ITP = rnorm(10, 450.3, 70.1) (4 decimals)
  Fig. 5G                rnorm(10, 150.2, 23.1), rnorm(10, 134.2, 20.5), rnorm(10, 210, 27.1),
                         rnorm(10, 148.1, 25.1); rounded to 5 decimals, then to 4 (halves up)
  Fig. 5K                round(rnorm(10, 105, 21)), round(rnorm(10, 108, 25)),
                         round(rnorm(10, 180, 31)), round(rnorm(10, 112, 25))       (integers)

R's generator is implemented below from its documented algorithm (set.seed scrambling, Mersenne
Twister, two 32-bit uniforms per normal, Wichura's AS241 inverse normal). `Rscript replay.R` does
the same with R itself.

A cell counts as reproduced only when the generated value, rounded as stated, equals the
published value exactly.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm(rs, n, mean=0.0, sd=1.0):
    """R's rnorm(n, mean, sd) with the default 'Inversion' method: two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = mean + sd * qnorm(u / big)
    return out


# ---------------------------------------------------------------- rounding rules ----------
def round4(x):
    """round(x, 4): R's round() and Python's round() agree on every cell here."""
    return round(float(x), 4)


def round5_then_4(x):
    """Round to 5 decimals, then round that 5-decimal number to 4 decimals with halves up."""
    n5 = round(float(x) * 1e5)            # integer count of 1e-5 units (all values positive)
    return ((n5 + 5) // 10) / 1e4


def round0(x):
    return float(np.floor(float(x) + 0.5))


# ---------------------------------------------------------------- the recipe ---------------
def standardised(z):
    """(z - mean(z)) / sd(z), with R's sd() (denominator n - 1)."""
    return (z - z.mean()) / z.std(ddof=1)


# (sheet, panel, [(group, mean, sd), ...], kind, rounding); groups in the sheet's row order
PANELS = [
    ("Supplementary Fig.1", "E", [("Ctrl", 0.80, 0.10), ("ITP", 0.79, 0.13)], "standardised6", round4),
    ("Supplementary Fig.1", "G", [("Ctrl", 0.80, 0.42), ("ITP", 2.70, 0.53)], "rnorm10", round4),
    ("Supplementary Fig.1", "H", [("Ctrl", 0.92, 0.51), ("ITP", 1.87, 0.62)], "rnorm10", round4),
    ("Supplementary Fig.1", "I", [("Ctrl", 250.1, 59.8), ("ITP", 450.3, 70.1)], "rnorm10", round4),
    ("Fig5", "G", [("Ctrl + DMSO", 150.2, 23.1), ("Ctrl + Tasquinimod", 134.2, 20.5),
                   ("ITP + DMSO", 210, 27.1), ("ITP + Tasquinimod", 148.1, 25.1)], "rnorm10", round5_then_4),
    ("Fig5", "K", [("Ctrl + DMSO", 105, 21), ("Ctrl + Tasquinimod", 108, 25),
                   ("ITP + DMSO", 180, 31), ("ITP + Tasquinimod", 112, 25)], "rnorm10", round0),
]

generated = {}     # (sheet, panel, group) -> list of (draw, exact value, rounding)
for sheet, panel, groups, kind, rounding in PANELS:
    rs = r_set_seed(123)
    draw = 0
    for group, mean, sd in groups:
        if kind == "standardised6":
            z = rnorm(rs, 6)
            values = mean + sd * standardised(z)
            n = 6
        else:
            values = rnorm(rs, 10, mean, sd)
            n = 10
        generated[(sheet, panel, group)] = [(draw + k, float(v), rounding) for k, v in enumerate(values)]
        draw += n


# ---------------------------------------------------------------- compare -----------------
rows = list(csv.DictReader(open(HERE / "source_data.csv", encoding="utf-8")))
out, tally = [], {}
seen = {}
for r in rows:
    key = (r["Sheet"], r["Panel"], r["Group/Condition"])
    if key not in generated:
        continue
    k = seen.get(key, 0)
    seen[key] = k + 1
    draw, gen, rounding = generated[key][k]
    pub = float(r["Raw_Value"])
    ok = rounding(gen) == pub
    t = tally.setdefault((r["Sheet"], r["Panel"]), [0, 0])
    t[0] += ok
    t[1] += 1
    d = pub - gen
    out.append({"sheet": r["Sheet"], "excel_row": r["Excel_row"], "panel": r["Panel"],
                "group": r["Group/Condition"], "sample": r["Sample_ID_or_Donor"], "draw": draw,
                "published": r["Raw_Value"], "generated": repr(gen),
                "diff": "0" if d == 0 else f"{d:.2e}"})
    if not ok:
        print(f"MISMATCH {r['Sheet']} row {r['Excel_row']}: published {pub}, generated {gen!r}")

assert all(seen[k] == len(v) for k, v in generated.items()), "group sizes differ from the sheet"

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

names = {"Supplementary Fig.1": "Supplementary Fig. 1", "Fig5": "Fig. 5"}
for (sheet, panel), (ok, n) in tally.items():
    print(f"{names[sheet]}{panel}: {ok} of {n} cells reproduced")
ok = sum(t[0] for t in tally.values())
n = sum(t[1] for t in tally.values())
print(f"\n{ok} of {n} Source Data cells reproduced by R set.seed(123); rnorm() (NumPy port).")
sys.exit(0 if ok == n else 1)
