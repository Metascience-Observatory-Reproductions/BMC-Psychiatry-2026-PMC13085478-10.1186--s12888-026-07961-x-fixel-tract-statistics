"""Regenerate the t, p and Cohen's d values of Supplementary Tables S2-S4 of PMC13085478 that
equal R's set.seed(2025); rnorm() output.

Paper: Zhou, Yang et al., "Structural network alterations in adolescent major depression and
bipolar disorder: a graph-theoretical and fixel-based analysis", BMC Psychiatry 26:322 (2026).
https://doi.org/10.1186/s12888-026-07961-x

The three tables (12888_2026_7961_MOESM3/4/5_ESM.docx) are transcribed in
PMC13085478-fba-tables-S2-S4.csv. This script regenerates, with NumPy only:

    set.seed(2025)
    z <- rnorm(200)                 # draws 0-199
    t <- sign * 0.7 * z[draw]       # one draw per table cell, listed in DRAWS below
    p <- 2 * pt(-abs(t), df = 58)   # two-sided p value
    d <- 2 * t / sqrt(58)           # Cohen's d
    all three printed to 3 decimals

DRAWS was read off the published values (it is not predicted); checks.py shows that the draws
it uses run in increasing order through the three tables, apart from repeated rows and draws
78-80 in Table S4 FDC.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R` gives the
same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC13085478-fba-tables-S2-S4.csv"
SEED, N_DRAWS, SCALE, DF = 2025, 200, 0.7, 58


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


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


def p_two_sided(t, df):
    """2 * pt(-|t|, df) for an even df: the closed-form Student t series (exact, no SciPy)."""
    theta = math.atan(abs(t) / math.sqrt(df))
    c2 = math.cos(theta) ** 2
    term, total = 1.0, 1.0
    for k in range(1, df // 2):
        term *= c2 * (2 * k - 1) / (2 * k)
        total += term
    return 1.0 - math.sin(theta) * total


# ---------------------------------------------------------------- the recipe ---------------
z = rnorm_std(r_set_seed(SEED), N_DRAWS)        # set.seed(2025); z <- rnorm(200)

TRACTS = ["AF", "ATR", "CA", "CC", "CG", "FPT", "FX", "ICP", "IFO", "ILF", "MLF", "OR", "POPT",
          "SCP", "SLF_I", "SLF_II", "SLF_III", "UF"]
# For each table and measure, the draw (0-based) whose 0.7 * z is the tract's t, in the tables'
# row order AF ... UF, with the sign applied ("-0" = minus 0.7 * z[0]). "" = not reproduced.
DRAWS = {
    ("S2", "FD"):  ["", "", "", "", "-0", "-1", "+2", "-3", "", "+5", "", "+6", "+7", "+8", "", "+9", "", "+11"],
    ("S2", "FC"):  ["", "-14", "", "", "+16", "", "+18", "", "", "", "", "", "", "", "-21", "", "", ""],
    ("S2", "FDC"): ["", "+25", "", "", "-75", "+76", "-77", "", "", "", "", "", "", "", "", "+87", "+88", "-89"],
    ("S3", "FD"):  ["+90", "+91", "+93", "+94", "+95", "+98", "+99", "+100", "+101", "+102", "+103", "+105",
                    "+106", "+107", "+108", "+109", "", "+111"],
    ("S3", "FC"):  ["", "", "", "", "+117", "+118", "", "+119", "+120", "+121", "", "+123", "+124", "+125",
                    "+126", "+127", "+129", "+130"],
    ("S3", "FDC"): ["+131", "+132", "+133", "+134", "+135", "+136", "+137", "+138", "+139", "+140", "+131",
                    "+142", "+143", "+144", "+145", "+146", "+147", "+148"],
    ("S4", "FD"):  ["", "", "", "", "", "", "", "-179", "+180", "+181", "", "", "", "-185", "+186", "+187", "", ""],
    ("S4", "FC"):  ["+149", "-150", "-151", "-152", "-153", "-154", "", "+155", "+156", "+157", "+158", "+159",
                    "+160", "+169", "", "+171", "+172", "+173"],
    ("S4", "FDC"): ["+190", "+191", "+192", "+193", "+194", "+195", "+196", "+197", "+198", "+199", "+190",
                    "+191", "+192", "+193", "+194", "-78", "-79", "-80"],
}
# Derived cells (p, d) of reproduced t rows that do NOT follow 2 * pt(-|t|, 58) or 2t / sqrt(58);
# all six rows are in Table S2. They are compared and listed in compare.csv, but not claimed.
NOT_CLAIMED = {("S2", "FD", "FPT", "p"), ("S2", "FD", "FX", "p"), ("S2", "FD", "ILF", "p"),
               ("S2", "FD", "ILF", "Cohen’s d"), ("S2", "FC", "CG", "Cohen’s d"),
               ("S2", "FDC", "FPT", "p"), ("S2", "FDC", "FPT", "Cohen’s d"), ("S2", "FDC", "FX", "Cohen’s d")}

# ---------------------------------------------------------------- compare -----------------
rows = {(r["table"], r["Tracts"]): r for r in csv.DictReader(open(DATA, encoding="utf-8"))}
out = []
tally = {}          # (table, statistic) -> [reproduced, claimed]
for (tab, meas), draws in DRAWS.items():
    assert len(draws) == 18
    for tract, code in zip(TRACTS, draws):
        if not code:
            continue
        k = int(code[1:])
        t = (-1.0 if code[0] == "-" else 1.0) * SCALE * float(z[k])
        gen = {"t": t, "p": p_two_sided(t, DF), "Cohen’s d": 2.0 * t / math.sqrt(DF)}
        for stat in ("t", "p", "Cohen’s d"):
            text = rows[(tab, tract)][f"{meas} {stat}"]
            pub, g = float(text), gen[stat]
            dec = len(text.split(".")[1])
            ok = abs(pub - g) <= 0.5 * 10.0 ** -dec + 1e-12     # g rounds to the printed digits
            claimed = (tab, meas, tract, stat) not in NOT_CLAIMED
            c = tally.setdefault((tab, stat), [0, 0])
            c[0] += ok and claimed
            c[1] += claimed
            if claimed and not ok:
                print(f"MISMATCH {tab} {tract} {meas} {stat}: published {text}, generated {g!r}")
            dd = pub - g
            out.append({"table": tab, "Tracts": tract, "measure": meas, "statistic": stat,
                        "draw": k, "sign": code[0], "published": text, "generated": repr(g),
                        "diff": "0" if dd == 0 else f"{dd:.2e}", "claimed": int(claimed)})

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)

# all 200 draws, and the cells that hold each one (read by checks.py)
used = {}
for (tab, meas), draws in DRAWS.items():
    for tract, code in zip(TRACTS, draws):
        if code:
            used.setdefault(int(code[1:]), []).append(f"{tab} {meas} {tract} ({code[0]})")
with open(HERE / "draws.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["draw", "z", "0.7z", "cells"])
    for k in range(N_DRAWS):
        w.writerow([k, repr(float(z[k])), f"{SCALE * float(z[k]):.4f}", "; ".join(used.get(k, []))])

print(f"R set.seed({SEED}); rnorm(); t = 0.7 z, p = 2 pt(-|t|, {DF}), d = 2 t / sqrt({DF})")
for tab in ("S2", "S3", "S4"):
    parts = [f"{stat} {tally[(tab, stat)][0]} of {tally[(tab, stat)][1]}" for stat in ("t", "p", "Cohen’s d")]
    print(f"Table {tab}: " + ", ".join(parts))
n_t = sum(v[1] for (tab, s), v in tally.items() if s == "t")
print(f"{len(NOT_CLAIMED)} p / d cells of reproduced rows do not follow from t (listed in compare.csv, claimed = 0)")
ok = sum(v[0] for v in tally.values())
n = sum(v[1] for v in tally.values())
print(f"\n{ok} of {n} claimed values reproduced ({n_t} t values and {n - n_t} p and Cohen's d values).")
sys.exit(0 if ok == n else 1)
