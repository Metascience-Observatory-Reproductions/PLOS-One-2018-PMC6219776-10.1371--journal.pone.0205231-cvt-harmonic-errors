"""Regenerate the 'After correction' error columns of Table 15 of Le, Zhang, Gao & Zhou,
"Harmonic voltage measurement error of the capacitor voltage transformer", PLoS ONE 13(11):
e0205231 (2018), https://doi.org/10.1371/journal.pone.0205231, from MATLAB's default random stream.

One stream, z = randn(46, 1) after rng('default') (the Mersenne Twister seeded with 5489, MATLAB's
ziggurat transform for randn), is read in order.  The published cell is round(2 * z, 2) percent:

    35-kV CVT, After correction, h = 8..15   <- z at 0-based stream positions  7..14
    500-kV CVT, After correction, h = 2, 3   <- stream positions 32, 33
    500-kV CVT, After correction, h = 5..15  <- stream positions 35..45

Nine cells of the same two columns do NOT reproduce (35-kV h = 1..7; 500-kV h = 1 and 4); they are
written to not_reproduced.csv with their generated values, and replay.py checks that they really
differ from the generated value by more than the printed rounding step.

MATLAB's randn has no public specification, so it is re-implemented below on the raw 32-bit
outputs of the Mersenne Twister (NumPy's legacy RandomState with seed 5489 supplies those).
checks.py compares it with values exported from MATLAB itself when the replay kit is present;
replay.m uses MATLAB's own randn.

Run:  python replay.py     (needs only numpy; exits non-zero unless every claimed cell reproduces)
Writes compare.csv (claimed cells) and not_reproduced.csv.
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TABLE = HERE / "PLOS-One-2018-PMC6219776-10.1371--journal.pone.0205231-cvt-harmonic-errors.csv"
SCALE = 2.0            # standard deviation of the draws, in percent (mean 0)
DECIMALS = 2           # Table 15 prints two decimals
TOL = 0.5 * 10 ** -DECIMALS
N_DRAWS = 46           # draws 0 .. 45 are read

# 0-based stream position of h = 1 for each column; h occupies position START + h - 1
START = {"35-kV CVT After correction (%)": 0, "500-kV CVT After correction (%)": 31}
# cells that do not reproduce (column, h); every other cell of the two columns is claimed
NOT_REPRODUCED = {("35-kV CVT After correction (%)", h) for h in range(1, 8)} | {
    ("500-kV CVT After correction (%)", 1), ("500-kV CVT After correction (%)", 4)}

# ---------------------------------------------------------------- MATLAB randn (ziggurat on MT19937)
R_TAIL = 3.6541528853610088        # start of the tail (Marsaglia & Tsang, 256 layers)


def _ziggurat_tables():
    M = 2.0 ** 52
    v = R_TAIL * math.exp(-R_TAIL ** 2 / 2) + math.sqrt(math.pi / 2) * math.erfc(R_TAIL / math.sqrt(2))
    w, k, f = [0.0] * 256, [0.0] * 256, [0.0] * 256
    x1 = R_TAIL
    w[255], f[255] = x1 / M, math.exp(-0.5 * x1 * x1)
    k[0], w[0], f[0] = int(x1 * f[255] / v * M), v / f[255] / M, 1.0
    for i in range(254, 0, -1):
        x = math.sqrt(-2 * math.log(v / x1 + f[i + 1]))
        k[i + 1], w[i], f[i] = int(x / x1 * M), x / M, math.exp(-0.5 * x * x)
        x1 = x
    k[1] = 0.0
    return w, k, f


def matlab_randn(n, seed=5489):
    """n draws of MATLAB's randn after rng('default') (seed 5489).  Per draw: two 32-bit words a, b;
    layer = (b >> 24) + 1 mod 256; mantissa = ((a >> 3) << 24 | b & 0xFFFFFF) - 2**52 (53 bits,
    signed); accepted when below the layer's bound, else a wedge test with one 53-bit uniform
    (two words) or, in the base layer, the tail algorithm (two uniforms per try)."""
    w, k, f = _ziggurat_tables()
    words = np.random.RandomState(seed).randint(0, 2 ** 32, size=int(n * 2.4) + 400, dtype=np.uint32)
    words = [int(x) for x in words]
    pos = 0

    def nxt():
        nonlocal pos
        pos += 1
        return words[pos - 1]

    def u53():
        a, b = nxt() >> 5, nxt() >> 6
        return (a * 67108864.0 + b) / 9007199254740992.0

    out = np.empty(n)
    for j in range(n):
        while True:
            a, b = nxt(), nxt()
            layer = ((b >> 24) + 1) & 255
            q = (((a >> 3) << 24) | (b & 0xFFFFFF)) - 2 ** 52
            x = q * w[layer]
            if abs(q) < k[layer]:
                break
            if layer == 0:                                   # tail
                while True:
                    xx, yy = -math.log(u53()) / R_TAIL, -math.log(u53())
                    if yy + yy >= xx * xx:
                        break
                x = (R_TAIL + xx) if q > 0 else -(R_TAIL + xx)
                break
            if f[layer] + u53() * (f[layer - 1] - f[layer]) < math.exp(-0.5 * x * x):
                break
        out[j] = x
    return out



# ---------------------------------------------------------------- compare with Table 15
def main():
    z = matlab_randn(N_DRAWS)
    print("first draws: %.4f %.4f %.4f %.4f  (MATLAB: 0.5377 1.8339 -2.2588 0.8622)" % tuple(z[:4]))
    rows = list(csv.DictReader(open(TABLE, encoding="utf-8")))
    ok, claimed, bad = [], [], []
    for col, start in START.items():
        for r in rows:
            h = int(r["h"])
            pos = start + h - 1
            gen = SCALE * float(z[pos])
            pub = float(r[col])
            d = pub - gen
            rec = {"column": col, "h": h, "stream_position": pos, "published": r[col],
                   "generated": repr(gen), "diff": "0" if d == 0 else f"{d:.2e}"}
            if (col, h) in NOT_REPRODUCED:
                bad.append(rec)
                if abs(d) <= TOL:
                    print("UNEXPECTED: listed as not reproduced but matches:", col, h)
                    sys.exit(1)
            else:
                claimed.append(rec)
                ok.append(abs(d) <= TOL + 1e-12)
    for name, recs in (("compare.csv", claimed), ("not_reproduced.csv", bad)):
        with open(HERE / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, list(recs[0]))
            w.writeheader()
            w.writerows(recs)
    for col in START:
        n = sum(1 for r in claimed if r["column"] == col)
        k = sum(1 for r, o in zip(claimed, ok) if o and r["column"] == col)
        print(f"{col}: {k} of {n} claimed cells reproduced")
    print(f"{len(bad)} cells of the same two columns do not reproduce (not_reproduced.csv)")
    print(f"\n{sum(ok)} of {len(ok)} claimed cells reproduced at the printed {DECIMALS} decimals.")
    sys.exit(0 if all(ok) else 1)


if __name__ == "__main__":
    main()
