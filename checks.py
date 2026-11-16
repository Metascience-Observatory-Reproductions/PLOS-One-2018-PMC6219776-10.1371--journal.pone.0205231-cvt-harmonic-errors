"""Consistency checks for the Table 15 reproduction; they need no generator except check 2, which
uses replay.py's re-implementation of MATLAB's randn.  Run:  python checks.py"""

import csv
import glob
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np

from replay import TABLE, matlab_randn

HERE = Path(__file__).resolve().parent


def read(path):
    rows = list(csv.reader(open(path, encoding="utf-8")))
    return rows[0], [[float(x) for x in r] for r in rows[1:]]


def rank(a):
    r = np.empty(len(a))
    r[np.argsort(a, kind="stable")] = np.arange(len(a))
    return r


hdr, T15 = read(TABLE)
T15 = np.array(T15)
h = T15[:, 0].astype(int)
b35, a35, b500, a500 = T15[:, 1], T15[:, 2], T15[:, 3], T15[:, 4]
z = matlab_randn(62)
g35, g500 = 2 * z[0:15], 2 * z[31:46]

print("1. Table 15, 35-kV 'Before correction' equals Table 10 (two decimals), h = 2..15")
_, T10 = read(HERE / "table10.csv")
t10 = {int(r[0]): r[1] for r in T10}
def r2(x):
    return float(Decimal(repr(x)).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP))


same = [r2(t10[k]) == b35[k - 1] for k in range(2, 16)]
print(f"   {sum(same)} of {len(same)} rows equal (h = 1 is not in Table 10); Table 10 lists orders 2..{max(t10)}")

print("2. The randn re-implementation against values exported from MATLAB")
kit = glob.glob(str(HERE / "rngdetect_replay_kit" / "**" / "matlab_matlab_normal_seed0_32-45.txt"), recursive=True)
if kit:
    ex = np.loadtxt(kit[0])
    print(f"   {len(ex)} draws exported from MATLAB (stream positions 32..45): "
          f"largest difference to this repo's randn {np.max(np.abs(ex - z[32:46])):.1e}")
else:
    print("   (replay kit not present; skipped)  documented first draws 0.5377 1.8339 -2.2588 0.8622:",
          np.round(z[:4], 4))

print("3. The nine 'After correction' cells that do not reproduce (published - generated, percent)")
for name, pub, gen, idx in (("35-kV", a35, g35, range(0, 7)), ("500-kV", a500, g500, (0, 3))):
    for i in idx:
        d = pub[i] - gen[i]
        extra = ""
        for s in (1, 2):
            if round(gen[i] + s, 2) == pub[i]:
                extra = f"  = round(generated + {s}, 2)"
        print(f"   {name} h={h[i]:2d}: published {pub[i]:6.2f}  generated {gen[i]:8.4f}  diff {d:+.4f}{extra}")

print("4. Spread of the 'After correction' columns (all 15 published cells; sample SD, mean)")
for name, a in (("35-kV", a35), ("500-kV", a500)):
    print(f"   {name}: mean {a.mean():+.3f}, SD {a.std(ddof=1):.3f}")
print(f"   generated 2*z, positions 0..14: SD {g35.std(ddof=1):.3f}; positions 31..45: SD {g500.std(ddof=1):.3f}")
for name, b, a in (("35-kV", b35, a35), ("500-kV", b500, a500)):
    r = np.corrcoef(rank(np.abs(b)), rank(np.abs(a)))[0, 1]
    print(f"   {name}: rank correlation of |Before| and |After| over h = 1..15: {r:+.2f}; "
          f"|Before| ranges {np.abs(b).min():.2f}..{np.abs(b).max():.2f}, |After| ranges {np.abs(a).min():.2f}..{np.abs(a).max():.2f}")

print("5. Stream bookkeeping")
print("   35-kV h=1..15 occupy positions 0..14; 500-kV h=1..15 occupy positions 31..45; positions 15..30 "
      f"({31 - 15} draws) are not visible in Table 15.")
print(f"   Harmonic orders 1..{max(t10)} number {max(t10)}; 31 = the offset of the second block.")

print("6. Table 13 against itself and against Table 15 (500-kV 'After correction')")
_, T13 = read(HERE / "table13.csv")
T13 = np.array(T13)
h13 = T13[:, 0].astype(int)
uf, u2, k, u1, err = T13[:, 1], T13[:, 2], T13[:, 3], T13[:, 4], T13[:, 5]
calc = (u1 / uf - 1) * 100
gen13 = np.array([2 * z[30 + int(x)] for x in h13])
u1_gen = uf * (1 + gen13 / 100)
u1_pub = uf * (1 + a500[h13 - 1] / 100)
print("   h  printed Error  Ucvt1/Ufilter-1  Table15 500-kV After  generated 2*z   Ucvt1 printed  Ufilter*(1+generated)  Ufilter*(1+Table15)")
for i, x in enumerate(h13):
    print(f"   {x:2d} {err[i]:+10.2f} {calc[i]:+16.4f} {a500[x - 1]:+20.2f} {gen13[i]:+14.4f} {u1[i]:14.3f} {u1_gen[i]:21.3f} {u1_pub[i]:20.3f}")
eq = [int(x) for i, x in enumerate(h13) if err[i] == a500[x - 1]]
ne = [int(x) for i, x in enumerate(h13) if err[i] != a500[x - 1]]
print(f"   printed Table 13 Error equals Table 15 500-kV 'After correction' at h = {eq}; differs at h = {ne}")
mism = [int(x) for i, x in enumerate(h13) if abs(round(calc[i], 2) - err[i]) > 0.005 + 1e-9]
print(f"   printed Error differs from Ucvt1/Ufilter - 1 (rounded to two decimals) at h = {mism}")
exact = [int(x) for i, x in enumerate(h13) if abs(u1_gen[i] - u1[i]) <= 0.0005 + 1e-9]
print(f"   Ucvt1 equals Ufilter*(1 + 0.02*z) with the unrounded draw to all printed digits (3 decimals) at h = {exact}")
exact_pub = [int(x) for i, x in enumerate(h13) if abs(u1_pub[i] - u1[i]) <= 0.0005 + 1e-9]
print(f"   Ucvt1 equals Ufilter*(1 + printed Table 15 error) at h = {exact_pub}")
print(f"   largest |Ucvt1/Ufilter - 1|: {np.abs(calc).max():.2f}% (h={h13[np.argmax(np.abs(calc))]}); "
      f"largest printed |Error|: {np.abs(err).max():.2f}%  (text: 'less than 2% for each harmonic component')")

print("7. Values the text quotes")
print(f"   500-kV, 11th harmonic: Before {b500[10]:.2f}% (text 63.57%), After {a500[10]:.2f}% (text -0.48%)")
print(f"   35-kV, 10th harmonic, Table 10 {t10[10]:.2f}% (text 81.65%); Table 15 Before {b35[9]:.2f}%")

print("8. Search for the seven unmatched 35-kV cells (h = 1..7) in the first 6000 draws of the same stream")
big = matlab_randn(6000)
pub7 = a35[:7]
hits = [o for o in range(len(big) - 7) if np.max(np.abs(2 * big[o:o + 7] - pub7)) <= 0.0051]
print(f"   windows of 7 consecutive draws with 2*z within the printed step of all seven: {len(hits)}")
for n in (3, 4):
    hits = [o for o in range(len(big) - n) if np.max(np.abs(2 * big[o:o + n] - pub7[:n])) <= 0.0051]
    print(f"   same search for the first {n} cells only: {len(hits)} windows")
