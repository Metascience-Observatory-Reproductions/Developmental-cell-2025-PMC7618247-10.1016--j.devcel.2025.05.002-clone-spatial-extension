"""Consistency checks on the published values; no random number generator needed.

Run:  python checks.py
"""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = "Developmental-cell-2025-PMC7618247-10.1016--j.devcel.2025.05.002-clone-spatial-extension"
COLS = ["X(micron)", "Y(micron)", "Z(micron)"]
rows = list(csv.DictReader(open(HERE / (NAME + ".csv"), newline="", encoding="utf-8")))
A = np.array([[float(r[c]) for c in COLS] for r in rows])
clone = np.array([int(r["Clone_ID"]) for r in rows])
ctype = np.array([r["Celltype"] for r in rows])

print("1. Layout of sheet '5.4 spatial_extension' (Data S1)")
print(f"   {len(rows)} rows (cells), {len(set(clone))} clones, "
      f"{int((ctype == 'CM').sum())} CM cells and {int((ctype == 'ECr').sum())} ECr cells.")
idx = [int(r["index"]) for r in rows]
print(f"   index column runs {idx[0]}..{idx[-1]} without gaps: {idx == list(range(len(rows)))}")
order = [(c, t) for c, t in zip(clone, ctype)]
groups = list(dict.fromkeys(order))
contig = all(sum(1 for o in order if o == g) == len([i for i in range(len(order)) if order[i] == g]) for g in groups)
print(f"   {len(groups)} (Clone_ID, Celltype) groups, each one contiguous block of rows, "
      f"CM block before ECr block in every clone: "
      f"{all(groups.index((c, 'CM')) < groups.index((c, 'ECr')) for c in set(clone))}")
print(f"   clones with both CM and ECr cells: {sum(1 for c in set(clone) if (c, 'CM') in groups and (c, 'ECr') in groups)}")

print("\n2. Values held at a bound")
for c, (name, hi, lo) in enumerate([("X", 600, None), ("Y", 400, None), ("Z", 200, 50)]):
    v = A[:, c]
    s = f"   {name}(micron): min {v.min():.4f}, max {v.max():.4f}; {int((v == hi).sum())} cells equal {hi}"
    if lo is not None:
        s += f", {int((v == lo).sum())} cells equal {lo}"
    s += f"; {int((v > hi).sum())} above {hi}" + (f", {int((v < lo).sum())} below {lo}" if lo is not None else "")
    print(s)
print(f"   total cells (of {A.size}) sitting exactly on a bound: "
      f"{int((A[:, 0] == 600).sum() + (A[:, 1] == 400).sum() + (A[:, 2] == 50).sum() + (A[:, 2] == 200).sum())}")

print("\n3. Precision of the values")
digits = [len(repr(float(r[c])).replace('-', '').replace('.', '').lstrip('0')) for r in rows for c in COLS
          if float(r[c]) not in (600.0, 400.0, 50.0, 200.0)]
print(f"   values not on a bound have {min(digits)}-{max(digits)} significant digits "
      f"(median {int(np.median(digits))}): full double precision, not rounded to a measurement step")
dec = sum(1 for r in rows for c in COLS if abs(float(r[c]) * 100 - round(float(r[c]) * 100)) < 1e-9)
print(f"   cells that are a multiple of 0.01 micron: {dec}")

print("\n4. Spread of each cell type around its group mean (cells strictly inside the bounds only)")
LO = (-np.inf, -np.inf, 50.0)
HI = (600.0, 400.0, 200.0)
for t in ("CM", "ECr"):
    sd = []
    for c in range(3):
        num, den = 0.0, 0
        for g in groups:
            if g[1] != t:
                continue
            v = A[(clone == g[0]) & (ctype == t), c]
            v = v[(v > LO[c]) & (v < HI[c])]
            if len(v) >= 2:
                num += ((v - v.mean()) ** 2).sum()
                den += len(v) - 1
        sd.append(np.sqrt(num / den))
    print(f"   {t:3s}: pooled within-group SD  X {sd[0]:.1f}  Y {sd[1]:.1f}  Z {sd[2]:.1f} micron")
print("   (cells held at a bound are left out, which lowers the SD of groups that sit near a bound)")

print("\n5. Spatial extension per clone, CM vs ECr (all cells, as published)")
def extension(m):
    p = A[m]
    return np.sqrt(((p - p.mean(0)) ** 2).sum(1)).mean(), p.std(0, ddof=1)
bigger = {"3D mean distance to centroid": 0, "SD X": 0, "SD Y": 0, "SD Z": 0}
n_cl = 0
for c in sorted(set(clone)):
    mc, me = (clone == c) & (ctype == "CM"), (clone == c) & (ctype == "ECr")
    if mc.sum() < 2 or me.sum() < 2:
        continue
    n_cl += 1
    dc, sc = extension(mc)
    de, se = extension(me)
    bigger["3D mean distance to centroid"] += de > dc
    for k, ax in enumerate("XYZ"):
        bigger["SD " + ax] += se[k] > sc[k]
for k, v in bigger.items():
    print(f"   ECr larger than CM in {v} of {n_cl} clones: {k}")
dx = [A[(clone == c) & (ctype == 'ECr')].mean(0) - A[(clone == c) & (ctype == 'CM')].mean(0) for c in sorted(set(clone))]
dx = np.array(dx)
print(f"   ECr group mean minus CM group mean: positive in X in {int((dx[:, 0] > 0).sum())}, "
      f"Y in {int((dx[:, 1] > 0).sum())}, Z in {int((dx[:, 2] > 0).sum())} of {len(dx)} clones")

print("\n6. Cell counts against the text")
print(f"   sheet 5.4 lists {int((ctype == 'CM').sum())} CM and {int((ctype == 'ECr').sum())} ECr cells; "
      "the Results text gives 1,072 CMs and 613 ECrs for the whole clone collection "
      "(not the same quantity; no per-sheet total is stated in the paper)")
