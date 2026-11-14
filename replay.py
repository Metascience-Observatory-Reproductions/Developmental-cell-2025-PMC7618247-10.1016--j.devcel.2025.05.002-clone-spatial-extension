"""Regenerate the cell positions of Data S1, sheet '5.4 spatial_extension' with NumPy only.

One stream: np.random.RandomState(88).standard_normal(). Each (Clone_ID, Celltype) group draws
its X values, then its Y values, then its Z values, as  centre + SD * z  (SD by cell type),
clipped to X <= 600, Y <= 400 and 50 <= Z <= 200. The 108 group centres below were fitted from
the published values; see README.md ("Finding" and "Not explained").

Writes compare.csv and exits non-zero unless every claimed cell is reproduced (abs diff < 1e-9).
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = "Developmental-cell-2025-PMC7618247-10.1016--j.devcel.2025.05.002-clone-spatial-extension"
SEED = 88
TOL = 1e-9
COLS = ["X(micron)", "Y(micron)", "Z(micron)"]
SD = {"CM": (20, 15, 20), "ECr": (30, 25, 30)}      # per axis
LO = (-np.inf, -np.inf, 50.0)
HI = (600.0, 400.0, 200.0)

# (Clone_ID, Celltype, stream position of the group's first X draw, stream position used for the
#  first X cell if it is not that one (else None), centre X, centre Y, centre Z).
# A centre is None when every value of that group and axis sits on the bound (not determined).
GROUPS = [
    (2, 'CM', 6, None, 411.8877623382558, 276.072453231962, 107.55072421370157),
    (2, 'ECr', 33, None, 558.4048388595413, 348.0719246720113, 138.9796372698356),
    (4, 'CM', 52, None, 283.67036361784517, 295.2162115863729, 143.74960012549064),
    (4, 'ECr', 82, None, 437.2252965556212, 359.01659457941696, 160.11053373205138),
    (6, 'CM', 115, 109, 350.8195266179514, 283.257742505092, 100.45142126185215),
    (6, 'ECr', 154, None, 459.4098900852279, 342.1013056027009, 115.53694981173511),
    (11, 'CM', 217, None, 491.45054371908134, 322.4929207261897, 85.00128702371408),
    (11, 'ECr', 310, None, 523.9099550612539, 364.7716751058218, 97.05330859328618),
    (13, 'CM', 372, None, 437.64492813111326, 261.7304817716039, 139.98681933461302),
    (13, 'ECr', 468, None, 583.3728911044639, 317.9191287172444, 150.05460457582825),
    (15, 'CM', 507, 501, 284.8772806629136, 320.5273998348936, 120.38711027466108),
    (15, 'ECr', 576, None, 416.58361639038475, 398.5816355272917, 144.30047278814365),
    (19, 'CM', 621, 615, 362.5115840423275, 323.8940429052392, 75.02998942762625),
    (19, 'ECr', 675, None, 424.7694538072986, 388.30040604477284, 90.3485251232441),
    (21, 'CM', 729, 723, 258.0647582519524, 253.6397552397591, 103.30898289671147),
    (21, 'ECr', 747, None, 396.22903364251545, 310.08730962168784, 135.50775146854636),
    (24, 'CM', 777, 771, 311.755402078516, 228.5608799904399, 108.52607804216797),
    (24, 'ECr', 846, None, 409.14519995493424, 277.4265757725929, 147.31179362325128),
    (30, 'CM', 895, 891, 285.81673880745245, 316.45050475061487, 60.54914728215391),
    (30, 'ECr', 907, None, 351.62341320953755, 360.76090494785524, 93.75379082877787),
    (31, 'CM', 925, 919, 473.06961149154347, 248.95581637247605, 96.90068225338672),
    (31, 'ECr', 946, None, 512.8839401683044, 309.56913804948164, 134.7627745169541),
    (57, 'CM', 1009, 1003, 392.10932621424433, 347.69032297402805, 62.625187262808126),
    (57, 'ECr', 1021, None, 470.67886092005665, None, 97.77932336011656),
    (62, 'CM', 1037, 1033, 406.9650689421225, 312.6915853908434, 120.11826299267125),
    (62, 'ECr', 1094, None, 437.70844214094166, 371.54346071665077, 145.9333638049217),
    (64, 'CM', 1161, 1157, 297.55231370465106, 252.01661812339296, 112.99990379883073),
    (64, 'ECr', 1209, None, 340.6896085904007, 290.4685410520279, 150.087058696878),
    (65, 'CM', 1279, 1275, 307.1399027457841, 330.7492975364984, 125.07974197074356),
    (65, 'ECr', 1333, None, 404.9285762971661, 420.09352740917575, 138.51204095795924),
    (67, 'CM', 1394, None, 488.6990754388375, 241.78988824223228, 104.50946782574002),
    (67, 'ECr', 1448, None, 646.589558340031, 298.8836421542261, 118.28708067903823),
    (68, 'CM', 1475, 1469, 306.75227119592705, 330.15623454618856, 121.30887409892512),
    (68, 'ECr', 1529, None, 403.07703250647967, 403.5940581391551, 146.1845100646309),
    (76, 'CM', 1574, None, 323.124500458135, 349.75364007922485, 66.37393124059881),
    (76, 'ECr', 1586, None, 461.1438031974961, 386.79235423995874, 76.5982828960619),
]

z = np.random.RandomState(SEED).standard_normal(1700)

rows = list(csv.DictReader(open(HERE / (NAME + ".csv"), newline="", encoding="utf-8")))
used = set()
gen = {}      # (row index, axis) -> (unclipped generated or None, clipped generated or None)
for clone, ctype, o, x0, *centres in GROUPS:
    idx = [i for i, r in enumerate(rows) if int(r["Clone_ID"]) == clone and r["Celltype"] == ctype]
    n = len(idx)
    for c in range(3):
        for k, i in enumerate(idx):
            if centres[c] is None:
                gen[(i, c)] = (None, None)
                continue
            pos = o + c * n + k
            if c == 0 and k == 0 and x0 is not None:
                pos = x0
            used.add(pos)
            u = centres[c] + SD[ctype][c] * z[pos]
            gen[(i, c)] = (u, float(min(max(u, LO[c]), HI[c])))

# a group/axis is claimed when >= 2 published cells lie strictly inside the bounds (so the
# fitted centre is checked by more than one value)
claim = {}
for clone, ctype, o, x0, *centres in GROUPS:
    idx = [i for i, r in enumerate(rows) if int(r["Clone_ID"]) == clone and r["Celltype"] == ctype]
    for c in range(3):
        free = [i for i in idx if LO[c] < float(rows[i][COLS[c]]) < HI[c]]
        claim[(clone, ctype, c)] = centres[c] is not None and len(free) >= 2

header = ["index", "Clone_ID", "Celltype"]
for col in COLS:
    header += [col + s for s in ("_published", "_generated", "_diff", "_unclipped_generated", "_status")]
out = []
n_claimed = n_ok = 0
max_diff = 0.0
counts = {}
bad = []
for i, r in enumerate(rows):
    line = [r["index"], r["Clone_ID"], r["Celltype"]]
    for c, col in enumerate(COLS):
        pub = float(r[col])
        u, g = gen[(i, c)]
        key = (int(r["Clone_ID"]), r["Celltype"], c)
        at_bound = not (LO[c] < pub < HI[c])
        if g is None:
            status = "bound, centre not determined"
            line += [r[col], "", "", "", status]
        else:
            d = pub - g
            if not claim[key]:
                status = "centre set by a single cell" if not at_bound else "bound, not claimed"
            elif at_bound:
                status = "held at bound"
            else:
                status = "reproduced"
            if claim[key]:
                n_claimed += 1
                max_diff = max(max_diff, abs(d))
                if at_bound:   # the unclipped value must lie beyond the bound it was held at
                    ok = abs(d) < TOL and ((u >= pub) if pub == HI[c] else (u <= pub))
                else:
                    ok = abs(d) < TOL
                n_ok += ok
                if not ok:
                    bad.append((i, col, pub, g))
            line += [r[col], repr(g), "0" if d == 0 else f"{d:.2e}", repr(float(u)), status]
        counts[status] = counts.get(status, 0) + 1
    out.append(line)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(header)
    w.writerows(out)

for s, k in sorted(counts.items()):
    print(f"{k:5d} cells: {s}")
runs, p = [], 0
last = max(used)
while p <= last:
    if p not in used:
        q = p
        while q + 1 not in used and q + 1 <= last:
            q += 1
        runs.append((p, q))
        p = q + 1
    else:
        p += 1
print(f"stream positions 0-{last}: {len(used)} used, {last + 1 - len(used)} unused, in {len(runs)} runs:")
print("  " + ", ".join(f"{a}-{b}" if a != b else str(a) for a, b in runs))
print(f"{sum(claim.values())} of {len(claim)} group-axis centres are checked by at least two cells")
print(f"largest |published - generated| among claimed cells: {max_diff:.2e}")
for b in bad[:20]:
    print("MISMATCH", b)
print(f"{n_ok} of {n_claimed} claimed values reproduced "
      f"({len(rows)} rows x 3 columns = {3 * len(rows)} cells in the sheet).")
sys.exit(0 if n_ok == n_claimed else 1)
