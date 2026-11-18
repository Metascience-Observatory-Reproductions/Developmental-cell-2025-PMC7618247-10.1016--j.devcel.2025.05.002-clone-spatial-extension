# Reproducing data in "Myocardium and endocardium of the early mammalian heart tube arise from independent multipotent lineages specified at the primitive streak" with a random number generator

**Summary**

- Data S1, sheet `5.4 spatial_extension` lists 506 cells with `X(micron)`, `Y(micron)` and `Z(micron)` positions. 1,507 of its 1,518 coordinates are reproduced by one NumPy stream, `np.random.RandomState(88)`, drawn in order for each clone and cell type.
- Recipe: for each (`Clone_ID`, `Celltype`) group, X, then Y, then Z values equal `centre + SD × z`. The SD depends on cell type: 20, 15, 20 micron for CM and 30, 25, 30 micron for ECr. Values are held at X ≤ 600, Y ≤ 400 and 50 ≤ Z ≤ 200. The 108 group centres are fitted constants.
- The paper presents these as cell positions within clones ("ECr showed a greater spatial extension than CM in CM + ECr clones"). It does not say they were generated.
- The match is tight: the largest difference is 1.14e-13 micron on values printed to 13–16 digits, with the same two SD settings in every group. The detector's automatic replay kit reproduced 859 of these values block by block; the whole sheet turns out to be one stream with 80 unused draws in 16 runs ("Not explained").

## Paper

Miquel Sendra, Katie McDole, Juan de Dios Hourcade, Susana Temiño, Morena Raiola, Léo Guignard, Philipp J. Keller, Jorge N. Domínguez, Miguel Torres. "Myocardium and endocardium of the early mammalian heart tube arise from independent multipotent lineages specified at the primitive streak". *Developmental Cell* 60(18):2434–2444.e5, 2025.
DOI: [10.1016/j.devcel.2025.05.002](https://doi.org/10.1016/j.devcel.2025.05.002) · Europe PMC: [PMC7618247](https://europepmc.org/article/PMC/PMC7618247)

## Dataset

Supplementary workbook `EMS209379-supplement-Data_S1.xlsx` (Data S1). The Key Resources Table lists it as "Clone collection metadata | This paper | Data S1", and the captions of Figures 1–3 give "Source data: Data S1". Sheet `5.4 spatial_extension` has the columns `Clone_ID`, `Celltype` (CM or ECr), `X(micron)`, `Y(micron)`, `Z(micron)` and an unnamed index column (0–505, called `index` here). It holds 273 CM and 233 ECr cells from 18 clones (36 groups, each one block of rows). The Results section ("Lineage relationships of CMs and ECrs with other mesodermal tissues") says: "In addition, ECr showed a greater spatial extension than CM in CM + ECr clones (Figures S6E–S6G)." The link between that sentence and this sheet is inferred from the sheet name; the Figure S6 legends are in Document S1, which is not part of the files used here.

The paper's text does not describe how the coordinates were measured or computed for the clone collection, and it does not describe them as simulated, random or illustrative. The only uses of "random" in the text are "a random, lineage-unrestricted clonal analysis", "random cell lineage tracing" and "Random Cre–mediated recombination", which describe the labelling, not the coordinates. Data availability: raw data are on Zenodo (10.5281/zenodo.14922060) and "All original code used for analysis and figure generation has been deposited and is publicly available at GitHub". The Key Resources Table lists "Python version 3.9".

The transcription is `Developmental-cell-2025-PMC7618247-10.1016--j.devcel.2025.05.002-clone-spatial-extension.csv`: the whole sheet, every row, values at the precision stored in the workbook.

## Finding

```python
import numpy as np
rs = np.random.RandomState(88)
SD = {"CM": (20, 15, 20), "ECr": (30, 25, 30)}
for clone, celltype, n, centre in groups:        # 36 groups, in sheet order
    x = rs.normal(centre[0], SD[celltype][0], n)  # then y, then z
    y = rs.normal(centre[1], SD[celltype][1], n)
    z = rs.normal(centre[2], SD[celltype][2], n)
    x, y, z = np.minimum(x, 600), np.minimum(y, 400), np.clip(z, 50, 200)
# (a few draws are skipped between some groups; see "Not explained")
```

- **Ranges and distributions.** Within a group, `value − SD × z` is the same number for every cell that is not held at a bound. That constant is the group's centre (for example 411.8878, 276.0725, 107.5507 for clone 2, CM). ECr group means are above CM group means in X and Y in 18 of 18 clones and in Z in 16 of 18 (`checks.py`, section 5).
- **Bounds.** 80 cells sit exactly on a bound (X = 600: 11; Y = 400: 49; Z = 200: 4; Z = 50: 16) and none lies beyond one. For each such cell the generated unclipped value lies beyond the bound.
- **Stream positions.** Group by group the draws run through positions 0–1597 in sheet order, X block, Y block, Z block. Only the centres are fitted; positions are fixed by the sheet's cell counts plus the gaps listed below.
- **Derived columns.** None. Every column of the sheet is a coordinate or an ID.
- **Not stated in the paper.** The paper does not say the coordinates were simulated or generated.
- **Strength of the match.** 106 of the 108 group-axis centres are each checked by at least two cells, each agreeing to better than 1e-9 micron (largest actual difference 1.14e-13).

Run `python replay.py`. It prints, among other lines, the summary

```
1507 of 1507 claimed values reproduced (506 rows x 3 columns = 1518 cells in the sheet).
```

The other 11 cells are not claimed: 4 Y values of clone 57 ECr (all four at 400, so the centre is undetermined), 1 X value of clone 67 ECr that alone fixes its centre, and the 6 cells held at 600 in that group.

## Published vs generated values

Produced from `compare.csv` (shown to 4 decimals; `compare.csv` holds the exact generated values and differences). Row 33 is the first cell of clone 6 CM (see "Not explained"); rows 318 and 504 contain values held at a bound.

<table>
<tr><th rowspan="2">index</th><th rowspan="2">Clone_ID</th><th rowspan="2">Celltype</th><th colspan="2">X(micron)</th><th colspan="2">Y(micron)</th><th colspan="2">Z(micron)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>0</td><td>2</td><td>CM</td><td>393.2568</td><td>393.2568</td><td>279.0803</td><td>279.0803</td><td>98.1959</td><td>98.1959</td></tr>
<tr><td>1</td><td>2</td><td>CM</td><td>426.4964</td><td>426.4964</td><td>264.8625</td><td>264.8625</td><td>79.0009</td><td>79.0009</td></tr>
<tr><td>2</td><td>2</td><td>CM</td><td>408.4635</td><td>408.4635</td><td>292.0937</td><td>292.0937</td><td>125.2668</td><td>125.2668</td></tr>
<tr><td>33</td><td>6</td><td>CM</td><td>360.0988</td><td>360.0988</td><td>272.5804</td><td>272.5804</td><td>117.2087</td><td>117.2087</td></tr>
<tr><td>318</td><td>57</td><td>CM</td><td>418.3366</td><td>418.3366</td><td>355.4427</td><td>355.4427</td><td>50.0000</td><td>50.0000</td></tr>
<tr><td>503</td><td>76</td><td>ECr</td><td>439.3408</td><td>439.3408</td><td>347.1307</td><td>347.1307</td><td>95.4268</td><td>95.4268</td></tr>
<tr><td>504</td><td>76</td><td>ECr</td><td>445.5376</td><td>445.5376</td><td>400.0000</td><td>400.0000</td><td>50.0000</td><td>50.0000</td></tr>
<tr><td>505</td><td>76</td><td>ECr</td><td>492.6083</td><td>492.6083</td><td>383.4783</td><td>383.4783</td><td>108.0312</td><td>108.0312</td></tr>
</table>

## Supporting observations (`python checks.py`, sections 1–6)

1. (section 1) The sheet has 506 rows, 18 clones, 36 groups; each group is a contiguous block with the CM block before the ECr block, and all 18 clones have both.
2. (sections 2–3) 80 of 1,518 coordinates sit exactly on 600, 400, 200 or 50, none beyond; the other 1,438 have 13–16 significant digits (median 16), that is, full double precision.
3. (section 4) Pooled within-group SD (cells inside the bounds): CM X 19.7, Y 15.1, Z 20.3; ECr X 30.7, Y 19.5, Z 29.1 micron. The ECr Y value is lowered by cells held at 400.
4. (section 5) ECr mean distance to the group centroid is larger than CM's in 17 of 18 clones; SD in Z in 18 of 18, in X 14, in Y 12. This is the direction of the paper's statement, and the SD setting of the recipe is larger for ECr.
5. (section 6) The paper gives 1,072 CMs and 613 ECrs for the whole clone collection; the sheet lists 273 CM and 233 ECr cells. These are not the same quantity, so no comparison is possible. The paper reports no numbers for Figures S6E–S6G in the text.

## Not explained

- **The centres.** 108 centre constants (258–647 micron in X, 229–420 in Y, 61–160 in Z; a centre can lie beyond a bound) were fitted, not generated. A CPU `rngdetect screen` of the 36 × 3 centres found no generator match (`screen/`). They may be measured clone positions to which noise was added, but this is not established.
- **Unused draws.** 80 stream positions are never used (the list is printed by `replay.py`), in 16 runs of 2–6 positions, one at each of the 16 CM groups that has a gap before it (the first run is positions 0–5). The 4 positions 1025–1028 belong to the undetermined Y block of clone 57 ECr.
- **First X cell of 12 CM groups.** In clones 6, 15, 19, 21, 24, 30, 31, 57, 62, 64, 65, 68 the first X value equals the draw at the first position of the gap before the group (for clone 6: position 109), not the draw at the block start (115). The remaining X values of the group use the block positions. Four other CM groups preceded by unused draws (clones 2, 4, 13, 67) use the block start.
- **11 cells** are not claimed (above).
- **Other sheets.** The other 12 sheets (counts, dates, ratios, probabilities) were screened and gave no finding (`screen/run_meta_original_screen.json`: 389 sequences tested, one finding, this one).
- Nothing was compared with the figures: Figure S6 is not in the files used.

## Open checks

- Compare with the Zenodo raw data (10.5281/zenodo.14922060) and the GitHub code (`MiquelSendra/CardiacLineage`); neither was downloaded here.
- Look for an earlier version (thesis, preprint) of the clone-position table.
- Read the Figure S6E–S6G legends and the STAR Methods description of how spatial extension was computed.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-14).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- Generator: `numpy_legacy:normal:even`, seed 88 (`np.random.RandomState(88).standard_normal`, polar method; `normal(loc, scale)` is `loc + scale * z`). Stream positions count standard-normal draws from 0.
- A group's X draws start at its position `o`, Y at `o + n`, Z at `o + 2n`, with `n` the number of cells.
- Claim rule in `replay.py`: a group-axis is claimed when at least two published values lie strictly inside the bounds. Differences below 1e-9 count as equal; the rest is floating-point rounding of the fitted centre.
- `compare.csv`: `generated` is the value after holding at the bound, `_unclipped_generated` before; `_status` says how each cell was treated.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(437.6449281, 20, 404)` | — | 372–403 | 32 of 32 |
| F1B2 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(261.73048177, 15, 436)` | — | 404–435 | 32 of 32 |
| F1B3 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(139.98681933, 20, 468)` | — | 436–467 | 32 of 32 |
| F1B4 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(491.4505437, 20, 248)` | — | 217–247 | 31 of 31 |
| F1B5 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(322.4929207, 15, 279)` | — | 248–278 | 31 of 31 |
| F1B6 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(85.00128702, 20, 310)` | — | 280–309 | 28 of 28 |
| F1B7 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(320.52739983, 15, 553)` | — | 530–552 | 23 of 23 |
| F1B8 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(228.56088, 15, 823)` | — | 800–822 | 23 of 23 |
| F1B9 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(120.38711027, 20, 576)` | — | 553–575 | 23 of 23 |
| F1B10 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(108.52607804, 20, 846)` | — | 823–845 | 23 of 23 |
| F1B11 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(284.87728066, 20, 530)` | — | 508–529 | 22 of 22 |
| F1B12 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(311.7554021, 20, 800)` | — | 778–799 | 22 of 22 |
| F1B13 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(340.6896086, 30, 1231)` | — | 1209–1230 | 22 of 22 |
| F1B14 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(290.46854105, 25, 1253)` | — | 1231–1252 | 22 of 22 |
| F1B15 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(459.4098901, 30, 175)` | — | 154–174 | 21 of 21 |
| F1B16 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(437.70844214, 30, 1115)` | — | 1094–1114 | 21 of 21 |
| F1B17 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(342.1013056, 25, 196)` | — | 175–195 | 21 of 21 |
| F1B18 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(145.9333638, 30, 1157)` | — | 1136–1156 | 21 of 21 |
| F1B19 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(523.9099551, 30, 330)` | — | 310–329 | 20 of 20 |
| F1B20 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(97.05330859, 30, 370)` | — | 350–369 | 20 of 20 |
| F1B21 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(150.0870587, 30, 1275)` | — | 1253–1274 | 20 of 20 |
| F1B22 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(512.8839402, 30, 965)` | — | 946–964 | 19 of 19 |
| F1B23 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(404.9285763, 30, 1352)` | — | 1333–1351 | 19 of 19 |
| F1B24 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(309.56913805, 25, 984)` | — | 965–983 | 19 of 19 |
| F1B25 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(312.6915854, 15, 1075)` | — | 1056–1074 | 19 of 19 |
| F1B26 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(115.53694981, 30, 217)` | — | 196–216 | 19 of 19 |
| F1B27 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(134.76277452, 30, 1003)` | — | 984–1002 | 19 of 19 |
| F1B28 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(120.118263, 20, 1094)` | — | 1075–1093 | 19 of 19 |
| F1B29 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(138.51204096, 30, 1390)` | — | 1371–1389 | 19 of 19 |
| F1B30 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(406.96506894, 20, 1056)` | — | 1038–1055 | 18 of 18 |
| F1B31 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(488.6990754, 20, 1412)` | — | 1394–1411 | 18 of 18 |
| F1B32 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(364.7716751, 25, 350)` | — | 330–349 | 18 of 18 |
| F1B33 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(323.8940429, 15, 657)` | — | 639–656 | 18 of 18 |
| F1B34 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(330.74929754, 15, 1315)` | — | 1297–1314 | 18 of 18 |
| F1B35 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(241.78988824, 15, 1430)` | — | 1412–1429 | 18 of 18 |
| F1B36 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Y(micron)' | `np.random.seed(88)`, then `np.random.normal(330.15623455, 15, 1511)` | — | 1493–1510 | 18 of 18 |
| F1B37 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(125.07974197, 20, 1333)` | — | 1315–1332 | 18 of 18 |
| F1B38 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(104.50946783, 20, 1448)` | — | 1430–1447 | 18 of 18 |
| F1B39 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'Z(micron)' | `np.random.seed(88)`, then `np.random.normal(121.3088741, 20, 1529)` | — | 1511–1528 | 18 of 18 |
| F1B40 | EMS209379-supplement-Data_S1.xlsx [5.4 spatial_extension], column 'X(micron)' | `np.random.seed(88)`, then `np.random.normal(362.51158404, 20, 639)` | — | 622–638 | 17 of 17 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Developmental-cell-2025-PMC7618247-10.1016--j.devcel.2025.05.002-clone-spatial-extension.csv` | sheet `5.4 spatial_extension`, transcribed |
| `replay.py` | NumPy replay; writes `compare.csv`; exits non-zero on any mismatch |
| `checks.py` | consistency checks that need no generator |
| `compare.csv` | published, generated, difference, status for every cell |
| `screen/` | `rngdetect` screen of the fitted centres and the original screen's run record |
| `requirements.txt` | `numpy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgments). "This work was funded by grants PGC2018-096486-B-I00 and PID2022-140058NB-C31 from the Agencia Estatal de Investigación to M.T.; European Commission H2020 Program grant SC1-BHC-07-2019. Ref. 874764 “REANIMA” to M.T., Comunidad de Madrid grant P2022/BMD-7245 CARDIOBOOST-CM to M.T."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
