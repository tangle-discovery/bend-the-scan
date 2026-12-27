# How accurately must the coils be placed?

**About 0.15 mm is normal and enough. 0.5 mm still works on paper. At 1 mm the shim trays run out of room.**

Good placement does not buy a sharper picture, because steel shims take the error back to about 9 ppm whatever it was. It buys less steel, fewer rounds of shimming and some reserve. Without shims, no factory could do it: 0.05 mm still leaves 190 ppm.

All results are **computed**, by a linear model of coil errors (checked against exact fields for one build: within 0.6 ppm). ppm means peak to peak over the 45 cm sphere, as a share of 1.5 T.

Shimmed figures are judged on 4250 points, finer than the 738 the steel was fitted on. At the fit points alone they would read 1 to 2 ppm lower, and an earlier version of this page did. Remixes: every script here follows `design.json`; `QUICK=1` runs 400 builds in about a minute and marks its results `quick`.

## Placement error in, picture error out

Each coil gets independent random errors with the same standard deviation: position in three directions, tilt (as run-out at the coil radius), radius, length, and out-of-roundness. 4000 builds for the raw field; six of them shimmed at each level (`sweep.json`).

| Standard deviation, mm | Raw field, ppm: 5% / median / 95% | After shims, ppm: best / median / worst of 6 | Steel, kg, median | Full pockets of 360, median | Under 10 ppm |
|---|---|---|---|---|---|
| 0.05 | 114 / 190 / 295 | 8.7 / 9.5 / 10.9 | 5 | 0 | 4 of 6 |
| 0.10 | 220 / 371 / 577 | 8.9 / 9.0 / 10.5 | 5 | 0 | 5 of 6 |
| **0.15** | **327 / 555 / 860** | **8.2 / 8.8 / 10.3** | **6** | **1** | **5 of 6** |
| 0.30 | 651 / 1108 / 1726 | 7.5 / 8.6 / 9.4 | 12 | 10 | 6 of 6 |
| 0.50 | 1085 / 1846 / 2885 | 8.3 / 8.7 / 9.7 | 19 | 23 | 6 of 6 |
| 1.00 | 2176 / 3691 / 5780 | 9.0 / 10.7 / 47.3 | 38 | 102 | 2 of 6 |

Worst case at 0.15 mm, with every error at three standard deviations and all signs against us: **5100 ppm**. The shims could not be relied on to fix that.

**Why 0.15 mm.** Published winding accuracy is [0.1 mm](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html), and raw magnets are [300 to 1000 ppm](https://pmc.ncbi.nlm.nih.gov/articles/PMC12322119/). We also asked the one built magnet with a published coil table and a measured raw field: its 96 ppm fits 0.14 mm, with a 90% range of 0.08 to 0.31 mm. Its individual field terms, leaving out one large systematic one, suggest 0.05 mm. So the honest range is **0.05 to 0.31 mm** (`calib.json`).

**What matters most** at 0.15 mm, in ppm rms: position along the bore 207, radius 133, tilt 57 per axis, sideways 45 per axis, out of round 19 per phase, length 10. Per coil and per millimetre: [per_mm.md](per_mm.md). By harmonic: `sensitivity.json`. If every whole layer is wrong in radius by a random 0.1 mm, one M1 or M2 coil adds about 12 ppm; single random turns add 2.5 ppm or less.

## In millimetres of picture

A field error moves the picture by error / gradient. Largest shift anywhere on the sphere, after the centre frequency is set:

| Reading gradient | Median build, raw | Shimmed | 95% build, raw | Shimmed |
|---|---|---|---|---|
| 5 mT/m | 127 mm | 1.4 mm | 144 mm | 1.4 mm |
| 10 mT/m | 63 mm | 0.7 mm | 72 mm | 0.7 mm |
| 20 mT/m | 32 mm | 0.3 mm | 36 mm | 0.3 mm |

The rms shift after shimming is 0.28 mm at 10 mT/m. The raw figures include the straight slope, which any scanner removes before it scans; without it the median raw field is 321 ppm instead of 555.

## The shims

24 trays of 15 pockets at radius 0.3885 m, each up to 50 x 60 x 10 mm of steel in 0.102 mm leaves. The steel is Arnon 4, 3% silicon (`parts.csv`), 7650 kg/m3. It saturates at about 2.02 T: iron at 2.15 T (**assumed**) less the 6% the maker states. An earlier version used 0.100 mm and 2.0 T. A linear programme picks the thicknesses.

| | Median build | 95% build |
|---|---|---|
| Raw, ppm | 555 | 861 |
| Best plan, any thickness | 5.8 | 6.2 |
| Rounded to whole leaves | 8.4 | 8.5 |
| First fitting, steel 1% and position 0.5 mm uncertain | 14.3 | 16.5 |
| **Second fitting, after measuring** | **8.8** | **8.7** |
| Steel, kg / heaviest tray, kg | 8.1 / 0.84 | 7.6 / 0.97 |
| Drift with steel temperature, ppm per kelvin | 0.11 | 0.17 |

- Rounding costs more than anything else. Leaves half as thick would bring the plan to about 7 ppm.
- These figures allow one correction after the first fitting. `analysis/edge/RESULT.md` shows that a second one is worth having.
- The temperature figure assumes steel loses 0.02% of its magnetism per kelvin. Ten kelvin of gradient heating would cost 1 to 2 ppm.
- Published, measured shimming for scale: [85 to 7.9 ppm](https://pubmed.ncbi.nlm.nih.gov/37287208/) on a 7 T whole-body magnet, and [119 to 1.3 ppm](https://link.springer.com/content/pdf/10.1007/s10334-023-01063-5.pdf) over 22 cm with 30 kg of iron at 11.7 T.
- Steel per pocket: `shim_iron.csv`. Field maps before and after: `asbuilt.npz`.

## The magnet moves when it is switched on

Coil movements from `analysis/structure/ccx_coldmass.json`, turned into field here (`extras.json`):

| Design | S1 radius grows | Field change, ppm |
|---|---|---|
| Coils loose on the former | 0.49 mm | 32 |
| Coils bonded | 0.12 mm | 6.5 |
| Banded, joints treated as glued | 0.11 mm | 7.7 |
| **Banded, as bolted** (`coil_shift.json`) | **0.11 mm, and 0.17 mm outward along the bore** | **16.9** |

With the design's own pattern added, the as-bolted magnet stands at 22 ppm at full current. This is a fixed shift, the same at every ramp, so the winding sizes can be corrected for it, or the shims absorb it: the field is mapped at full current. The Monte Carlo leaves it out. By hand, with no former at all, S1 grows 0.51 mm.

## Drift

Loop resistance divided by inductance (46 H) sets the decay. 0.1 ppm per hour allows 1.3 nanoohm for the whole loop. With the 24 joints of `cad/export/winding_sheet.json` at 1e-11 ohm each (**assumed**; that is the published limit per joint) drift is 0.019 ppm per hour, or 164 ppm in a year. The built 7 T magnet **measured** 0.049 ppm per hour, which implies about 3 nanoohm.

## Weak points

- Real errors are not all random. The 7 T magnet's largest error was systematic, and this model would not have predicted it.
- Only six builds were shimmed per level. "6 of 6" is not a yield figure.
- The shim plan trusts a perfect field map. No probe noise or probe position error is included.
- Steel in the building, welds in the former and magnetised wire are left out.

## Rebuild

`sens.py`, `mc.py` (about 1.5 minutes on a busy machine), `page.py`, `extras.py`, `iron.py`, in that order. `mc.py sweep` (about 5 minutes) makes the first table. `calib.py` stands alone.
