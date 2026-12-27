# Checking the field code against magnets we did not design

`python validation/run.py` reruns everything in about 1.5 minutes and writes `validation.json`. Sources and quotes are in `refs/published.json`. "Error" is ours minus theirs, as a share of theirs.

**Measured hardware: one direct check of the field, one indirect.** Everything else below is somebody else's calculation. We looked twice for a second built magnet with a full coil table and a measured field map and did not find one we could use. No measured check exists of our field *evenness* at ppm level.

## Against measurement

### MICE spectrometer solenoid (built, five coils, 4 T, mapped with Hall probes)

[Coil table and map](https://accelconf.web.cern.ch/pac2013/papers/thpho15.pdf). We read the points from the drawing in the PDF (`data/mice_ss2.json`; reading error about 0.05 mT).

| Comparison, on the axis | Theirs | Ours | Error |
|---|---|---|---|
| Mean field, middle of the magnet, printed currents | 3.975 T measured | 3.970 T | -0.1% |
| The same, point by point over 0.85 m | measured | | -1.4% to +0.2% |
| Field per ampere of the centre coil | 14.479 mT/A measured | 14.408 mT/A | -0.5% |
| Mean field, currents solved from the authors' own calculation | 3.975 T measured | 3.957 T | -0.4% |
| That same model against the authors' calculation | | | within 0.014% |

![MICE](mice.png)

**The -0.1% is partly luck.** The paper prints each coil's *maximum* current, not the setting that was mapped, and with those the shape is wrong: we fall 1.4% low at one end. So we also solved the five currents from the authors' calculated curve, never from the measurement. Our code then follows theirs to 0.014% and misses the measurement by 0.4%, just as theirs does. The authors blame turn counts in the as-built table. Read this as: the code is right to about 0.5% on real hardware, limited by what is known about the hardware.

### 7 T animal magnet, before shimming (indirect)

The bare field was **measured** at 96 ppm peak to peak over 13 cm ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12118741/)). We use it to test the placement-error model, in `tolerances/calib.py`. It is a partial miss: the size fits coil errors near 0.14 mm, but most of that error is one term, Z2 (46 ppm), about four times what random placement predicts. Something systematic made it.

## Against published calculations

| Magnet | Quantity | Published | Ours | Error |
|---|---|---|---|---|
| [1.5 T whole body](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/) | centre field, T | 1.5 | 1.4995 | -0.03% |
| | energy, MJ | 2.28 | 2.283 | +0.1% |
| | peak field, four coils | 2.05 / 2.14 / 2.69 / 2.00 T | 2.12 / 2.22 / 2.75 / 2.05 | **+2.2 to +3.8%** |
| | largest mean hoop stress, MPa | 33.3 | 33.5 | +0.5% |
| | 5 gauss, radial / axial, m | 2.86 / 2.72 | 2.95 / 2.91 | **+3% / +7%** |
| | evenness 45 cm, largest distance from the centre field, ppm | 9.6 | 9.58 | -0.3% |
| 3 T whole body, same paper | centre field, T | 3.0 | 3.0000 | 0.00% |
| | energy, MJ | 8.8 | 8.83 | +0.3% |
| | peak field, four coils | 3.69 / 3.63 / 3.80 / 2.76 T | 3.77 / 3.71 / 3.87 / 2.81 | **+1.7 to +2.3%** |
| | largest mean hoop stress, MPa | 67.8 | 68.1 | +0.4% |
| | 5 gauss, radial / axial, m | 2.88 / 3.45 | 3.14 / 3.76 | **+9% / +9%** |
| | evenness 45 cm, same measure, ppm | 9.7 | 9.55 | -1.6% |
| [1.5 T finger magnet](https://pmc.ncbi.nlm.nih.gov/articles/PMC5813820/) | centre field, T | 1.5 | 1.5004 | +0.03% |
| | uniformity 2 cm, ppm | 4.2 | 4.20 | 0.0% |
| | energy, kJ | 6.71 | 6.75 | +0.5% |
| | axial force, three coils, kN | 14.0 / -33.1 / 6.2 | 13.98 / -33.05 / 6.22 | within 0.3% |
| | hoop stress, four coils | 11.9 / 16.0 / 16.6 / 22.6 MPa | 11.4 / 14.7 / 15.3 / 21.2 | **-4 to -8%** |
| | 5 gauss radius, m | 0.4 | 0.34 | **-15%** |
| [7 T animal magnet](https://pmc.ncbi.nlm.nih.gov/articles/PMC12118741/) | centre field, T | 7 | 7.0002 | 0.00% |
| | 5 gauss, radial / axial, m | 1.85 / 2.95 | 1.85 / 2.93 | +0.1% / -0.8% |
| | energy, MJ | 3.50 | 3.58 | +2.1% |
| | inductance, H | 211 | 247 | **+17%** |
| | evenness 13 cm, peak to peak, ppm | 10 | 10.6 | **+6%** |

## Evenness, on more magnets

An outside reader, an AI agent playing a machinist, told us to work on evenness before anything else. So we went looking for magnets whose coil tables are printed finely enough to test it. `more_magnets.py` (under a minute) runs them; sources and quotes are in `more_magnets.json`, results in `more_magnets_result.json`.

**The strongest test: tables from 1969.** M. W. Garrett computed 615 thick coils for Oak Ridge (ORNL-4281) and printed how far along the axis each stays within 0.2% and within 1% of its centre field. That is 1230 numbers. **All 1230 of ours fall inside the last digit printed.** In field, the median gap is 7 ppm at the 0.2% points and 17 ppm at the 1% points; the worst are 50 and 100. It tests the axis only.

"Range" below is what the answer does when every printed size moves inside its own last digit, 4000 times. Where the range is wide, agreement or disagreement means little.

| Magnet | Quantity | Published | Ours | Range | |
|---|---|---|---|---|---|
| 153 four-ring systems (Kedzia, 2013) | second and fourth order cancel | 0 | 0 in 152 of 153 | | one row looks misprinted |
| Small shim coils, **built** (MIT) | strength of Z1 / Z2, Hz/cm^n per ampere | 2674.4 / -2965.0 calculated | 2674.4 / -2965.2 | | 0.01% |
| the same coils | the same, **measured** | about 2555 / 2810 | 2674 / 2965 | | **+4.7% / +5.5%**, the gap the authors report too |
| 0.5 T head magnet, 560 mm bore (MIT design) | 26 cm sphere, peak to peak, ppm | 9.4 | 11.0 | 9.1 to 21 | **+17%** |
| the same magnet | 26 x 20 cm ellipsoid, peak to peak, ppm | 2.6 | 3.9 | 2.3 to 11 | **+51%** |
| 23.5 T lab magnet, 2023 (MIT design) | 1 cm sphere, ppm | 0.100 | 0.1002 | 0.05 to 4.6 | +0.2% |
| 23.5 T lab magnet, 2019 (MIT design) | 5 mm sphere, ppm | 0.6 | 0.55 | 0.003 to 1.4 | -8% |
| 24 T lab magnet, 2024 (MIT design) | 1 cm cylinder, ppm | 0.036 | 0.028 | | **-22%** |

The head magnet is the one to look at: at its printed sizes we miss, and the volume average misses worse (1.06 against 0.56 ppm). Sizes printed to 0.1 mm cannot settle it: one draw inside the last digit gives all four of its published figures within 2%. That is also the lesson for a builder. A tenth of a millimetre decides evenness.

**Still missing: a built magnet with its full coil table and a measured map of its evenness.** One came close, a 0.5 T magnet mapped after it was built, but its coil table is not the magnet that was mapped: the authors' own currents through their own table give 0.451 T and they measured 0.4705. The best lead is a report on a 1.5 T prototype of 24 double pancakes, on a server that did not answer us.

## The misses

- **Evenness, three misses of 68, 80 and 110%: two causes found, one of them ours** (`evenness.py`, `evenness.json`).
  - *The 7 T magnet: our mistake.* Our field code used 24 sample rings on every coil, however long. This magnet's inner coils are 6.5 radii long. At 24 rings we read 21.0 ppm, at 32 rings 10.3, and from 64 on 10.62, by two routes. The paper says 10 and draws a contour at plus and minus 5; ours is 5.4. `em.py` now adds rings to long coils by itself. Our own coils are a third of a radius long and did not move in the fourth decimal. The +6% that is left is more than their rounding of the coil sizes explains (10.6 to 10.8), and may be how "10" was rounded.
  - *The two whole-body designs: a word.* Their table heads the row "peak to peak". Their text defines what they plot as "the absolute difference between the z component of the magnetic field and the magnetic field at the center". By that measure we are 0.3% and 1.6% low. Peak to peak ours are 16.2 and 17.4. The same text also gives 4.8 and 5.5 ppm for these designs, and we reproduce neither.
- **Inductance of the 7 T magnet.** The paper contradicts itself: its inductance and current give 3.06 MJ, its table says 3.50. Our energy sides with the table.
- **Peak field.** Explained for the whole-body designs. We quote the field at the skin of the winding. Taken at the centre of the outermost wire, ours match all eight of their values within 0.3% (`peak_gap.py`). The small magnet lands between the two, up to 2.3% low.
- **Stray field.** 3 to 9% further out than the whole-body paper says, 15% nearer than the finger magnet paper says (its figure is rounded, and may be an average over directions). Unexplained. The 7 T magnet and our finite-element model both agree with the code within 1%.
- **Hoop stress of the finger magnet.** 4 to 8% low; the paper does not say how it averages.

## Checked separately

- **Two sums that share no code with ours.** `second_look.py` adds up all 13,064 turns one by one. `third_look.py` is the work of a reader who had built none of this; it prints eleven figures beside the ones in the main README.
- **A second code.** `analysis/magnet/fem.py`: harmonics within 0.02 ppm, peak field and energy within 0.1%. Tables in `analysis/magnet/hand.md`. It exposed a real error in our first peak-field routine, 2 to 5% high.
- **The wire** (`wire.py`). The critical-current curve against **catalogue minimums** for 7:1 wire-in-channel: +3% at 4 T for the grade we name (NO.4), within 2% from 2 to 4 T for NO.1. Two grades fit badly, NO.6 (+9%) and NO.8 (+25%). Bare wire size is assumed, because the catalogue gives only insulated size. The curve's shape against a **measured** strand: within 1% from 5.5 to 6.5 T, 4% high at 7 T, 9% high at 7.5 T. Our peak is 3.8 T, below the measured range.

## Tried and dropped

A home-made Helmholtz pair (arXiv 1007.0726) has a table and a measured curve, but its table and its own plotted theory differ by a factor of two.
