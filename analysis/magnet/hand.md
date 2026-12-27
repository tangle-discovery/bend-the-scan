# The magnet by hand, and in two codes

All numbers here are **computed**. `hand.py` does the arithmetic below with nothing beyond square roots, logarithms and one arctangent. `em.py` sums exact ring fields. `fem.py` is a finite-element model (FEniCSx) with its own mesh and its own loads. The coil sizes and the current all come from `analysis/params.py`.

## Field at the centre

A loop of radius r at distance z along the axis gives B = mu0 NI r^2 / (2 (r^2 + z^2)^1.5). Treat each coil as one loop at the middle of its winding:

| Coil | NI, A-turns | r, m | z, m | one loop, T | thin solenoid, T |
|---|---|---|---|---|---|
| M1 (each of 2) | 321 007 | 0.530 | 0.094 | 0.3632 | 0.3603 |
| M2 (each of 2) | 458 581 | 0.532 | 0.310 | 0.3492 | 0.3500 |
| M3 (each of 2) | 1 059 322 | 0.525 | 0.651 | 0.3137 | 0.3167 |
| S1 (each of 2) | -616 027 | 0.880 | 0.604 | -0.2466 | -0.2469 |
| S0 | -82 545 | 0.866 | 0 | -0.0599 | -0.0599 |
| **Sum** | | | | **1.4992** | **1.5004** |

The shield takes away 0.55 T. That is the price of keeping the stray field in the room.

## Stored energy

Each coil alone: E = 1/2 (NI)^2 mu0 r (ln(8r/g) - 2), with g = 0.2235 (width + height). Pairs: Maxwell's formula for two loops, with its elliptic integrals done by repeated averaging. Coils alone give 3.756 MJ, pairs give -0.440 MJ (the shield opposes the rest). **Total 3.32 MJ.**

## Peak field on the end coil M3

Three pieces: the winding as a straight bar, 3.30 T; the bend of the bar into a ring, mu0 NI / (4 pi r) (ln(8r/g) - 1) = 0.70 T; every other coil, taken on the axis at the same z, 0.10 T. **Total 4.09 T.**

## One millimetre

Move one M3 coil 1 mm along the axis. The change in field slope is the second derivative of the loop formula: 410 ppm at 22.5 cm, which is 2.7 mT/m. A weak reading gradient is 5 mT/m. So one end coil 1 mm out of place adds about half a reading gradient nobody asked for.

## Side by side

| Quantity | Hand | em.py | Finite elements | Largest gap |
|---|---|---|---|---|
| Field at centre, T | 1.5004 | 1.5000 | 1.4999998 | 0.03% |
| Stored energy, MJ | 3.32 | 3.373 | 3.370 | 1.7% |
| Peak field M3, T | 4.09 | 3.828 | 3.828 | 7% |
| Peak field M1 / M2 / S1 / S0, T | - | 1.781 / 2.106 / 3.053 / 1.183 | 1.781 / 2.106 / 3.053 / 1.183 | 0.01% |
| Slope from M3 moved 1 mm, ppm at 22.5 cm | 410 | 410 (`sensitivity.json`) | - | 0.2% |
| 5 gauss, midplane / axis, m | - | 2.477 / 3.825 | 2.477 / 3.824 | 0.01% |

No gap exceeds 10%. The hand peak field is 7% high because the bend term assumes the current sits at the middle of the winding, not spread to the skin where the peak is.

The peak-field agreement was not there at first. See `making/moments.md`.

## Mesh convergence of the finite-element model

| Mesh size | Element order | Unknowns | Energy, MJ | Peak M3, T | Worst harmonic error against em.py, ppm | Worst axis error to 1 m, ppm |
|---|---|---|---|---|---|---|
| 2 | 3 | 4 714 | 3.37014 | 3.8273 | 6.5 | 474 |
| 1 | 3 | 15 247 | 3.37016 | 3.8283 | 1.1 | 37 |
| 0.5 | 3 | 54 883 | 3.37016 | 3.8281 | 0.042 | 1.2 |
| 0.7 | 4 | 52 231 | 3.37016 | 3.8281 | 0.016 | 1.2 |

Harmonics are the even zonal terms 2 to 20 on the 45 cm sphere. The finite-element model confirms the design's 7.8 ppm pattern term by term: for example order 12 is -4.66 ppm in both. The last 1.2 ppm on the axis is close to where the coils are, not in the picture. The outer boundary is at 30 m; its effect at the centre is 0.2 microtesla.

Limits: both codes treat each winding as a block of uniform current. Neither knows about single wires, layer jumps, joints or steel in the room.
