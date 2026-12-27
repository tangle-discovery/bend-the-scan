# Gradient coils
Teaching design, not a medical device. Rebuild: `build.py` (design, copper paths, field maps), `analyse.py`, `pns.py`, `acoustic.py`, `fem2.py`, `summary.py`. Numbers are **computed** unless marked assumed; full list in `gradient.json`.

| | X | Y | Z |
|---|---|---|---|
| Efficiency, uT/m/A | 63.0 | 62.9 | 61.9 |
| Current for 40 mT/m, A | 635 | 636 | 646 |
| Worst field error on the 45 cm sphere, % of G x 0.225 m | 6.6 | 6.8 | 3.7 |
| Worst local gradient error, 45 / 30 cm, % | 30 / 6 | 30 / 6 | 20 / 3 |
| Inductance, uH | 664 | 733 | 447 |
| Resistance at 20 / 60 C, mohm (DC) | 152 / 176 | 163 / 189 | 98 / 114 |
| Slew the amplifier can drive (2 kV assumed), T/m/s | 179 | 161 | 267 |
| **Slew a patient can take, -40 to +40 ramp, normal mode** | **44** | **45** | **56** |
| Heat at 30 % rms current, kW | 6.4 | 6.9 | 4.3 |
| Net force at 40 mT/m, N (sum of absolute forces ~2e5 N) | 21 | 48 | 0.3 |
| Leakage at the warm bore / 0.47 m shield, mT | 2.0 / 1.2 | 2.0 / 1.2 | 3.4 / 0.9 |
| Eddy field if the shield were perfect, % of G | -1.9 | -1.8 | -1.0 |

## Three ways
1. **By hand.** Z: adding `1.5 mu0 a^2 z/(a^2+z^2)^2.5` over the 86 rings gives 61.90. X: one integral over the sheet, `mu0 a (2a^2-z^2)/4R^5`, gives 62.99. A Maxwell pair with all 27 primary turns at its ideal place would give 169 for Z; the real primary, spread out for linearity, gives 129, and the shield takes 52 % of that. A Golay set with X's turns would give 235; ours gives 118, then 63 after shielding.
2. **Straight-segment Biot-Savart** on the copper paths: the table.
3. **Finite elements** (`fem2.py`: vector/scalar potential, own mesh, real plate thickness): efficiency within 0.03 %, field within 0.1 % at five points, inductance -1.6, -1.3, +0.8 %. X and Y sit low because the elements carry only the first azimuthal harmonic. The first Z run was 12 % high: it modelled the 7 mm conductors as infinitely thin. Given their width, the gap closed.
Convergence: chord error 1.2 to 0.05 mm moves efficiency 0.03 %; mesh 6 to 2.5 mm moves inductance 0.1 %.
All three share one drawing, so they cannot catch a wrong drawing. No measured whole-body coil has been reproduced here.

## Beyond the 45 cm sphere
GE states its imaging sphere as 48 cm. There our local gradient is 38 % too weak on the axis and 36 % too strong off it, so the diffusion error reaches **86 %**: worse than GE's 60 cm bore scanner (54 %), about the same as its 55 cm one (90 %). GE's torso volume is not stated. On our own 45 cm the figure is 58 %. `sizes.py`; doubling the sampling moves X from 84.6 to 85.3.

## Nerve stimulation limits this coil, not the amplifier
On a 0.20 m radius cylinder a full -40 to +40 ramp at hardware slew gives 78 T/s (X) against a first-level limit of 36 T/s. Formula `20(1+0.36/ts)`: published, `refs/published.json` safety_dbdt. All three axes together: about 22 T/m/s per axis in normal mode. The induced field in a uniform body (assumed) gives similar answers for X and Y (47); its 2.2 V/m rheobase is from memory. The imaging sequences in `sequences.json` peak at 24.9 T/s against 30.4 allowed, so they pass. The page's own scan has faster ramps: see `nerve` in `sound.json`.

## Noise
Echo-planar at 40 mT/m: median **117 dB(A), +/-19 dB (2 sigma)** over 400-1200 Hz; worst single point 133 dB(A), where the train meets the Z breathing mode near 1 kHz. Our spin-echo and gradient-echo sequences, one shot per 50 ms: about 92 dB(A), same band. Published for a 1.5 T imager: 115 dB SPL at 1 kHz, 123 dB peak. The band is wide because stiffness and loss are assumed (varied: 8 dB rms) and so is the wall coupling (6 dB assumed).
By hand: 83 kA/m x 1.5 T = 125 kPa on 265 kg/m2 at 1 kHz gives 121 dB. Breathing mode `sqrt(E/rho)/2 pi R` ~ 980 Hz; computed 956 and 1006.
Settle it with a tap test on the finished tube.

## Weak points
- X heat crosses the epoxy: about 31 K from copper to water, one-dimensional estimate, 0.8 W/mK assumed.
- Resistance rises about 1.3 times at 1 kHz from each coil's own field alone. Heat above is DC.
- Paths are closed loops. Turn-to-turn links and leads are not drawn; a thin link loop adds 0.06 % on X.
- A shield error of -1.9 % of G needs pre-emphasis. Real walls decay; this is the instant-response bound.
- Radial build is tight: 1 mm or so of insulation between Y and Z.
