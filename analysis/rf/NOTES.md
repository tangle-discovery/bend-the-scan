# Radio coil
16-rung high-pass birdcage, 0.31 m radius, 0.50 m between ring centres, 25 mm rungs, 40 mm rings, shield at 0.33 m, 63.87 MHz. Teaching design, not a medical device. Run `birdcage.py`, then `check2.py`. **Computed** unless marked assumed.

| Ring capacitor | pF |
|---|---|
| Fourier-Bessel mesh modes, perfect shield | **118.5** |
| Filaments + image currents | 116.3 |
| Filaments + 1.1 m shield of patch loops | 110.8 |
| By hand, strips over a plane | 121.5 |
| By hand, with strip-to-shield capacitance | 114.3 |

Buy about 111 pF and trim +/-10 %. Without the shield it would be 46.8.
The 6 % gap to the patch model is the corner current: the two methods spread it differently where rungs meet rings. With 4 mm strips and no shield they agree to 0.2 %. Centre B1+ agrees to 0.5 %, and to 2.1 % at the worst of seven points. The strip-to-shield correction (-6 %) is by hand only.

- **B1+**: 0.200 uT/sqrt(W) loaded, 0.54 empty. Body: uniform cylinder 0.17 x 0.50 m, 0.6 S/m, permittivity 70 (assumed).
- **Uniformity, empty**: sd 1.6 % in the axial plane over 45 cm; 4.4 % over a 30 cm sphere (0.80 to 1.05 of centre); falls to 0.51 at the ends of the 45 cm sphere. **Useful length: 0.30 m above 80 %, 0.36 m above 70 %**, shorter than the magnet's 45 cm.
- **Power**: the imaging sequence's 180 (2.56 ms windowed sinc) peaks at 25.8 uT: **16.6 kW**, 1.5 kV on each capacitor. Amplifier: 25 kW peak, 1.34 times what is needed after 0.5 dB of cable loss (assumed). A 5.1 ms pulse would need a quarter of the power.
- **SAR**: 6.5 J per 90-180 pair in a 45 kg exposed trunk; 13.9 slices a second reach 2 W/kg (published limit, `safety_sar`), so 6 slices fit in the T1 sequence's 500 ms TR.

Weak points: no segmented tissue, so local SAR is not known; quasi-static fields, with rungs a tenth of a wavelength; capacitor Q 2000 and strip crowding 1.5 are assumed; no feed, matching or detuning circuit.
Phase convention: B1+ = (Bx - iBy)/2 with exp(+i w t). Points beyond 0.295 m are NaN.

**Remix at 3 T:** the quasi-static capacitor is 29.6 pF, but the hand correction for strip-to-shield capacitance takes it to 17.4 pF. At 128 MHz this model gives a starting value only; the coil needs a full-wave solve. Head-only size at 1.5 T: 155 pF, or 157 by hand with the same correction. Tissue conductivity stays at its 64 MHz value unless you change it.
