# What one millimetre does to the field

Computed by `sens.py` and `extras.py`. Peak to peak over the 45 cm sphere, in ppm of 1.5 T. The linear part is a plain slope: the scanner takes it out with a steady gradient current. The curved remainder needs shims. The two do not add up to the total, because their extremes sit at different places. Mirror coils behave the same.

| Coil | Move | Total, ppm peak to peak per mm | Linear part (gradients can cancel) | Curved remainder |
|---|---|---|---|---|
| M1 | 1 mm along the bore | 818 | 925 | 456 |
| M1 | 1 mm sideways | 738 | 462 | 319 |
| M1 | tilt, 1 mm at the coil radius | 680 | 371 | 479 |
| M1 | radius 1 mm larger | 594 | 533 | 467 |
| M1 | 1 mm longer | 62 | 59 | 54 |
| M1 | 1 mm out of round | 357 | 0 | 357 |
| M2 | 1 mm along the bore | 454 | 183 | 487 |
| M2 | 1 mm sideways | 330 | 92 | 369 |
| M2 | tilt, 1 mm at the coil radius | 856 | 659 | 262 |
| M2 | radius 1 mm larger | 710 | 828 | 290 |
| M2 | 1 mm longer | 63 | 55 | 38 |
| M2 | 1 mm out of round | 171 | 0 | 171 |
| M3 | 1 mm along the bore | 811 | 821 | 182 |
| M3 | 1 mm sideways | 482 | 410 | 136 |
| M3 | tilt, 1 mm at the coil radius | 444 | 249 | 278 |
| M3 | radius 1 mm larger | 255 | 1 | 240 |
| M3 | 1 mm longer | 26 | 31 | 8 |
| M3 | 1 mm out of round | 171 | 0 | 171 |
| S1 | 1 mm along the bore | 108 | 115 | 49 |
| S1 | 1 mm sideways | 72 | 58 | 36 |
| S1 | tilt, 1 mm at the coil radius | 183 | 161 | 45 |
| S1 | radius 1 mm larger | 190 | 188 | 55 |
| S1 | 1 mm longer | 6 | 4 | 3 |
| S1 | 1 mm out of round | 28 | 0 | 28 |
| S0 | 1 mm along the bore | 61 | 72 | 7 |
| S0 | 1 mm sideways | 41 | 36 | 6 |
| S0 | tilt, 1 mm at the coil radius | 18 | 0 | 18 |
| S0 | radius 1 mm larger | 20 | 0 | 20 |
| S0 | 1 mm longer | 0 | 0 | 0 |
| S0 | 1 mm out of round | 13 | 0 | 13 |
