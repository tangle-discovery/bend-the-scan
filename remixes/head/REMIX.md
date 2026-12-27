# 1.5 T head-only

Made by `python remix.py --head --quick` (quick: coarser meshes and fewer random builds) in 11.6 minutes. Rerun later: cad, drift, five, page. Teaching design, not a medical device.

Every number below was computed for this machine by the scripts in this folder. **The other .md files still describe the reference 1.5 T scanner**, and so do `refs/`, `validation/` and `analysis/edge/`.

| | reference | 1.5 T head-only | |
|---|---:|---:|---|
| field, T | 1.5 | 1.5 |  |
| imaging sphere, cm | 45 | 24 |  |
| opening for the patient, cm | 60 | 32 |  |
| magnet length, m | 1.7 | 1.27 |  |
| magnet outside diameter, m | 1.97 | 1.6 |  |
| cold mass, t | 4.9 | 2.25 |  |
| wire, km | 50.9 | 17.1 |  |
| current, A | 382.2 | 527.7 |  |
| stored energy, MJ | 3.37 | 1.13 |  |
| field error as designed, peak to peak, ppm | 7.83 | 0.965 |  |
| second code against the first, field at centre, ppm | 0.145 | 0.18 |  |
| field error as built, before shims, median, ppm | 555 | 442 |  |
| field error after shims, median build, ppm | 8.82 | 4.72 |  |
| shim steel, kg | 8.11 | 1.59 |  |
| 5 gauss line, sideways, m | 2.48 | 1.78 |  |
| 5 gauss line, along the bore, m | 3.82 | 3.15 |  |
| peak field on the wire, T | 3.83 | 3.88 |  |
| load line used at 4.2 K, % | 67 | 77.5 |  |
| temperature margin, K | 1.8 | 1.25 |  |
| peak hoop stress in a winding, MPa | 50.2 | 43.7 |  |
| worst steel stress at 4 K, MPa | 74.1 | 61.5 |  |
| largest axial pull on a coil, kN | 981 | 472 |  |
| hottest spot in a quench from M3, heaters fire, K | 82.4 | 81.6 |  |
| hottest spot in a quench from M3, heaters dead, K | 126 | 125 |  |
| hottest spot, heaters dead, worst starting coil, K | 284 | 233 |  |
| voltage to ground in a quench from M3, heaters dead, V | 812 | 441 |  |
| voltage to ground, heaters dead, worst starting coil, V | 812 | 441 |  |
| helium pressure, worst of quench and lost vacuum, bar abs | 1.6 | 1.91 |  |
| vent pipe bore, mm | 125 | 100 |  |
| heat into the helium, W | 1.38 | 0.729 |  |
| cold head capacity over heat load | 1.13 | 2.19 |  |
| helium inventory, L | 2055 | 1021 |  |
| vacuum vessel buckling factor | 6.39 | 11.9 |  |
| helium bore tube buckling factor at 3 bar | 3.3 | 3.74 |  |
| vessel yield factor, helium | 1.39 | 2.17 |  |
| vessel yield factor, vacuum | 2.14 | 2.84 |  |
| gradient strength, weakest axis, mT/m | 40 | 40 |  |
| gradient slew at 2 kV, slowest axis, T/m/s | 161 | 1,421 |  |
| gradient position error at the sphere edge, % | 6.82 | 3.84 |  |
| gradient heat, kW | 17.5 | 1.33 |  |
| nerve limit: usable slew, X+Y+Z together, T/m/s | 23.9 | 59.8 |  |
| nerve limit: hardware slew over first-level limit | 2.68 | 2.12 | **over 1** |
| loudest imaging sequence, dBA | 93.2 | 80.5 |  |
| Larmor frequency, MHz | 63.87 | 63.87 |  |
| ring capacitor of the radio coil, pF | 118 | 162 |  |
| ring capacitor with stray capacitance counted, change, % | 5.9 | 1.54 |  |
| radio pulse power, 1 ms 180, kW | 3.46 | 0.21 |  |
| 180 pulses per second at 2 W/kg, 1/s | 30.4 | 85.3 |  |
| signal to noise of white matter, T1 picture, head average | 17.8 | 72.1 |  |
| picture error after shims, worst rod, mm | 0.133 | 1.13 | **over 1** |
| picture error, M3 moved 1 mm, mm | 12.9 | 54 |  |
| parts that cannot be got in | 0 | 0 |  |
| pairs of parts that collide | 0 | not run |  |

## Where it fails or is weak

- nerve limit: hardware slew over first-level limit is 2.12  (limit 1): the amplifier can go faster than nerves allow: software must hold it back.
- picture error after shims, worst rod is 1.13 mm (limit 1): bends the picture by more than a pixel.
- signal to noise rises 4.1 times for 1.0 times the field: the usual rule is one for one at the same size. A smaller, closer coil explains part of it; the uniform body in our radio model may flatter the rest.

Not run: stress_fem, stress_sum, grad_fem, pictures, solids.

Slowest stages: safety 285 s, rods 254 s, picture 244 s, cad 141 s, noise 100 s, radio 94 s.

Change `design.json`, then `python remix.py --here`.
