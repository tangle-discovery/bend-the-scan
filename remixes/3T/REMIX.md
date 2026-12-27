# 3 T whole-body

Made by `python remix.py --field 3 --quick` (quick: coarser meshes and fewer random builds) in 13.1 minutes. Rerun later: cad, page. Teaching design, not a medical device.

Every number below was computed for this machine by the scripts in this folder. **The other .md files still describe the reference 1.5 T scanner**, and so do `refs/`, `validation/` and `analysis/edge/`.

| | reference | 3 T whole-body | |
|---|---:|---:|---|
| field, T | 1.5 | 3 |  |
| imaging sphere, cm | 45 | 45 |  |
| opening for the patient, cm | 60 | 60 |  |
| magnet length, m | 1.7 | 1.89 |  |
| magnet outside diameter, m | 1.97 | 2.12 |  |
| cold mass, t | 4.9 | 11.1 |  |
| wire, km | 50.9 | 90.2 |  |
| current, A | 382.2 | 454.1 |  |
| stored energy, MJ | 3.37 | 12.3 |  |
| field error as designed, peak to peak, ppm | 7.83 | 6.19 |  |
| second code against the first, field at centre, ppm | 0.145 | 0.161 |  |
| field error as built, before shims, median, ppm | 555 | 498 |  |
| field error after shims, median build, ppm | 8.82 | 4.08 |  |
| shim steel, kg | 8.11 | 7.26 |  |
| 5 gauss line, sideways, m | 2.48 | 2.82 |  |
| 5 gauss line, along the bore, m | 3.82 | 4.56 |  |
| peak field on the wire, T | 3.83 | 5.32 |  |
| load line used at 4.2 K, % | 67 | 68.8 |  |
| temperature margin, K | 1.8 | 1.76 |  |
| peak hoop stress in a winding, MPa | 50.2 | 47.9 |  |
| worst steel stress at 4 K, MPa | 74.1 | 92.5 |  |
| largest axial pull on a coil, kN | 981 | 4,308 |  |
| hottest spot in a quench from M3, heaters fire, K | 82.4 | 92.2 |  |
| hottest spot in a quench from M3, heaters dead, K | 126 | 137 |  |
| hottest spot, heaters dead, worst starting coil, K | 284 | 231 |  |
| voltage to ground in a quench from M3, heaters dead, V | 812 | 1,383 |  |
| voltage to ground, heaters dead, worst starting coil, V | 812 | 1,383 |  |
| helium pressure, worst of quench and lost vacuum, bar abs | 1.6 | 1.31 |  |
| vent pipe bore, mm | 125 | 250 |  |
| heat into the helium, W | 1.38 | 3.43 |  |
| cold head capacity over heat load | 1.13 | 0.495 | **under 1** |
| helium inventory, L | 2055 | 2384 |  |
| vacuum vessel buckling factor | 6.39 | 5.13 |  |
| helium bore tube buckling factor at 3 bar | 3.3 | 3.6 |  |
| vessel yield factor, helium | 1.39 | 1.5 |  |
| vessel yield factor, vacuum | 2.14 | 2.24 |  |
| gradient strength, weakest axis, mT/m | 40 | 40 |  |
| gradient slew at 2 kV, slowest axis, T/m/s | 161 | 166 |  |
| gradient position error at the sphere edge, % | 6.82 | 6.78 |  |
| gradient heat, kW | 17.5 | 17.4 |  |
| nerve limit: usable slew, X+Y+Z together, T/m/s | 23.9 | 24.2 |  |
| nerve limit: hardware slew over first-level limit | 2.68 | 2.68 | **over 1** |
| loudest imaging sequence, dBA | 93.2 | 99.1 | **over 99** |
| Larmor frequency, MHz | 63.87 | 127.7 |  |
| ring capacitor of the radio coil, pF | 118 | 29.6 |  |
| ring capacitor with stray capacitance counted, change, % | 5.9 | 42.7 | **over 20** |
| radio pulse power, 1 ms 180, kW | 3.46 | 6.13 |  |
| 180 pulses per second at 2 W/kg, 1/s | 30.4 | 16.9 |  |
| signal to noise of white matter, T1 picture, head average | 17.8 | 35.7 |  |
| picture error after shims, worst rod, mm | 0.133 | 0.144 |  |
| picture error, M3 moved 1 mm, mm | 12.9 | 38.8 |  |
| parts that cannot be got in | 0 | 0 |  |
| pairs of parts that collide | 0 | not run |  |

## Where it fails or is weak

- cold head capacity over heat load is 0.495  (needs 1): the cold head cannot keep up: helium boils away.
- nerve limit: hardware slew over first-level limit is 2.68  (limit 1): the amplifier can go faster than nerves allow: software must hold it back.
- loudest imaging sequence is 99.1 dBA (limit 99): above the 99 dBA limit at the ear before ear protection.
- ring capacitor with stray capacitance counted, change is 42.7 % (limit 20): the simple radio model is past its range: real capacitors must be found on the bench or with a full-wave code.

Not run: stress_fem, stress_sum, grad_fem, pictures, solids.

Slowest stages: safety 252 s, picture 246 s, rods 245 s, shim 207 s, stress 129 s, sweep 112 s.

Change `design.json`, then `python remix.py --here`.
