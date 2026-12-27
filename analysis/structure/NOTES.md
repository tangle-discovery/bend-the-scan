# Structure
`model.py` geometry and materials; `ccx_coldmass.py` CalculiX, quadrilaterals; `fem_coldmass.py` FEniCSx, triangles, own field evaluation; `vessels.py`; `report.py` -> `structure.json`, `coil_shift.json`.

| | hand | CalculiX | FEniCSx |
|---|---|---|---|
| M3 mean hoop, coil free, MPa | 20.5 | 20.5 | 20.4 |
| S1 mean hoop, coil free | 57.7 | 57.7 | 57.6 |
| S1 peak hoop, coil free | | 65.6 | 65.6 |
| S1 growth, coil free, mm | 0.47 | 0.49 | 0.49 |
| S1 peak hoop, banded, cold, energised | | 44.0 | 44.4 |
| Centre tube under M3+M2+M1 | -21.0 | -20.5 | -20.6 |
| Tie bars | 26.3 | 26.6 | 26.5 |

The large "J B r" figure in magnet.json (hundreds of MPa) is what an inner turn would see alone. A potted pack shares it.

- Wire: peak on metal 56 MPa (M1), 49 (S1), 44 (M3). Factor on a 100 MPa minimum yield: 1.8, 2.0, 2.3. S1 unbanded: 1.37.
- All coils stay pressed on average when energised: S1 0.50 MPa, M3 0.86, M2 1.2, M1 1.8. S0 by hand only: band 113 kN against 27 kN.
- Steel: worst wall stress 107 MPa, in the S1 outer flange, cold with no current; factor 4.0 on 4 K yield. This is the average plus linear part through the wall, 5 mm clear of corners: it moves under 1 % from the 3 to the 2 mm mesh (M1 flange 3.5 %). An earlier 166 MPa was one point beside a sharp corner, which climbs with every finer mesh. Those points are kept apart in `ccx_coldmass.json`; real corners get a fillet.
- Quench with all heaters dead (`quench_loads.py`): at 8.24 s M2 is pulled with 827 kN, four times normal, but M3 has dropped to 196. Worst wall 95 MPa, wire factor 1.8, both codes. Nothing yields. S0, which can reach 284 K if it starts the quench, is not in this model.
- Movement cold to energised, banded: S1 +0.112 mm radius, 0.17 mm outward (joints that can part, single tie bars; the ring model with glued joints said 0.033); M3 +0.056 and -0.066. Repeatable, so the bobbins can be cut to allow for it.
- Vacuum shell buckles at 6.5 bar by hand, 6.8 by FE. End plate 62 MPa, factor 2.1 at the worst corner.
- Helium vessel at 3 bar: bore tube buckles at 9.9 by hand, 11.0 by FE, factor 3.3. End plate 98 MPa mid span.
- Proof test at 1.43 times that, warm (`proof.py`): the vessel as it was fails. The 6 mm bore tube bends to 345 MPa where it meets the end plate, twice yield; `vessels.py` left out a 12 mm zone there and hid it. Lips machined on the end plates (6 mm on the tube, 12 mm on the shell, 10 mm corner radius) bring it to 145 MPa in both codes, factor 1.17. Welds are not modelled; the holes for the necks are in `neck.py`.

**After the attack of the machinist, an AI agent in that role (24 December).**
- Shield force turned round (`shield_reversal.json`): 70 kN in a failed quench, 191 at the bound. Holds, factor 5. The ordinary outward pull opens the bobbin seat by 0.13 mm; with the screw circle at 862 mm it is 0.05 and the web sees 216 MPa, factor 2.0. That web number still rises with a finer mesh.
- Load path (`load_path.json`): the 981 kN on the end coil closes on itself in the centre tube at 21 MPa. The weight did not: keys on the bare 6 mm shell gave 236 MPa standing, 929 at 4 g. Now it goes through the end plates: 52 and 186. The vacuum vessel at the feet is the thinnest margin at 4 g, factor 1.2 with the atmosphere. No transport frame is drawn.
- Fits (`fits.json`): 62 fits warm, cold, energised. 13 failed as first drawn; `drawing_now` says which are changed.
- Two necks (`neck.json`): 44 ripples 7 mm deep, 0.4 mm wall. They buckle as a column at 4.5 bar by the makers' rule. More ripples would leak less heat and fail the 4.29 bar test. Hole edges 163 MPa (necks) and about 197 (cold head sleeve) at the test, against 170: the second passes yield once in a thin skin. The rings are checked in one code only; the plain hole in two, 4 % apart.
- Shim tray (`shim_tray.py`): holds 10 or 15 mm of steel in its slot with the magnet on. Pulled halfway out in the field it is at its breaking point with 10 mm and past it with 15: magnet down first. Lid, filler, end screw and glue lines are not drawn.
- The cold vessel holds no more than the warm one: the bore tube fails by buckling, and strength does not help there. The vacuum vessel's bore tube buckles inward at 1.8 bar over the room, by hand, if perfectly round, so the relief plate must hold it below 0.5.

Weak points: winding moduli and the 30 MPa of winding tension left after relaxation are assumed. Banded runs treat the coil as bonded; local peaks of 25 to 30 MPa radial tension at coil corners are edge effects of that and **would crack or release the epoxy there**. Contact is an average: S1 and M3 lift locally at the ends (up to +4 MPa in the bonded model). Buckling is for perfect shells. Weld joints are checked by hand only. No fatigue check.
