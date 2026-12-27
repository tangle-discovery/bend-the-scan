# Quench
`common.py` influence matrices; `quench.py` code A; `code_b.py` code B; `heaters.py`; `vent.py`; `report.py` -> `quench.json`; `event.py` -> `event.json` for the page. All geometry comes from `design.json` through `analysis/cryo/stack.json`. `analysis/engineering.sh` runs cryostat, quench and structure in order; `QUICK=1` uses coarser meshes.

By hand: 3.37 MJ spread over all the wire gives 59 K; dumped in one M3, 114 K. The wire takes 0.99 MA2s to reach 300 K: full current for 6.8 s.

| case | hot spot K | same, by hand from the current | finer mesh, same instant | to ground V | half current s |
|---|---|---|---|---|---|
| both heater circuits, start M3 | **82** | 79 | 82 | 121 | 3.8 |
| one circuit dead | 88 | 84 | | 135 | 4.0 |
| all heaters dead, start M3 | 126 | 120 | 121 -> 119 at 9 s | **812** | 5.1 |
| all heaters dead, start M1 | **172** | 167 | 169 -> 169 at 59 s | 551 | 6.2 |
| all heaters dead, start M2 | 145 | 140 | | 384 | 5.6 |
| all heaters dead, start S0 | **284** | 279 | 277 -> 277 at 60 s | 653 | 7.8 |
| both circuits, start S0 | 78 | 77 | | 129 | 4.0 |
| one circuit dead, start S0 | 84 | 83 | | 147 | 4.2 |
| no heaters, no shunts | 163 | 155 | | 1189 | 6.0 |

**The machine needs its heaters.** With all of them dead, a quench that starts in the small centre coil S0 has only that coil to warm, and it reaches 284 K. We had only tried M3, M1 and S1 and called this survivable; it is not something to rely on. One working circuit is enough wherever it starts. 812 V also needs insulation proven well above that, and current lingers 2 to 4 minutes. The shunts take up to 1.32 MJ in one section, which sets their copper: 18, 26 and 25 kg, ending at 221 to 223 K.

**Two mistakes found late, both ours.** (1) Temperature was stepped from 4.2 K, where heat capacity is tiny; the first step jumped tens of kelvin. Now enthalpy is stepped. (2) Some field points sat almost on a source filament, so M1's peak field read 17 % high. Both shifted the 1.5 T hot spots by only a few kelvin, but a smaller, higher-current test design came out at 105 K when the hand value was 53. That mismatch exposed them.

**Second code.** Code B has no propagation law; heat diffuses turn to turn.

| hot spot K | code A | code B |
|---|---|---|
| heaters, start M3 | 82 | 72 |
| heaters dead, start M3 | 126 | 100 |
| heaters dead, start M1 | 172 | 124 |
| bare | 163 | 131 |

**They disagree by 12 to 28 %**, B always lower. B lets the hot spot cool into its neighbours, and its normal zone spreads faster than the measured law. With the textbook law code A gives 133 K bare, next to B's 131, so there most of the gap is the choice of law. We design on the higher number. Only a measured quench could settle it.

**Outside check.** MICE coupling coil: ours 158 K, 2339 V, 240 V layer to layer; published simulations 135 K, 2114 to 2800 V, 155 V. We read 17 % hot and 55 % high on layer voltage. Those are other people's calculations: **no measured quench has been compared.**

- 5 gauss line: 2.5 to 4.2 m sideways, 3.8 to 5.5 m axially, for a few seconds with heaters working. Starting in S1 with heaters dead: 7.2 and 9.2 m.
- Helium: 1349 L boiled in 5 minutes, peak heat 70 kW, 1.51 bar absolute and 2.5 kg/s through the first way out as drawn: DN125 neck, a swept bend in the header, then a 150 mm pipe. That is 0.09 bar below the second disc, and liquid in the pipe takes it past, so both may burst. Vacuum lost: 1.60 bar with both necks open, 2.56 with one blocked, against a design of 3.0. Doubling the heat transfer: 1.62 bar with both open. Gas only; with liquid thrown into the pipe see `analysis/safety/relief.json`.
- One pipe, one function: `drawn()` in `vent.py`, also used by `analysis/safety/relief.py`. Until 24 December this file ran 125 mm all the way out and gave 1.58 and 2.93. The turn in the header was in neither file. Counted as it was drawn, a sharp corner with a loss of 1.0, it took the worst double fault with liquid to 3.04 bar, over the limit. So the header became a swept bend: 0.32 on the second neck, 0.5 on the first, which has the hole for the leads (handbook size, assumed). Now 2.91, with the gas held at 40 K. `pipe_gas.py` follows the heat in the pipe steel instead: 2.27 at 8 m, but 3.55 at 30 m, so the rule is at most 10 m and four bends. DN100 and DN200 in `vent.json` are straight pipes, for comparison only.
- Heater delay: 3 ms computed, 27 ms by hand at 30 K properties; 50 ms used after a 10 V trip.

Weak points: RRR 100, epoxy conductivity and insulation thickness assumed. Coils are adiabatic while the current decays. No eddy heating of the wire (it would help). The vent lets vapour leave first; a real quench throws liquid, which raises pressure. 6 kW/m2 for loss of vacuum is a remembered literature value. Joints and the persistent switch are not modelled. Whether the measured propagation law still holds at the fields and currents of other designs (3 T, head-only) has not been checked.
