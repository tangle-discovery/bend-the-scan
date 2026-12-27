# How much coil error can shimming hide, and what stops it?

**About 0.8 mm in the trays as drawn, and what stops it is room for steel.** Pockets twice as deep hide almost twice the error. Twice as many pockets, in the same room, hide hardly more. But deep pockets only pay if the steel is measured and corrected more than once. In short: **too full, and patience.**

The first change we would make: 15 mm of steel in the tray already drawn. That lifts the limit from 0.85 to 1.23 mm.

All of this is **computed**, for this one 1.5 T magnet. The prediction was committed before the run (`bbdf413`), the method too (`2cb44ab`, `984c18c`), the first table as `77c938f`. Those commits are in the working copy of the team, which is not public: they are from 24 December 2026, 00:26, 00:35, 00:51 and 01:42 UTC, and for that you have only our word.

**s50** is the coil error (one standard deviation, mm) at which half of all magnets still come out under 10 ppm over 45 cm.

## Prediction against outcome

This is the table as planned: 32 new random magnets (the six old ones are not reused), the same in every row, one round of correction.

| | Predicted | Came out | Verdict |
|---|---|---|---|
| 1. Pockets twice as deep | s50 x 1.6 to 2.2 | **x 1.65** (95% range 0.9 to 1.9) | Right, but not firmly |
| 2. Twice as many pockets, same room | under +15% | **+13%** (+6 to +21%) | Right, but not firmly |
| 3. No limit on depth | s50 above 3 mm | **0.8 mm** (below 0.5 to 1.1) | **Wrong** |
| 4. Drift with steel temperature at 1 mm | 0.6 to 0.9 ppm per kelvin | **0.72**, from 0.11 at 0.15 mm | Right |

"Too fine wins if 2 helps more than 1": it did not. "Neither wins if both move s50 by less than 15%": not so either. **Too full** stands, but prediction 3 failed, and that needed explaining.

| Setting | s50, mm | 95% range | s50 with perfect steelwork, mm |
|---|---|---|---|
| As drawn: 24 x 15 pockets, 10 mm deep | 0.79 | 0.73 to 0.86 | 0.90 |
| 20 mm deep | 1.30 | 0.69 to 1.50 | 1.67 |
| 30 pockets along the bore, same room | 0.89 | 0.82 to 0.98 | 0.93 |
| No limit on depth | 0.77 | below 0.5 to 1.06 | above 4 |
| Gradient coils take the straight slopes | 1.17 | 1.08 to 1.33 | 1.30 |
| Imaginary strips that push both ways | 1.47 | 1.29 to 1.64 | 1.68 |
| 48 narrower trays, same room | 0.64 | below 0.5 to 0.75 | 0.90 |

"Perfect steelwork" means the best plan, before rounding to leaves and before any error in weight or place.

## Why prediction 3 failed

Not for lack of room. With no depth limit the perfect plan still works for all 32 magnets at 4 mm. The steel put in was wrong. It is **assumed** to be 1% out in weight and 0.5 mm out in place. At 1 mm of coil error the magnet needs about 45 kg, and a small error on a large correction is a large mistake. We allowed one round of correction, and that left the median magnet at 10.9 ppm.

So our own rule of correcting once may be doing the talking. The added runs below test that.

## What the failing magnets fail on

Figures from `left.py`, medians over magnets (`shim_limit.json`, `left`).

- **As drawn, at 0.84 mm:** 20 of 32 fail. In 12 of them even the perfect plan fails, 3 more fail at rounding and 5 at fitting. About 85 of 360 pockets are full.
- **A full tray looks like one that is too coarse.** Where the perfect plan fails at 1 mm, the large smooth errors (orders 1 to 5) are cut from hundreds of ppm to 5 or less. What is left sits in orders 6 to 12, up to 21 ppm at order 8. The coils put only 13 ppm there. **The steel made the rest itself**: some pockets are full, their neighbours stand in for them, and the pattern turns lumpy. Someone who saw only this map would order finer pockets. Finer pockets gain 13%, deeper ones 65%.
- **At 2 mm** the trays give up on the smooth errors too: 150 to 320 ppm is left in each of orders 1 to 6.
- **No depth limit:** up to 4 mm the perfect plan never fails. At 2 mm what is left is 1 to 3 ppm in every order. That is the print of steel with small errors in weight and place.
- **Order 12 belongs to the design**, 4.7 ppm before any coil error. Magnets that pass still have 4 to 6 ppm there.
- **One-way steel costs as much as depth.** Strips that could push both ways would hide 1.9 times the error, about the gain of doubling the depth. Real steel in this field is magnetised one way only.
- **The straight slopes take about 40% of the steel.** Leaving them to steady gradient currents raises s50 by 48%. Whether the gradient amplifiers can spare that current was not worked out.

## Weak points

- One magnet design, one steel layout, one pass mark. At 5 or 20 ppm the numbers differ.
- The map is measured perfectly.
- With 32 magnets, the deep setting is loosely pinned under one correction: its share of good magnets goes 0.81, 0.50, 0.69 at 0.5, 0.71 and 1 mm.
- Earlier work names both limits (`PRIOR.md`). Abe of Hitachi wrote in 2017 that trays must both form the shapes and hold enough iron. We found no published measurement of which limit comes first; that does not mean there is none. We claim only the sweep.
- The runs use 0.100 mm leaves, 2.0 T and 7850 kg/m3. The steel since chosen (`parts.csv`) is 0.102 mm, 2.02 T and 7650. A full pocket then pushes 1% harder, far inside the ranges above. Not run again.

## Deviations from the plan

- The plan solver was changed before any result was read (`METHOD.md`, amended). On two trial magnets its objective matched HiGHS to 0.0002 ppm. No solve failed in any setting.
- The first saved version of this page (`e66a219`) gave wrong figures for the leftover orders. They were written before they were checked against the run files. The section above replaces them.
- Everything below this line was added after the first table was seen.

---

# Added after the first table was seen

Planned in the addenda of `METHOD.md`. The verdicts above stay as they are.

## More rounds of correction

Same 32 magnets. Every leaf added gets its own fresh error; leaves left alone keep theirs. s50 in mm, 95% range in brackets.

| Corrections | As drawn | 20 mm deep | No limit on depth |
|---|---|---|---|
| 1 | 0.82 (0.75 to 0.88) | 1.22 (0.68 to 1.34) | 1.00 (0.60 to 1.15) |
| 2 | 0.85 (0.80 to 0.91) | 1.60 (1.49 to 1.74) | 2.2 (1.8 to 2.9) |
| 3 | 0.85 | 1.62 (1.49 to 1.76) | 4.1 (2.6 to 4.8) |
| 4 | 0.85 | 1.62 | 4.6 (3.8 to 5.4) |
| 5 | 0.85 | 1.62 | 5.0 (4.3 and up) |

- **The answer is: too full, and patience.** With room and three corrections, half the magnets pass at 4 mm. Prediction 3 was wrong for one correction. With three the estimate is above 3 mm; with four the whole range is.
- **Prediction 1 gets firm.** After two corrections, 20 mm deep hides 1.88 times the error of the trays as drawn (1.80 to 1.96).
- **The second correction is the one worth paying for.** At 0.5 mm of coil error, 24 of 32 magnets pass after one correction and all 32 after two. A third helps only where a lot of steel goes in.
- **"No limit" is a thought experiment.** At 1 mm the thickest pile is 100 mm, and at 4 mm it is half a metre. The gap between the gradient windings is 59 mm.

## Cleaner work: which steel error matters?

One change at a time. The run so far assumed 0.5 mm in place and 1% in weight. s50 in mm after one correction, and after two.

| | As drawn, 1 / 2 | 20 mm deep, 1 / 2 | No limit, 1 / 2 |
|---|---|---|---|
| 0.5 mm, 1% (as assumed) | 0.82 / 0.85 | 1.22 / 1.60 | 1.0 / 2.2 |
| Place 0.25 mm | 0.83 / 0.85 | 1.41 / 1.61 | 1.5 / above 4 |
| Place 0.1 mm | 0.84 / 0.85 | 1.53 / 1.62 | **2.9 / above 4** |
| Weight 0.3% | 0.85 / 0.85 | 1.54 / 1.63 | 1.2 / 3.0 |

- **Place matters more than weight**, and it shows once piles are thick. With no depth limit, putting each pile within 0.1 mm lifts the first-correction limit from 1.0 mm (0.6 to 1.1) to 2.9 (1.8 to 3.4). Weighing three times better lifts it to 1.2 (0.9 to 1.6).
- **In 20 mm pockets either one helps about equally.** At 1 mm of coil error, 20 of 32 magnets pass after one correction with 0.5 mm and 1%. With 0.25 mm it is 29, with 0.1 mm 30, with 0.3% 28. A second correction with the sloppy steel also gives 30.
- So a tray that holds each pile to 0.25 mm or better **saves one round of correction** at that error. It does not move the final limit of 1.6 mm. Only room does that.
- Trays as drawn gain almost nothing from either: they are full.

## The dip at 0.71 mm was chance

In the first table the share for 20 mm pockets went 0.81, 0.50, 0.69 at 0.5, 0.71 and 1 mm. We fitted the same 32 magnets four times over, each with new steel errors. At 0.71 mm the four shares were 0.50, 0.84, 0.66 and 0.53. The averages are 0.79, 0.63 and 0.61: a slow fall, no dip. The rise from 0.71 to 1 mm is -0.02 (95% range -0.11 to +0.05).

That is why prediction 1 was so loosely pinned under one correction: near 10 ppm, one draw of steel errors decides whether a magnet passes.

## A gentler rule, tried first

Before the rounds above we had started a kinder version: each pocket keeps one fixed error for good, so that measuring teaches the installer that error. After six corrections it gives 0.86 mm as drawn, 1.63 mm at 20 mm and 5.2 mm with no depth limit. Nearly the same, so the rule for errors does not decide the answer. A fourth setting, double pockets with 20 mm, was cut short for time and gives no s50.

## Could the answer be an artefact?

The checks promised in `METHOD.md`, on the first eight magnets, near each setting's s50 (`checks.py`; `checks` in `shim_limit.json`).

- **Solver.** No solve failed in any run.
- **Too few fit points.** With 3002 points instead of 902 the same magnets pass: 3 of 8 as drawn, 4 of 8 with double pockets. The perfect plan gets 5% better as drawn and 10% better with double pockets, so prediction 2 is a little unkind to small pockets.
- **Thrift.** With steel counted at a twentieth of the price the same perfect plans pass. The finished magnets are no better: 2 of 8 instead of 1 as drawn, 1 instead of 2 at 20 mm. With no depth limit they get much worse, 0 instead of 4, because more steel brings more error.
- **Strips are not thin.** With blocks of real thickness, planned again, the same magnets pass as drawn (3 of 8) and at 20 mm (6 of 8). But the thin-strip plan carried out with real blocks is 5 to 21 ppm worse as drawn. Whoever shims a real magnet must plan with real blocks.
- **Strips are not thin, with no depth limit.** Here the simple check failed: planned again with real blocks, 6 of 8 magnets stayed above 10 ppm and jumped about. A better method (`thick_plan.py`), with piles kept to the 59 mm between the gradient windings, does settle. At 0.84 mm all eight perfect plans reach 3.6 to 5.7 ppm. At 2 mm three of three finished ones reach 3.8 to 5.3. A fourth stood at 12.8 and was still improving when time ran out; the other four were not run. So at 0.84 mm the room is real, and at 2 mm it looks so. These are perfect plans; fitting such piles was not simulated. The 4 and 5 mm in the table of rounds are for thin strips only.
- **Saturation.** The field inside the blocks stays above 890 kA/m as drawn and 790 kA/m at 20 mm. We take silicon steel as full far below that. That is **from memory**; a data sheet for this steel would settle it.

## One step past it: what should a builder change first?

**Put 15 mm of steel in the tray that is already drawn, instead of 10.** The tray is 22 mm high. After two corrections s50 goes from 0.85 to **1.23 mm** (1.14 to 1.31), 1.44 times as much (1.41 to 1.48). We had written down "about 1.25" first. At 1 mm of coil error 29 of 32 magnets pass instead of 6. The tray can hold it: 6.5 MPa in its slot with the magnet on, against 40 for a lasting load (assumed). But no tray may be moved with the field on. Halfway out, a full one reaches 117 MPa with 10 mm of steel and 147 with 15, against a strength of 120 (`analysis/structure/shim_tray.json`). So every correction costs a ramp down and up.

What each change buys, cheapest first (the order is our judgement, nothing was priced):

| Change | What it buys |
|---|---|
| Measure and correct a second time | At 0.5 mm of coil error, all 32 magnets pass instead of 24 |
| 15 mm of steel in the same tray | s50 x 1.44 |
| Hold each pile to 0.25 mm in deeper pockets | one round of correction saved |
| 20 mm of steel, needs a higher tray | s50 x 1.88 |
| 20 mm of steel, and the gradient coils carry the straight slopes | **s50 2.4 mm** (2.2 to 2.6), x 2.8 |
| Finer pockets | s50 +13%: last on the list. With 20 mm of steel, 16 of 32 pass at 1.68 mm instead of 13 |

We had expected 2.3 mm for the slopes. That row costs steady current in the gradient amplifiers, and nobody here has worked out how much. Our first run of it gave 0 of 32 at every error: the script judged the field with the slopes still in. It was corrected and run again.

More steel is not free. At 1 mm of coil error the trays hold about 49 kg of steel, and the field moves about 0.7 ppm for each kelvin the steel warms (computed for 10 and 20 mm; both give 0.72).

Two runs were cut short when the machine had to close: double pockets with 20 mm of steel (two coil errors finished, so no s50) and the thick piles at 2 mm.
