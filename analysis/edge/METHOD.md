# How the experiment is run

Written and committed before the big run. The question and the prediction are in `PREDICTION.md`. Anything changed after the first result is listed in `RESULT.md` as a deviation.

## Magnets
- 32 random magnets, seeds `[81000, 0]` to `[81000, 31]`. They are new: the six old magnets of `tolerances/sweep.json` are **not** reused.
- Every coil gets independent normal errors with the same sigma in mm: place in three directions, tilt (run-out at the coil radius) about two axes, radius, length, and two phases of ovality. Scatter of whole layers stays at 0.1 mm at every sigma.
- One magnet keeps the same random numbers at every sigma and in every setting. Only the size changes.
- Fields of the moved coils are exact. Ovality is linear.

## Coil errors (sigma)
0.5, 0.71, 1, 1.41, 2, 2.83 and 4 mm in every setting. The base setting also gets 0.15 mm, for the temperature claim.

## Settings
| Name | Change from the drawn trays (24 trays x 15 pockets, 50 x 60 mm, 10 mm deep) | Why |
|---|---|---|
| base | none | |
| deep | 20 mm deep | prediction 1 |
| double pockets | 30 pockets of 30 mm along the bore, same total room | prediction 2 |
| no depth limit | none, strips still thin | prediction 3 |
| slopes to the gradients | steady gradient currents take the straight part, and it is not judged | attempt to break it: same steel, easier job |
| both signs | imaginary strips that push either way | attempt to break it: is one-way steel really what costs? |
| double trays | 48 trays of 25 mm round the bore, same total room | finer in the other direction |

## Shimming
The routine of `tolerances/mc.py`: plan with a linear programme (least peak, plus a thrift of 0.002 ppm per mm of full-size leaf), round to 0.1 mm leaves, fit with 1% steel error and 0.5 mm place error, measure perfectly, correct once.

Changes from that file, made before the run:
- 902 fit points spread evenly over the sphere instead of 738 on a grid, because the old points left gaps of 1 to 2 ppm.
- Thrift is charged by weight, so half-size leaves cost half.
- The rounding step uses single-precision arithmetic, for speed.

## Judging
Peak to peak on the 45 cm sphere at 4250 other points. A magnet passes under 10 ppm. The perfect plan and the rounded plan are judged too, to see which step fails.

**s50** is the sigma where the share of passing magnets falls through one half: nearest falling curve, straight line in log sigma. Its range is the middle 95% of 4000 redraws of the 32 magnets. Ratios to the base use the same redraw for both.

## Stopping rule
1. Run the whole table once.
2. If more than half still pass at 4 mm, add 5.66 mm, then 8 mm. Then stop, and give s50 as a lower bound.
3. If s50 is bracketed, add one sigma halfway across the bracket, for all 32 magnets.
4. No other sigma and no more magnets.

## Solver
HiGHS interior point, 300 s; if it stops for any reason, the simplex method, 900 s. If both stop, the run is counted as "solver failed" and left out of the share. It is never counted as a bad magnet.

**Amended before any result was looked at.** The first start of the run was stopped after 11 trials because the computer was busy and each took a minute. Only their run times were read. The plan now goes first to our own interior point method, which solves the same linear programme to 0.001 ppm in under a second. HiGHS (both ways, as above) is used if that does not close. The 11 trials are thrown away.

## Checks for false answers
Done on some magnets near s50, after the main run:
1. **Too few fit points.** Refit base and double pockets on about 3000 points.
2. **Thrift.** Repeat with one twentieth of it.
3. **Thin strips.** Compare with blocks of real thickness, magnetised in the direction the field and their own shape give. Then plan again with the thick blocks.
4. **Saturation.** Work out the field inside each block and compare it with what silicon steel needs.
5. **Room.** Thickest strip against the 59 mm between gradient winding and shield winding.

## Seen before writing this
Three trial runs with another seed (5), one magnet, at 0.15 and 0.3 mm, to time the code. All three passed. The old six-magnet sweep is described in `PREDICTION.md`.

# Addendum: runs added after the first table was seen

The table above was run and committed first (77c938f). It is left standing. What it showed: with deeper or unlimited pockets the perfect plan works, but the fitted steel does not come out under 10 ppm. That could be our own rule of correcting only once. So:

1. **Rounds.** Base, deep and no depth limit, with up to five measure-and-correct rounds, same 32 magnets. Leaves that are added get fresh weight and place errors. Leaves left alone keep theirs. A magnet passes as soon as one round brings it under 10 ppm. A magnet whose perfect plan is worse than 12 ppm gets one round only, because fitting cannot rescue it.
2. **Cleaner work.** The same with place error 0.25 mm, then 0.1 mm, then weight error 0.3%, one at a time, three rounds each.
3. **The dip.** The share for deep trays falls from 0.81 to 0.50 and rises to 0.69. Four independent draws of the fitting errors at 0.5, 0.6, 0.71, 0.84 and 1 mm, one correction as in the first table, show whether that is chance.
4. **A gentler error rule**, started before these were asked for: each pocket keeps one fixed error share for good, so measuring teaches the installer that error. Up to seven fittings. Also tried on doubled pockets with doubled depth.

Coil errors: base 0.5 to 1 mm, deep 0.5 to 2 mm, no limit 0.5 to 5.66 mm.

Seen before writing this: the results of item 4 for base and deep (they gain from a second correction and little after it). Nothing of items 1 to 3.

Expected: no depth limit climbs above 3 mm within three corrections. Place and weight errors matter about equally.

**Trimmed for time while running** (the machine closes). Seen by then: item 1 except the largest errors with no depth limit, none of items 2 and 3. Item 2 now runs at 0.71, 0.84 and 1 mm (base), 0.71, 1, 1.41 and 1.68 mm (deep), 0.71 to 4 mm (no limit). Item 3 runs at 0.5, 0.71 and 1 mm.

# Second addendum: one step past it, what should a builder change first?

Written while items 1 to 3 were still running. Seen so far: rounds for base and deep. Not seen: no depth limit, cleaner work, the dip.

Same 32 magnets, same error rule as item 1 (0.5 mm, 1%, fresh errors on every leaf added), up to five corrections. Three changes a builder could make:

- **15 mm of steel** in the 22 mm high tray that is already drawn. Whether the tray stays strong enough with 3.5 mm above and below the steel is not checked.
- **20 mm of steel, and the straight slopes left to the gradient coils.**
- **20 mm of steel and twice as many pockets.**

Expected s50 after two corrections: 15 mm about 1.25 mm, halfway between the 0.86 and 1.6 seen for 10 and 20 mm. With the slopes left out, 2.3 mm. With twice as many pockets, no more than 15% above 20 mm alone.
