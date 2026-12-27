# How much coil error can shimming hide, and what stops it?

Written before the experiment was run. The commit that adds this file is the proof. It is not edited afterwards; results go in `RESULT.md`.

## What we already knew when writing this
`tolerances/sweep.json`: six random magnets, scaled. At 0.5 mm of coil error (one sigma) shimming still works. At 1.0 mm, 3 of 6 come out under 10 ppm peak to peak over 45 cm. At 0.15 mm the typical magnet takes 8.4 kg of steel. So the rough place where it stops is not a prediction. **Why** it stops is.

## The two explanations
- **Too fine.** Coil errors make field shapes too detailed for steel strips at the bore wall to copy. More steel would not help. More, smaller pockets would.
- **Too full.** The pockets run out of room. The shapes are copyable; there is just not enough steel. Deeper pockets would help. More pockets with the same total room would not.

## Prediction: too full
Reason. A coil error made at about 0.5 m from the axis fades by about (0.225/0.5)^n at the edge of the imaging sphere for a shape of order n. By order 10 it is a few parts in ten thousand of the error itself. Steel in a 1.5 T field is saturated, so each strip pushes with a fixed strength and always the same way along the field. Correcting both signs therefore costs steel twice.

Let s50 be the coil error at which half of all magnets come out under 10 ppm, judged between the points the steel was fitted at.

1. **Twice the pocket depth** moves s50 by a factor of 1.6 to 2.2.
2. **Twice as many pockets along the bore, same total room,** moves s50 by less than 15 %.
3. **No limit on depth** (strips still counted as thin): s50 rises above 3 mm.
4. **The error is hidden, not removed.** Change of the shimmed field per kelvin of steel temperature grows in proportion to the coil error: 0.11 ppm/K at 0.15 mm becomes 0.6 to 0.9 ppm/K at 1 mm.

## What would prove this wrong
"Too fine" wins if 2 helps more than 1. Neither wins if both move s50 by less than 15 %. Point 4 fails if the growth is outside its range.

At least 24 random magnets per setting, seeds fixed before the first run, all settings run on the same magnets. Every result is published, including a no.
