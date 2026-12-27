# What is unfinished, and where to start

## The dense model

It was rebuilt in one hour on 24 December 2026, because the earlier picture looked thin and too clean. The main view is installation day: covers off, a quarter of the magnet sawn out.

State at the last count: 17 modules, 41,411 pieces, 4,730 part names. Many names are single turns, sheets or bands, so the number of really different kinds is lower, perhaps a third.

What is weakest, the worst first:

1. **No complete collision check.** `dense/clash.py` stops at its time limit. Run it with `seconds=600 jobs=4` on a quiet computer. The last run (`dense/CLASH.txt`) reached about two fifths of 245,000 pairs, small shapes first, and found 18 pieces floating and overlaps up to 7.3 cm³. Known ones: the ring added under the M3 keeper (`coils.M3p_end_ring`) runs into the former's wedges, a red hose into a bore bracket, plugs into an eye bolt.
2. **Views nobody has looked at:** the service end of vessel and gradient coil, the inside of the covers, the warm side of the straps, the opened table pedestal from behind, the compressor side of the wall.
3. **Sizes are assumed** for most small hardware. Two things were added only to fill the pockets of the main coils: about 4 mm of cover band and a 4 mm ring under the M3 keeper. Neither is in the calculated design.
4. **The page and `parts.csv` still show the older model.** Either bring the two together or say so wherever both appear.

## The pictures

Agents who had built nothing scored them against photographs: 32 of 100 before the rebuild, then 41, 46, 58 and 66. What they still called fake, and what we see ourselves:

1. Signs and cable tags are speckled. The label material is changed in `dense/scene.py`, but nobody has rendered it since.
2. Coil sections: the noise filter smears the wire ends into something like wood grain. More samples, a larger picture, darker resin between the wires.
3. Magnet webs look a little like smoked glass. Foil flecks are too even, like tinsel. Shield, second foil and helium wall merge into one stripe.
4. The gradient coil is copper-brown between the tracks instead of dark red-brown.
5. Shell and table are too clean: no fingerprints, scuffs or dust. The window panes are flat grey with a hard white rectangle.
6. The water bottle renders almost black. It needs more passes for glass and water.

`dense/scene.py` also holds a larger exploded layout and a new light that have never been rendered. `W=900 S=16 T=8 dense/shots.sh all` shows them all. The cutaway at 2400 pixels took 12 minutes on eight cores.

A film was planned and never begun.

## The machine itself

The open points stand in the README under *What is wrong with it* and, in full, in `faults.md`: the loop against outside fields, the shim trays' lid and screw, the vent for a long pipe, a measured quench to compare with, and a built magnet whose evenness somebody has mapped.

A way of working that paid off: give the pictures to somebody who built nothing, ask for the five most fake things, and fix those first.
