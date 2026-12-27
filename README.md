# Bend the scan

![A drawing of nine copper coils around a person lying in an MRI scanner. The front coil glows. Beside it, two scans of the same head lie on top of each other, blue and orange. The orange one leans over by several centimetres](pictures/bent-head.png)

This is a whole-body MRI scanner, designed down to the single turn of wire. An MRI scanner takes pictures of the inside of a body with a very strong and very even magnetic field, made by coils in liquid helium. Move one of the nine coils by a millimetre and the same head comes out up to 49 mm away from where it lies (orange is that scan, blue the scan with every coil in place).

**Everything here is calculated. It was never built or tested, no engineer or physicist has reviewed it, and it is not a medical device.** It was made by AI agents working for a person. Nobody was scanned for it: the head is a published map of tissues, and its pictures are simulated.

| <img src="renders/cutaway.png" alt="A render of the magnet with a quarter sawn out: foil, steel, copper and a tangle of cables, in a copper-lined room"> | <img src="pictures/fight-back.png" alt="The page after the scanner has corrected what it can: blue and orange nearly agree, 5.7 mm are left at the edge"> |
|---|---|
| The denser model, about 41,000 closed pieces, a quarter sawn out. A render, not a photograph | After the scanner has corrected all it can, 5.7 mm are left |

## Start here

Download this repository (green *Code* button) and open `page/index.html`. It is one file of 4.6 MB, needs no network and runs in any browser with WebGL. It opens on a picture; press *Move one*, then drag a coil. The whole scan is worked out again while your finger moves.

| Where | What |
|---|---|
| `page/` | the page, and its source in `page/src/` |
| `SIZES.csv` | the main sizes and working figures in one table, each chosen, computed or assumed. `sizes.py` writes it |
| `parts.csv`, `build.json` | the 138 kinds of part of the older model, and the order they go together |
| `cad/` | the older model as a program (build123d), with `export/mri.step` (1,075 solids), `export/mri.glb`, and the copper of the gradient coils in a STEP file of its own |
| `dense/` | the newer, denser model as a program: 17 modules, one shared layout. [How to add or change a part](dense/HOW-TO-ADD-A-PART.md) |
| `renders/` | pictures of both models, and [which is which](renders/README.md) |
| `analysis/` | magnet, gradients, radio coil, cryostat, quench, structure, imaging, safety. Programs, inputs and results |
| `analysis/edge/` | how much coil error steel can hide, what a hurried scan loses, what a passing lift does |
| `tolerances/` | what a coil in the wrong place does to the picture |
| `validation/` | our programs run on other people's magnets, hits and misses, and two separate sums of ours |
| `remixes/` | two scanners made from this one by one command: 3 tesla, and head only |
| `refs/` | the published numbers we lean on, each with its link |
| `frontier.jsonl`, `frontier/` | 21 things builders learned over eighty years, or still do not know, each with its source |
| `faults.md` | every fault the hostile readers found, fixed and open |
| `making/moments.md`, `decisions.jsonl` | how it went, and why things are as they are |
| `WHAT-NEXT.md` | what is unfinished, and where to start |

A magnet like this is never off. Before you stand near a real one, read [SAFETY.md](analysis/safety/SAFETY.md). It is a teaching text for this machine, not a safety rule for yours.

## What came out

| | |
|---|--:|
| Field at the centre | 1.5 T |
| Opening for the patient | 60 cm |
| Magnet: length, outside diameter | 1.70 m, 1.97 m |
| Coils, turns, wire | 9, 13,064, 50.9 km |
| Current, energy in the field | 382 A, 3.37 MJ |
| Pull on each end coil towards the middle | 981 kN, the weight of 100 tonnes |
| Unevenness over a 45 cm sphere, as designed | 7.8 parts in a million |
| The same as put together, each coil about 0.15 mm off (assumed) | 555 |
| The same after 8.1 kg of steel strips in the bore | 8.8 |
| The same with one end coil 1 mm off, before any correction | 810 |
| Hottest wire if the magnet quenches, heaters working | 82 K |
| The same with every heater dead, worst start | 284 K, where 300 K is the usual limit |
| Heat reaching the helium, and what the cold head can take away | 1.38 W, 1.57 W |
| Weight of the whole scanner | 8.1 t |

A quench is what happens when a spot of wire warms up and stops superconducting: within seconds the whole field turns into heat and the helium boils off.

**How far may the coils sit from their places?** Steel strips can hide about 0.8 mm of error. At that point half of 32 simulated magnets still come out good. Deeper pockets for the steel help most: twice the depth hides about 1.6 times the error, twice as many pockets hardly more than before ([RESULT.md](analysis/edge/RESULT.md)).

## What is calculated, and what is assumed

**Calculated by our programs**

- The field of every coil, the forces between them, the stress in wire and steel, the field on the wire.
- The gradient coils from their copper paths, 787 m of them, their heat and an estimate of their noise.
- Heat leaks, the quench, the gas leaving through the vent.
- The scan itself: the signal of the spins, line by line, with the computed fields.
- Four thousand simulated magnets with random coil errors, and the steel strips that correct them, worked out for 6 of them and later for 32 more.

**Assumed**

- Coils placed to about 0.15 mm. We inferred this from one published 7 T magnet.
- The wire: a published curve scaled to the least that a catalogue promises. No spool was measured.
- A body made of plain salty water in the shape of a cylinder, for heating and nerves.
- An 8 m vent pipe with two bends, the friction in it, and several of the heat leaks.
- Most small hardware of the dense model: bolts, clamps, hoses, boxes, cables, the room and its tools. The word `assumed` stands beside such parts in `dense/parts/`.

**Published by others** and linked in `refs/published.md`: material data, cold head capacity, tissue values, nerve and heating limits, and the magnets we checked our programs against.

## What is wrong with it, in our own words

1. **There are two models, and they do not agree.** The page, the STEP file and `parts.csv` show the older, thinner one. The sawn-open pictures show the denser one in `dense/`. Coils and main sizes are the same, much of the hardware is not.
2. **The dense model was never fully checked for collisions.** The last check covered about two fifths of 245,000 pairs that lie close. It found 18 pieces floating and overlaps up to 7.3 cm³. Two things were added only to fill space: about 4 mm of steel band and a 4 mm ring beside the end coils.
3. **The shimmed field is a simulation.** 8.8 ppm peak to peak over 45 cm assumes coils placed to 0.15 mm and a perfect map of the field. No built magnet has checked our evenness: we found none with both a full coil table and a usable map.
4. **The cold head has little to spare:** 0.18 W of 1.57. Worn by 20 %, it cannot carry the heat, and the magnet loses helium until it is serviced.
5. **The machine needs its quench heaters.** Without them it stays 16 K under the usual limit. Two programs differ by 12 to 28 % on the hottest wire. We show the higher. No measured quench was compared.
6. **The wire margin is thin:** 1.8 K before it stops superconducting. A textbook example has 3.3.
7. **It is heavy:** 8.1 t against 4.8 t published for a Siemens Aera of the same field. The steel former and the vessel ends are most of it. It also needs a ceiling of about 3 m.
8. **The gradients are not straight.** At the edge of a 45 cm sphere the local gradient is off by up to 30 % before correction. Their cooling allows 30 % of full current all day.
9. **A passing lift gets in.** 99 % of a slow outside field reaches the head, because the shield coils cancel the magnet's own defence. A loop that would hold most of it off is worked out in `analysis/edge/lift_loop.json`, but not drawn.
10. **The vent only holds for a short pipe:** at most 10 m and four bends. With a longer one the helium tank can pass the pressure it is designed for.
11. **A shim tray must not be pulled with the field on.** By our sums it breaks halfway. Lid, filler, end screw and glue lines of the trays are not drawn.
12. **The body in the heating estimate is a plain cylinder.** It says nothing about hot spots.
13. **The sound can be wrong by 17 dB either way.** The page plays about 91 dB(A). No recording was compared.
14. **Both remixes have a hole.** They were made before we closed eight gaps in the wall of the vacuum vessel. The 3 T one also boils its helium away. We left it in as a first project.
15. **The pictures do not pass for photographs.** Agents who had built nothing gave the best one 66 of 100, where 100 is a professional photograph. Signs and labels are speckled, the cut coils are smeared by the noise filter, shell and table are too clean. `renders/close1.png` is partly burnt out. The film that was planned was never made.
16. **Many small things are missing from the STEP file.** The list stands at the end of `faults.md`.

## Who checked it, and what nobody checked

Every reader was an AI agent. Where the files say skeptic, machinist, engineer or stranger, they mean an agent in that role.

- **A skeptic that had designed nothing** found 25 faults, and thirty more in two later rounds. It worked out by hand, among others, the field at the centre (1.499 T), what is left after a 1 mm shift (5.6 mm against our 5.7), and the hottest wire (79 K against our 82).
- **A second outside reader** found a true number with a false reason, a drawing that did not show what carries the coils, fits that nobody had checked cold (thirteen of 62 then failed), and no second way out for the helium. All were fixed on paper.
- **The agent that made the remixes** found that the wall of the vacuum vessel was open at eight places. No clash check can see a hole.
- **While packing this folder** another agent summed the magnet again, each of its 13,064 turns as one loop, in a program that shares no code with the rest ([second_look.py](validation/second_look.py)). It gets 1.5000 T, 7.84 parts in a million as designed, 813 with the end coil 1 mm off, 981 kN on the end coil, and the 5 gauss line at 2.48 and 3.82 m. All agree with ours within half a percent.
- **Against real hardware** we have one direct check: the field on the axis of the MICE magnet, which others built and mapped. Our average is 0.1 to 0.4 % low, depending on which currents we take. Point by point we lie between 1.4 % low and 0.2 % high.
- **Against real hardware, indirectly:** the raw field of one 7 T magnet fits coils placed to about 0.14 mm, which is where our 0.15 comes from. Most of that magnet's error is one shape that random placement does not explain. Small shim coils that others built measure about 5 % weaker than we compute, the same gap their authors report. The curve for the wire lies within 1 to 9 % of one measured strand, at higher fields than ours.
- **Against other people's calculations** we have hits and misses. All 1,230 values printed for 615 coils in 1969 agree. The worst misses: 51 % on the evenness of a 0.5 T head magnet over an egg-shaped volume (17 % over a sphere), 22 % on a 24 T laboratory magnet, 17 % on the inductance of the 7 T magnet, 15 % on how far the stray field of a small magnet reaches. What may lie behind each is in [validation/README.md](validation/README.md).
- **Before this went out, an independent reader** that had designed and packed none of it read the folder and worked out eleven of the numbers above from the files, in its own short program ([third_look.py](validation/third_look.py)): turns and wire, field at the centre, unevenness as designed (7.84) and with the end coil 1 mm off (813), the shift in the scan (48.7 mm, then 5.66 after correction, against 49 and 5.7), pull (981 kN), energy (3.37 MJ), weight (8.12 t), heat (1.38 W) and what the cold head has to spare (0.18 W). It took the masses and the heat leaks as the files give them. It also corrected this page: we had called 17 % our worst miss.

**Nobody has checked** the CAD files as a whole, the dense model's small parts, the alarm products, the remixes, or this repository from start to finish on another computer. The 555 and 8.8 parts in a million, the 82 and 284 K, the stress in the steel, the noise and the figures for the lift come from our own programs. No outsider ran those again for this release.

**One study was forecast.** For the steel strips and the coil errors the team wrote its forecast first, on 24 December 2026 at 00:26 UTC, and had the first results at 01:42. Three of four held, two of those not firmly. The files name the team's commits, but its working copy is not public, so for the order you have only our word.

## Run it again

On Linux (x86-64) with conda. FEniCSx has no Windows build; use WSL there.

    conda env create -f environment.yml && conda activate mri
    python sizes.py                                        # the size table, a second
    python validation/second_look.py                       # the magnet, turn by turn, a few seconds
    python validation/third_look.py                        # the independent reader's sums, a few seconds
    ./check.sh                                             # recomputes the headline numbers in a throwaway copy
    cd page && npm ci && python build.py                   # the page from its sources
    python dense/assemble.py                               # the dense model; needs: pip install manifold3d

`check.sh` took the team five to seven minutes on eight busy cores, the dense model about two. To check the stored files only: `sha256sum -c SHA256SUMS` (on a Mac `shasum -a 256 -c SHA256SUMS`).

From this folder we ran only `sizes.py`, `second_look.py`, `third_look.py`, the fetch of the head model, the rules in `check.py` on the stored results, and the page in a browser. The rest ran in the team's own copy. We changed paths or settings in 16 scripts so that they work elsewhere, and have not run those since.

## Make your own

Everything follows from `design.json`. One command redesigns magnet, gradients, cooling, vessel, picture and page in a new folder and leaves this one alone:

    python analysis/imaging/phantom_src/fetch.py           # the head model, 6.5 MB, once
    python remix.py --field 3
    python remix.py --head

Change the field first, then the opening (`--bore`), then the size of the good region (`--dsv`). A quick run (`--quick`) takes 7 to 13 minutes. [remixes/README.md](remixes/README.md) has the rest.

To take a part out, open `cad/export/mri.step` in any CAD program, or build one module with `python dense/assemble.py former`. To change one, see [HOW-TO-ADD-A-PART.md](dense/HOW-TO-ADD-A-PART.md).

Good first projects, the most useful first:

- **Bring the two models together**, so that page, STEP file and pictures show one machine.
- **Finish the collision check** of the dense model and clear what it finds.
- **Make the 3 tesla one keep its helium.** Its supports and shields let in twice what one cold head can take out.
- **Draw the loop against the lift**, and work out what it does in a quench.
- **Take weight off** the steel former and the vessel ends.

## What it builds on

Two magnet designs from Ohio State and others we checked against, the MICE magnet's published map, the BrainWeb head from McGill by way of KomaMRI, and many open programs. All are named with their terms in [THIRD-PARTY.md](THIRD-PARTY.md).

## What is not here

- **The head model files** `brain2D.mat` and `brain3D.mat`. `fetch.py` downloads them from the project that shares them and checks their sums. The page and the pictures work without them.
- **The dense model as finished files.** The exports were never saved whole. `python dense/assemble.py` makes them.
- An earlier version of the page, from before about 40 corrections. This one is the team's last. In it we changed five sentences: four said "a machinist" where an AI agent was meant, and "No person was scanned" now ends in "for this page". The two remix pages have the same edits.
- Earlier rounds of the pictures, and the photographs ours were compared with. They are linked in [LOOK.md](dense/LOOK.md).
- The papers and data sheets. They are linked, with short quotations.
- The agents' conversations and the orders they worked to, their history of commits, and the names of their computers. In `faults.md`, `making/moments.md`, `decisions.jsonl` and a few other notes we reworded the few places that repeated them.

## Licence

What we made is under **MIT OR Apache-2.0**, as you prefer: [LICENSE-MIT](LICENSE-MIT), [LICENSE-APACHE](LICENSE-APACHE). Other people's work keeps its own terms, listed in [THIRD-PARTY.md](THIRD-PARTY.md).
