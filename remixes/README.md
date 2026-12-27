# Make your own scanner

One command designs a new magnet and recomputes everything that depends on it: field, gradients, radio coil, cryostat, quench, stress, build errors, pictures, 3D model and the page. This is a teaching design, not a medical device.

## Install (once)

You need Linux on x86-64, about 6 GB of disk, git, and conda, mamba or micromamba. Nothing else has to be on the machine.

```
git clone https://github.com/tangle-discovery/bend-the-scan machine
cd machine
conda env create -f environment.yml
conda activate mri
cd page && npm ci && cd ..
python analysis/imaging/phantom_src/fetch.py     # the head model, 6.5 MB, from the KomaMRI project
```

FEniCSx (`fenics-dolfinx`) has no Windows build; there, use WSL.

## Run

```
python remix.py --field 3
python remix.py --head
```

Each makes a new folder next to this one (`../remix_3T`, `../remix_1.5T_head`), never touches the original, and prints progress, a table of old against new, and warnings. Open `page/index.html` in the new folder. `REMIX.md` there keeps the table.

Add `--quick` for a first look: fewer random builds, coarser meshes, no solid model.

How long it took us, from a fresh clone in a fresh environment, on 8 cores that five other jobs were also using:

| | `--quick` | full |
|---|---:|---:|
| install (conda, then npm) | 5 min | |
| `--field 3` | 11 to 13 min | 19 to 37 min |
| `--head` | 7 to 12 min | 23 min |

The long runs shared the computer with four or five times more work than it has cores. We have not timed an idle machine. On a busy one, `export OMP_NUM_THREADS=1` first: too many threads fighting for cores can make a script many times slower.

`3T/` and `head/` here hold the results of the quick runs: `design.json`, the table in `REMIX.md`, and the finished page. The full runs were timed some hours before the last changes and have not been repeated from start to end since. The two examples were built before we found, on 24 December, that the drawing left the wall of the vacuum vessel open beside each strap port. Their 3D models still have that fault. On the 3 T example those ports also touch the 50 K shield, and the solid of its vent header comes out invalid in the STEP model. We did not finish the check for colliding parts on either example.

## What to change first

| Option | Means | Default |
|---|---|---|
| `--field 3` | field, tesla | 1.5 |
| `--bore 0.7` | opening the patient sees, metres across | 0.60, head 0.32 |
| `--dsv 0.40` | imaging sphere, metres across | 0.45, head 0.24 |
| `--length 1.6` | longest vessel allowed, metres | grows with field and bore |
| `--stray 2.5,4` | 5 gauss line: sideways, along the bore, metres | grows with field and bore |
| `--name mine` | folder name | from the field |
| `--magnet-only` | stop after the magnet, about a minute | |

Then go deeper. In the new folder, edit `design.json` and run `python remix.py --here`. The block called `override` replaces any constant in `analysis/params.py`: wire size, copper share, gradient radii, shim trays, vessel. `python remix.py --here --only cryo` reruns one stage; stages that use its results are not rerun, so finish with a full `--here`.

## What can go wrong

- **A warning is a result.** The 3 T example boils helium: its supports and shields leak more heat than one cold head removes. We left it in. Fixing it is a good first project.
- **No magnet fits.** A short vessel, a big sphere and a high field pull against each other. When nothing usable exists it stops and says what to loosen. When the best try misses its targets it carries on and warns; read the load line and the field error before believing the rest.
- **Above 3 T is untested.** Real 7 T magnets use the same superconductor, but they are much longer and heavier than the search will try.
- **The radio coil at 3 T is a starting value.** The model ignores stray capacitance in its main number and is past its range at 128 MHz. Its field also piles up at the exact centre of a uniform body, which would triple the signal there, so the table gives the average over the head: twice the signal for twice the field.
- **A stage fails.** The rest carries on where it can, and the table says "not run". The log is in `remix_log/`. Old numbers are deleted before the run, so nothing stale can pass as new.
- **The text files do not change.** Reports, `refs/`, `validation/` and `analysis/edge/` in the copy still describe the 1.5 T reference.

