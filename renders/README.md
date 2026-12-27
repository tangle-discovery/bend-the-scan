# The pictures

Every picture here is a render, not a photograph. The first seven show the machine in `dense/`: each part, and each thing in the room, is a closed solid from `dense/parts/`, written out by `dense/assemble.py`. Only the ceiling, the light, the sky and trees behind the open wall and the surface marks (saw lines, pen lines, chipped paint, brushing, foil creases) are made in `dense/scene.py`. The room, its tools and its sizes are assumed.

| Picture | What it shows |
|---|---|
| `cutaway.png` | installation day: the magnet with a quarter sawn out, covers off |
| `hero.png` | the whole scanner with its covers on |
| `exploded.png` | every subsystem floating apart |
| `close1.png` | through the wall, from room air to the helium vessel and a shield coil; an early try, partly burnt out |
| `close2.png` | the necks, relief valves and cold head on top |
| `close3.png` | the coils, the gradient coil in its window, the cables in the bore |
| `close4.png` | the bore and the table end |
| `page_opening.png` | the older, thinner model from `cad/`, a quarter cut away, a person on the table. The page opens with this one |
| `open.png` | the older model with its layers peeled |

They come from different rounds of the same evening, so small things differ between them. The white speckle on signs and cable tags comes from the label material. It is changed in `dense/scene.py`, but nobody has rendered it since.

```
python dense/assemble.py                      # the solids, whole and cut
W=900 S=12 T=8 ROUND=1 dense/shots.sh all     # or: cutaway hero exploded close1 close2 close3 close4
blender -b -P dense/scene.py -- out.png 900 12 shot=cutaway at=-3.9,-3.9,.49 to=.134,-.225,.04 lens=48
```

`shots.sh` writes to `renders/round_N/` and copies the newest over the pictures here. Blender has to be on your PATH, or in `BLENDER`. Loading takes about 45 seconds and 3 GB. The noise filter smooths some of the finest wires.

`cut.py`, `scene.py`, `blanket.py`, `blanket.npz`, `open.png`, `page_opening.png` and `hero.json` belong to the older model. `page/build.py` uses `page_opening.png` only if the coils in `hero.json` are still the coils of the design.
