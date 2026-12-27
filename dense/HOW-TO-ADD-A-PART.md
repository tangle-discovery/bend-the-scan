# How to add or change a part

This folder builds the scanner as closed solids: 17 modules, about 41,000 pieces, one shared layout. The idea is density with reasons. No plain cylinder, no blank box, no pipe without a clamp, no flange without bolts and gasket, no hole without what goes in it. Every part does a job, and a cut anywhere should convince.

## Before you start

- `layout.py` holds every main dimension, says who owns which joint, and how far each layer is cut back. Read it first.
- `kit.py` makes the closed solids: turned parts, plates, bolts, pipes, welds. It is short.
- `LOOK.md` says what real magnets look like, with links to photographs. `GAPS.md` says what a stranger missed in ours.
- `OLD.txt` lists every part of the earlier model with its sizes in millimetres. `old('id')` gives you one of its shapes as a solid when it is hard to draw again.

## The form of a module

One file per subsystem, `parts/<name>.py`:

```python
from kit import *
def build():
    S = Sub('<name>', 'vac')                # second word: the cut layer from layout.CUT
    S.add('end_ring_bolt', bolt(10, 30), 'bolt', around(48, 900, 850), 'M10 bolt, end ring', 'holds the ring', cut='vac')
    S.fit('a', 'b')                         # these two are meant to sit inside each other (press fit, cast in)
    return S
```

- A repeated part is built once and placed many times. Bolt, washer, nut and gasket are separate parts, and a bolt needs a hole in what it passes through.
- Closed solids only: the kit refuses anything else. Keep small repeated parts light, a bolt under 200 triangles and a whole module under about 1.5 million stored triangles.
- Every number comes from the layout or the old model. Where you choose one yourself, write `assumed` in the last text. Do not invent a published fact or a maker's part number.
- Material names come from `layout.MATS`.
- At a joint named in `JOINTS`, the first module draws flange, bolts and gasket, the second leaves the hole.
- The quarter from 125 to 213 degrees is cut away, and the camera looks in from the front left. Small pieces inside the cut disappear, large ones are sliced.

## Build, check, look

You need Python with `numpy` and `manifold3d`. For pictures also Blender 4.2.

```
python dense/assemble.py                 # every module into dense/export/, and the count
python dense/assemble.py former          # one module
python dense/assemble.py check former    # floating pieces, and pieces that run into others
python dense/clash.py seconds=600 jobs=4 # the same for the whole machine; says how many pairs it did not reach
BLENDER=blender dense/preview.sh former 20 15 3000 0,0,0 cut also=coils    # one quick picture, into dense/export/previews/
BLENDER=blender dense/shots.sh cutaway close1 W=900 S=32                   # the finished pictures
```

In a preview the numbers are azimuth, elevation, distance in mm and the point looked at in mm. Azimuth 0 looks from the patient end along the bore, 90 from +x, -40 from the front left. Heavy jobs wait for each other through `slot.py`: two builds, one picture. Change the limits at its top if your computer is larger than 8 cores and 16 GB.
