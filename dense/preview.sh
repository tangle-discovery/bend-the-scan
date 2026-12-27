#!/bin/bash
# dense/preview.sh sub az el dist x,y,z [cut] [also=a,b] [lens=50] [s=10] [w=720]   -> dense/export/previews/<sub>.png. One picture at a time (slot.py).
# Needs Blender 4.2: put it on your PATH or set BLENDER=/path/to/blender. Build the solids first: python dense/assemble.py
H=$(cd "$(dirname "$0")" && pwd); D=$H/export/previews; mkdir -p "$D"; s=$1; o=$D/${s%%,*}
nice -n 10 python "$H/slot.py" render env -u PYTHONPATH -u PYTHONHOME "${BLENDER:-blender}" -b -P "$H/preview.py" -- "$o.png" "$@" > "$o.log" 2>&1; grep -E "Error|^no |line [0-9]" "$o.log"; ls -la "$o.png"
