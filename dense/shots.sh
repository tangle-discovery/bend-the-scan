#!/bin/bash
# dense/shots.sh [all | name ...] [key=value ...]   the pictures of one round into renders/round_N/, the newest copied to renders/<name>.png
# needs Blender 4.2, on your PATH or in BLENDER; build the solids first: python dense/assemble.py
# names: hero cutaway exploded close1 close2 close3 close4. ROUND=N picks the round, W and S width and samples, T threads.
D=$(cd "$(dirname "$0")" && pwd); R=$D/../renders; W=${W:-900}; S=${S:-32}; T=${T:-3}
N=(); K=(); for a in "$@"; do case $a in all) N+=(cutaway hero exploded close1 close2 close3 close4);; *=*) K+=("$a");; *) N+=("$a");; esac; done
[ ${#N[@]} = 0 ] && N=(cutaway hero exploded close1 close2 close3 close4)
if [ -z "$ROUND" ]; then ROUND=1; while [ -e "$R/round_$ROUND/$N.png" ]; do ROUND=$((ROUND+1)); done; fi
O=$R/round_$ROUND; mkdir -p "$O" "$D/export/pictures"
P=$D/export/pictures
take() {  # one loading of the machine, several pictures
  local q=$(IFS=,; echo "$*") L=$P/${ROUND}_$1.log; for n in "$@"; do rm -f "$P/out_$n.png"; done
  SLOT_PRIO=1 python "$D/slot.py" render env -u PYTHONPATH -u PYTHONHOME "${BLENDER:-blender}" -b -P "$D/scene.py" -- "$P/out_$1.png" $W $S shot=$q threads=$T "${K[@]}" > "$L" 2>&1 &
  local pid=$!; local left=("$@")
  while [ ${#left[@]} -gt 0 ]; do sleep 2; local live=1; kill -0 $pid 2>/dev/null || live=0; local again=()
    for n in "${left[@]}"; do if grep -q "done .*out_$n.png" "$L"; then cp "$P/out_$n.png" "$O/$n.png"; cp "$O/$n.png" "$R/$n.png"; echo "$n: round $ROUND, $(grep -oE '[0-9]+ pieces$' "$L" | tail -1), $(grep -c -E 'SKIP|BAD|NO MATERIAL' "$L") complaints, $(date -u +%H:%M)"; else again+=("$n"); fi; done; left=("${again[@]}")
    if [ $live = 0 ] && [ ${#left[@]} -gt 0 ]; then echo "FAILED: ${left[*]}"; grep -E 'rror|line [0-9]' "$L" | tail -5; break; fi
  done; wait $pid; }
CUT=(); for n in "${N[@]}"; do case $n in hero|exploded) ;; *) CUT+=("$n");; esac; done
[ ${#CUT[@]} -gt 0 ] && take "${CUT[@]}"
for n in "${N[@]}"; do case $n in hero|exploded) take $n;; esac; done
exit 0
