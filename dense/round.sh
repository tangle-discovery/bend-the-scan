#!/bin/bash
# dense/round.sh   assemble all modules, look for floating pieces and collisions in every subsystem (three at a time), one report in dense/export/checks/
H=$(cd "$(dirname "$0")" && pwd); export OMP_NUM_THREADS=1; cd "$H/.."; D=$H/export/checks; mkdir -p "$D"
python dense/assemble.py | tee "$D/count.txt"
for s in $(python -c "import json; print(' '.join(r['sub'] for r in json.load(open('dense/count.json')) if r['pieces']))"); do echo $s; done | xargs -P 3 -I{} sh -c "nice -n 5 python dense/assemble.py check {} > '$D/check_{}.txt' 2>&1"
cat "$D"/check_*.txt | grep -vE "^nothing" > "$D/checks.txt"; grep -c "RUNS INTO" "$D/checks.txt"; grep -E "looked at|FLOATING: \{" "$D/checks.txt" | cut -c1-300
