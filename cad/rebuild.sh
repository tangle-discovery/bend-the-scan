#!/bin/bash
# Rebuilds everything in cad/ from design.json (through analysis/params.py) and analysis/cryo/stack.json.
#   cad/rebuild.sh        page model, winding sheet, build order (about ten seconds)
#   cad/rebuild.sh full   also STEP, GLB, masses, parts.csv, clearance, insertion and grounding checks (about half an hour on two cores)
set -e; cd "$(dirname "$0")"
python winding_sheet.py; python build_steps.py; python page_model.py; python insertion.py > /dev/null && echo "every round part can get in"
if [ "$1" = full ]; then python field_map.py > /dev/null; python machine.py; python parts.py; python build_steps.py > /dev/null; python page_model.py; python clearance.py; python vacuum_tight.py; python grounded.py; fi
