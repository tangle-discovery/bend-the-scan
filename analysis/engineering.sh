#!/bin/sh
# Cryostat, quench, structure: everything from design.json. QUICK=1 = coarser meshes, four quench cases, no second quench code. Run analysis/magnet/magnet.py first.
set -e; cd "$(dirname "$0")/.."; export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}; FEM=${FEM_PY:-python}
python analysis/cryo/stack.py >/dev/null; python analysis/cryo/heat.py >/dev/null; python analysis/cryo/stack.py | grep -E "WARNING|OVERLAP|cold_mass" || true
python analysis/quench/heaters.py >/dev/null
if [ -n "$QUICK" ]; then python analysis/quench/quench.py design fail & python analysis/quench/quench.py M1_fail S1_fail & wait
else for c in "design half S1_design" "fail M1_fail" "bare S1_fail M1_design"; do python analysis/quench/quench.py $c & done; wait; python analysis/quench/quench.py each_fail; fi
python analysis/quench/vent.py; python analysis/quench/pipe_gas.py; python analysis/structure/shim_tray.py; python analysis/quench/report.py; python analysis/quench/event.py
python analysis/structure/ccx_coldmass.py >/dev/null
[ -x "$FEM" ] && "$FEM" analysis/structure/fem_coldmass.py >/dev/null || echo "no FEniCSx: second code skipped"
python analysis/structure/vessels.py >/dev/null; python analysis/structure/report.py
# The checks of 24 December. Written for the reference magnet: not tried on a remix. Slow, and not run from here in one go. Run the CAD first (load_path.py and fits.py read cad/export).
if [ -n "$DEEP" ]; then
python analysis/structure/quench_loads.py ccx; "$FEM" analysis/structure/quench_loads.py fem; python analysis/structure/quench_loads.py report; python analysis/structure/force_signs.py
"$FEM" analysis/structure/web3d.py 14 10; "$FEM" analysis/structure/joint3d.py 8; "$FEM" analysis/structure/joint3d.py 8 862; python analysis/structure/shield_reversal.py; python analysis/structure/shell_loads.py; python analysis/structure/report.py
python analysis/structure/neck.py ripple; python analysis/structure/neck.py holes; "$FEM" analysis/structure/neck.py fenics; python analysis/structure/neck.py collect; python analysis/structure/load_path.py; python analysis/structure/fits.py; fi
