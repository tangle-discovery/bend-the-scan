#!/bin/sh
# Recomputes the headline numbers from source in a throwaway copy, and fails if any has drifted from the committed result files.
# Quench and structure run at the same mesh as the committed files; the rest uses QUICK=1 where that leaves the numbers unchanged.
# ./check.sh          everything, in parallel     (needs the python from environment.yml, node, optionally FEniCSx)
set -u; ROOT=$(cd "$(dirname "$0")" && pwd);
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT INT TERM; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 QUICK=1
(cd "$ROOT" && tar cf - --exclude=.git --exclude=node_modules --exclude=__pycache__ --exclude=remixes --exclude=analysis/structure/work --exclude=spooles.out .) | (cd "$T" && tar xf -); [ -d "$ROOT/page/node_modules" ] && ln -s "$ROOT/page/node_modules" "$T/page/node_modules"
cd "$T"; mkdir log; S=$(date +%s)
job(){ n=$1; shift; ( s=$(date +%s); if sh -ec "$*" >log/$n 2>&1; then echo "ran   $n ($(( $(date +%s)-s )) s)"; else echo "BROKE $n"; tail -4 log/$n; touch log/$n.bad; fi ) & }
job magnet     'python analysis/magnet/magnet.py; python analysis/magnet/hand.py'
job validation 'python validation/run.py; python validation/wire.py'
job quench     'unset QUICK; export OMP_NUM_THREADS=2; python analysis/quench/quench.py design'
job cryostat   'python analysis/cryo/stack.py; python analysis/cryo/heat.py'
job failed-quench 'unset QUICK; python analysis/quench/quench.py fail M1_fail'
job bloch      'python analysis/imaging/verify.py'
job gradients  'python analysis/gradient/analyse.py'
job shimming   'unset QUICK; export OMP_NUM_THREADS=2; python tolerances/mc.py'
job radio      'python analysis/rf/birdcage.py'
job vessels    'unset QUICK; export OMP_NUM_THREADS=2; python analysis/structure/vessels.py'
job pairs      'python analysis/magnet/pairs.py'
job hold       'python analysis/magnet/hold.py'
job evenness   'python validation/evenness.py'
job more-magnets 'python validation/more_magnets.py'
job grounded   'python cad/grounded.py quick'
job airtight   'python cad/vacuum_tight.py'
job relief     'python analysis/safety/relief.py'
wait
job shield-flip 'python analysis/quench/shield_flip.py'
job vent       'unset QUICK; python analysis/quench/vent.py; python analysis/quench/report.py; python analysis/quench/event.py'
job five       'python analysis/five.py'
job structure  'unset QUICK; export OMP_NUM_THREADS=2; python analysis/structure/ccx_coldmass.py'
job load-path 'python analysis/structure/fits.py; python analysis/structure/load_path.py'
job nerves     'python analysis/gradient/pns.py'
job picture    'cd page && node test_scan.mjs && node test_live.mjs'
job sequence   'cd page && node test_seq.mjs'
job sound      'cd page && node test_sound.mjs'
job page       'cd page && python build.py'
wait
python "$ROOT/check.py" "$ROOT" "$T"; r=$?; python "$ROOT/check.py" --selftest "$ROOT" || r=1; ls log/*.bad >/dev/null 2>&1 && r=1
echo "$(( $(date +%s)-S )) seconds"; [ $r = 0 ] && echo "PASS" || echo "FAIL"; exit $r
