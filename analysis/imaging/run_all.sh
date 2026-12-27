#!/bin/sh
# Reruns every picture and number of the imaging study (about 15 minutes on a busy machine). Needs the Python of environment.yml and the head phantom: python phantom_src/fetch.py
cd "$(dirname "$0")" && set -e
python seq.py; python page_export.py; python simulate.py bend; python simulate.py rods
for p in axial sagittal; do python simulate.py grid $p; done
for p in T1waxial T1wsagittal T2waxial; do python simulate.py head $p; done
python simulate.py gre; python verify.py; if [ -f results.py ]; then python results.py; fi
