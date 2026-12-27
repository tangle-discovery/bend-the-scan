# Imaging: notes

Teaching design, not a medical device. Everything here is computed from this machine's own field files. Rerun: `python phantom_src/fetch.py; ./run_all.sh`.

**Chain.** Coil fields (`../gradient/fields.npz`, `../magnet/perturb_page.json`) become solid harmonics (`mri.py`). Spins from a 0.5 mm labelled head or a phantom are excited by Bloch-computed pulses where the field puts the slice (`scan.py`). Their phases are summed into k-space, Fourier transformed, then corrected with the same fields. `verify.py` checks it, `simulate.py` runs the cases, `results.json` has the numbers.

**What it shows.** The picture shift is dB/G along the readout, and the slice shift is dB/Gs. Landmarks measured in the simulated pictures agree with that prediction to about 0.01 mm rms. The agreement means the simulator and the estimator are consistent. It is not evidence about a real scanner. Rods within 10 mm of a neighbour through the wrap at the picture edge are left out: before that rule one merged pair read 1.03 mm off (as built, unshimmed, axial). When the picture runs off the edge, the counts in `results.json` say how many rods were usable.

**The checks that matter.** `whole_sequence` in `verify.json` runs every RF sample, crusher and phase-encode step by brute force, nothing reset, and differs by 0.2% rms. It first failed by 48%; the history is in the file. The Shepp-Logan check compares against a closed form.

## Weak points
- No measured scanner image is compared. All checks are against theory or a second calculation.
- The correction is given the exact field that made the distortion. A scanner has to measure it, so real correction is worse. It cannot restore signal that piled up or anatomy outside the slice.
- Gradient echo assumes perfect spoiling. Only the spin echo follows magnetisation from one repetition to the next.
- Left out: eddy currents (`../gradient/gradient.json` gives about 1% before compensation), concomitant fields, motion, flow (vessels are simply dark), partial-volume tissue, magnetisation transfer.
- Noise is for the body coil receiving, one average, loaded by a 17 cm radius body and not by a head. That is pessimistic for a head; a real scanner would use a close-fitting receive array, which this design does not include.
- The 180 pulse peaks at 25 uT. At the efficiency in `../rf/rf.json` that needs about 16 kW.
- Head volume is cut at the neck; the susceptibility sum continues the lowest slice 90 mm down. Susceptibility values are textbook ones quoted from memory.
- Tissue table: BrainWeb 1.5 T values through KomaMRI. Skin T2 (47 ms) is our assumption.
- T2w here is a plain spin echo and would take 17 minutes. Hospitals use a train of echoes.

## Another field strength
Everything reads `design.json` through `params.py`. After a remix, once the magnet, gradient, RF and tolerance scripts have run, `python page_export.py` (20 s) rewrites the page files; `run_all.sh` redoes the study. T1 scales as B0^0.382 for white and B0^0.376 for grey matter (Rooney 2007, doi 10.1002/mrm.21122, read as abstract only); CSF is fixed. The exponents for muscle, skin, marrow and fat, and a fixed T2, are assumed. Fat shift and the reversible part of T2* scale with B0. At 3 T the 180 pulse needs roughly four times the power, so the T1w sequence as written would probably hit the heating limit; that is not checked here.

## Head phantom
`phantom_src/brain3D.mat`: BrainWeb digital phantom (Aubert-Broche, Evans, Collins 2006; McGill), as redistributed in KomaMRI.jl under MIT. It is not in this repository: `phantom_src/fetch.py` downloads it. BrainWeb's own site names no licence and asks for its papers to be cited; see `phantom_src/PROVENANCE.md`.
