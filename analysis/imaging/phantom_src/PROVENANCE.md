# Digital head phantom

The two files are not in this repository. `python fetch.py` downloads them from the project that shares them and checks their sums. You need them only to run the imaging study again or to make a remix. The page and the pictures work without them.

- Files: `brain2D.mat` (axial, coronal, sagittal label slices, 64 kB), `brain3D.mat` (`data`, 434 x 362 x 362 labels, 6.4 MB).
- From: https://github.com/JuliaHealth/KomaMRI.jl, commit 8f515b1b851b10e37a9d3a58a32f43901278a666, `KomaMRIBase/src/datatypes/phantom/`.
- sha256: 2D df2ecf32d1b73aa9efc6d58d312f01ce8c277b6b2b00ada4fc8ddbb5dc2f37e9, 3D 033f54c16d70523bb5e82f27c2b599854f1af61df464fb7495d725dc826557ac
- What it is: a map of tissues, not a scan. It comes from BrainWeb, McConnell Brain Imaging Centre, McGill, which calls the set "20 Anatomical Models of 20 Normal Brains". Such models are made from MRI scans of people; these files hold tissue labels, no scan and no name.
- Licence: the KomaMRI repository is MIT (`LICENSE.KomaMRI`). BrainWeb's own site, read on 27 December 2026, offers the models for download and asks that published work cite its papers. It names no licence. So we link the files instead of copying them.
- The papers BrainWeb asks for: Cocosco and others 1997; Kwan, Evans and Pike 1999; Kwan, Evans and Pike 1996; Collins and others 1998. For the 20 models: Aubert-Broche, Evans and Collins 2006; Aubert-Broche, Griffin, Pike, Evans and Collins 2006. Full titles stand in `THIRD-PARTY.md`.
- Voxel: 0.5 mm, as stated in the KomaMRI source. Labels: 0 air, 23 CSF, 46 grey, 70 white, 93 fat, 116 muscle, 139 skin/muscle, 162 skull, 185 vessels, 209 fat 2, 232 dura, 255 marrow.
- Tissue values: see `relax_brainweb` in `refs/published.json`.
