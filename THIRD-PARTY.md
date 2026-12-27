# What is not ours

The two licences at the top of this repository cover what we made. They do not cover what is listed here. Everything here keeps its own terms.

## Inside the files

| What | Whose | Where it is here | Terms |
|---|---|---|---|
| The head: a map of tissues, cut down to two slices | [BrainWeb](https://brainweb.bic.mni.mcgill.ca/), McConnell Brain Imaging Centre, Montreal Neurological Institute, McGill University, by way of [KomaMRI.jl](https://github.com/JuliaHealth/KomaMRI.jl) | `analysis/imaging/page_phantom.json`, `page/index.html`, `remixes/*/index.html`, the simulated scans in `analysis/imaging/figs/` and `pictures/` | KomaMRI is MIT ([notice](analysis/imaging/phantom_src/LICENSE.KomaMRI)). **BrainWeb itself names no licence.** Read the note below |
| three.js 0.170.0 | three.js authors | inside the three pages | [MIT](licences/MIT-three.js.txt) |
| Archivo, the typeface | The Archivo Project Authors | inside the three pages | [SIL Open Font License 1.1](licences/OFL-Archivo.txt) |
| Coil table and measured field map of the MICE spectrometer solenoid, read off a drawing | [the authors of the PAC 2013 paper](https://accelconf.web.cern.ch/pac2013/papers/thpho15.pdf) | `validation/data/mice_ss2.json`, `validation/mice.png` | numbers from a published paper, credited |
| Coil tables, specifications, material data and short quotations | the authors and makers named beside each entry | `refs/`, `validation/more_magnets.json`, `frontier.jsonl`, `frontier/`, and the parts of the pages that show them | facts and short quotations with their source; the papers are not copied |

### About the head

No scan of anybody is in this repository. BrainWeb calls its set "20 Anatomical Models of 20 Normal Brains": MRI scans of people, turned into maps of tissue types. What is here is two slices of such a map, without a name, from which our program simulates a scan.

We read BrainWeb's site on 27 December 2026. It offers the models for download and asks that published work which uses them cites the papers below. We found no licence on it. KomaMRI passes two files on under its MIT licence. We therefore link those two files, copy only the two thin slices the page needs, and name both sources wherever the head is shown. If you need firmer ground, a [set built from the same models](https://zenodo.org/records/8067595) is on Zenodo under CC BY 4.0. Using it means running `analysis/imaging/page_export.py` on another file.

The papers BrainWeb asks for:

- C. A. Cocosco, V. Kollokian, R. K.-S. Kwan, A. C. Evans: *BrainWeb: Online Interface to a 3D MRI Simulated Brain Database.* NeuroImage 5(4), part 2/4, S425, 1997.
- R. K.-S. Kwan, A. C. Evans, G. B. Pike: *MRI simulation-based evaluation of image-processing and classification methods.* IEEE Transactions on Medical Imaging 18(11), 1085–97, 1999.
- R. K.-S. Kwan, A. C. Evans, G. B. Pike: *An Extensible MRI Simulator for Post-Processing Evaluation.* Visualization in Biomedical Computing, Lecture Notes in Computer Science 1131, 135–140, 1996.
- D. L. Collins, A. P. Zijdenbos, V. Kollokian, J. G. Sled, N. J. Kabani, C. J. Holmes, A. C. Evans: *Design and Construction of a Realistic Digital Brain Phantom.* IEEE Transactions on Medical Imaging 17(3), 463–468, 1998.

And for the twenty models:

- B. Aubert-Broche, D. L. Collins, A. C. Evans: *A new improved version of the realistic digital brain phantom.* NeuroImage, 2006.
- B. Aubert-Broche, M. Griffin, G. B. Pike, A. C. Evans, D. L. Collins: *20 new digital brain phantoms for creation of validation image data bases.* IEEE Transactions on Medical Imaging, 2006.

The see-through person on the page and the one on the table in two renders are shaped by our own program (`page/body.py`). They are nobody.

## Programs behind the files

None of these is copied here. `environment.yml` and `page/package.json` name the versions.

numpy, scipy, numba, matplotlib, contourpy, shapely, trimesh, [build123d](https://github.com/gumyr/build123d), [manifold](https://github.com/elalish/manifold), [Gmsh](https://gmsh.info), [CalculiX](http://www.calculix.de), [FEniCSx](https://fenicsproject.org), [CoolProp](https://coolprop.org), [FINUFFT](https://github.com/flatironinstitute/finufft), [HiGHS](https://highs.dev), [esbuild](https://esbuild.github.io), [Puppeteer](https://pptr.dev), and [Blender](https://www.blender.org) 4.2 with the studio light picture it ships with, which the metal in the renders reflects.

## Makers and models named

Siemens, GE, Philips, Dunlee, Sumitomo and others are named because we compare with their published figures or because a part in `parts.csv` is one you can buy. The names are theirs. Naming them, or any author, does not mean they agree with us. None of them has looked at this work.
