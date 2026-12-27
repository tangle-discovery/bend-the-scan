# Has someone already answered this?

The question: how much coil placement error can passive shimming hide in a whole-body magnet, and what stops it: field shapes too fine to copy, or pockets too full?

**We found no published answer. We cannot say there is none.** Both limits are known and named. One 2026 paper comes close and we could only read its abstract. Makers must know the answer for their own magnets, and most of what they have written is in patents we could not open. So the fair wording is "we found no published measurement of which limit comes first", never "nobody knows".

Searched on 24 December 2026.

## Closest

| Work | What it has | What it leaves out |
|---|---|---|
| [Finite-element model of a 1.5 T scanner's passive shimming: impact of technological tolerances, 2026](https://doi.org/10.35470/2226-4116-2026-15-2-193-200). Abstract only | Moves the central coil along and across the axis, shims, and offers the method for setting build tolerances. **Read this before claiming anything new** | From the abstract we cannot tell whether it finds a limit or says why |
| [Abe, Hitachi, 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5743519/). Full text | Names both limits as design rules. Trays need two abilities: to form the field shapes, and "to hold enough iron volumes to compensate the error fields". Also: asking for too many shapes "may make the iron volume too large and iron piece placements impossible". So the two limits are linked: fine shapes cost much more iron | An open 0.5 T magnet. No sweep of coil error, no statement of which comes first |
| [Lvovsky and others, GE, 2012](https://cds.ismrm.org/protected/12MProceedings/PDFfiles/2583.pdf). Full text | Says most shim steel at the factory goes to correct coil positions, materials and assembly, and that the need grows at 3 T and above | Gives steel as shares of the total, not in kilograms, and no coil error in mm |
| [Overweg, Philips, 2017](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html). Full text | Coils are placed to about 0.1 mm; what is left, typically under 1000 ppm, "can be shimmed out nearly perfectly" | Where that stops being true |
| [Shim settings under varying field errors, 3 T, 2025](https://doi.org/10.1016/j.jmr.2025.107969). Abstract only | Over 300 pocket layouts on four real magnets with different build errors. They end at 12, 10, 27 and 55 ppm, so some magnets are much harder to shim | A 200 mm animal magnet. The errors are whatever the four magnets had, not a controlled sweep |

## Also read, less close
- [Zhao and others, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12322119/), full text: raw errors of 300 to 1000 ppm are normal and shimmable; 462 to 6.7 ppm by calculation, with pockets limited to 12 mm.
- [Iseult 11.7 T](https://pmc.ncbi.nlm.nih.gov/articles/PMC10140097/), full text: 119 to 1.3 ppm in eight rounds.
- [Shimmer, 2026](https://arxiv.org/abs/2608.22351), full text: a small permanent magnet. Small shim magnets run out of strength against errors of the main rings. That is "too full" in another kind of machine.
- Abstracts only: [7 T whole body](https://doi.org/10.1002/mp.16538), [9.4 T whole body](https://doi.org/10.1063/5.0167006), [denser tray slots at 3 T](https://pubmed.ncbi.nlm.nih.gov/39530789/) (says ordinary trays can fail to cancel some shapes, which leans to "too fine"), [local shimming at 7 T](https://pubmed.ncbi.nlm.nih.gov/42017269/), [Hoult and Lee, 1985](https://doi.org/10.1063/1.1138480).

## Seen only as search summaries, not opened, so not evidence
US 8604793 and US 11885859 (trays without enough room), US 5532597 and US 7196520 (magnets that are hard to shim, shapes of high order), US 6181137 / EP 1072899, US 6778054. If the summaries are right, makers have met both limits. These are the likeliest place for an earlier answer.

## How far we looked
- About ten web searches in English and Japanese; about twenty queries to OpenAlex in English, German and Japanese; PubMed and PubMed Central; ISMRM abstracts; arXiv.
- The German and Japanese queries gave nothing on this question.
- Not reached: IEEE Xplore, where most magnet engineering is printed; Wiley and ScienceDirect full texts; Google Patents, the US and European patent offices; most thesis collections. **This is the main hole in the search.**

## What this means for the experiment
A result that says only "both limits exist" is not new; Abe wrote that. What we did not find is a sweep of coil error on a whole-body magnet, with pocket depth and pocket number changed separately at equal total room, that says which gives way first and at how many millimetres.
