# Cryostat
Files: `stack.py` -> `stack.json` (CAD), `props.py` (NIST fits), `heat.py` -> `heat.json`. Run stack, heat, stack.

**Sizes are cold sizes.** Machine cold parts at size x `warm_scale` (0.30 % larger). The coil radii in params.py are operating sizes too.

| | hand | computed | source class |
|---|---|---|---|
| Radiation to 50 K | 18 m2 x 1 W/m2 = 18 W | 20.9 W with 15 % for seams | published flux, CERN |
| Radiation to 4 K | 0.57 W | 0.78 W | published flux; 20-layer value scaled by layer count |
| Straps, 300-50 K | 2.04 W | 2.06 W | NIST G10 used for S-glass/epoxy |
| 50 K stage total | | 37.6 W at 46.1 K | |
| 4 K stage total | | **1.38 W** | |
| Cold head at 4.05 K | | **1.57 W** | SHI RDE-418D4 map, read off the graph, about 3 % |

- Margin 1.13, 0.18 W to spare. **A head worn by 20 % has 0.91: not enough, helium is slowly lost.** The bath heater trims the spare.
- The margin was 0.28 W for a day. The two DN125 necks cost little, but this file had taken every tube as rippled over its full length, path twice the height. The drawing had short, shallow ripples. Now the ripples counted here are the ripples drawn (`necks[].ripples` in stack.json). ANL measured this model at 1.91 W for our stage 1 load, so the map is the cautious choice.
- The 1 W head (408D2 class) covers 0.72 of the load.
- Shield: shell 53.0 K mean (mesh 53.0, 52.7, 52.6), middle of bore tube 56.9 K.
- Cold head off: 33 h sealed before 1.31 bar, then about 114 L a day by day 5. 7.0 days to 1300 L, 12.1 days to 35 %.
- Cooldown: 375 MJ to 77 K, 1750 L of LN2 at 60 % use of the cold gas; then 26 MJ, 1450 L of LHe; fill 2055 L. About 4.2 days with purge.
- Cold mass 4647 kg: 142 kg more than before, from the shunt copper and fittings (76.5 kg) and the end plate lips (76 kg), less 11 kg bored from the former.
- Straps: 8 of 230 mm2, factor 3.0 at 4 g vertical, 2.5 with the bend round the pin, one direction at a time. Natural frequency 26 Hz vertical, **14 Hz axial**.

Weak points: gradient eddy heat (5 W and 0.1 W), stopped-head leak, shipping shock, strap strength and seam factor are assumed. The gradient set's computed leakage gives a few watts, consistent with the 5 W. About 2055 L is more helium than the 1700 L guideline. The cold mass, 4.5 t, is heavier than it need be because it is all 316L.
