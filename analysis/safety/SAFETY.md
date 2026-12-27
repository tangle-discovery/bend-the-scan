# Switched off is not safe

*A teaching design, not a medical device. Nobody has built this scanner. (c) computed by us, (p) published, in a document we opened, (a) assumed.*

**Pull the mains plug, and all of this is still there:**

| Still there | What it does to you | How you know | What ends it |
|---|---|---|---|
| **The magnet**, 1.5 T | Pulls steel. An oxygen bottle feels almost nothing at 2 m from the opening, twice its own weight at 1 m, fourteen times at 0.5 m. It arrives at about 20 m/s, and so do scissors (c) | Only the line on the floor: 2.5 m to the side, 3.8 m along the bore (c) | The red run-down button, in about 15 s (c) |
| **The shim trays**, drawers of steel in the bore wall | Pull one halfway out with the magnet on and a full one is at its breaking point, and tears back in with the weight of 90 to 130 kg (c) | It looks like a drawer | Ramping the magnet down first |
| **Helium**, 2,055 litres of liquid | As gas it fills this room 14 times (c) and pushes the air out. You do not choke, you just go out | A bang, a roar, white fog, the horn | Leaving |
| **Stopped cooler** | Nothing for about 33 hours. Then some 114 litres boil off each day; after 12 days a third is left (c) | The chirping has stopped | A service engineer |
| **Charged boxes**: heater supplies, 900 V and 6 kJ each; gradient amplifier, 2,000 V class | One touch can stop your heart. The heater supplies stay charged on purpose, to protect the magnet | The voltage lamp on the box | The key switch that empties them, then a meter |
| **Cold**, 269 degrees below zero | Burns like fire, through thin gloves too (p 1) | Frost, dripping | Distance |
| **Vacuum** round the tank | Let air in, and the helium boils as fast as in a quench (c) | You do not | Loosen nothing on the vessel |
| **Ice in a neck** | Closes the way out while its gauge looks normal | The gauges on the two necks disagree. The second gauge is still missing in our drawing | A service engineer |

**If the horn sounds, or you hear a bang or see fog**

1. Everybody out, now. If all the helium comes into the room, the air at mouth height is gone about 10 seconds after the bang (c). At 6 percent oxygen you can think for about 15 seconds (p 2). Go low: near the floor the air lasts up to 10 seconds longer (c).
2. The door opens outwards. If it will not open, break the window to the control room. An operator did so in 1989 to get a patient out (p 3).
3. Do not go back in for anyone. The fire service brings its own air.
4. Nobody enters until the display *outside* the door reads above 19.5 percent.

**If the outside pipe is blocked** by ice, water, a bird's nest or a forgotten cap, a quench takes the tank past its design pressure (3.0 bar) in 18 seconds and past its proof test (4.3 bar) in 24 (c). Our first drawing had one way out, and no oxygen alarm. The design now asks for a second neck with its own disc and its own pipe outdoors. Then the tank peaks at 2.2 bar (c). If the vacuum is lost while one way is blocked, and liquid goes along with the gas, it reaches 2.9: just under the design pressure (c). That holds the helium in the pipe at 40 kelvin. The steel of an 8 m pipe has not the heat to keep it that warm, so there we are on the safe side (c). A long pipe has. **The rule: at most 10 m of pipe and four bends to the open air.** Then the double fault stays at 2.6 bar, or 2.9 with a rougher turn, more steel and twice the heat transfer in the pipe together (c). The heat that a lost vacuum lets in is assumed. A longer pipe needs a new sum: at 30 m it reaches about 3.6, above the design pressure, below the proof test (c). An ordinary quench with one way blocked reaches 3.4 if two of our assumptions are wrong at once, twice the heat and gas at 80 kelvin (c). Only a measured vent test would settle it. An ordinary quench may burst both discs. That is no danger, but look at both before you close anything. Both ways out can ice up. In 2023 both were blocked, and the helium wrecked the room (p 4). In 2025 the second was found iced shut (p 5). Look at both every year.

**No fan saves you from a quench.** To hold 18 percent oxygen it would have to move 107 cubic metres a second (c). A real one moves 0.6 (p 6). It is there for slow leaks: one night of boil-off into this room with the fan off brings it to about 15 percent (c).

**The alarm.** One sensor at the ceiling, because helium rises; one at 1.5 m, because people breathe there. First alarm at 19.5 percent (p 7), second at 18 (p 8), own battery, tested every year with helium in air: some monitors that are right in nitrogen are wrong in helium (p 9). A fooled one can still show 18 when the air holds 15 to 16 (p 9). It breathes through a fine hole. Order one with a membrane over its whole face, or have it set with helium in air. The horn is also wired to the magnet's quench detector, which knows 5 seconds before the first gas comes out (c).

---

**How sure is this?** The room (7.6 x 5.0 x 3.0 m) is assumed, and the air is computed as a stack of layers: a sketch. In a small room take 5 seconds off. The seconds are for gas alone, arriving at 40 kelvin: other assumptions give 9 to 15 at mouth height, liquid would make it faster, and helium at 10 kelvin sinks and takes the air near the floor first, also after about 10. So go low, but above all go. After a blocked vent in 2012 General Electric tested and found 4 to 6 percent oxygen (p 10); we get 1 percent when all the helium comes in, 6 at mouth height when a fifth does. We found no published curve of oxygen against time for a scanner like this one, so nothing here is proven by measurement. Our first pressure model was wrong on the unsafe side: it reached 3.0 bar two seconds late. The next one forgot the sharp turn we had drawn above each neck. Counted, it gave 3.04 bar, so the turn is now a smooth bend. How much liquid leaves with the gas is not known; we computed three ways and give the worst.

**Sources.** FDA reports, by number, at api.fda.gov/device/event: (1) 2240869-2016-04615, (4) 3004754211-2023-00006, (5) 3002808157-2025-00009, (10) 3008193097-2012-00001. (2) Cold Facts, December 2016, p. 8, OSTI 1429219. (3) Cadwallader, EGG-FSP-9977, 1991, table 2-I, OSTI 10138956. (6) GE Signa Champion planning sheet, p. 15. (7) SLAC, ODH requirements, 2022, p. 6. (8) GE Direction 5133303, p. 302. (9) Jefferson Lab, PAC 2001, pp. 636 to 638, accelconf.web.cern.ch/p01/PAPERS/ROPB013.PDF, numbers read off its figures 5 and 6. Our numbers: pull, room_air, relief and alarm (.json, beside this page), and analysis/cryo/heat.json.
