"""Slice selection without the reversed gradient, which is how David Hoult says it was first published (ISMRM interview, p. 3): pulse with the gradient on, then listen. How much signal is left without the reversed gradient afterwards?
Uses the machine's own Bloch table for its 2.56 ms sinc pulse. Spins spread evenly along the gradient, relaxation left out. Run: python slice_1974.py"""
import json, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "../imaging"))
from mri import RFTable, TP
T = 2.56e-3; o = {}
for a in (30, 90):
    t = RFTable(np.radians(a), T, 4.); f = t.F; m = t.cxy[:, np.argmin(np.abs(t.S-1))]            # phase referred to the pulse centre: this IS the refocused state
    best = abs(m.sum()); tm = np.linspace(0, 1.2, 241); s = np.array([abs((m*np.exp(-1j*TP*f*T*x)).sum()) for x in tm])/best   # x = area of gradient after the pulse centre, in units of the whole lobe
    at_end = np.interp(.5, tm, s); o["flip_%d" % a] = dict(signal_left_at_end_of_pulse=round(float(at_end), 4), brightest_later_if_gradient_stays_on=round(float(s[tm >= .5].max()), 4), signal_with_reversed_gradient=1.0)
    print(a, o["flip_%d" % a])
json.dump(dict(cls="computed (slice_1974.py)", **o), open(os.path.join(H, "slice_1974.json"), "w"), indent=1)
