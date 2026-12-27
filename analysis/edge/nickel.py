"""Does the 1948 trick of trimming with nickel foil help our steel shims? Writes nickel.json. A few minutes on a busy computer.
Nickel saturates at 0.61 T, steel here at 2.0 T, so a 0.1 mm nickel leaf counts as 0.03 mm of steel.
Same two builds as tolerances/ (median and 95 %), same linear programme, judged on the fine grid. No fitting errors added."""
import json, os, sys; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE+'/../../tolerances')
from mc import *
RAT = .61/MS; o = {}; order = np.argsort(v)
for nmz, pc in (('median', .5), ('p95', .95)):
    f = F[order[int(pc*N)]]; B = f[:nd]*B0*1e-6; A1 = A[:nd]; fc = NCK+ECK@harm(f[nd:]-nom[nd:], P[nd:], W, 14); pt = lambda k: float(np.ptp(fc+ACK@k*1e6/B0))
    t = solve(B, A1); s = quantise(t, B, A1); half = quantise(t, B, A1, q=.05e-3)
    k0 = np.floor(t/TQ+1e-9)*TQ; ni = quantise((t-k0)/RAT, B+A1@k0, A1*RAT)
    o[nmz] = dict(any_thickness=pt(t), steel_0p1=pt(s), steel_0p05=pt(half), steel_0p1_plus_nickel_0p1=pt(k0+ni*RAT), kg_steel=mass(k0), kg_nickel=float(ni.sum()*WPH*WZ*8900), nickel_leaves=int(round(ni.sum()/TQ)), most_nickel_leaves_in_a_pocket=int(round(ni.max()/TQ))); print(nmz, o[nmz], flush=True)
json.dump(o, open(HERE+'/nickel.json', 'w'), indent=1)
