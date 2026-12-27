"""Which way does the centre field go when the shim steel warms, and can steel alone do what scanners were seen to do?
16 random builds, each shimmed by the same linear programme as tolerances/. Writes warm_steel.json. About two minutes on a busy box.
Steel loses 0.02 % of its magnetism per kelvin (assumed, as in tolerances/README.md)."""
import json, os, sys; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE+'/../../tolerances')
os.environ.setdefault('QUICK', '1'); import mc as M; from mc import *
n = 16; K = 2e-4; R = []; bz1 = basis(D, 2); nmz = nm(2)
for i in range(n):
    b = F[i]*B0*1e-6; t = solve(b[:nd], A[:nd]); fe = As@t; c = np.linalg.lstsq(bz1, fe[:nd], rcond=None)[0]
    R.append(dict(kg=float(mass(t)), centre=float(-K*(fe[nd:]@(W/W.sum()))), slope_z=float(-K*c[nmz.index((1, 0))]) if (1, 0) in nmz else None, pp=float(K*np.ptp(fe[:nd]))))
c = np.array([r['centre'] for r in R]); pp = np.array([r['pp'] for r in R]); kg = np.array([r['kg'] for r in R])
o = dict(builds=n, steel_loss_per_K=K, sigma_mm=SIG, kg_median=float(np.median(kg)), centre_ppm_per_K_warming=dict(min=float(c.min()), median=float(np.median(c)), max=float(c.max())), share_where_field_rises=float((c > 0).mean()),
  spread_over_sphere_ppm_per_K=dict(median=float(np.median(pp)), max=float(pp.max())), centre_change_over_spread=float(np.median(np.abs(c)/pp)), kelvin_needed={k: [float(v/np.abs(c).max()), float(v/np.median(np.abs(c)))] for k, v in {'GE 0.85 ppm': .85, 'Philips 2.02 ppm': 2.02, 'Avanto 150 Hz = 2.36 ppm': 2.36}.items()})
print(json.dumps(o, indent=1)); print(np.round(c, 3)); o['each'] = R; json.dump(o, open(HERE+'/warm_steel.json', 'w'), indent=1)
