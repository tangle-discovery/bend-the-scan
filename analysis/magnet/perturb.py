"""Writes perturb.npz (grid spans 1.16 x the imaging sphere): nominal map and the field change per mm / mrad of every coil. ~40 s."""
import os; from pertlib import *
H = os.path.dirname(os.path.abspath(__file__))
ax = np.arange(-13, 14)*.02*DSV/.45; X = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3); sh = (27,)*3
nom = sum(bz_moved(k, X) for k in PK.values()); o = dict(ax=ax, B0map=(nom-B0).reshape(sh).astype('f8'))
d = 1e-3
for n, k in C:
    for t, kw in (('dz', 'dz'), ('dx', 'dx'), ('tilt', 'ty')):      # tilt: +1 mrad about +y through the coil's own centre
        o[f'{t}_{n}'] = ((bz_moved(k, X, **{kw: d})-bz_moved(k, X, **{kw: -d}))/2).reshape(sh).astype('f4')
np.savez_compressed(H+'/perturb.npz', **o)
i = np.linalg.norm(X, axis=1) <= DSV/2*(1+1e-9)
print('nominal ppm pp grid pts in DSV', pp(nom[i]))
for n in NAMES: print(n, *(f'{t} {pp(o[f"{t}_{n}"].ravel()[i]):.1f}' for t in ('dz', 'dx', 'tilt')), 'ppm pp per mm / mrad')
