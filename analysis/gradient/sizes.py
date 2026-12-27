"""Gradient error of each coil on spheres of the sizes published sources use, signed, from the copper paths. Adds by_size to gradient.json.
local: d(Bz)/d(axis) against its centre value. diffusion: that ratio squared, minus 1 (the coefficient goes as gradient squared).
Bz is harmonic inside the coil, so its derivative peaks on the surface: only the surface is searched."""
import json, os, numpy as np; from analyse import *
def sizes(A, D, n=65, m=96, h=1e-3):
    k = 'XYZ'.index(A); sg = wires.allsegs(pat[A]); eta = grad_axis(sg, A); S = sphere(D/2, n, m); d = np.zeros(3); d[k] = h; g = (wires.bs(*sg, S+d)-wires.bs(*sg, S-d))[:, 2]/(2*h)/eta; e = wires.bs(*sg, S)[:, 2]/eta-S[:, k]; q = g*g-1; i, j = g.argmin(), g.argmax()
    return dict(local_min_pct=100*(g.min()-1), local_max_pct=100*(g.max()-1), at_min_m=S[i].round(3).tolist(), at_max_m=S[j].round(3).tolist(), diffusion_low_pct=100*q.min(), diffusion_high_pct=100*q.max(), diffusion_worst_pct=100*np.abs(q).max(), field_error_pct=100*np.abs(e).max()/(D/2), shift_mm=1e3*np.abs(e).max())
def run():
    f = os.path.join(H, 'gradient.json'); r = lambda x: {k: (v if isinstance(v, list) else round(float(v), 2)) for k, v in x.items()}; o = {f'{D*100:g}cm': {A: r(sizes(A, D)) for A in 'XYZ'} for D in sorted({P.DSV, .48, .50}) if D/2 < P.R_PATIENT}
    chk = sizes('X', .48, 129, 192); o['mesh_check_X_48cm_double'] = r(chk) if P.R_PATIENT > .24 else None; g = json.load(open(f)); g['by_size'] = o; json.dump(g, open(f, 'w'), indent=1); print('by_size', {k: {A: v[A]['diffusion_worst_pct'] for A in 'XYZ'} for k, v in o.items() if k.endswith('cm') and 'X' in v})
if __name__ == '__main__': run()
