"""Why do our peak fields sit 2 to 4% above the published ones? Compare the pack skin with the centres of the outermost wires.
Writes peak_gap.json."""
import sys, os, json; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path[:0] = [R+'/analysis', R+'/analysis/magnet']
import numpy as np; from peak import total, edge
E = {e['id']: e['value'] for e in json.load(open(R+'/refs/published.json'))['entries']}; out = []
def go(nm, P, h, w, pub, idx):
    for lab, i in idx:
        k = P[i]; r = []
        for f in (0, .5):
            q = (k[0]+f*h[i], k[1]-f*h[i], k[2]+f*w[i], k[3]-f*w[i], 0); e = edge(q, 81); r.append(float(np.hypot(*total(P, e[:, 0], e[:, 1])).max()))
        out.append(dict(magnet=nm, coil=lab, published=pub[lab], skin=r[0], skin_err_pct=100*(r[0]/pub[lab]-1), wire_centre=r[1], wire_centre_err_pct=100*(r[1]/pub[lab]-1)))
for t in ('osu15', 'osu3'):
    c = E[f'mag_{t}_coils']; h, w = c['wire_radial_mm']*1e-3, c['wire_axial_mm']*1e-3
    P = [(k['rc_m']-k['Nr_layers']*h/2, k['rc_m']+k['Nr_layers']*h/2, k['zc_m']-k['Nz_turns_per_layer']*w/2, k['zc_m']+k['Nz_turns_per_layer']*w/2, k['polarity']*c['Iop_A']*k['Nr_layers']*k['Nz_turns_per_layer']) for k in c['coils']]
    go(t, P, [h]*8, [w]*8, {i+1: c['coils'][i]['Bmax_T'] for i in range(4)}, [(i+1, i) for i in range(4)])
c = E['mag_mit_coils']; P = []; h = []; w = []; idx = []
for k in c['coils']:
    for q in ((1,) if k['name'] == 'C1' else (1, -1)):
        if q > 0: idx.append((k['name'], len(P)))
        z = sorted((q*k['z1_mm'], q*k['z2_mm'])); P.append((k['r1_mm']*1e-3, k['r2_mm']*1e-3, z[0]*1e-3, z[1]*1e-3, k['sign']*c['I_A']*k['turns']*k['layers'])); h.append((k['r2_mm']-k['r1_mm'])*1e-3/k['layers']); w.append((z[1]-z[0])*1e-3/k['turns'])
go('mit', P, h, w, E['mag_mit_results']['Bmax_T'], idx)
json.dump(out, open(R+'/validation/peak_gap.json', 'w'), indent=1)
for o in out: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in o.items()})
