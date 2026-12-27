"""|B| through the helium space, to place joints and switch. Uses analysis/em.py and params.py. -> export/helium_field.json"""
import json, os, sys, numpy as np
import layout as L
import em
def B(P, r, z):
    packs = [c for _, c in P.coil_list()]; r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
    br, bz = em.field(packs, r.ravel(), z.ravel()); return np.hypot(br, bz).reshape(r.shape)
def box_range(P, r1, r2, z1, z2, n=9):
    R, Z = np.meshgrid(np.linspace(r1, r2, n), np.linspace(z1, z2, n)); b = B(P, R, Z); return float(b.min()), float(b.max())
if __name__ == '__main__':
    P = L.params_copy(); r = np.arange(.57, .911, .02); z = np.arange(0, .771, .035); Z, R = np.meshgrid(z, r); b = B(P, R, Z)
    print('rows r, columns z'); print('       '+' '.join('%4.2f' % x for x in z))
    for i in range(len(r)): print('%.3f  ' % r[i]+' '.join('%4.2f' % x for x in b[i]))
    json.dump(dict(computed_by='cad/field_map.py with analysis/em.py', r_m=r.round(3).tolist(), z_m=z.round(3).tolist(), B_T=b.round(3).tolist()), open(os.path.join(L.HERE, 'export/helium_field.json'), 'w'))
