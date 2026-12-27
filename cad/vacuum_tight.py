"""Is the vacuum vessel closed? A clash check cannot see a hole, so this one looks for them. -> export/vacuum_tight.json; exit 1 on a leak.
Round every opening cut into the vessel the space is divided into 3 mm cells. Starting from the vacuum side, all cells that are not steel are filled one from the next.
If the filling comes out on the air side, beside the port, there is a way for air to get in. Gaps thinner than about 3 mm are not seen: those are the weld gaps, and grounded.py names them.
The long round seams are checked in the (r, z) section. The rods, nuts and the cold head are left out: nothing may depend on them to be tight, except where a cap or a flange is named below."""
import json, math, os, sys
import numpy as np
from scipy import ndimage
from shapely.geometry import Polygon; from shapely.ops import unary_union
H = .003
def rows(solids, P0, d, n):
    """cells inside any of the solids, along lines from P0 (m, many) in direction d (many), n cells of H"""
    from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector; from OCP.gp import gp_Pnt, gp_Dir, gp_Lin
    out = np.zeros((len(P0), n), bool); t = (np.arange(n)+.5)*H*1e3
    for s in solids:
        I = IntCurvesFace_ShapeIntersector(); I.Load(s.wrapped, 1e-4); b = s.bounding_box(); lo, hi = np.array([*b.min]), np.array([*b.max]); L = n*H*1e3
        for k in range(len(P0)):
            p = P0[k]*1e3; q = p+d[k]*L
            if np.any(np.maximum(p, q) < lo) or np.any(np.minimum(p, q) > hi): continue
            I.Perform(gp_Lin(gp_Pnt(*map(float, p)), gp_Dir(*map(float, d[k]))), -1e4, 1e4); x = sorted(set(round(I.WParameter(i+1), 3) for i in range(I.NbPnt())))
            for a, c in zip(x[::2], x[1::2]): out[k] |= (t > a) & (t < c)
    return out
def flood(full, start, air):       # full: cells of steel; start: cells of vacuum; air: cells that must stay dry
    lab, _ = ndimage.label(~full); wet = np.unique(lab[start & ~full]); wet = wet[wet > 0]; return int((np.isin(lab, wet) & air).sum())
def run(log=True):
    import layout as L, machine as M
    WALL = ['vac_shell', 'vac_end_p', 'vac_end_m', 'vac_bore', 'doublers', 'strap_ports', 'turret', 'neck_vac', 'neck_vac2', 'vac_valve', 'vac_relief']
    A, D, out = M.build(only=set(WALL), log=False); p = {q.id: q for q in A}; pl = {k: M.placed(p[k], v) for k, v in out.items()}; W = [s for k in WALL for s in pl.get(k, [])]; R = []
    near = lambda c, r: [s for s in W if all(getattr(s.bounding_box().min, a) <= 1e3*(c[i]+r) and getattr(s.bounding_box().max, a) >= 1e3*(c[i]-r) for i, a in enumerate('XYZ'))]
    kinds = []
    for q in p['vac_shell'].cuts:
        a, b, rad = np.array(q[1]), np.array(q[2]), q[3]; u = (b-a)/np.linalg.norm(b-a); radial = abs(u[2]) < 1e-6 and abs(abs(np.dot(a[:2], u[:2]))-np.hypot(*a[:2])) < 1e-6 and abs(a[0]*u[1]-a[1]*u[0]) < 1e-6; kinds.append((radial, a, b, rad))
    for radial, a, b, rad in kinds:
        m = a+(b-a)*np.clip((D.r_voi-np.hypot(*a[:2]))/max(1e-9, np.hypot(*b[:2])-np.hypot(*a[:2])), 0, 1) if radial else (a+b)/2
        half = rad+.040 if radial else np.linalg.norm(b-a)/2+rad; th0 = math.atan2(m[1], m[0]); r0 = D.r_voi-.010; r1 = D.r_voo+(.050 if radial else .110); n = int((r1-r0)/H); s = np.arange(-half, half, H); z = m[2]+np.arange(-half, half, H); T, Z = np.meshgrid(th0+s/D.r_voo, z, indexing='ij')
        d = np.stack([np.cos(T), np.sin(T), 0*T], -1).reshape(-1, 3); P0 = d*r0; P0[:, 2] = Z.ravel(); full = rows(near(m, half+.12), P0, d, n).reshape(len(s), len(z), n); r = r0+(np.arange(n)+.5)*H
        start = np.zeros_like(full); start[:, :, 0] = True; edge = np.zeros_like(full); edge[:, :, -1] = True; edge[[0, -1]] = True; edge[:, [0, -1]] = True; air = edge & (r > D.r_voo+.003)[None, None]
        if radial: air &= (np.hypot((T-th0)*D.r_voo, Z-m[2]) > rad+.003)[..., None]        # inside the tube of the port is vacuum by design, up to its own flange
        R.append(dict(opening='%s at %.0f degrees, z %.3f m' % ('tube' if radial else 'strap port', math.degrees(th0), m[2]), cells=int(full.size), wet_cells_on_the_air_side=flood(full, start, air)))
        if log: print(R[-1], flush=True)
    for e, f in (('vac_end_p', 1), ('vac_end_m', -1)):
        for q in p[e].cuts:
            a, rad = np.array(q[1]), q[3]; c = np.array([a[0]*(1 if f > 0 else -1), a[1], f*D.z_vi]); half = rad+.040; g = np.arange(-half, half, H); X, Y = np.meshgrid(c[0]+g, c[1]+g, indexing='ij'); n = int((D.z_vo-D.z_vi+.010+.160)/H)
            P0 = np.stack([X, Y, 0*X+f*(D.z_vi-.010)], -1).reshape(-1, 3); d = np.tile([0., 0., f], (len(P0), 1)); full = rows(near(c, half+.17), P0, d, n).reshape(len(g), len(g), n); h = D.z_vi-.010+(np.arange(n)+.5)*H
            start = np.zeros_like(full); start[:, :, 0] = True; edge = np.zeros_like(full); edge[:, :, -1] = True; edge[[0, -1]] = True; edge[:, [0, -1]] = True
            R.append(dict(opening='%s, x %.3f y %.3f m' % (e, c[0], c[1]), cells=int(full.size), wet_cells_on_the_air_side=flood(full, start, edge & (h > D.z_vo+.003)[None, None])))
            if log: print(R[-1], flush=True)
    sec = unary_union([Polygon([(r, (-1 if p[k].inst and p[k].inst[0][10] < 0 else 1)*z) for r, z in q[1]]).buffer(.0003) for k in ('vac_shell', 'vac_end_p', 'vac_end_m', 'vac_bore') for q in p[k].prims if q[0] == 'rev'])
    ring = sec.geom_type == 'Polygon' and any(Polygon(i).area > .1 for i in sec.interiors)
    return dict(what=' '.join(__doc__.split()), cell_mm=H*1e3, openings=R, seams_closed_in_section=bool(ring), seam_gap_ignored_mm=.6, leaks=sum(x['wet_cells_on_the_air_side'] > 0 for x in R)+(not ring), class_='computed on the solids of cad/layout.py')
if __name__ == '__main__':
    r = run(); json.dump(r, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'export/vacuum_tight.json'), 'w'), indent=1); print('openings', len(r['openings']), 'leaks', r['leaks'], 'seams closed', r['seams_closed_in_section']); sys.exit(r['leaks'] > 0)
