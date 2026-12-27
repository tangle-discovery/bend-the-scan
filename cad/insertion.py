"""Can each round part get in? Slides every body of revolution out along its insertion axis, one centimetre at a time, through everything that is
already in place when its build step comes, and reports the smallest gap met on the way (warm-size corrections are in clearance.py). -> export/insertion.json"""
import json, os, sys
import layout as L
from shapely.geometry import Polygon; from shapely.ops import unary_union; from shapely.affinity import translate
PATH = {  # part: direction it leaves in (+1 = patient end). Parts wound, wrapped or fitted radially are listed under OTHER with the reason
 's1_bobbin_p': 1, 's1_bobbin_m': -1, 'keeper_p': 1, 'keeper_m': -1, 'he_shell': -1, 'he_bore': 1, 'he_end_p': 1, 'he_end_m': -1, 'shield_bore': 1, 'shield_end_p': 1, 'shield_end_m': -1,
 'vac_shell': -1, 'vac_bore': 1, 'vac_end_p': 1, 'vac_end_m': -1, 'grad_body': 1, 'rf_shield': 1, 'bore_liner': 1, 'cover_front': 1, 'cover_rear': -1}
OTHER = {'web_p': 'welded to the former before turning', 'web_m': 'same', 'coil_*': 'wound in place, wire fed radially', 's0_bobbin': 'two halves, radially: as a closed ring it would have to pass the webs', 'tie_bars': 'radially between the webs',
         'shield_shell': 'three staves, radially, around the strap lugs', 'mli_*': 'wrapped', 'turret, neck, cold head': 'down their own axis from outside'}
ALONG = {'coldhead': ['ch_sleeve', 'turret'], 'recond': ['ch_sleeve']}
def section(p):
    """(r,z) silhouette: exact for round parts, bounding rectangle per solid for the rest"""
    f = -1 if p.inst and p.inst[0][10] < 0 else 1
    if all(q[0] == 'rev' for q in p.prims): return unary_union([Polygon([(r, f*z) for r, z in q[1]]) for q in p.prims])
    import machine as M, numpy as np; from shapely.geometry import box; out = []
    if p.info.get('rz'): return unary_union([box(a, c, b, d) for a, b, c, d in p.info['rz']])
    cutbar = lambda q: [q] if q[0] != 'bar' else [('bar', *(tuple(a+(b-a)*k_/8 for a, b in zip(q[1], q[2])) for k_ in (k, k+1)), *q[3:]) for k in range(8)]      # a sloping bar in eight pieces, or its rectangle claims far too much
    for q in [x for q in p.prims for x in cutbar(q)]:
        s = M.solid(q)
        for T in (p.inst or [None]):
            v = np.array([(a.X, a.Y, a.Z) for a in (s if T is None else s.moved(M.loc(T))).tessellate(1, .2)[0]])/1e3; r = np.hypot(v[:, 0], v[:, 1])
            out.append(box(r.min()-(.0002 if q[0] == 'bolt' else .003 if q[0] != 'tube' else .001), v[:, 2].min(), r.max(), v[:, 2].max()))
    return unary_union(out)
def run(P=None, stack=None):
    A, D = L.build(P, stack); B = json.load(open(os.path.join(L.ROOT, 'build.json'))); st = {s['id']: s for s in B['steps']}
    anc = {}
    def before(i):
        if i not in anc: anc[i] = set(st[i]['waits_for']).union(*[before(w) for w in st[i]['waits_for']]) if st[i]['waits_for'] else set()
        return anc[i]
    parts = {p.id: p for p in A}; sec = {}; rows = []
    BENCH = {'grad_body': 'gradient', 'bore_liner': 'rf'}      # built on a bench: what counts is the step that slides them in
    WHEN = {'grad_body': 'grad_in', 'bore_liner': 'rf_in', 'rf_shield': 'rf_in', 's1_bobbin_p': 's1_fit', 's1_bobbin_m': 's1_fit'}
    SELF = {'he_shell': 'port_rings', 'grad_body': 'grad_', 'bore_liner': 'bc_', 's1_bobbin_p': 'coil_S1p', 's1_bobbin_m': 'coil_S1m'}
    order = ['he_end', 'shield_end', 'vac_bore', 'vac_end', 'cover']
    for i, dr in PATH.items():
        p = parts[i]; w = WHEN.get(i, p.step); own = {x.id for x in A if i in SELF and x.id.startswith(SELF[i])}
        body = unary_union([section(p)]+[section(parts[x]) for x in own if x not in ('grad_mounts', 'grad_leads') and (i[:2] != 's1' or x[:4] == 'coil')])
        OWN_ = {'coil_S1p', 'coil_S1m', 's1_bobbin_p', 's1_bobbin_m', 'coil_insul', 'coil_bands', 'q_heaters'} if i[:2] == 's1' else set()
        there = [q for q in A if q.id not in OWN_ and (q.step in before(w)) and q.id != i and q.id not in own and not (q.id == 'rf_shield' and i == 'rf_shield')]
        if i == 'bore_liner': there.append(parts['rf_shield'])
        if i in ('he_end_p', 'he_end_m'): there += [parts['he_shell'], parts['he_bore']]
        if i.startswith('shield_end'): there += [parts['shield_shell'], parts['shield_bore']]
        if i.startswith('vac_end'): there += [parts['vac_shell'], parts['vac_bore']]
        skip = {'suspend': ('straps', 'strap_rods', 'strap_ports')}
        obs = [q for q in there if not (i == 'vac_shell' and q.id in ('strap_rods', 'strap_ports')) and not (i == 'shim_trays')]
        gmin, by = 9., ''; hit = []
        for q in obs:
            if q.id not in sec: sec[q.id] = section(q)
            for k in range(1, 260):
                z = dr*k*.01; m = translate(body, 0, z)
                if m.bounds[1] > 2.2 or m.bounds[3] < -2.2: break
                d = m.distance(sec[q.id])
                if d == 0 and m.intersection(sec[q.id]).area > 1e-7: hit.append((q.id, round(z, 2))); break
                if 0 < d < gmin: gmin, by = d, q.id
        rows.append(dict(part=i, direction='%sz' % ('+' if dr > 0 else '-'), step=w, free=not hit, blocked_by=hit, smallest_gap_mm=round(gmin*1e3, 2), next_to=by))
    return rows
if __name__ == '__main__':
    R = run(); json.dump(dict(checked=R, not_axial=OTHER, note='gaps at cold size; a part already touching at rest is measured once it has moved 10 mm'), open(os.path.join(L.HERE, 'export/insertion.json'), 'w'), indent=1)
    for r in R: print(r)
    sys.exit(not all(r['free'] for r in R))
