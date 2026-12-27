"""Interference and clearance between every pair of parts, cold (as drawn) and at room temperature (as assembled).
Round-on-round pairs are compared as (r,z) sections (exact), everything else as solids. -> export/clearance.json; exit 1 on a clash."""
import json, math, os, sys, itertools, time
import layout as L, machine as M
import numpy as np
from scipy.spatial import cKDTree
from build123d import Shape; from OCP.BRepAlgoAPI import BRepAlgoAPI_Common; from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from shapely import distance, points; from shapely.geometry import Polygon, box; from shapely.ops import unary_union

MISSING, BYPOINTS = [], []; T0 = time.time(); LIMIT = next((float(x) for x in sys.argv[1:] if x.isdigit()), 0)
def run(P=None, stack=None, log=True, solids=True):
    A, D, out = M.build(P, stack, log=False); parts = {p.id: p for p in A}
    A = [p for p in A if p.info.get('external') != 'patterns']
    isrev = lambda p: all(q[0] == 'rev' for q in p.prims) and not p.holes and not p.cuts
    sec, pl, env, sub = {}, {}, {}, {}
    for p in A:
        f = -1 if p.inst and p.inst[0][10] < 0 else 1
        if all(q[0] == 'rev' for q in p.prims): sec[p.id] = unary_union([Polygon([(r, f*z) for r, z in q[1]]) for q in p.prims])
        if p.info.get('hull'): h_ = [M.solid(q) for q in p.info['hull']]; out[p.id] = list(h_[0].fuse(*h_[1:]).solids())       # rippled tubes: a smooth sleeve round all ripples stands in for them
        pl[p.id] = M.placed(p, out[p.id]); E = []
        for s in pl[p.id]:
            if p.id in sec: b = s.bounding_box(); E.append(None); continue
            v = np.array([(q.X, q.Y, q.Z) for q in s.tessellate(2, .3)[0]])/1e3; r = np.hypot(v[:, 0], v[:, 1]); bb = s.bounding_box()
            E.append((r.min()-.004, r.max()+.0005, v[:, 2].min(), v[:, 2].max(), np.array([*bb.min])/1e3, np.array([*bb.max])/1e3))
        if p.id in sec: b = sec[p.id]; E = [(q.bounds[0], q.bounds[2], q.bounds[1], q.bounds[3], None, None) for q in [b]]*len(pl[p.id])
        env[p.id] = E
        if p.id in sec and not p.inst and len(p.prims) == len(pl[p.id]):
            for i, q in enumerate(p.prims): sub[p.id, i] = Polygon(q[1])
    # pairs measured before between unchanged parts are read back; the file is not in git, so a fresh copy measures all of them
    import grounded, hashlib, inspect; fp = grounded.prints(A) if P is None and stack is None else {}; code = hashlib.md5((inspect.getsource(M.solid)+inspect.getsource(M.build)).encode()).hexdigest()[:6]; F_ = os.path.join(L.HERE, 'export/clearance.cache'); mem = json.load(open(F_)) if fp and os.path.exists(F_) else {}; saved = time.time()
    # moulded covers are slow to measure exactly. Far from them (more than 30 mm, by points no more than 20 mm apart on both surfaces) the points are enough
    skins = {p.id for p in A if any(q[0] == 'skin' for q in p.prims)}; pts = {}
    def cloud(id_, i):
        if (id_, i) not in pts:
            v, f = pl[id_][i].tessellate(1, .2); T = np.array([(q.X, q.Y, q.Z) for q in v])[np.array(f)]; done = []
            while len(T):
                e = np.linalg.norm(T-np.roll(T, 1, 1), axis=2).max(1) > 20; done.append(T[~e].reshape(-1, 3)); T = T[e]; m_ = (T+np.roll(T, -1, 1))/2; a_, b_, c_ = T[:, 0], T[:, 1], T[:, 2]; ab, bc, ca = m_[:, 0], m_[:, 1], m_[:, 2]
                T = np.concatenate([np.stack(x, 1) for x in ((a_, ab, ca), (b_, bc, ab), (c_, ca, bc), (ab, bc, ca))]) if len(T) else T
            pts[id_, i] = cKDTree(np.unique(np.vstack(done).round(2), axis=0))
        return pts[id_, i]
    clash, allowed, gaps = [], [], []
    for a, b in itertools.combinations(A, 2):
        ok = b.id in a.embed or a.id in b.embed or a.info.get('soft') or b.info.get('soft')
        if a.id.startswith('bolts') or b.id.startswith('bolts'):
            bo, ot = (a, b) if a.id.startswith('bolts') else (b, a)
            if bo.id in ot.holes: ok = True        # threads
        if a.id in sec and b.id in sec:
            A2 = sec[a.id].intersection(sec[b.id]); v = 2*math.pi*A2.centroid.x*A2.area*1e9 if A2.area > 1e-12 else 0
            g = sec[a.id].distance(sec[b.id])
            if v > 1: (allowed if ok else clash).append((a.id, b.id, round(v)))
            elif 0 < g < .03: gaps.append((round(g*1e3, 3), a.id, b.id))
            continue
        if not solids or a.info.get('soft') or b.info.get('soft'): continue
        if ok and (a.id.startswith('bolts') or b.id.startswith('bolts')): continue
        t0 = time.time()
        V, dmin = 0, 1e9
        if a.id in sec or b.id in sec:       # round part against the (r,z) envelope of each solid of the other: cheap and conservative
            q, o_ = (a, b) if a.id in sec else (b, a)
            far = [sec[q.id].distance(box(e[0]+.0035, e[2], e[1], e[3])) for e in env[o_.id]]
            if min(far) > .002: dmin = min(far); (gaps.append((round(dmin*1e3, 3), a.id, b.id)) if dmin < .03 else None); continue
        ck = '%s %s %s %d' % (code, fp.get(a.id), fp.get(b.id), bool(ok)); hit = mem.get(ck) if fp else None; by_ = bool(hit and len(hit) > 2); hit = hit and hit[:2]
        if hit: V, dmin = hit
        elif 'stored' in sys.argv or LIMIT and time.time()-T0 > LIMIT: MISSING.append((a.id, b.id)); continue        # python clearance.py stored (or a number of seconds): write down what has been measured so far, and name the pairs that have not
        if '-v' in sys.argv and not hit: print('look', a.id, b.id, round(time.time()-T0), flush=True)
        if not hit and (a.id in skins and b.id in sec or b.id in skins and a.id in sec):       # moulded cover beside a round cover: thousands of points on the one against the exact section of the other
            k_, o_ = (a.id, b.id) if a.id in skins else (b.id, a.id); w_ = min(float(distance(sec[o_], points(np.hypot(v_[:, 0], v_[:, 1]), v_[:, 2])).min()) for v_ in [np.array([(t.X, t.Y, t.Z) for t in s.tessellate(.2, .1)[0]])/1e3 for s in pl[k_]])
            if w_ > 1e-4: dmin = w_; hit = (V, dmin); by_ = True
        for i, s in enumerate(pl[a.id]) if not hit else ():
            for j, t in enumerate(pl[b.id]):
                e, f = env[a.id][i], env[b.id][j]
                if (a.id, i) in sub and sub[a.id, i].distance(box(f[0]+.0035, f[2], f[1], f[3])) > .002 or (b.id, j) in sub and sub[b.id, j].distance(box(e[0]+.0035, e[2], e[1], e[3])) > .002: continue
                if e[0] > f[1] or f[0] > e[1] or e[2] > f[3]+.002 or f[2] > e[3]+.002: continue
                if e[4] is not None and f[4] is not None and (np.any(e[4] > f[5]+.002) or np.any(f[4] > e[5]+.002)): continue
                if (a.id in skins or b.id in skins) and not np.isfinite(cloud(a.id, i).query(cloud(b.id, j).data, distance_upper_bound=57)[0]).any(): dmin = min(dmin, .031); continue        # 30 mm + 2 x 20/sqrt(3) + 2 x 1 mm of facet error, rounded up
                C = BRepAlgoAPI_Common(s.wrapped, t.wrapped); v = 0.
                if C.IsDone() and not C.Shape().IsNull(): v = M.vol(Shape(C.Shape()))
                V += v
                if v < .5 and dmin > .0005 and not ok: X = BRepExtrema_DistShapeShape(s.wrapped, t.wrapped); dmin = min(dmin, X.Value()/1e3)
        mem[ck] = (V, dmin, 'points') if by_ else (V, dmin)
        if by_: BYPOINTS.append((a.id, b.id))
        if fp and time.time()-saved > 60: saved = time.time(); json.dump(mem, open(F_, 'w'))
        if log and time.time()-t0 > 4: print('   %s %s %.0fs' % (a.id, b.id, time.time()-t0), flush=True)
        if V > 5 and not ok and log: print('   CLASH', a.id, b.id, round(V), 'mm3', flush=True)
        if V > 5: (allowed if ok else clash).append((a.id, b.id, round(V)))
        elif dmin < .03 and dmin > 1e-6: gaps.append((round(dmin*1e3, 3), a.id, b.id))
    if fp: json.dump(mem, open(F_, 'w'))
    return clash, allowed, sorted(gaps), D

AL = {'316L': 1.00298, '304L': 1.00298, '1100': 1.00392, '6061': 1.00392}     # 293 K size / cold size (NIST contraction, as in analysis/cryo/stack.py); shield taken 293 to 50 K
def warm(D):
    """Gaps that change between the shop floor (293 K, where things are assembled) and operation. Lengths in mm."""
    s4, sh = AL['316L'], AL['1100']; k = 1e3; rows = []
    def r(n, cold, warm_, need): rows.append(dict(gap=n, cold_mm=round(cold*k, 2), warm_mm=round(warm_*k, 2), needed_mm=need, ok=bool(min(cold, warm_)*k >= need)))
    r('vacuum bore tube to shield bore', D.r_sb-D.r_vbo, D.r_sb*sh-D.r_vbo, 10.5)
    r('shield bore to helium bore tube', D.r_hb-D.r_sbo, D.r_hb*s4-D.r_sbo*sh, D.t_mli_cb*k+.3)
    r('helium shell to shield shell', D.r_soi-D.r_hoo, D.r_soi*sh-D.r_hoo*s4, D.t_mli_co*k)
    r('shield shell to vacuum shell, after outer blanket', D.r_voi-D.r_soo-D.t_mli_vo, D.r_voi-D.r_soo*sh-D.t_mli_vo, 10.)
    r('helium end to shield end', D.z_si-D.z_ho, D.z_si*sh-D.z_ho*s4, D.t_mli_ce*k)
    r('shield end to vacuum end, after blanket', D.z_vi-D.z_so-D.t_mli_ve, D.z_vi-D.z_so*sh-D.t_mli_ve, 3.)
    r('helium bore tube to former', D.r_f-D.r_hbo, (D.r_f-D.r_hbo)*s4, 1.5)
    r('end plate lip to former', D.r_f2-D.r_hbo-D.lip_b, (D.r_f2-D.r_hbo-D.lip_b)*s4, 1.5)
    r('former in its seat on the end plate', D.seat, D.seat*s4, .15)
    r('web rim to helium shell', D.r_hoi-D.r_w, (D.r_hoi-D.r_w)*s4, 5.)
    r('gradient coil to warm bore', D.P.R_BORE_WARM-D.g_ro, D.P.R_BORE_WARM-D.g_ro, 5.)
    return rows
if __name__ == '__main__':
    c, a, g, D = run(); w = warm(D)
    json.dump(dict(clashes=c, intended_overlaps=[dict(a=x, b=y, mm3=v) for x, y, v in a], smallest_gaps_mm=g[:60], warm_and_cold=w, pairs_not_measured_yet=MISSING, measured_by_points_on_the_moulded_cover=BYPOINTS), open(os.path.join(L.HERE, 'export/clearance.json'), 'w'), indent=1)
    print('clashes', len(c)); [print('  ', x) for x in c]; print('allowed', len(a)); print('small gaps', g[:40]); [print(x) for x in w]
    if MISSING: print(len(MISSING), 'pairs NOT measured yet:', sorted(set(x for y in MISSING for x in y)))
    sys.exit(bool(c or MISSING) or not all(x['ok'] for x in w))
