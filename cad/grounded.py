"""Nothing may float. A contact graph over every solid of the machine: two solids are joined if they touch (0.05 mm), or if the drawing
names a weld, bond or clamp between them (layout.JOINS, Part.embed) and they really lie that close. Every solid must have a path to the floor.
Every fastener, one by one: what its head bears on, what it runs through, how deep it is held, and whether those are the parts it claims to join.
Then the same question for export/page_model.json as a visitor sees it, whole and at every setting of the cut.
-> export/grounded.json; exit 1 if anything floats. Neighbours by outline first, exact distance only between their faces.
   python grounded.py        both, minutes: every distance is measured (only once for parts that do not change)
   python grounded.py quick  for check.sh: the stored verdict counts only if the machine is still the one it was made for; the page model is tested afresh
   python grounded.py page   the page model only"""
import base64, collections, hashlib, json, math, os, re, sys, time
import numpy as np
import layout as L
from shapely.geometry import Polygon, box; from shapely.ops import unary_union; from shapely import contains_xy, distance, points; from scipy.spatial import cKDTree
TOL = .05                    # mm, touching
SEE = 2.0                    # mm, touching in the page model, whose round parts are drawn with flat facets
OUT = os.path.join(L.HERE, 'export/grounded.json')

def sample(V, F, edge):        # points on every triangle, no more than edge apart, corners and edges included
    T = V[F]; m = np.ceil(np.linalg.norm(T-np.roll(T, 1, 1), axis=2).max(1)/edge).astype(int).clip(1, 400); out = [V]
    for n in np.unique(m):
        a, b = np.meshgrid(np.arange(n+1), np.arange(n+1)); k = a+b <= n; a, b = a[k]/n, b[k]/n; t = T[m == n]; out.append((t[:, None, 0]*(1-a-b)[None, :, None]+t[:, None, 1]*a[None, :, None]+t[:, None, 2]*b[None, :, None]).reshape(-1, 3))
    return np.vstack(out)
def spots(V, F, lo, hi, edge, bx):   # the same, only on the triangles that reach the box lo..hi
    k = np.all((bx[0] <= hi) & (bx[1] >= lo), 1)
    if not k.any(): return np.zeros((0, 3))
    v = sample(V, F[k], edge); return v[np.all((v >= lo) & (v <= hi), 1)]

class Sets:
    def __init__(s, n): s.p = list(range(n))
    def find(s, i):
        while s.p[i] != i: s.p[i] = s.p[s.p[i]]; i = s.p[i]
        return i
    def join(s, a, b): s.p[s.find(a)] = s.find(b)

def declared(A, D):
    """(id, id) -> (kind, largest gap in mm it may bridge)."""
    J = {}
    for p in A:
        for q in p.embed: J[tuple(sorted((p.id, q)))] = ('let in or welded: ' + p.info.get('fix', '')[:60], 1.0)
    for a, b, kind, mm in getattr(L, 'JOINS', []):
        for x in [p.id for p in A if p.id == a or a.endswith('*') and p.id.startswith(a[:-1])]:
            for y in [p.id for p in A if p.id == b or b.endswith('*') and p.id.startswith(b[:-1])]:
                if x != y or a == b: J[tuple(sorted((x, y)))] = (kind, mm)
    return J

def prints(A):                  # one fingerprint per part: all that decides its shape
    by = {p.id: p for p in A}; own = lambda p: repr((p.prims, p.inst, p.cuts))
    return {p.id: hashlib.md5((own(p)+''.join(own(by[h]) for h in p.holes)).encode()).hexdigest()[:12] for p in A}
def fingerprint(A, D): return hashlib.md5(json.dumps([sorted(prints(A).items()), sorted((*k, v[1]) for k, v in declared(A, D).items()), [[p.id, p.holes, p.info.get('joins')] for p in A], D.floor]).encode()).hexdigest()
CACHE = os.path.join(L.HERE, 'export/grounded.cache')        # distances already measured between unchanged parts; not in git

def rz_sec(p): f = -1 if p.inst and p.inst[0][10] < 0 else 1; return [Polygon([(r*1e3, f*z*1e3) for r, z in q[1]]) for q in p.prims]

def solids(log=True):
    import machine as M
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape as DS; from OCP.Bnd import Bnd_Box; from OCP.BRepBndLib import BRepBndLib
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex; from OCP.gp import gp_Pnt, gp_Dir, gp_Lin; from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
    T = time.time(); A, D, out = M.build(log=False); parts = {p.id: p for p in A}; J = declared(A, D); N = []
    def bb(s): b = Bnd_Box(); BRepBndLib.Add_s(s.wrapped, b, False); b.SetGap(0); p, q = b.CornerMin(), b.CornerMax(); return np.array([p.X(), p.Y(), p.Z()]), np.array([q.X(), q.Y(), q.Z()])
    for p in A:
        rev = all(q[0] == 'rev' for q in p.prims); sec = rz_sec(p) if rev else None; plain = rev and not p.cuts and not p.holes and len(p.prims) == len(out[p.id])
        for i, m in enumerate(p.inst or [None]):
            for j, s in enumerate(out[p.id]):
                q = s.moved(M.loc(m)) if m is not None else s; n = types_ns(id=p.id, i=i, j=j, s=q, lo=None, hi=None, sec=None, exact=plain, env=None, rz=None, bolt=p.prims[0][0] == 'bolt', cut=bool(p.cuts))
                n.lo, n.hi = bb(q)
                if rev: n.sec = sec[j] if len(sec) == len(out[p.id]) else unary_union(sec)
                else:
                    v = np.array([(t.X, t.Y, t.Z) for t in q.tessellate(1.5, .3)[0]]); r = np.hypot(v[:, 0], v[:, 1]); n.rz = np.c_[r, v[:, 2]]; n.env = box(max(0, r.min()-6), v[:, 2].min(), r.max()+.6, v[:, 2].max())
                N.append(n)
    FC = {}
    def faces(k):
        if k not in FC: f = N[k].s.faces(); b = [bb(x) for x in f]; FC[k] = f, np.array([x[0] for x in b]), np.array([x[1] for x in b]), np.array([x.geom_type.name != 'PLANE' for x in f])
        return FC[k]
    CL = {}
    def tris(k):
        if k not in CL: v, f = N[k].s.tessellate(1.5, .3); V, F = np.array([(t.X, t.Y, t.Z) for t in v]), np.array(f); CL[k] = V, F, (V[F].min(1), V[F].max(1))
        return CL[k]
    def far(i, j):                 # True if they certainly do not come within 1 mm
        a, b = N[i], N[j]
        if a.sec is not None and b.sec is not None: return a.sec.distance(b.sec) > 1.1
        return apart(i, j, 10.) or apart(i, j, 2.5)
    def apart(i, j, edge):         # edge: spacing of the points; the flat facets of a round face lie up to 1.5 mm off it
        a, b = N[i], N[j]; w = (2 if a.sec is None and b.sec is None else 1)*(edge/math.sqrt(3)+1.5)+1.1; q = []
        for x, y in ((i, b), (j, a)):
            if N[x].sec is None: V, F, bx = tris(x); q.append(spots(V, F, y.lo-w, y.hi+w, edge, bx))
            if q and not len(q[-1]): return True
        if len(q) == 2: return cKDTree(q[0]).query(q[1], distance_upper_bound=w)[0].min() > w
        x = a if a.sec is not None else b; return float(distance(x.sec, points(np.hypot(q[0][:, 0], q[0][:, 1]), q[0][:, 2])).min()) > w
    def gap(i, j, lim, stop):            # smallest distance, looking only at faces whose boxes come within lim; stops at the first touch
        a, b = N[i], N[j]
        if a.sec is not None and b.sec is not None: return a.sec.distance(b.sec)
        for x, y in ((a, b), (b, a)):                       # corners of a small part lying on, or in, a round one that has no openings
            if x.sec is not None and not x.cut and y.rz is not None and (d := float(distance(x.sec, points(y.rz)).min())) <= stop: return d
        for x, k in ((a, j), (b, i)):                        # the same with openings: the nearest corners, each measured against the solid itself
            if x.sec is not None and x.cut and N[k].rz is not None:
                V = tris(k)[0]; w = distance(x.sec, points(np.hypot(V[:, 0], V[:, 1]), V[:, 2]))
                for c in np.argsort(w)[:400:20]:
                    if w[c] <= stop and (d := DS(BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, V[c]))).Vertex(), x.s.wrapped).Value()) <= stop: return d
        fa, la, ha, ra = faces(i); fb, lb, hb, rb = faces(j); P = []
        sa = np.all(la <= b.hi+lim, 1) & np.all(ha >= b.lo-lim, 1); sb = np.all(lb <= a.hi+lim, 1) & np.all(hb >= a.lo-lim, 1); B = np.where(sb)[0]
        for x in np.where(sa)[0]:
            g = np.sqrt((np.maximum(np.maximum(lb[B]-ha[x], la[x]-hb[B]), 0)**2).sum(1)); vol = np.prod(np.minimum(hb[B], ha[x])-np.maximum(lb[B], la[x])+.1, 1)
            P += [(int(ra[x])+int(rb[B[k]]), g[k], abs(vol[k]), x, B[k]) for k in range(len(B)) if g[k] <= lim]
        best = 1e9
        for _, g, _, x, y in sorted(P):      # flat faces first: they settle most cases and are quick
            if g >= best: continue
            d = DS(fa[x].wrapped, fb[y].wrapped); best = min(best, d.Value())
            if best <= stop: break
        return best
    TABLE = {'pedestal', 'tabletop', 'bridge', 'bridge_brackets'}; own_feet = None       # the table last: the magnet must stand on its own feet, not hang on the table
    HEAVY = {p.id for p in A if any(q[0] == 'skin' or q[0] == 'lathe' and len(q[3]) > 60 for q in p.prims)}       # moulded covers and rippled tubes: slow to measure, so last; most are joined to the floor by then and need no measuring
    LO, HI = np.array([n.lo for n in N]), np.array([n.hi for n in N]); S = Sets(len(N)+1); FLOOR = len(N); fl = D.floor*1e3; E = []; C = []
    for k, n in enumerate(N):
        if n.lo[1] <= fl+TOL: S.join(k, FLOOR); E.append((n.id, 'floor', 'stands on it', round(float(n.lo[1]-fl), 3)))
    # fasteners, each one: four lines down its side, just outside the clearance hole
    rows, bad = [], []; tm = time.time()
    for p in A:
        if p.prims[0][0] != 'bolt': continue
        claim = p.info.get('joins'); mine = [k for k in range(len(N)) if N[k].id == p.id]; res = collections.Counter(); ex = {}
        for im, m in enumerate(p.inst or [L.rotz(0)]):
            for iq, q in enumerate(p.prims):
                o, d, dia, Lb, hd = np.array(M.xf(m, q[1]))*1e3, np.array(M.xf(m, q[2], 0)), q[3]*1e3, q[4]*1e3, q[5]*1e3; hh = q[6]*1e3 if len(q) > 6 else None
                u = np.cross(d, [0, 0, 1.] if abs(d[2]) < .9 else [1., 0, 0]); u /= np.linalg.norm(u); w = np.cross(d, u); lo, hi = np.minimum(o, o+d*Lb)-hd, np.maximum(o, o+d*Lb)+hd
                near_ = [k for k in np.where(np.all(LO <= hi, 1) & np.all(HI >= lo, 1))[0] if N[k].id != p.id and p.id in parts[N[k].id].holes]; inn = {}; head = collections.Counter(); me = mine[im*len(p.prims)+iq]; who = {}
                for a_ in range(4):
                    e = math.cos(a_*math.pi/2+.4)*u+math.sin(a_*math.pi/2+.4)*w
                    for k in near_:
                        for rad, dst in ((dia/2+.55, inn), (max(dia/2+.55, (dia/2+.5+hd/2)/2) if hh is None else dia/2+.55, head)):
                            I = IntCurvesFace_ShapeIntersector(); I.Load(N[k].s.wrapped, 1e-4); P0 = o+rad*e; I.Perform(gp_Lin(gp_Pnt(*map(float, P0)), gp_Dir(*map(float, d))), -1e4, 1e4); x = sorted(set(round(I.WParameter(z+1), 4) for z in range(I.NbPnt())))
                            if dst is head:
                                if x and any(abs(z) < (.06 if hh is None else 1.2) for z in x): head[N[k].id] += 1; who[N[k].id] = k
                            else:
                                seg = sum(min(x[z+1], Lb)-max(x[z], 0) for z in range(0, len(x)-1, 2) if min(x[z+1], Lb) > max(x[z], 0))
                                if seg > .2: who[N[k].id] = k; inn.setdefault(N[k].id, []).append((seg, min(z for z in x if z > -hd/2) if any(z > -hd/2 for z in x) else 0))
                order = sorted(((np.mean([v[1] for v in vs]), pid, sum(v[0] for v in vs)/4) for pid, vs in inn.items())); hb = head.most_common(1)[0][0] if head and head.most_common(1)[0][1] >= 3 else None
                path = tuple(x[1] for x in order); grip = sum(x[2] for x in order[:-1]); eng = order[-1][2]/dia if order else 0
                k_ = (hb, path); res[k_] += 1; [S.join(me, who[x]) for x in ({hb} | {path[-1]} if hb and path else ())]; ex[k_] = (round(grip, 1), round(eng, 2))
        for (hb, path), n in res.items():
            g, e = ex[hb, path]; why = []
            if hb is None: why.append('head bears on nothing')
            if len(set(path)) < 2: why.append('joins %d part(s)' % len(set(path)))
            if len(path) > 1 and e < p.info.get('min_eng', 1.0): why.append('held by only %.2f diameters of thread' % e)
            if claim is None: why.append('no claim in the drawing of what it joins')
            elif not any((hb or '').startswith(x) and path and path[-1].startswith(y) for x, y in claim): why.append('claims %s' % claim)
            rows.append(dict(id=p.id, how_many=n, size='M%g x %g' % (q[3]*1e3, q[4]*1e3), head_bears_on=hb, runs_through=list(path), grip_mm=g, engagement_diameters=e, ok=not why, why=why)); bad += [rows[-1]] if why else []
    for i in range(len(N)):
        for j in np.where(np.all(LO[i] <= HI+1.1, 1) & np.all(LO <= HI[i]+1.1, 1))[0]:
            if j <= i or N[i].bolt or N[j].bolt: continue
            a, b = N[i], N[j]
            if (a.sec is not None or b.sec is not None) and (a.sec if a.sec is not None else a.env).distance(b.sec if b.sec is not None else b.env) > 1.1: continue
            key = tuple(sorted((a.id, b.id))); vol = float(np.prod(np.minimum(HI[i], HI[j])-np.maximum(LO[i], LO[j])+1)); C.append((9 if a.id in TABLE or b.id in TABLE else 0 if a.exact and b.exact else 1 if key in J else 2+(a.id in HEAVY)+(b.id in HEAVY), vol, i, int(j), key))
    if log: print('%d solids, %d neighbours to look at, %.0f s' % (len(N), len(C), time.time()-T), flush=True)
    fp = prints(A); live = set(); mem = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    saved = time.time(); near = {}; used = collections.Counter(); touch = collections.Counter(); wide = {}; slow = []
    for k_, _, i, j, key in sorted(C):
        if k_ == 9 and own_feet is None: own_feet = S.find(FLOOR) == S.find(next(k for k in range(len(N)) if N[k].id == 'former_main'))
        if S.find(i) == S.find(j): continue
        a, b = N[i], N[j]; ck = '%s.%d.%d %s.%d.%d' % (fp[a.id], a.i, a.j, fp[b.id], b.i, b.j); live.add(ck)
        if '-v' in sys.argv and ck not in mem: print('look', i, j, key, end=' ', flush=True)
        t = time.time(); d = mem[ck] if ck in mem else 1e9 if far(i, j) else gap(i, j, 1.1, J[key][1] if key in J else TOL); mem[ck] = float(d); t = time.time()-t
        if t > .2 and time.time()-saved > 60: saved = time.time(); json.dump(mem, open(CACHE, 'w'))      # a run cut short loses a minute, not all
        if '-v' in sys.argv: print(round(d, 3), round(t, 1), flush=True)
        if t > 5 and log: print('   slow %.0f s' % t, key, round(d, 3), flush=True)
        if t > 1: slow.append((round(t, 1), key))
        if d <= TOL: S.join(i, j); touch[key] += 1
        elif key in J and d <= J[key][1]: S.join(i, j); used[key] += 1; wide[key] = max(wide.get(key, 0), round(d, 3))
        elif d < 1.1: near.setdefault((i, j), round(d, 3))
    json.dump({k: v for k, v in mem.items() if k in live}, open(CACHE, 'w'))
    root = S.find(FLOOR); grp = {}
    for k in range(len(N)):
        if S.find(k) != root: grp.setdefault(S.find(k), []).append(k)
    fl_ = []
    for g in grp.values():
        c = collections.Counter(N[k].id for k in g); s_ = set(g); nb = sorted((d, N[a].id, N[b].id) for (a, b), d in near.items() if (a in s_) != (b in s_)); fl_.append(dict(solids=len(g), parts=dict(c), nearest=[list(x) for x in nb[:4]]))
    if own_feet is False: fl_.append(dict(solids=0, parts={'former_main': 'reaches the floor only through the table'}, nearest=[]))
    if log:
        print('joined by touch: %d pairs of parts; by a named joint: %d; %.0f s' % (len(touch), len(used), time.time()-T))
        for r in rows: print('  %-14s %3d %-9s head on %s, through %s, grip %s mm, held %s diameters %s' % (r['id'], r['how_many'], r['size'], r['head_bears_on'], ' > '.join(r['runs_through']), r['grip_mm'], r['engagement_diameters'], '' if r['ok'] else '  BAD: '+'; '.join(r['why'])))
        for f in fl_: print('FLOATS:', f)
    return dict(fingerprint=fingerprint(A, D), solids=len(N), touching_mm=TOL, magnet_stands_on_its_own_feet=own_feet, floating=fl_, fasteners=rows, fasteners_bad=len(bad), named_joints=[dict(a=a, b=b, kind=J[a, b][0], gap_mm=wide[a, b], limit_mm=J[a, b][1], how_many=n) for (a, b), n in sorted(used.items())], touching_pairs=sorted(' + '.join(k) for k in touch), seconds=round(time.time()-T))

def types_ns(**k): import types; return types.SimpleNamespace(**k)
def page_rule():
    """How the page cuts, read from the page itself: which parts stay whole (scene.js) and where the wedge lies for a setting of the slider (inside.js)."""
    src = open(os.path.join(L.ROOT, 'page/src/scene.js')).read(); ins = open(os.path.join(L.ROOT, 'page/src/inside.js')).read()
    w = re.search(r'const WHOLE=/(.+?)/;', src).group(1); assert 'if(!WHOLE.test(p.id)) this.cutMat(m)' in src, 'the page no longer cuts by its WHOLE rule: teach grounded.py the new one'
    a = set(re.findall(r'M\.setCut\(([^,()]+),cut\)', ins)); assert a == {'END-cut'}, 'the page places its cut in a new way: %s' % a
    e = re.search(r'const END=(.+?);', ins).group(1); e = re.sub(r'^D\.model\.turret_axis\?(.+):[^:]+$', r'\1', e)
    top = float(re.search(r'Cut <input type="range" min="0" max="([\d.]+)"', ins).group(1)); return (lambda p: not re.search(w, p['id'])), e, w, top

def tri_dist(P, V, F):          # points to triangles, metres
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]; ab, ac = b-a, c-a; n = np.cross(ab, ac); L2 = np.einsum('ij,ij->i', n, n); ok = L2 > 1e-24; a, b, c, ab, ac, n, L2 = [x[ok] for x in (a, b, c, ab, ac, n, L2)]; best = np.full(len(P), 9.)
    for k in range(0, len(P), 400):
        p = P[k:k+400, None]; ap = p-a; v = np.einsum('kij,ij->ki', np.cross(ap, ac), n)/L2; w = np.einsum('kij,ij->ki', np.cross(ab, ap), n)/L2
        d = np.where((v >= 0) & (w >= 0) & (v+w <= 1), np.abs(np.einsum('kij,ij->ki', ap, n))/np.sqrt(L2), 9.)
        for s0, e0 in ((a, ab), (b, c-b), (a, ac)): t = np.clip(np.einsum('kij,ij->ki', p-s0, e0)/np.einsum('ij,ij->i', e0, e0), 0, 1); d = np.minimum(d, np.linalg.norm(p-s0-t[..., None]*e0, axis=2))
        best[k:k+400] = d.min(1)
    return best

def near_dist(q, y, lim):
    if y.tree is None: y.tree = cKDTree(y.S)
    out = np.full(len(q), 9.); c = np.isfinite(y.tree.query(q, distance_upper_bound=lim+.6*y.edge)[0])          # the surface of y is never more than 0.6 of its point spacing from a point
    if c.any(): out[c] = near_tri(q[c], y, lim)
    return out
def near_tri(q, y, lim):
    k = np.all((y.box[0] <= q.max(0)+lim) & (y.box[1] >= q.min(0)-lim), 1); return tri_dist(q, y.V, y.F[k]) if k.any() else np.full(len(q), 9.)

def inside(p, y):               # a ray from p leaves the closed mesh y an odd number of times
    d = np.array([.5377, .3491, .7675]); a, b, c = y.V[y.F[:, 0]], y.V[y.F[:, 1]], y.V[y.F[:, 2]]; e1, e2 = b-a, c-a; h = np.cross(d, e2); k = np.einsum('ij,ij->i', e1, h); ok = np.abs(k) > 1e-15; f = np.where(ok, 1/np.where(ok, k, 1), 0); s = p-a
    u = f*np.einsum('ij,ij->i', s, h); q = np.cross(s, e1); v = f*(q@d); t = f*np.einsum('ij,ij->i', e2, q); return bool(np.sum(ok & (u >= 0) & (v >= 0) & (u+v <= 1) & (t > 0)) % 2)

def page(path=None, log=True):
    """The drawn model: every separate shell of every mesh and every ring is one body."""
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    T = time.time(); P = json.load(open(path or os.path.join(L.HERE, 'export/page_model.json'))); A, D = L.build(); J = declared(A, D); cutit, js2, js, top = page_rule(); B = []; see = SEE/1e3; th = np.radians(np.arange(0, 360, 7.5))
    def body(p, V=None, F=None, poly=None, inst=0, S=None, edge=0.):
        b = types_ns(id=p['id'], inst=inst, V=V, F=F, poly=poly, cut=poly is not None or cutit(p), tree=None, edge=edge)
        if poly is None:
            b.S = S; b.box = (V[F].min(1), V[F].max(1)); b.lo, b.hi = V.min(0), V.max(0)
        else: g = np.array(poly.exterior.coords); r = g[:, 0].max(); b.lo, b.hi = np.array([-r, -r, g[:, 1].min()]), np.array([r, r, g[:, 1].max()]); b.S = np.array([(q[0]*math.cos(t), q[0]*math.sin(t), q[1]) for q in g for t in th])
        B.append(b)
    for p in P['parts']:
        if 'mesh' in p:
            m = p['mesh']; V0 = np.frombuffer(base64.b64decode(m['pos']), '<i2').reshape(-1, 3)*m['scale']+np.array(m['offset']); F0 = np.frombuffer(base64.b64decode(m['idx']), '<u2' if m['idx_type'] == 'u16' else '<u4').reshape(-1, 3).astype(int)
            n, lab = connected_components(coo_matrix((np.ones(2*len(F0)), (np.r_[F0[:, 0], F0[:, 1]], np.r_[F0[:, 1], F0[:, 2]])), shape=(len(V0),)*2), directed=False)
            sh = []
            for k in range(n): ix = np.where(lab == k)[0]; f = np.searchsorted(ix, F0[lab[F0[:, 0]] == k]); v = V0[ix]; e_ = max(.003, min(.015, (v.max(0)-v.min(0)).max()/8)); sh.append((v, f, sample(v, f, e_), e_))
            for i, M_ in enumerate(p.get('instances') or [L.rotz(0)]):
                R = np.array(M_).reshape(4, 4).T; mv = lambda q: q@R[:3, :3].T+R[:3, 3]
                for v, f, q, e_ in sh: body(p, mv(v), f, inst=i, S=mv(q), edge=e_)
        else:
            for g in p.get('revolves') or [p['revolve']]: body(p, poly=Polygon(g).buffer(0))
    for p in P['external_parts']:                                  # coils and gradient windings, drawn by the page from the same numbers
        for q in next(a for a in A if a.id == p['id']).prims: body(p, poly=Polygon(q[1]))
    n = len(B); LO, HI = np.array([b.lo for b in B]), np.array([b.hi for b in B]); C = []; fl = P['floor_y']
    ground = [k for k in range(n) if B[k].lo[1] <= fl+see]
    near0 = np.hypot(np.maximum(np.maximum(LO[:, 0], -HI[:, 0]), 0), np.maximum(np.maximum(LO[:, 1], -HI[:, 1]), 0)); far0 = np.hypot(np.maximum(-LO[:, 0], HI[:, 0]), np.maximum(-LO[:, 1], HI[:, 1])); Q = np.array([b.poly if b.poly is not None else box(near0[k], b.lo[2], far0[k], b.hi[2]) for k, b in enumerate(B)], object)
    for i in range(n):
        for j in np.where(np.all(LO[i] <= HI+.006, 1) & np.all(LO <= HI[i]+.006, 1) & (np.arange(n) > i) & (distance(Q[i], Q) < .006))[0]:
            a, b = B[i], B[int(j)]; key = tuple(sorted((a.id, b.id))); lim = max(see, J[key][1]/1e3+.001) if key in J else see
            if a.poly is not None and b.poly is not None:
                if a.poly.distance(b.poly) <= lim: r_ = a.poly.buffer(lim).intersection(b.poly).centroid; C.append((i, int(j), np.c_[r_.x*np.cos(th), r_.x*np.sin(th), 0*th+r_.y]))
                continue
            hit = []
            for x, y in ((a, b), (b, a)):
                if x.poly is not None: continue
                q = x.S[np.all((x.S >= y.lo-lim) & (x.S <= y.hi+lim), 1)]
                if not len(q): continue
                if y.poly is not None: hit.append(q[distance(y.poly, points(np.hypot(q[:, 0], q[:, 1]), q[:, 2])) <= lim]); continue
                g = q[::max(1, len(q)//150)]; g = g[near_dist(g, y, lim) <= lim]; hit.append(g if len(g) else q[near_dist(q, y, lim) <= lim])   # a few points first, all of them if none touches
            hit = np.vstack(hit) if hit else np.zeros((0, 3))
            for x, y in ((a, b), (b, a)) if not len(hit) else ():                 # one shut inside the other, as the shim steel in its drawer (the page draws no pockets)
                if x.poly is None and y.poly is None and np.all(x.lo > y.lo) and np.all(x.hi < y.hi) and inside(x.V.mean(0), y): hit = x.S
            if len(hit): C.append((i, int(j), hit))
    if log: print('page model: %d bodies, %d contacts, %.0f s' % (n, len(C), time.time()-T), flush=True)
    def left(b, q, a0, w, m=0.):   # which points of q are still drawn
        if not w or not b.cut: return np.ones(len(q), bool)
        t = np.mod(np.arctan2(q[:, 1], q[:, 0])-a0+m, 2*math.pi); return t >= w+2*m
    out = []; end = eval(js2.replace('D.model.turret_axis', 'P["turret_axis"]').replace('Math.', 'math.'), dict(P=P, math=math))
    for w in sorted({round(x*.2, 2) for x in range(int(top/.2)+1)} | {1.9, top}):
        a0 = end-w if w else 0.; S = Sets(n+1); [S.join(k, n) for k in ground]
        for i, j, q in C:
            if S.find(i) != S.find(j) and (left(B[i], q, a0, w) & left(B[j], q, a0, w)).any(): S.join(i, j)
        lost = collections.Counter(); why = {}
        for k, b in enumerate(B):
            if S.find(k) != S.find(n) and left(b, b.S, a0, w, .006).any(): lost[b.id] += 1
        out.append(dict(cut=w, from_deg=round(math.degrees(a0), 1), to_deg=round(math.degrees(a0+w), 1), floating=dict(lost)))
        if log and lost: print('  cut %.1f (%.0f to %.0f degrees): FLOATS %s' % (w, math.degrees(a0), math.degrees(a0+w), dict(lost)))
    if log and not any(o['floating'] for o in out): print('  nothing floats, whole or at any of %d settings of the cut' % len(out))
    return dict(bodies=n, contacts=len(C), seen_as_touching_mm=SEE, parts_the_page_never_cuts=js, end_of_the_cut_in_the_page=js2, settings=out, seconds=round(time.time()-T))

if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'full'; R = json.load(open(OUT)) if os.path.exists(OUT) else {}
    if mode == 'full': R['machine'] = solids()
    bad = 0
    if mode != 'page':
        A, D = L.build(); m = R.get('machine', {})
        if m.get('fingerprint') != fingerprint(A, D): print('grounded: the machine has changed since the last full run: python cad/grounded.py'); sys.exit(2)
        bad = len(m['floating'])+m['fasteners_bad']; print('machine: %d solids, %d floating groups, %d kinds of fastener with a fault' % (m['solids'], len(m['floating']), m['fasteners_bad']))
    R['page'] = page(log=mode != 'quick'); bad += sum(bool(o['floating']) for o in R['page']['settings'])
    if mode != 'quick': json.dump(R, open(OUT, 'w'), indent=1)
    print('grounded: %s' % ('everything has a path to the floor' if not bad else '%d FAULTS' % bad)); sys.exit(bool(bad))
