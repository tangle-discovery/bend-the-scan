"""The builders' kit: closed solids only (manifold kernel). Millimetres, degrees. Everything returns a Manifold; + joins, - cuts, ^ intersects."""
import math, os, numpy as np, manifold3d as m3
from manifold3d import Manifold, CrossSection, Mesh
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import layout as L
pol = L.pol; HERE = os.path.dirname(os.path.abspath(__file__))
def nseg(r, sag=.12): return int(max(12, min(240, 4*math.ceil(math.pi/math.acos(max(-1, 1-sag/max(r, .2)))/4))))
# ---- shapes about the z axis
def rev(poly, n=None, a=360.):
    """turned part: closed outline [(r, z), ...] round the z axis (the bore axis, or the part's own)"""
    p = np.asarray(poly, float); q = 0.5*np.sum(p[:, 0]*np.roll(p[:, 1], -1)-np.roll(p[:, 0], -1)*p[:, 1]); p = p if q > 0 else p[::-1]
    return CrossSection([p]).revolve(n or nseg(p[:, 0].max()), a)
def ring(ri, ro, z0, z1, n=None): return rev([(ri, z0), (ro, z0), (ro, z1), (ri, z1)], n)
def arc(ri, ro, z0, z1, a0, a1, n=None): s = rev([(ri, z0), (ro, z0), (ro, z1), (ri, z1)], n or nseg(ro), a1-a0); return s.rotate((0, 0, a0))
def cyl(r, z0, z1, ri=0, n=None): c = Manifold.cylinder(z1-z0, r, r, n or nseg(r)).translate((0, 0, z0)); return c if ri <= 0 else c-Manifold.cylinder(z1-z0+2, ri, ri, n or nseg(ri)).translate((0, 0, z0-1))
def cone(r0, r1, z0, z1, n=None): return Manifold.cylinder(z1-z0, r0, r1, n or nseg(max(r0, r1))).translate((0, 0, z0))
def ball(r, n=24): return Manifold.sphere(r, n)
def box(sx, sy, sz, c=(0, 0, 0), r=0):
    """block, centre c; r rounds the four edges along z"""
    if r <= 0: return Manifold.cube((sx, sy, sz), True).translate(c)
    return CrossSection.square((sx-2*r, sy-2*r), True).offset(r, m3.JoinType.Round, 2, 24).extrude(sz).translate((c[0], c[1], c[2]-sz/2))
def plate(outline, t, holes=(), z0=0, r=0):
    """flat plate from an outline [(x, y), ...]; holes = [(x, y, radius), ...]; r rounds corners"""
    p = np.asarray(outline, float); q = 0.5*np.sum(p[:, 0]*np.roll(p[:, 1], -1)-np.roll(p[:, 0], -1)*p[:, 1]); c = CrossSection([p if q > 0 else p[::-1]])
    if r: c = c.offset(-r, m3.JoinType.Miter, 2, 24).offset(r, m3.JoinType.Round, 2, 24)
    for x, y, h in holes: c = c-CrossSection.circle(h, nseg(h)).translate((x, y))
    return c.extrude(t).translate((0, 0, z0))
def ngon(n, across, z0, z1): r = across/2/math.cos(math.pi/n); return Manifold.cylinder(z1-z0, r, r, n).translate((0, 0, z0))
def chamfer_cyl(r, z0, z1, c=1., ri=0): return rev([(ri, z0), (r-c, z0), (r, z0+c), (r, z1-c), (r-c, z1), (ri, z1)])
# ---- sweeps: pipes, wires, hoses, welds
def smooth_path(pts, bend=0., step=6.):
    """polyline with rounded corners: bend = radius of every corner"""
    P = [np.asarray(p, float) for p in pts]; out = [P[0]]
    for a, b, c in zip(P, P[1:], P[2:]):
        u, v = (a-b)/np.linalg.norm(a-b), (c-b)/np.linalg.norm(c-b); ang = math.acos(max(-1, min(1, float(u@v)))); 
        if bend <= 0 or ang > math.pi-.02: out.append(b); continue
        t = min(bend/math.tan(ang/2), .49*np.linalg.norm(a-b), .49*np.linalg.norm(c-b)); R = t*math.tan(ang/2); w = (u+v)/np.linalg.norm(u+v); o = b+w*R/math.sin(ang/2); s, e = b+u*t-o, b+v*t-o; f = math.pi-ang; n = max(4, int(f/math.radians(step)))
        out += [o+(math.sin((1-k/n)*f)*s+math.sin(k/n*f)*e)/math.sin(f) for k in range(n+1)]
    out.append(P[-1]); q = [out[0]]
    for p in out[1:]:
        if np.linalg.norm(p-q[-1]) > 1e-4: q.append(p)
    return np.array(q)
def sweep(path, prof, closed=False, scale=None, up=None, twist=0.):
    """profile [(u, v), ...] along a path (n,3). scale: one factor per path point. closed: joins end to start. up: keeps v towards this direction (or 'axis' = away from the z axis)"""
    P = np.asarray(path, float); n = len(P); prof = np.asarray(prof, float); q = 0.5*np.sum(prof[:, 0]*np.roll(prof[:, 1], -1)-np.roll(prof[:, 0], -1)*prof[:, 1]); prof = prof if q > 0 else prof[::-1]; k = len(prof)
    T = (np.roll(P, -1, 0)-np.roll(P, 1, 0)) if closed else np.gradient(P, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]+1e-12
    N = np.zeros_like(P); h = np.eye(3)[np.argmin(abs(T[0]))]; N[0] = h-T[0]*(h@T[0]); N[0] /= np.linalg.norm(N[0])
    if up is None:
        for i in range(1, n): v = N[i-1]-T[i]*(N[i-1]@T[i]); N[i] = v/np.linalg.norm(v)
        if closed:
            v = N[-1]-T[0]*(N[-1]@T[0]); v /= np.linalg.norm(v); g = math.atan2(np.cross(v, N[0])@T[0], v@N[0]); B = np.cross(T, N); f = np.arange(n)/n*g; N = N*np.cos(f)[:, None]+B*np.sin(f)[:, None]
        U, V = N, np.cross(T, N)
    else:
        W = np.c_[P[:, :2], np.zeros(n)] if isinstance(up, str) else np.tile(np.asarray(up, float), (n, 1)); V = W-T*np.sum(W*T, 1)[:, None]; V /= np.linalg.norm(V, axis=1)[:, None]; U = np.cross(V, T)
    if twist: f = np.linspace(0, math.radians(twist), n); U, V = U*np.cos(f)[:, None]+V*np.sin(f)[:, None], V*np.cos(f)[:, None]-U*np.sin(f)[:, None]
    s = np.ones(n) if scale is None else np.asarray(scale, float)
    X = (P[:, None]+s[:, None, None]*(prof[None, :, 0, None]*U[:, None]+prof[None, :, 1, None]*V[:, None])).reshape(-1, 3); F = []
    m = n if closed else n-1; i = np.arange(m)[:, None]; j = np.arange(k)[None]; a = i*k+j; b = i*k+(j+1) % k; c = ((i+1) % n)*k+(j+1) % k; d = ((i+1) % n)*k+j; F = np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3), np.stack([a, c, d], -1).reshape(-1, 3)])
    if not closed: t = np.array(m3.triangulate([prof])); F = np.concatenate([F, t[:, ::-1], t+(n-1)*k])
    M = Manifold(Mesh(X.astype('f4'), F.astype('u4')))
    if M.status() != m3.Error.NoError: raise ValueError('sweep is not closed: %s' % M.status())
    return M if M.volume() > 0 else Manifold(Mesh(X.astype('f4'), F[:, ::-1].astype('u4')))
def circ(r, n=16): t = np.arange(n)*2*math.pi/n; return np.c_[r*np.cos(t), r*np.sin(t)]
def pipe(pts, r, ri=0, bend=0., n=None):
    """round bar or pipe along points with bends of radius `bend`"""
    P = smooth_path(pts, bend); n = n or max(10, min(48, nseg(r))); s = sweep(P, circ(r, n))
    if ri > 0: a, b = P[0]-P[1], P[-1]-P[-2]; s = s-sweep(np.vstack([P[0]+a/np.linalg.norm(a), P, P[-1]+b/np.linalg.norm(b)]), circ(ri, n))
    return s
def hose(pts, r, bend=60., pitch=0., depth=.12, n=14):
    """hose; pitch > 0 gives corrugation of that pitch"""
    P = smooth_path(pts, bend, 4.)
    if pitch: d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; m = max(8, int(d[-1]/pitch*4)); u = np.linspace(0, d[-1], m+1); P = np.c_[[np.interp(u, d, P[:, i]) for i in range(3)]].T; return sweep(P, circ(r, n), scale=1-depth*.5*(1-np.cos(2*math.pi*u/pitch)))
    return sweep(P, circ(r, n))
def spline(pts, n=60):
    """soft curve through points, for cables that hang"""
    from scipy.interpolate import CubicSpline; p = np.asarray(pts, float); t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; return CubicSpline(t, p)(np.linspace(0, t[-1], n))
def cable(pts, r, n=60, k=10): return sweep(spline(pts, n), circ(r, k))
def helix(r, pitch, turns, wr, n=40, k=8, z0=0): t = np.linspace(0, turns*2*math.pi, int(turns*n)+1); return sweep(np.c_[r*np.cos(t), r*np.sin(t), z0+pitch*t/2/math.pi], circ(wr, k))
def weld(pts, w=7., closed=False, ripple=3., bend=0.):
    """weld bead: flat oval with ripples along points"""
    P = np.asarray(pts, float) if closed else smooth_path(pts, bend); Q = np.vstack([P, P[:1]]) if closed else P; d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]; m = max(12, min(1400, int(d[-1]/ripple*2))); u = np.linspace(0, d[-1], m+1); X = np.c_[[np.interp(u, d, Q[:, i]) for i in range(3)]].T; X = X[:-1] if closed else X
    t = np.arange(8)*math.pi/4; return sweep(X, np.c_[w/2*np.cos(t), w/2.6*np.sin(t)], closed, scale=1+.10*(np.arange(len(X)) % 2))
def weld_ring(r, z, w=7., ripple=3.5): n = min(720, max(60, int(2*math.pi*r/ripple))); t = np.arange(n)*2*math.pi/n; return weld(np.c_[r*np.cos(t), r*np.sin(t), np.full(n, float(z))], w, True, ripple)
def bellows(ri, ro, z0, z1, waves, t=.6): z = np.linspace(z0, z1, waves*8+1); q = (ri+ro)/2-(ro-ri)/2*np.cos((z-z0)/(z1-z0)*2*math.pi*waves); return rev(list(zip(q, z))+list(zip(q[::-1]+t, z[::-1])))
def spring(r, wr, z0, z1, turns): return helix(r, (z1-z0-2*wr)/turns, turns, wr, z0=z0+wr)
# ---- hardware. seat at z = 0, head towards +z, shank towards -z
def bolt(d, l, head='hex'):
    """hex, socket, button, csk. threads as rings on the last third"""
    s = cyl(d/2, -l, .01, n=16)
    if head == 'hex': return s+(ngon(6, 1.6*d, 0, .65*d) ^ cone(1.02*d, .80*d, 0, .72*d, 24))
    if head == 'socket': return s+(rev([(0, 0), (.75*d, 0), (.75*d, .92*d), (.68*d, d), (0, d)], 24)-ngon(6, .84*d, .45*d, 1.1*d))
    if head == 'button': return s+(rev([(0, 0), (.9*d, 0), (.8*d, .3*d), (.5*d, .5*d), (0, .55*d)], 20)-ngon(6, .6*d, .2*d, d))
    if head == 'csk': return s+(cone(d/2, d, -.5*d, 0, 20)-ngon(6, .62*d, -.35*d, 1))
def nut(d, h=None): h = h or .82*d; return (ngon(6, 1.6*d, 0, h) ^ rev([(0, 0), (.80*d, 0), (.95*d, .12*d), (.95*d, h-.12*d), (.80*d, h), (0, h)], 24))-cyl(d/2, -1, h+1, n=16)
def washer(d, t=None, o=None): return cyl(o or 1.05*d, 0, t or .16*d, d/2+.2, n=24)
def stud(d, z0, z1, p=None):
    """threaded bar: rings, not a helix"""
    p = p or max(1., .15*d); n = min(60, max(2, int((z1-z0)/p))); p = (z1-z0)/n; q = [(0, z0)]
    for i in range(n): q += [(.43*d, z0+i*p), (.5*d, z0+(i+.5)*p)]
    return rev(q+[(.43*d, z1), (0, z1)], 14)
def flange(ri, ro, t, n=0, pcd=0, hole=0, z0=0, a0=0): f = ring(ri, ro, z0, z0+t); return f if not n else f-union([cyl(hole/2, z0-1, z0+t+1, n=14).translate(pol(pcd/2, a0+360*i/n)) for i in range(n)])
def clamp(r, w=14, t=3., ear=16):
    """pipe clamp, pipe along z through the origin, ears along +-x, foot plane at y = -r-t"""
    return (cyl(r+t, -w/2, w/2)+box(2*(r+t+ear), t*2, w)+box(2*(r+t), r+t, w, (0, -(r+t)/2, 0)))-cyl(r, -w, w)
def tie(r, w=3.6): return ring(r, r+1.3, -w/2, w/2, 24)+box(5, 6, w+1.4, (0, r+3, 0))
def rivet(d): return rev([(0, -1.5*d), (d/2, -1.5*d), (d/2, 0), (d, 0), (.9*d, .3*d), (.5*d, .5*d), (0, .55*d)], 14)
def data_plate(w, h, t=1.): return plate([(-w/2, -h/2), (w/2, -h/2), (w/2, h/2), (-w/2, h/2)], t, [(x*(w/2-4), y*(h/2-4), 1.6) for x in (-1, 1) for y in (-1, 1)], r=2.5)
def union(s): s = [x for x in s if x is not None]; return Manifold.batch_boolean(s, m3.OpType.Add) if len(s) > 1 else s[0]
def warp(s, f, edge=8.): """bend a solid: f maps (n,3) to (n,3)"""; return s.refine_to_length(edge).warp_batch(lambda v: np.asarray(f(np.asarray(v)), dtype='f8'))
def wrap(s, r, edge=8.):
    """lay a flat part on a cylinder of radius r about z: x becomes the way round, y becomes z, z becomes outwards"""
    return warp(s, lambda v: np.c_[(r+v[:, 2])*np.cos(v[:, 0]/r), (r+v[:, 2])*np.sin(v[:, 0]/r), v[:, 1]], edge)
# ---- placing
def at(x=0, y=0, z=0, rx=0, ry=0, rz=0):
    c, s = [math.cos(math.radians(q)) for q in (rx, ry, rz)], [math.sin(math.radians(q)) for q in (rx, ry, rz)]; X = np.array([[1, 0, 0], [0, c[0], -s[0]], [0, s[0], c[0]]]); Y = np.array([[c[1], 0, s[1]], [0, 1, 0], [-s[1], 0, c[1]]]); Z = np.array([[c[2], -s[2], 0], [s[2], c[2], 0], [0, 0, 1]]); M = np.eye(4); M[:3, :3] = Z@Y@X; M[:3, 3] = x, y, z; return M
def frame(o, z, x=None):
    """placement with the part's own z along direction z (and its x near direction x), origin at o"""
    z = np.asarray(z, float); z = z/np.linalg.norm(z); h = np.asarray(x, float) if x is not None else np.eye(3)[np.argmin(abs(z))]; h = h-z*(h@z); h /= np.linalg.norm(h); M = np.eye(4); M[:3, 0] = h; M[:3, 1] = np.cross(z, h); M[:3, 2] = z; M[:3, 3] = o; return M
def around(n, r, z=0, a0=0, face='z', step=None):
    """n places on a circle about the bore axis. face: 'z' or '-z' (heads along the bore), 'out', 'in' (heads away from or towards the axis). The part's x runs round the circle"""
    R = []
    for i in range(n): a = a0+i*(step or 360/n); e = np.array(pol(1, a)); t = np.array([-e[1], e[0], 0]); d = {'z': (0, 0, 1), '-z': (0, 0, -1), 'out': e, 'in': -e}[face]; R.append(frame(np.array(pol(r, a, z)), d, t))
    return R
def mul(A, Bs): return [A@B for B in (Bs if isinstance(Bs, list) else [Bs])]
def put(s, M): return s.transform(np.asarray(M)[:3])
_old = None
def old(id_):
    """a part of the earlier model as one solid in its place, holes and all (names in dense/OLD.txt); for shapes that were hard to draw"""
    global _old
    if _old is None: _old = np.load(HERE+'/old.npz')
    return Manifold(Mesh(_old[id_+'|V'], _old[id_+'|F'].astype('u4')))
# ---- a subsystem: a list of parts
class Sub:
    def __init__(s, name, cut='none'): s.name, s.cut, s.parts, s.fits = name, cut, [], []
    def add(s, id_, solid, mat, at=None, name='', why='', cut=None):
        """id_: short name, one per kind. at: one 4x4 placement or a list. cut: layer name from layout.CUT, 'none' for never cut, or (a, b) degrees"""
        if mat not in L.MATS: raise ValueError('%s: material %s is not in layout.MATS' % (id_, mat))
        if any(p['id'] == id_ for p in s.parts): raise ValueError('two parts are called '+id_)
        if solid.is_empty() or solid.status() != m3.Error.NoError or solid.volume() <= 0: raise ValueError(id_+': empty or not closed')
        T = [np.eye(4)] if at is None else [at] if isinstance(at, np.ndarray) and at.ndim == 2 else list(at)
        s.parts.append(dict(id=id_, solid=solid, mat=mat, T=np.array(T, 'f8'), name=name or id_.replace('_', ' '), why=why, cut=cut or s.cut)); return solid
    def fit(s, a, b): """these two are meant to go into each other (press fit, cast in, potted)"""; s.fits.append((a, b))
