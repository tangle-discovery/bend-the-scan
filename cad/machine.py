"""Whole scanner as build123d solids, from layout.py. Run: python machine.py  -> export/mri.step, export/windings.step, export/mri.glb, export/mass.json"""
import json, math, os, sys, time
import layout as L
from build123d import (Vector, Plane, Location, Solid, Compound, Wire, Face, Edge, Polyline, Axis, Color, Cylinder, Box as B3Box, Pos, RegularPolygon,
                       extrude, revolve, make_face, Circle, export_step, export_gltf, Unit, Shape)
from OCP.gp import gp_Trsf
MM = 1000.0
v3 = lambda p: Vector(*[MM*float(x) for x in p])

def pl(o, z, x=None): return Plane(origin=v3(o), z_dir=Vector(*z), x_dir=Vector(*x) if x else None)
def solid(pr):
    k = pr[0]
    if k == 'rev':
        w = Wire.make_polygon([Vector(MM*r, 0, MM*z) for r, z in pr[1]], close=True)
        return revolve(Face(w), Axis.Z, 360).solid()
    if k == 'tube':
        _, p0, p1, r, ri = pr; h = math.dist(p0, p1); d = tuple((b-a)/h for a, b in zip(p0, p1)); P = pl(p0, d)
        s = Solid.make_cylinder(MM*r, MM*h, P)
        return s if ri <= 0 else (s - Solid.make_cylinder(MM*ri, MM*h, P)).solid()
    if k == 'bolt':
        _, p, d, dia, Lb, h = pr[:6]; back = lambda e: pl([x-y*e for x, y in zip(p, d)], d)
        if len(pr) > 6: ck = pr[6]; b = Solid.make_cone(MM*h/2, MM*dia/2, MM*ck, back(ck)); return (Solid.make_cylinder(MM*dia/2, MM*Lb, pl(p, d)).fuse(b) - extrude(back(ck) * RegularPolygon(MM*dia*.34, 6), MM*ck*.6)).solid()
        a = Solid.make_cylinder(MM*dia/2, MM*Lb, pl(p, d)); b = Solid.make_cylinder(MM*h/2, MM*dia, pl([x-y*dia for x, y in zip(p, d)], d))
        hx = extrude(pl([x-y*dia for x, y in zip(p, d)], d) * RegularPolygon(MM*dia*.42, 6), MM*dia*.6)
        return (a.fuse(b) - hx).solid()
    if k == 'lathe':
        _, p0, d, prof = pr; ax = pl(p0, d); q = [v for i, v in enumerate(prof) if i == 0 or math.dist(v, prof[i-1]) > 1e-7]
        w = Wire.make_polygon([ax.origin + ax.x_dir*(MM*r) + ax.z_dir*(MM*h) for r, h in q], close=True)
        return revolve(Face(w), Axis(ax.origin, ax.z_dir), 360).solid()
    if k == 'elbow':
        _, p0, d0, d1, R, r, ri = pr; c = [MM*(a+R*b) for a, b in zip(p0, d1)]; q = pl(p0, d0); q = Plane(q.origin, x_dir=q.x_dir*-1, z_dir=q.z_dir); f = Solid.make_cylinder(MM*r, 1, q).faces().sort_by(lambda f: (f.center()-q.origin).length)[0]        # seam on this side: with it on the other, the nozzle of the vent header comes out as an invalid solid
        ax = Vector(*d1).cross(Vector(*d0))*-1; s = revolve(f, Axis(Vector(*c), ax), 90).solid()
        return s if ri <= 0 else (s - solid(('elbow', p0, d0, d1, R, ri, 0.))).solid()
    if k == 'skin':
        _, g, th = pr; rad = lambda q, t: Vector(MM*q[0]*(1-t/math.hypot(q[0], q[1])), MM*q[1]*(1-t/math.hypot(q[0], q[1])), MM*q[2])
        from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid; from OCP.TopoDS import TopoDS; from OCP.BRepLib import BRepLib
        from OCP.Geom import Geom_BSplineSurface; from OCP.collections import Array2_gp_Pnt, Array1_double, Array1_int; from OCP.gp import gp_Pnt; from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        import numpy as np; from scipy.interpolate import make_interp_spline
        near = lambda E, x: min(E, key=lambda e: (e.center()-x.center()).length); lim = [math.hypot(q[0], q[1])*MM for row in g for q in row]
        def through(t):                # cubic spline through every grid point, evenly spaced parameter. The library's own fit spaces it by chord length and wandered by 4 to 15 mm (once 125 m), always as a "valid" solid
            Q = np.array([[tuple(rad(q, t)) for q in row] for row in g]); u = make_interp_spline(np.arange(Q.shape[0]), Q, k=3, axis=0); v_ = make_interp_spline(np.arange(Q.shape[1]), np.swapaxes(u.c, 0, 1), k=3, axis=0); c = np.swapaxes(v_.c, 0, 1)
            a = Array2_gp_Pnt(1, c.shape[0], 1, c.shape[1]); [a.SetValue(i+1, j+1, gp_Pnt(*map(float, c[i, j]))) for i in range(c.shape[0]) for j in range(c.shape[1])]; kn = []
            for w in (u.t, v_.t):
                x, n = np.unique(w, return_counts=True); K, N = Array1_double(1, len(x)), Array1_int(1, len(x)); [(K.SetValue(i+1, float(x[i])), N.SetValue(i+1, int(n[i]))) for i in range(len(x))]; kn += [K, N]
            f = Face(BRepBuilderAPI_MakeFace(Geom_BSplineSurface(a, kn[0], kn[2], kn[1], kn[3], 3, 3), 1e-3).Face()); r = [math.hypot(v.X, v.Y) for v in f.tessellate(1, .2)[0]]
            if min(r) < min(lim)-MM*t-3 or max(r) > max(lim)-MM*t+3: raise ValueError('moulded cover: surface leaves its design points (radius %.0f to %.0f mm, wanted %.0f to %.0f)' % (min(r), max(r), min(lim)-MM*t, max(lim)-MM*t))
            return f
        a, b = through(0), through(th)
        sew = BRepBuilderAPI_Sewing(.2)
        for f in [a, b]+[Face.make_surface_from_curves(x, near(b.edges(), x)) for x in a.edges()]: sew.Add(f.wrapped)
        sew.Perform(); q = BRepBuilderAPI_MakeSolid(TopoDS.Shell(sew.SewedShape())).Solid(); BRepLib.OrientClosedSolid_s(q); return Solid(q)
    if k == 'box':
        _, c, s, a = pr; r = math.radians(a); b = Solid.make_box(MM*s[0], MM*s[1], MM*s[2]).translate(Vector(*[-MM*x/2 for x in s]))
        return b.rotate(Axis.Z, a).translate(v3(c))
    if k == 'bar':
        _, p0, p1, w, t, up = pr; h = math.dist(p0, p1); d = Vector(*[(b-a)/h for a, b in zip(p0, p1)]); u = Vector(*up); u = (u - d*(u.dot(d))).normalized(); n = d.cross(u)
        P = Plane(origin=v3(p0) - u*(MM*w/2) - n*(MM*t/2), x_dir=u, z_dir=u.cross(n)); q = Solid.make_box(MM*w, MM*t, MM*h, P)
        return q
    if k == 'arc':
        _, r1, r2, z1, z2, a1, a2 = pr
        w = Wire.make_polygon([Vector(MM*r, 0, MM*z) for r, z in ((r1, z1), (r2, z1), (r2, z2), (r1, z2))], close=True)
        return revolve(Face(w), Axis.Z, a2-a1).solid().rotate(Axis.Z, a1)
    raise ValueError(k)

def loc(M):
    t = gp_Trsf(); t.SetValues(M[0], M[4], M[8], MM*M[12], M[1], M[5], M[9], MM*M[13], M[2], M[6], M[10], MM*M[14])
    return Location(t)
def xf(M, p, w=1): return tuple(M[i]*p[0]+M[4+i]*p[1]+M[8+i]*p[2]+w*M[12+i] for i in range(3))

def base_solids(p, parts, local_inst=None):
    """Solids of one instance, holes cut. Bolt holes: every bolt in p.holes that touches is cut with 1 mm clearance."""
    S = [solid(q) for q in p.prims]
    if len(S) > 1 and p.prims[0][0] not in ('rev', 'bolt') and not (p.prims[0][0] == 'arc'):
        f = S[0].fuse(*S[1:]); S = list(f.solids())
    tools = [solid(q) for q in p.cuts]
    for h in p.holes:
        b = parts[h]
        for M in (b.inst or [L.rotz(0)]):
            for q in b.prims:
                _, o, d, dia, Lb, hd = q[:6]; o, d = xf(M, o), xf(M, d, 0)
                if p.inst and p.inst[0][10] < 0: o, d = (-o[0], o[1], -o[2]), (-d[0], d[1], -d[2])   # into the flipped part's own frame
                back = tuple(x-1.05*dia*y for x, y in zip(o, d)); end = tuple(x+(Lb+.002)*y for x, y in zip(o, d))
                tools.append(solid(('tube', o, end, dia/2+.0005, 0))); (tools.append(solid(('tube', back, o, hd/2+.0004, 0))) if len(q) < 7 else tools.append(Solid.make_cone(MM*(hd/2+(hd-dia)/2/q[6]*.001), MM*dia/2, MM*(q[6]+.001), pl([x-y*(q[6]+.001) for x, y in zip(o, d)], d))))
    if tools:
        out = []
        for s in S:
            bb = s.bounding_box(); T = [t for t in tools if all(getattr(t.bounding_box().min, a) <= getattr(bb.max, a)+.01 and getattr(t.bounding_box().max, a) >= getattr(bb.min, a)-.01 for a in 'XYZ')]
            r = s.cut(*T) if T else s; out += list(r.solids())
        S = out
    return S

WIDTH = {('X', 'primary'): .0055, ('Y', 'primary'): .0055, ('Z', 'primary'): .007, ('X', 'shield'): .008, ('Y', 'shield'): .008, ('Z', 'shield'): .007}   # strip widths; 1.3 mm or more left between turns
def strip_edges(path, w, dmin):
    """Edges of a strip of width w along a closed path on a cylinder, offset in the unrolled plane. Returns r, left (theta,z), right."""
    import numpy as np
    P = np.array(path); r = float(np.hypot(P[:, 0], P[:, 1]).mean()); th = np.unwrap(np.arctan2(P[:, 1], P[:, 0])); q = np.c_[r*th, P[:, 2]]
    full = abs(th[-1]-th[0]) > 4.5; wrap = np.zeros(2)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; n_ = max(24, int(s[-1]/dmin)); u = np.arange(n_)*s[-1]/n_; q = np.c_[np.interp(u, s, q[:, 0]), np.interp(u, s, q[:, 1])]
    if not full: q = (np.roll(q, 1, 0)+2*q+np.roll(q, -1, 0))/4       # takes out sampling kinks, moves the line by well under a millimetre
    th = q[:, 0]/r
    nx, pv = np.vstack([q[1:], q[:1]+wrap]), np.vstack([q[-1:]-wrap, q[:-1]])
    t = nx-pv; t /= np.linalg.norm(t, axis=1)[:, None]; n = np.c_[-t[:, 1], t[:, 0]]
    return r, (q+n*w/2)/[r, 1], (q-n*w/2)/[r, 1], full

def ribbon(path, w, t, dmin=.022):
    """One closed turn as a solid copper strip: four ruled B-spline faces between periodic edge curves, sewn."""
    from OCP.collections import HArray1_gp_Pnt, HArray1_double; from OCP.gp import gp_Pnt; from OCP.GeomAPI import GeomAPI_Interpolate; from OCP.GeomFill import GeomFill
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid; from OCP.TopoDS import TopoDS
    r, a, b, full = strip_edges(path, w, dmin)
    if full: z = float((a[:, 1]+b[:, 1]).mean()/2); q = [L.Ring(r-t/2, r+t/2, z-w/2, z+w/2)]; return solid(q[0]).cut(revolve(Face(Wire.make_circle(2.0, Plane(origin=(MM*r, 0, MM*z), z_dir=(0, 1, 0)))), Axis.Z, 360).solid()).solid()
    n = len(a); cv = []
    for rr, e in ((r-t/2, a), (r+t/2, a), (r+t/2, b), (r-t/2, b)):
        H = HArray1_gp_Pnt(1, n); K = HArray1_double(1, n+1)
        for i in range(n): H.SetValue(i+1, gp_Pnt(MM*rr*math.cos(e[i, 0]), MM*rr*math.sin(e[i, 0]), MM*e[i, 1]))
        for i in range(n+1): K.SetValue(i+1, float(i))
        I = GeomAPI_Interpolate(H, K, True, 1e-6); I.Perform(); cv.append(I.Curve())
    sew = BRepBuilderAPI_Sewing(1e-3)
    for i in range(4): sew.Add(BRepBuilderAPI_MakeFace(GeomFill.Surface_s(cv[i], cv[(i+1) % 4]), 1e-6).Face())
    sew.Perform(); sh = sew.SewedShape(); sh = TopoDS.Shell(sh) if sh.ShapeType().name.endswith('SHELL') else None
    s = Solid(BRepBuilderAPI_MakeSolid(sh).Solid())
    if s.volume < 0: s = Solid(s.wrapped.Reversed())
    return s

def windings():
    J = json.load(open(os.path.join(L.ROOT, 'analysis/gradient/patterns.json'))); out = {}
    for ax in 'XYZ':
        for ly in ('primary', 'shield'): out[ax, ly] = [ribbon(p, WIDTH[ax, ly], .007 if ax == 'Z' else .004) for p in J[ax][ly]]
    return out

def build(P=None, stack=None, only=None, log=True):
    A, D = L.build(P, stack); parts = {p.id: p for p in A}; out = {}
    for p in A:
        if only and p.id not in only: continue
        t = time.time(); S = base_solids(p, parts)
        if not S: raise RuntimeError('no solid for ' + p.id)
        for s in S:
            if not s.is_valid: print('INVALID', p.id)
        out[p.id] = S
        if log and time.time()-t > 5: print('%s %.1fs' % (p.id, time.time()-t), flush=True)
    return A, D, out

def placed(p, S):
    return [s.moved(loc(M)) if M is not None else s for M in (p.inst or [None]) for s in S]

def assembly(A, out):
    gr = {}
    for p in A:
        c = Color(*[((int(p.color[i:i+2], 16)/255)) for i in (1, 3, 5)]); kids = []
        for i, s in enumerate(placed(p, out[p.id])): s.color = c; s.label = p.id + ('' if len(out[p.id])*len(p.inst or [1]) == 1 else '_%d' % (i+1)); kids.append(s)
        if len(kids) == 1: kids[0].label = p.id; q = kids[0]
        else: q = Compound(label=p.id, children=kids)
        gr.setdefault(p.group, []).append(q)
    return Compound(label='MRI_1p5T_teaching_design', children=[Compound(label=g, children=k) for g, k in gr.items()])

def steady(path):                  # the date in the STEP header would make a new file of every rebuild
    import re
    b = open(path, 'rb').read(); h = b[:4000]; b = re.sub(rb"'\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d[^']*'", b"'2025-01-01T00:00:00'", h)+b[4000:]; n = iter(range(1, 10**7)); b = re.sub(rb"(NEXT_ASSEMBLY_USAGE_OCCURRENCE\(')\d+'", lambda q: q.group(1)+b"%d'" % next(n), b); open(path, 'wb').write(b)      # and the kernel numbers the uses by how many it made before
def vol(s):
    """mm3, integrated to 1e-4. The kernel's default integration is up to 60 % wrong on the closed B-spline copper strips."""
    from OCP.GProp import GProp_GProps; from OCP.BRepGProp import BRepGProp
    g = GProp_GProps(); BRepGProp.VolumeProperties_s(s.wrapped, g, 1e-4); return abs(g.Mass())
def masses(A, out):
    m = {}
    for p in A:
        V = sum(vol(s) for s in out[p.id])*1e-9*len(p.inst or [1]); m[p.id] = dict(volume_L=V*1e3, count=p.count, mass_kg=p.info.get('mass') or V*(p.info.get('dens') or 0))
    return m

def glb(A, out, W, col, path):
    """GLB in metres, one node per part instance, named by part id."""
    import numpy as np, trimesh
    sc = trimesh.Scene(); rgb = lambda c: [int(c[i:i+2], 16) for i in (1, 3, 5)]+[255]
    def tm(ss, c, tol=1.0, ang=.35):
        V, F, o = [], [], 0
        for s in ss:
            v, f = s.tessellate(tol, ang); V += [(q.X/MM, q.Y/MM, q.Z/MM) for q in v]; F += [(a+o, b+o, c_+o) for a, b, c_ in f]; o += len(v)
        mt = trimesh.visual.material.PBRMaterial(baseColorFactor=rgb(c), metallicFactor=.1, roughnessFactor=.6)
        return trimesh.Trimesh(np.array(V), np.array(F), process=False, visual=trimesh.visual.TextureVisuals(material=mt))
    for p in A:
        if p.info.get('external') == 'patterns': continue
        g = tm(out[p.id], p.color)
        for i, M in enumerate(p.inst or [L.rotz(0)]): sc.add_geometry(g, node_name=p.id if not p.inst or len(p.inst) == 1 else '%s_%d' % (p.id, i+1), geom_name=p.id, transform=np.array(M).reshape(4, 4).T)
    for ax in 'XYZ': sc.add_geometry(tm(W[ax, 'primary']+W[ax, 'shield'], col[ax], 1.5, .5), node_name='grad_'+ax, geom_name='grad_'+ax)
    open(path, 'wb').write(sc.export(file_type='glb'))

if __name__ == '__main__':
    t0 = time.time(); A, D, out = build(); E = os.path.join(L.HERE, 'export'); os.makedirs(E, exist_ok=True)
    print('built %d parts in %.0f s' % (len(A), time.time()-t0), flush=True)
    m = masses(A, out)
    json.dump(m, open(E+'/mass.json', 'w'), indent=1)
    asm = assembly([p for p in A if p.info.get('external') != 'patterns'], out)
    export_step(asm, E+'/mri.step'); steady(E+'/mri.step'); print('step', os.path.getsize(E+'/mri.step')/1e6, 'MB', time.time()-t0, flush=True)
    W = windings(); cu = {'grad_'+ax: sum(vol(s) for ly in ('primary', 'shield') for s in W[ax, ly])*1e-9 for ax in 'XYZ'}
    bad = [k for k, v in W.items() for s in v if not s.is_valid]; print('windings', {k: len(v) for k, v in W.items()}, 'invalid', len(bad), time.time()-t0, flush=True)
    gv = sum(cu.values()) + m['grad_cool']['volume_L']/1e3
    for k, v in cu.items(): m[k] = dict(volume_L=v*1e3, count=2, mass_kg=v*8940)
    m['grad_body']['volume_L'] -= gv*1e3; m['grad_body']['mass_kg'] = m['grad_body']['volume_L']*1.9
    json.dump(m, open(E+'/mass.json', 'w'), indent=1)
    col = {'X': '#d1495b', 'Y': '#3a9d5d', 'Z': '#3b6fd1'}; ch = []
    for (ax, ly), v in W.items():
        for i, s in enumerate(v): s.label = 'grad_%s_%s_%d' % (ax, ly, i+1); s.color = Color(*[int(col[ax][i_:i_+2], 16)/255 for i_ in (1, 3, 5)])
        ch.append(Compound(label='grad_%s_%s' % (ax, ly), children=v))
    export_step(Compound(label='gradient_windings', children=ch), E+'/gradient_windings.step', write_pcurves=False)
    steady(E+'/gradient_windings.step'); import gzip, shutil
    with open(E+'/gradient_windings.step', 'rb') as f, gzip.GzipFile(E+'/gradient_windings.step.gz', 'wb', mtime=0) as g: shutil.copyfileobj(f, g)
    os.remove(E+'/gradient_windings.step'); print('windings step.gz', os.path.getsize(E+'/gradient_windings.step.gz')/1e6, 'MB', time.time()-t0, flush=True)
    glb(A, out, W, col, E+'/mri.glb'); print('glb', os.path.getsize(E+'/mri.glb')/1e6, 'MB'); print('total mass %.0f kg' % sum(v['mass_kg'] for v in m.values()))
