"""Step 1 of the picture. Our own solids (cad/layout.py, cad/machine.py), covers left off, each layer cut back a little less than the one outside it.
Run: python renders/cut.py out.npz   -> triangles per part, in metres, with a flag for cut faces and turn/layer coordinates on the coils."""
import sys, os, math, json, time, numpy as np
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, R+'/cad'); os.chdir(R+'/cad')
import layout as L, machine as K
from build123d import Solid, Axis, Face, Wire, Vector, revolve, Plane
MM = 1000.
SKIP = {'cover_front', 'cover_rear', 'cover_studs', 'cover_barrel', 'grad_X', 'grad_Y', 'grad_Z', 'grad_cool', 'q_heaters', 'shim_iron', 'bc_caps', 'bc_rungs', 'bc_rings', 'rf_shield', 'rf_spacers'}
W = {}                                                                           # part: the angles taken out, degrees from +x, seen from the patient end
for k in 'vac_shell vac_end_p vac_end_m doublers'.split(): W[k] = (125, 213)
for k in 'shield_shell shield_end_p shield_end_m'.split(): W[k] = (128.5, 211)
for k in 'he_shell he_end_p he_end_m'.split(): W[k] = (132, 208.5)
for k in 'web_p web_m s1_bobbin_p s1_bobbin_m s0_bobbin coil_S1p coil_S1m coil_S0'.split(): W[k] = (139, 201)
for k in 'former_main keeper_p keeper_m coil_M1p coil_M1m coil_M2p coil_M2m coil_M3p coil_M3m'.split(): W[k] = (141, 199)
W.update(he_bore=(144, 196), shield_bore=(146.5, 193.5), vac_bore=(149, 191))
MLI = dict(mli_shield=[(147.7, 192.3), (127, 212)], mli_he=[(145.2, 194.8), (130.5, 209.5)])
GONE = dict(bolts_s1=(139, 201), bolts_tie=(139, 201), tie_bars=(139, 201), s0_saddles=(139, 201), bolts_keeper=(141, 199), axial_stop=(141, 199))   # whole pieces, taken off if they sit in the gap
for k in 'straps strap_rods he_lugs strap_washers strap_ports shield_ties shield_tie_lugs vac_valve'.split(): GONE[k] = (125, 213)

def wedge(a, b, r0=0., r1=3., z0=-2., z1=2.):
    w = Wire.make_polygon([Vector(MM*r, 0, MM*z) for r, z in ((r0, z0), (r1, z0), (r1, z1), (r0, z1))], close=True)
    return revolve(Face(w), Axis.Z, b-a).solid().rotate(Axis.Z, a)
OUT = {}
def put(name, solids, M=None, wed=None, tol=.35, ang=.035):
    import trimesh
    V, F, o = [], [], 0
    for s in solids:
        v, f = s.tessellate(tol, ang); V += [(q.X/MM, q.Y/MM, q.Z/MM) for q in v]; F += [(a+o, b+o, c+o) for a, b, c in f]; o += len(v)
    V = np.array(V); F = np.array(F, int)
    if M is not None: V = (np.c_[V, np.ones(len(V))] @ np.array(M).reshape(4, 4))[:, :3]
    m = trimesh.Trimesh(V, F, process=False); m.merge_vertices(digits_vertex=6); m.update_faces(m.nondegenerate_faces()); V, F = np.asarray(m.vertices), np.asarray(m.faces)
    cut = np.zeros(len(F), bool)
    if wed:
        n = np.cross(V[F[:, 1]]-V[F[:, 0]], V[F[:, 2]]-V[F[:, 0]])
        for a in wed:
            t = np.array([-math.sin(math.radians(a)), math.cos(math.radians(a)), 0]); cut |= np.all(abs(V[F] @ t) < 2e-5, axis=1)
    OUT[name] = (V.astype('f4'), F.astype('i4'), cut)

A, D = L.build(); parts = {p.id: p for p in A}; t0 = time.time(); coil = {('coil_'+n.replace('+', 'p').replace('-', 'm')): v[:4] for n, v in D.coils}
for p in A:
    if p.id in SKIP: continue
    fine = .05 if len(p.inst or [1])*len(p.prims) < 12 else .16
    try:
        if p.id in ('coil_bands', 'coil_insul'):                                 # bands taken back further than the coils, so that the wound copper shows
            for i, q in enumerate(p.prims):
                a, b = ((133, 207) if i < 6 else (135, 205)) if p.id == 'coil_bands' else ((141, 199) if i < 6 else (139, 201)); put('%s.%d' % (p.id, i), (K.solid(q)-wedge(a, b)).solids(), None, (a, b))
            continue
        if p.id in MLI:
            for i, q in enumerate(p.prims): a, b = MLI[p.id][0 if i == 0 else 1]; put('%s.%d' % (p.id, i), (K.solid(q)-wedge(a, b)).solids(), None, (a, b))
            continue
        S = K.base_solids(p, parts)
        if p.id == 'grad_body':                                                  # resin peeled to the copper: Z hoops behind, Y in the middle, X in front
            for r, z0, z1 in ((.4306, -.67, -.26), (.4236, -.26, .02), (.4166, .02, .67)): S = [x for s in S for x in (s-wedge(152, 188, r, .5, z0, z1)).solids()]
        for i, M in enumerate(p.inst or [None]):
            if p.id in W:
                a, b = W[p.id]; T = S if M is None else [s.moved(K.loc(M)) for s in S]; T = [x for s in T for x in (s-wedge(a, b)).solids()]; put('%s.%d' % (p.id, i), T, None, (a, b)); continue
            if p.id in GONE:
                T = []
                for s in S:
                    c = s.center(); c = K.xf(M or L.rotz(0), (c.X/MM, c.Y/MM, c.Z/MM)); g = math.degrees(math.atan2(c[1], c[0])) % 360
                    if not GONE[p.id][0] < g < GONE[p.id][1]: T.append(s)
                if T: put('%s.%d' % (p.id, i), T, M, None, .3, fine)
                continue
            put('%s.%d' % (p.id, i), S, M, None, .3, fine)
    except Exception as e: print('LEFT OUT', p.id, e, flush=True)
print('%d meshes, %d triangles, %.0f s' % (len(OUT), sum(len(f) for _, f, _ in OUT.values()), time.time()-t0), flush=True)
J = json.load(open(R+'/analysis/gradient/patterns.json'))                        # outer windings as copper strips, straight from the wire paths
for ax in 'XYZ':
    V, F, o = [], [], 0; w = K.WIDTH[ax, 'shield']; t = .007 if ax == 'Z' else .004
    zr = dict(X=(.02, .67), Y=(-.26, .02), Z=(-.67, -.26))[ax]
    for path in J[ax]['shield']:
        r, a, b, full = K.strip_edges(path, w, .006); n = len(a)
        ring = [np.c_[rr*np.cos(e[:, 0]), rr*np.sin(e[:, 0]), e[:, 1]] for rr, e in ((r-t/2, a), (r+t/2, a), (r+t/2, b), (r-t/2, b))]
        P = np.concatenate(ring); f = []
        for k in range(4):
            for i in range(n): j = (i+1) % n; q = (k*n+i, k*n+j, ((k+1) % 4)*n+j, ((k+1) % 4)*n+i); f += [(q[0], q[1], q[2]), (q[0], q[2], q[3])]
        V.append(P); F.append(np.array(f)+o); o += len(P)
    V, F = np.concatenate(V), np.concatenate(F); c = V[F].mean(1)[:, 2]; F = F[(c > zr[0]) & (c < zr[1])]                      # only where the resin is peeled down to this layer
    OUT['grad_'+ax] = (V.astype('f4'), F.astype('i4'), np.zeros(len(F), bool))
np.savez(sys.argv[1], names=np.array(list(OUT)), coils=json.dumps(coil), turns=json.dumps({q[0]: [q[1], q[2]] for q in L.params_copy().COILS+[L.params_copy().CENTRE]}), **{'%s|%s' % (k, x): v[i] for k, v in OUT.items() for i, x in enumerate('VFC')})
print('written, %.0f s' % (time.time()-t0))
