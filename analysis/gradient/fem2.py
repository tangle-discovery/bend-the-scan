"""SECOND formulation of the gradient coils, own mesh, finite plate thickness: current-vector-potential / magnetic
scalar-potential finite elements. H = T - grad(Omega), T = psi_m(z)/t r-hat inside each plate, div H = 0, for the azimuthal
harmonic m = 0 or 1. psi_m is the staircase read back from patterns.json. Quadratic triangles, gmsh mesh, scipy sparse.
Energy gives the inductance, -d(Omega)/dz the field. No stream-function series, no Biot-Savart."""
import sys, os, json; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import params as P
import numpy as np, gmsh, scipy.sparse as sp, scipy.sparse.linalg as spl
H = os.path.dirname(os.path.abspath(__file__)); MU0 = 4e-7*np.pi; T_PL = 4e-3; W_Z = 7e-3; Lw = P.L_GRAD/2; BX = .6*P.DSV
def staircase(loops, m, rot, z):
    """m-harmonic of psi (amperes per ampere) on the z grid, by ray counting around the cylinder: psi = sum of signed enclosures"""
    f = np.zeros(z.size)
    if m == 0:
        for l in loops:
            l = np.asarray(l); s = np.sign(l[1, 1]*l[0, 0]-l[1, 0]*l[0, 1]); f += s*np.clip((z-l[0, 2])/W_Z+.5, 0, 1)       # psi(-end)=0, dpsi/dz = Jphi
        return f
    for l in loops:
        # (1/pi) int psi cos(phi-rot) dphi : each edge crossing height z adds -+ sin(phi-rot)/pi
        l = np.asarray(l); p = np.unwrap(np.arctan2(l[:, 1], l[:, 0]))-rot; za, zb = l[:-1, 2], l[1:, 2]
        for a, b, pa, pb in zip(za, zb, p[:-1], p[1:]):
            lo, hi = min(a, b), max(a, b); i0, i1 = np.searchsorted(z, (lo, hi))
            if i1 > i0: zz = z[i0:i1]; f[i0:i1] += (1 if a > b else -1)*-1*np.sin(pa+(pb-pa)*(zz-a)/(b-a))/np.pi
    return f
def mesh(rp, rs, h, Rm=2.4*max(1, P.R_SZ/.432), Zm=3.0*max(1, P.L_GRAD/1.4)):
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); g = gmsh.model.occ; q = []
    q.append(g.addRectangle(0, 0, 0, Rm, Zm))
    for r in (rp, rs): q.append(g.addRectangle(r-T_PL/2, 0, 0, T_PL, Lw))
    q.append(g.addRectangle(0, 0, 0, BX, BX)); g.fragment([(2, q[0])], [(2, x) for x in q[1:]]); g.synchronize()
    fl = gmsh.model.mesh.field; k = []
    for x0, x1, z1, hh in ((rp-T_PL, rp+T_PL, Lw+.01, h), (rs-T_PL, rs+T_PL, Lw+.01, h), (0, BX, BX, 4*h)):
        i = fl.add('Box'); [fl.setNumber(i, n, v) for n, v in dict(VIn=hh, VOut=.15, XMin=x0, XMax=x1, YMin=0, YMax=z1, Thickness=1.6).items()]; k.append(i)
    i = fl.add('Min'); fl.setNumbers(i, 'FieldsList', k); fl.setAsBackgroundMesh(i)
    for o in ('MeshSizeExtendFromBoundary', 'MeshSizeFromPoints'): gmsh.option.setNumber('Mesh.'+o, 0)
    gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2)
    t, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3)[:, :2]; mp = np.zeros(int(t.max())+1, int); mp[t.astype(int)] = np.arange(len(t)); _, _, en = gmsh.model.mesh.getElements(2)
    E = mp[en[0].astype(int)].reshape(-1, 6); gmsh.finalize(); return X, E
GP = np.array([[.091576213509771, .091576213509771], [.816847572980459, .091576213509771], [.091576213509771, .816847572980459], [.445948490915965, .445948490915965], [.108103018168070, .445948490915965], [.445948490915965, .108103018168070]])
GW = np.r_[[.109951743655322]*3, [.223381589678011]*3]/2
def shp(u, v):
    w = 1-u-v; N = np.array([w*(2*w-1), u*(2*u-1), v*(2*v-1), 4*u*w, 4*u*v, 4*v*w])
    return N, np.array([[1-4*w, 1-4*w], [4*u-1, 0], [0, 4*v-1], [4*(w-u), -4*u], [4*v, 4*u], [-4*v, 4*(w-v)]])
def solve(X, E, m, rp, rs, fp, fs, zg):
    """z>=0 half: Omega odd in z for m=0 (Bz even?) handled by parity of psi: m=1 psi odd -> Omega=0 at z=0 ; m=0 psi even -> natural"""
    n = len(X); K = 0; F = np.zeros(n); W2 = 0; rows = np.repeat(E, 6, 1).ravel(); cols = np.tile(E, (1, 6)).ravel(); ds = []
    for (u, v), w in zip(GP, GW):
        N, D = shp(u, v); x = X[E]; J = np.einsum('ai,eaj->eij', D, x); dt = np.abs(np.linalg.det(J)); G = np.einsum('ai,eji->eaj', D, np.linalg.inv(J)); r = x[:, :, 0]@N; z = x[:, :, 1]@N
        T = np.where(abs(r-rp) < T_PL/2, np.interp(z, zg, fp), 0)+np.where(abs(r-rs) < T_PL/2, np.interp(z, zg, fs), 0); T = T/T_PL
        c = 2*np.pi if m == 0 else np.pi; q = w*dt*r*c
        K = K+np.einsum('e,eaj,ebj->eab', q, G, G)+(np.einsum('e,a,b->eab', q*m*m/r**2, N, N) if m else 0)
        np.add.at(F, E.ravel(), (q*T)[:, None].__mul__(G[:, :, 0]).ravel()); ds.append((q, T, G, N, r))
    A = sp.csr_matrix((K.ravel(), (rows, cols)), (n, n)); fix = np.zeros(n, bool); fix[X[:, 1] < 1e-9] = m == 1
    if m: fix[X[:, 0] < 1e-9] = True
    if m == 0: fix[np.argmax(X.sum(1))] = True
    fr = np.where(~fix)[0]; O = np.zeros(n); O[fr] = spl.spsolve(A[fr][:, fr].tocsc(), F[fr])
    for q, T, G, N, r in ds:
        Hr = T-np.einsum('ea,ea->e', G[:, :, 0], O[E]); Hz = -np.einsum('ea,ea->e', G[:, :, 1], O[E]); Hp = (O[E]@N)*m/r; W2 += np.sum(q*(Hr**2+Hz**2+Hp**2))
    return O, 2*MU0*W2          # L = int B.H, both halves
def field_line(X, E, O, m, pts):
    """Omega gradient by element lookup"""
    from matplotlib.tri import Triangulation; tr = Triangulation(X[:, 0], X[:, 1], E[:, :3]); e = tr.get_trifinder()(pts[:, 0], pts[:, 1]); out = []
    for k, (r, z) in zip(e, pts):
        x = X[E[k]]; uv = np.linalg.solve((x[1:3]-x[0]).T, np.array([r, z])-x[0]); N, D = shp(*uv); G = D@np.linalg.inv(D.T@x).T; out.append(-MU0*G[:, 1]@O[E[k]])
    return np.array(out)
if __name__ == '__main__':
    sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, '..')); import params as P, wires; pat = wires.load(); res = {}; f = os.path.join(H, 'gradient.json'); g = json.load(open(f)); zg = np.linspace(-P.L_GRAD/2-.05, P.L_GRAD/2+.05, 6001)+1e-7
    for A, rp, rs in (('X', P.R_GX, P.R_SX), ('Y', P.R_GY, P.R_SY), ('Z', P.R_GZ, P.R_SZ)):
        T_PL = W_Z if A == 'Z' else 4e-3      # Z conductor is 7 x 7 mm
        m = 0 if A == 'Z' else 1; rot = np.pi/2 if A == 'Y' else 0; fp, fs = [staircase(pat[A][n], m, rot, zg) for n in ('primary', 'shield')]; conv = []
        for h in (6e-3, 4e-3, 2.5e-3):
            X, E = mesh(rp, rs, h); O, L = solve(X, E, m, rp, rs, fp, fs, zg)
            p = np.array([[.02, .003], [.1, .003], [.2, .003], [.12, .12], [.16, .158]]) if m else np.array([[.003, .02], [.003, .1], [.003, .2], [.12, .12], [.158, .16]]); p = p*P.DSV/.45
            b = field_line(X, E, O, m, p); sg = wires.allsegs(pat[A]); Q = np.c_[p[:, 0]*np.cos(rot), p[:, 0]*np.sin(rot), p[:, 1]]; bw = wires.bs(*sg, Q)[:, 2]
            conv.append(dict(h_mm=h*1e3, nodes=len(X), L_uH=L*1e6, eta_uT_m_A=b[0]/(p[0, 1] if m == 0 else p[0, 0])*1e6)); print(A, conv[-1], np.round(b/bw, 4), flush=True)
        res[A] = dict(convergence=conv, eta_uT_m_A=conv[-1]['eta_uT_m_A'], L_uH=conv[-1]['L_uH'], field_ratio_fem_over_wires=dict(points_r_z_m=p.tolist(), ratio=(b/bw).tolist()), psi_max=[float(np.abs(fp).max()), float(np.abs(fs).max())])
    json.dump(res, open(os.path.join(H, 'fem2.json'), 'w'), indent=1)
