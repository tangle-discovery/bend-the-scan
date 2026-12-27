"""Second code for the main magnet: axisymmetric finite elements (FEniCSx), own gmsh mesh, own loads.
Unknown u = A_phi / r, so B_z = 2u + r du/dr and B_r = -r du/dz; on the axis B_z = 2u needs no derivative.
Upper half only (B_r = 0 at z = 0 is the natural condition); A = 0 on a sphere of 30 m. J is uniform per pack.
Run: python analysis/magnet/fem.py     (about a minute)"""
import sys, os, json, time; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/..')
import numpy as np, gmsh, ufl
from mpi4py import MPI; from petsc4py import PETSc
from dolfinx import fem, geometry; from dolfinx.io import gmsh as gio
from dolfinx.fem.petsc import LinearProblem
from scipy.special import lpmv; from scipy.optimize import brentq
from params import *
MU0 = 4e-7*np.pi; RINF = 30.
up = [(n.replace('+', ''), (k[0], k[1], max(k[2], 0.), k[3]), k[4]/((k[1]-k[0])*(k[3]-k[2]))) for n, k in coil_list() if '-' not in n]
RB = .26*DSV/.45; RA = max(1.4, max(np.hypot(b, d) for _, (_, b, _, d), _ in up)+.2)      # air balls: round the imaging sphere, round the coils
def mesh(s):
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); g = gmsh.model.occ
    dom = g.addDisk(0, 0, 0, RINF, RINF); box = g.addRectangle(0, 0, 0, RINF, RINF); dom = g.intersect([(2, dom)], [(2, box)])[0]
    air = g.intersect([(2, g.addDisk(0, 0, 0, RA, RA))], [(2, g.addRectangle(0, 0, 0, RA, RA))])[0]
    ball = g.intersect([(2, g.addDisk(0, 0, 0, RB, RB))], [(2, g.addRectangle(0, 0, 0, 1.2*RB, 1.2*RB))])[0]
    cs = [(2, g.addRectangle(a, c, 0, b-a, d-c)) for _, (a, b, c, d), _ in up]
    _, m = g.fragment(dom, air+ball+cs); g.synchronize(); tag = [x[0][1] for x in m[-len(cs):]]
    allv = [t for _, t in gmsh.model.getEntities(2)]
    for i, t in enumerate(tag): gmsh.model.addPhysicalGroup(2, [t], 10+i)
    gmsh.model.addPhysicalGroup(2, [t for t in allv if t not in tag], 1)
    out = [t for _, t in gmsh.model.getEntities(1) if np.hypot(*gmsh.model.occ.getCenterOfMass(1, t)[:2]) > .8*RINF and min(gmsh.model.getBoundingBox(1, t)[3:5]) > 1]
    gmsh.model.addPhysicalGroup(1, out, 99)
    F = gmsh.model.mesh.field; ed = [t for c in tag for _, t in gmsh.model.getBoundary([(2, c)], oriented=False)]
    F.add('Distance', 1); F.setNumbers(1, 'CurvesList', ed); F.setNumber(1, 'Sampling', 60)
    F.add('MathEval', 2); F.setString(2, 'F', f'{s}*(0.012+0.22*F1)'); F.add('MathEval', 3); F.setString(3, 'F', f'{s}*(0.05+0.16*Sqrt(x*x+y*y))')
    F.add('Min', 4); F.setNumbers(4, 'FieldsList', [2, 3]); F.setAsBackgroundMesh(4)
    for o in ('MeshSizeExtendFromBoundary', 'MeshSizeFromPoints', 'MeshSizeFromCurvature'): gmsh.option.setNumber('Mesh.'+o, 0)
    gmsh.option.setNumber('Mesh.Algorithm', 6); gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2)
    d = gio.model_to_mesh(gmsh.model, MPI.COMM_WORLD, 0, gdim=2); gmsh.finalize(); return d.mesh, d.cell_tags, d.facet_tags
class Ev:
    def __init__(s, m): s.m = m; s.t = geometry.bb_tree(m, 2)
    def cells(s, P):
        P = np.c_[P, np.zeros(len(P))]; c = geometry.compute_colliding_cells(s.m, geometry.compute_collisions_points(s.t, P), P); return P, np.array([c.links(i)[0] for i in range(len(P))])
    def __call__(s, f, P): P, c = s.cells(np.asarray(P, float)); return f.eval(P, c)
def solve(s, deg):
    t0 = time.time(); m, ct, ft = mesh(s); V = fem.functionspace(m, ('Lagrange', deg)); u, v = ufl.TrialFunction(V), ufl.TestFunction(V); r = ufl.SpatialCoordinate(m)[0]
    dx = ufl.Measure('dx', m, subdomain_data=ct, metadata={'quadrature_degree': 2*deg+3}); B = lambda w: ufl.as_vector((-r*w.dx(1), 2*w+r*w.dx(0)))
    a = ufl.inner(B(u), B(v))*r*dx; L = sum(MU0*J*r*v*r*dx(10+i) for i, (_, _, J) in enumerate(up))
    m.topology.create_connectivity(1, 2); bc = fem.dirichletbc(PETSc.ScalarType(0), fem.locate_dofs_topological(V, 1, ft.find(99)), V)
    uh = LinearProblem(a, L, bcs=[bc], petsc_options_prefix='mag', petsc_options={'ksp_type': 'preonly', 'pc_type': 'lu', 'pc_factor_mat_solver_type': 'mumps'}).solve()
    ev = Ev(m); I = lambda f: fem.assemble_scalar(fem.form(f)); o = dict(size=s, degree=deg, cells=m.topology.index_map(2).size_local, dofs=V.dofmap.index_map.size_global)
    o['E_JA_MJ'] = sum(I(.5*J*r*uh*2*np.pi*r*dx(10+i)) for i, (_, _, J) in enumerate(up))*2/1e6; o['E_B2_MJ'] = I(ufl.inner(B(uh), B(uh))*np.pi*r*dx)/MU0*2/1e6
    x, w = np.polynomial.legendre.leggauss(48); x, w = x[24:], w[24:]; r0 = DSV/2; S = np.sqrt(1-x*x); A = ev(uh, np.c_[r0*S, r0*x])[:, 0]*r0*S; b = []
    for n in range(0, 21, 2):
        k = n+1; b.append(float(2*np.sum(w*A*-lpmv(1, k, x))*(2*k+1)/(2*k*(k+1))*(n+1)*(n+2)/r0))
    o['B0_T'] = b[0]; o['zonal_ppm'] = [q/B0*1e6 for q in b[1:]]
    z = np.arange(0, 1.01, .05); o['axis_z'] = z.tolist(); o['axis_Bz'] = (2*ev(uh, np.c_[0*z, z])[:, 0]).tolist()
    W = fem.functionspace(m, ('DG', deg-1, (2,))); Bh = fem.Function(W); Bh.interpolate(fem.Expression(B(uh), W.element.interpolation_points))
    N = Bh.x.array.reshape(-1, 2); o['Bpk'] = {n: float(np.linalg.norm(N[np.concatenate([W.dofmap.cell_dofs(c) for c in ct.find(10+i)])], axis=1).max()) for i, (n, _, _) in enumerate(up)}
    f = lambda q, z: np.linalg.norm(ev(Bh, [[q, z]]))-5e-4; o['r5G_m'] = brentq(lambda q: f(q, 1e-6), max(k[1] for _, k, _ in up)+.4, 12); o['z5G_m'] = brentq(lambda z: f(1e-6, z), max(k[3] for _, k, _ in up)+.8, 14); o['seconds'] = time.time()-t0; return o
if __name__ == '__main__':
    R = [solve(*q) for q in (((2., 3), (1., 3)) if os.environ.get('QUICK') else ((2., 3), (1., 3), (.5, 3), (.7, 4)))]
    from em import zonal, field; c = [k for _, k in coil_list()]; ref = json.load(open(H+'/magnet.json')); zr = zonal(c, 20, DSV/2)[::2]
    E = dict(B0_T=zr[0], zonal_ppm=(zr[1:]/B0*1e6).tolist(), E_MJ=ref['energy_MJ'], Bpk={k.replace('+', ''): v['Bpk'] for k, v in ref['coils'].items() if '-' not in k}, r5G_m=ref['5G_radial_m'], z5G_m=ref['5G_axial_m'],
      axis_Bz=field(c, 0*np.array(R[0]['axis_z']), np.array(R[0]['axis_z']))[1].tolist())
    for q in R: q['axis_max_dev_ppm'] = float(np.abs(np.array(q['axis_Bz'])-E['axis_Bz']).max()/B0*1e6); q['zonal_max_dev_ppm'] = float(np.abs(np.array(q['zonal_ppm'])-E['zonal_ppm']).max())
    json.dump(dict(note='FEM levels vs ring-integral code (em)', em=E, fem=R), open(H+'/fem.json', 'w'), indent=1)
    for q in R: print({k: (np.round(v, 3).tolist() if isinstance(v, list) else {a: round(b, 4) for a, b in v.items()} if isinstance(v, dict) else round(v, 7)) for k, v in q.items() if not k.startswith('axis_z') and k != 'axis_Bz'})
    print('em', np.round(E['zonal_ppm'], 3), E['B0_T'], E['E_MJ'], E['Bpk'], E['r5G_m'], E['z5G_m'])
