"""Automatic magnet design. Nine packs (M1, M2, M3, S1 in mirrored pairs, S0 in the middle) on a chosen bore.
Continuous turns -> whole turns -> exact current. Every pack may move, shrink or grow; what is asked of it:
  b0 = B0; harmonics 2..14 small on the imaging sphere; 5 gauss inside an ellipse; coil length; the former, web and shield
  bobbin must fit between the packs; the hottest wire below a load line limit at 4.2 K; hoop load BJR below a limit; then least wire.
Used by remix.py:  design(spec) -> dict for design.json.  Run alone:  python auto.py --field 3"""
import sys, os; H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, '..')]
import numpy as np, itertools, json, time
from multiprocessing import Pool
from scipy.optimize import least_squares, brentq
import em, params as P; from peak import peak, _G
NAMES = ('M1', 'M2', 'M3', 'S1', 'S0'); NM = 14
def jc(B, T, j5=P.JC_5T_42):                        # same Bottura fit as magnet.py
    bc2 = lambda T: 14.5*(1-(T/9.2)**1.7); b = B/bc2(T)
    if b >= 1: return 0.
    h = lambda B, T: (1/B)*(B/bc2(T))**.57*(1-B/bc2(T))**.90*(1-(T/9.2)**1.7)**2.32
    return j5*h(B, T)/h(5., 4.2)
def loadline(B, I, w):
    A = w['WIRE_Z']*w['WIRE_R']/(1+w['CU_SC']); g = lambda s: jc(max(B*s, .02), 4.2)*A-I*s
    return 1/brentq(g, .02, 60)
WIRES = {                                            # bare 2.00 x 1.40 is the reference wire; the others keep its insulation
  'reference, Cu:SC 7':  dict(WIRE_Z=2.00e-3, WIRE_R=1.40e-3, PITCH_Z=2.10e-3, PITCH_R=1.50e-3, CU_SC=7.0),
  'reference size, Cu:SC 4': dict(WIRE_Z=2.00e-3, WIRE_R=1.40e-3, PITCH_Z=2.10e-3, PITCH_R=1.50e-3, CU_SC=4.0),
  'wide, Cu:SC 5': dict(WIRE_Z=2.60e-3, WIRE_R=1.70e-3, PITCH_Z=2.70e-3, PITCH_R=1.80e-3, CU_SC=5.0),
  'wide, Cu:SC 3.5': dict(WIRE_Z=2.60e-3, WIRE_R=1.70e-3, PITCH_Z=2.70e-3, PITCH_R=1.80e-3, CU_SC=3.5)}
def packs(x, L, S):
    """x: N[5] turns per layer, z[4], ds (shield radius shift), I/I0"""
    w = S['wire']; I = S['I0']*x[10]; o = []; rs = S['r_s']+x[9]; r = (S['r_m'][0], S['r_m'][1], S['r_m'][2], rs, rs)
    for k in range(5):
        h = x[k]*w['PITCH_Z']/2; z = x[5+k] if k < 4 else 0.; s = 1 if k < 3 else -1; ro = r[k]+L[k]*w['PITCH_R']
        for q in ((1, -1) if k < 4 else (1,)): o.append((r[k], ro, q*z-h, q*z+h, s*x[k]*L[k]*I))
    return o
def pts(S): t = np.linspace(0, np.pi/2, 13); return S['stray'][0]*np.sin(t), S['stray'][1]*np.cos(t)
# ---- fast field sums for the optimiser: fixed Gauss nodes, all packs at once (the final numbers come from em.py and peak.py)
_x, _w = np.polynomial.legendre.leggauss(4); _u, _v = np.polynomial.legendre.leggauss(8); XR, XZ = [q.ravel() for q in np.meshgrid(_x, _u, indexing='ij')]; WQ = np.outer(_w, _v).ravel()/4
_s = np.array([((i+.5)/2+a/4, (j+.5)/4+b/8, wa*wb/32) for i in range(2) for j in range(4) for a, wa in zip(*np.polynomial.legendre.leggauss(4)) for b, wb in zip(*np.polynomial.legendre.leggauss(4))]).T
def nodes(c): c = np.asarray(c); return ((c[:, :1]+c[:, 1:2])/2+(c[:, 1:2]-c[:, :1])/2*XR), ((c[:, 2:3]+c[:, 3:4])/2+(c[:, 3:4]-c[:, 2:3])/2*XZ), c[:, 4:5]*WQ
def zonal(nd, nmax, r0):
    a, z, w = [q.ravel() for q in nd]; R = np.hypot(a, z); t = z/R; b = np.empty(nmax+1); f = w*em.MU0/(2*R)*(a/R)**2; d0, d1 = np.ones_like(t), 3*t; q = r0/R   # d = P'_{n+1}
    for n in range(nmax+1): b[n] = f@d0; f = f*q; d0, d1 = d1, ((2*n+5)*t*d1-(n+3)*d0)/(n+2)
    return b
def edge_peak(c, i, n=9, nd=None):
    nd = nd or nodes(c); a, b, z1, z2, NI = c[i]; z = np.linspace(z1, z2, n); r = np.full(n, a+1e-7); k = [j for j in range(len(c)) if j != i]
    x, y = em.ring(nd[0][k].ravel(), nd[1][k].ravel(), r[:, None], z[:, None]); w = nd[2][k].ravel(); br, bz = x@w, y@w
    A, Z, W = a+(b-a)*_s[0], z1+(z2-z1)*_s[1], NI*_s[2]; u = A-r[:, None]; v = z[:, None]-Z; q = np.maximum(u*u+v*v, 1e-16); x, y = em.ring(A, Z, r[:, None], z[:, None])
    br = br+(x-em.MU0/2/np.pi*v/q)@W; bz = bz+(y-em.MU0/2/np.pi*u/q)@W; U = (a-r, b-r); V = (z-z2, z-z1); g = em.MU0*NI/((b-a)*(z2-z1))/2/np.pi
    bz = bz+g*(_G(U[1], V[1])-_G(U[0], V[1])-_G(U[1], V[0])+_G(U[0], V[0])); br = br+g*(_G(V[1], U[1])-_G(V[0], U[1])-_G(V[1], U[0])+_G(V[0], U[0]))
    return np.hypot(br, bz).max(), np.abs(bz).max()
def resid(x, L, S, fine=False, turns=True):
    w = S['wire']; c = packs(x, L, S); nd = nodes(c); b = zonal(nd, NM, S['r0']); I = S['I0']*x[10]; pz = w['PITCH_Z']; h = x[:5]*pz/2; z = x[5:9]
    rp, zp = S['pts']; a_, z_, w_ = [q.ravel() for q in nd]; br, bz = em.ring(a_, z_, rp[:, None], zp[:, None]); br, bz = br@w_, bz@w_; p = (b/S['B0']*1e6)[2::2]*S['wh']; J = I/(pz*w['PITCH_R']); o = [(b[0]/S['B0']-1)*3e5, *p, *np.maximum(0, np.hypot(br, bz)-4.85e-4)*3e5*S.get('soft', 1.)]
    gap = lambda g, m: max(0., m-g)*2e4*S.get('soft', 1.)
    o += [gap(S['zmax']-(z[2]+h[2]), 0), gap(S['zmax']-(z[3]+h[3]), .002), gap(z[0]-h[0], .0145), gap(z[1]-h[1]-z[0]-h[0], .040), gap(z[2]-h[2]-z[1]-h[1], .106), gap(z[3]-h[3]-(z[2]-h[2]-.0463), .0145), gap(z[3]-h[3]-h[4], .12), gap((z[2]+h[2])-(z[3]+h[3]), .005), gap(c[6][0]-c[4][1], S.get('hand', .25))]
    LLs = []
    for k, i in ((1, 2), (2, 4), (3, 6)):
        B, bzm = edge_peak(c, i, 9, nd); ll = loadline(B, I, w); LLs.append(ll); o += [max(0, ll-S['ll'])*3e2, max(0, bzm*J*c[i][0]/1e6-S['bjr'])*.5*S.get('soft', 1.)]
    ir = sum(np.pi*(q[0]+q[1])*abs(q[4]) for q in c)/1e6; o += [ir/S['ir0']*S['wir'], x[9]*20]
    return np.array(o)
REF = dict(z=(.0943, .31013, .65088, .60378), a=np.array([321., 459., 1059., 616., 83.])*1e3, w=np.array([.147, .158, .162, .130, .057]), r=.52)   # the hand-found 1.5 T design every search starts from
def cont(L, S, x0, nfev=60, tol=1e-4, free=False):
    """continuous turns. Variables are ampere-turns, so that the current can move without moving the field. free: layer counts are continuous too"""
    pz = S['wire']['PITCH_Z']; zm = S['zmax']; n = 11; sc = np.r_[S['REFa']/S['I0']/10, .02, .02, .02, .02, .04, .2]; L = np.array(L, float)
    f = lambda y: np.r_[y[:5]/y[10]/(y[11:]/L if free else 1.), y[5:11]]; y0 = np.r_[x0[:5]*x0[10], x0[5:]]; g = (lambda y: y[11:]) if free else (lambda y: L)
    # y[:5] = turns at I0 with the starting layer count, i.e. ampere-turns / (L I0)
    lo = np.r_[[1.]*5, .02, .08, .12, .12, -.08*S['s'], .4]; hi = np.r_[[400.]*5, .5*zm, .8*zm, zm, zm, .12, 1.6]
    if free: y0 = np.r_[y0, L]; lo = np.r_[lo, [2.]*5]; hi = np.r_[hi, 3*L+6]; sc = np.r_[sc, L/6]
    sc[:5] = np.maximum(sc[:5]/L, .5); w = lambda y: np.maximum(0, np.r_[8., 8, 12, 10, 8]-f(y)[:5])*2
    r = least_squares(lambda y: np.r_[resid(f(y), g(y), S), w(y)], np.clip(y0, lo+1e-6, hi-1e-6), x_scale=sc, bounds=(lo, hi), max_nfev=nfev, ftol=tol)
    return r.cost, g(r.x).copy(), f(r.x)
def chain(a):
    """walk from the reference magnet to the wanted one: bore and sphere first, then field in steps of 20 percent.
    A cold start lands in bad minima (the centre shield coil vanishes); this does not."""
    S, fw, jf = a; w = S['wire']; s = S['s']; up = S['B0'] > 1.5; n = max(1, int(np.ceil(np.log(S['B0']/1.5)/np.log(1.2)-1e-9))) if up else 1
    Bs = np.geomspace(1.5, S['B0'], n+1)[1:] if up else [S['B0']]; W = REF['w']*s*np.array(fw); I = S['I0']*jf
    at = REF['a']*s*Bs[0]/1.5; L = np.maximum(2, at/I/(W/w['PITCH_Z'])); x = np.r_[at/I/L, np.array(REF['z'])*s, 0., 1.]
    for i, B in enumerate(Bs):
        t = (i+1)/n; last = i == n-1; Q = spec(B, S['DSV'], S['r_m'][1]-.070, zmax=.735*s+(S['zmax']-.735*s)*t if n > 1 else S['zmax'], ll=S['ll'], bjr=S['bjr'], I0=I, wh=S['wh'], wir=S['wir'], REFa=REF['a']*s*B/1.5)
        Q['wire'] = w
        if last: Q.update(stray=S['stray'], pts=S['pts'], r_s=S['r_s'])
        try: c, L, x = cont(L, Q, x, 120 if last else 25, 1e-4 if last else 1e-2, True)
        except (ValueError, np.linalg.LinAlgError): return 1e9, L, x, Q
        if not last: k = (Bs[i+1]/B)**.5; L = L*k; x[:5] *= k
    return c, L, x, Q
def even(q):
    """layers to an even number (both wire ends leave at the same cheek), turns re-solved"""
    L, x, Q = q; L2 = np.maximum(2, 2*np.round(L/2)); x = x.copy(); x[:5] *= L/L2; c, L2, x = cont(L2, Q, x, 80, 1e-4); return c, tuple(int(l) for l in L2), x, Q
def whole(a):
    N, L, S, x0 = a; f = lambda y: np.r_[N, y]
    r = least_squares(lambda y: resid(f(y), L, S), x0[5:], x_scale=np.r_[.05, .05, .05, .05, .05, .5], max_nfev=25)
    return r.cost, f(r.x)
def finish(x, L, S, lab):
    """round positions, exact current from the full-order field, and the numbers that judge it"""
    x = np.r_[np.round(x[:5]), np.round(x[5:9], 5), round(x[9], 4), x[10]]; c = packs(x, L, S); x[10] *= S['B0']/em.zonal(c, 2, S['r0'])[0]; c = packs(x, L, S); I = S['I0']*x[10]
    th = np.linspace(0, np.pi, 181); R = S['DSV']/2; _, B = em.field(c, R*np.sin(th), R*np.cos(th)); b = em.zonal(c, 16, R)/S['B0']*1e6
    br, bz = em.field(c, *pts(S)); w = S['wire']; pk = {n: float(peak(c, i)[0]) for n, i in zip(NAMES, (0, 2, 4, 6, 8))}; rs = S['r_s']+x[9]; r = (*S['r_m'], rs, rs)
    J = I/(w['PITCH_Z']*w['PITCH_R'])
    return dict(COILS=[[n, int(x[k]), int(L[k]), float(x[5+k]), round(float(r[k]), 5), 1 if k < 3 else -1] for k, n in enumerate(NAMES[:4])], CENTRE=['S0', int(x[4]), int(L[4]), 0., round(float(rs), 5), -1], I_OP=float(I), wire=lab,
      check=dict(ppm_pp=float(np.ptp(B)/S['B0']*1e6), ppm_vrms=float(np.sqrt(sum(b[n]**2/(2*n+1)*3/(2*n+3) for n in range(1, 17)))), stray_on_ellipse_mT=float(np.hypot(br, bz).max()*1e3), ellipse_m=list(S['stray']), peak_T=pk,
        loadline={n: loadline(v, I, w) for n, v in pk.items()}, J_A_mm2=J/1e6, BJR_MPa={n: float(edge_peak(c, i, 15)[1]*J*c[i][0]/1e6) for n, i in zip(NAMES[1:4], (2, 4, 6))}, coil_half_length_m=float(max(q[3] for q in c)), wire_km=sum(np.pi*(q[0]+q[1])*abs(q[4]) for q in c)/I/1e3))
def spec(B0=1.5, DSV=.45, r_bore=.450, zmax=None, stray=None, shield_gap=None, ll=.78, wire=None, bjr=None, **k):
    k_ = max(1., B0/1.5); s = r_bore/.450; zmax = zmax or .735*s**.9*k_**.17
    S = dict(B0=B0, DSV=DSV, r0=DSV/2*1.1, r_m=(r_bore+.071, r_bore+.070, r_bore+.048), r_s=r_bore+.070+(shield_gap or .34*s**.6*k_**.12), zmax=zmax, stray=stray or (round(2.5*k_**.18*s**.5, 2), round(4.0*k_**.3*s**.5, 2)), ll=ll, bjr=bjr or 330., wh=1., wir=6., ir0=26*k_*s**2)
    S['s'] = s*(r_bore+.07)/.52/s; S.update(k); S['pts'] = pts(S); return S
def design(S, procs=3, log=print):
    t0 = time.time(); best = None
    wires = [S['wire']] if S.get('wire') else ['reference, Cu:SC 7', 'reference size, Cu:SC 4'] if S['B0'] < 1.8 else ['wide, Cu:SC 5', 'wide, Cu:SC 3.5']
    with Pool(procs) as pool:
        for lab in wires:
            w = WIRES[lab]; Q = dict(S, wire=w, I0=130e6*min(1, (1.5/S['B0'])**.4)*w['PITCH_Z']*w['PITCH_R'])
            jobs = [(Q, (1, 1, a, b, c), j) for a, b, c in ((1, 1, 1), (1.25, 1.25, 1), (.85, 1., 1.3)) for j in (.7, .85, 1.)]
            R = sorted(pool.map(chain, jobs, chunksize=1), key=lambda q: q[0]); log(f'  {lab}: {len(jobs)} walks from the reference magnet, best costs', [round(float(q[0]), 1) for q in R[:4]], f'{time.time()-t0:.0f} s', flush=True)
            R = sorted(pool.map(even, [q[1:] for q in R[:3]], chunksize=1), key=lambda q: q[0]); log(f'  even layers: {R[0][0]:.1f}, {time.time()-t0:.0f} s', flush=True); J2 = []
            for co, L, x, q in R[:3]:
                n0 = np.floor(x[:5]); J2 += [(n0+d, L, q, x) for d in sorted(itertools.product((0, 1), repeat=5), key=lambda d: np.abs(n0+d-x[:5])@[1, 1, 1, 1, .3])[:8]]
            for (co, x), j in zip(pool.map(whole, J2, chunksize=1), J2):
                if best is None or co < best[0]-1e-6: best = (co, x, j[1], j[2], lab)
            log(f'  whole turns: cost {best[0]:.1f}, {time.time()-t0:.0f} s', flush=True)
            if best[0] > 5000 or min(np.round(best[1][:5])) < 1: raise ValueError(f'no usable magnet with coils inside {2*S["zmax"]:.2f} m, a {S["DSV"]*100:.0f} cm sphere and this field and 5 gauss line (score {best[0]:.0f}, a good magnet scores under 200)')
            o = finish(best[1], best[2], best[3], best[4])
            if max(o['check']['loadline'].values()) < S['ll']+.01: break
    o['cost'] = float(best[0]); o['seconds'] = time.time()-t0; o['spec'] = {k: v for k, v in S.items() if k not in ('pts', 'wire')}; o['override_wire'] = WIRES[best[4]]; return o
if __name__ == '__main__':
    import argparse; a = argparse.ArgumentParser(); a.add_argument('--field', type=float, default=1.5); a.add_argument('--bore', type=float, default=.45); a.add_argument('--dsv', type=float, default=.45); a.add_argument('--z', type=float); a.add_argument('--ll', type=float, default=.78); a = a.parse_args()
    o = design(spec(a.field, a.dsv, a.bore, a.z, ll=a.ll)); print(json.dumps(o))
