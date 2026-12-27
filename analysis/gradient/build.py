"""Solve -> choose current per turn -> contour -> patterns.json, fields.npz, design.npz."""
import sys, json, numpy as np, contourpy, time
from design import *; import wires
CFG = {'X': dict(a=P.R_GX, b=P.R_SX, wL=1e-3, wP=1e-3, wS=.02, peak=3e-3, mm=1.6, eta=(60.25320, 63.11003)),
       'Y': dict(a=P.R_GY, b=P.R_SY, wL=1e-3, wP=1e-3, wS=.02, peak=3e-3, mm=1.6, eta=(60.51486, 63.01548)),
       'Z': dict(a=P.R_GZ, b=P.R_SZ, wL=1e-3, wP=1e-3, wS=.03, peak=3e-3, mm=1, eta=(58.76062, 64.88151))}
G_NOM = 0.040          # T/m
# eta = window for the efficiency, uT/m/A at the reference size: sets how many whole turns are cut. A smaller coil keeps more turns, as SC^-1.5
# (a 42 cm head coil is published at 130-148 uT/m/A: refs/published.json grad_ge_head)
def solve_axis(ax):
    c = CFG[ax]; return solve('Z' if ax == 'Z' else 'X', c['a'], c['b'], LP, LS, wL=c['wL'], wP=c['wP'], wS=c['wS'], peak=c['peak'], mm=c['mm'])
def f_step(f, D, m):
    """the m-harmonic of the staircase psi that whole turns of current D make out of f(z) cos(m phi)"""
    lv = (np.arange(1, 60)-.5)*D; x = np.abs(f)[:, None]
    if m == 0: return np.sign(f)*D*(x > lv).sum(1)
    return np.sign(f)*(4*D/np.pi)*np.sqrt(np.clip(1-(lv/np.maximum(x, 1e-12))**2, 0, 1)).sum(1)
def choose(r, m, win):
    """scan amps per turn; score the step error as seen in the DSV and at the cold shield"""
    p, s = r['p'], r['s']; z = np.linspace(0, P.L_GRAD/2, 2801); g = np.cos if m == 0 else np.sin
    fp, fs = p.psi(z)@r['cp'], s.psi(z)@r['cs']; rng = np.abs(fp).max()*np.array(win)*1e-6/SC**1.5; pts = dsv_points(); zz = np.linspace(0, ZTOP, 41)
    tgt = pts[:, 0] if m else pts[:, 1]; dz = z[1]-z[0]; Tk = 2*g(np.outer(K, z))*dz   # transform of psi
    sg = 1 if m else -1                                                                # J transform = +-k * psi transform
    best = None
    class Q: pass
    for N in np.linspace(*rng, 25):
        D = np.abs(fp).max()/N; B = 0; S = 0
        for sh, f in ((p, fp), (s, fs)):
            q = Q(); q.a, q.m = sh.a, sh.m
            # J = df/dz ; transform J = k*F(sin)  for m=1 (integrate by parts) ; for m=0 with sin transform of J: -k*F(cos)
            q.Jk = (K*(Tk@f_step(f, D, m))*(-1 if m else -1))[:, None]
            if m: q.Jk = -q.Jk*-1
            B = B+Sheet.bz(q, *pts.T)[:, 0]; S = S+Sheet.br_out(q, R_EDDY, zz)[:, 0]
        i = tgt != 0; k = (B@tgt)/(tgt@tgt); e = np.abs(B/k-tgt).max()/RD; st = np.abs(S/k).max()
        score = e+st*1e3/400
        if best is None or score < best[0]: best = (score, N, D, k, e, st)
    return best
def dp(L, tol):
    """Douglas-Peucker on an open polyline"""
    keep = np.zeros(len(L), bool); keep[[0, -1]] = 1; st = [(0, len(L)-1)]
    while st:
        i, j = st.pop()
        if j <= i+1: continue
        d = L[j]-L[i]; n = np.linalg.norm(d); v = L[i+1:j]-L[i]
        h = np.linalg.norm(v-np.outer(v@d/n**2, d), axis=1) if n > 1e-9 else np.linalg.norm(v, axis=1)
        k = h.argmax()
        if h[k] > tol: k += i+1; keep[k] = 1; st += [(i, k), (k, j)]
    return L[keep]
def contours(sh, c, D, rot, tol, ng=701):
    """closed loops, ordered along J = grad(psi) x n"""
    out = []; a = sh.a; z = np.linspace(-sh.Lh, sh.Lh, 2*ng-1); f = sh.psi(z)@c
    if sh.m == 0:
        lv = (np.arange(1, 60)-.5)*D; ph = np.linspace(0, 2*np.pi, NRING+1)
        for s_ in (1, -1):
            for l in lv:
                g = s_*f-l; i = np.where(g[:-1]*g[1:] < 0)[0]
                for k in i:
                    zc = z[k]+(z[k+1]-z[k])*g[k]/(g[k]-g[k+1]); sg = s_*np.sign(g[k+1]-g[k])     # Jphi = dpsi/dz
                    out.append(np.c_[a*np.cos(sg*ph), a*np.sin(sg*ph), np.full(ph.size, zc)])
        return out
    ph = np.linspace(-np.pi, np.pi, 1441)+.3e-3+np.pi/2                          # seam sits on a psi=0 meridian
    F = np.outer(f, np.cos(ph)); cg = contourpy.contour_generator(ph, z, F)
    for l in np.arange(-59, 60, 2)*D/2:
        if abs(l) > np.abs(f).max(): continue
        for ln in cg.lines(l):
            if np.linalg.norm(ln[0]-ln[-1]) > 1e-9: raise RuntimeError('open contour')
            # orientation: dphi*a ~ dpsi/dz, dz ~ -dpsi/dphi/a
            k = len(ln)//2; d = ln[k+1]-ln[k]; pm = (ln[k+1]+ln[k])/2
            jz = (sh.psi(pm[1])@c)[0]*np.sin(pm[0])/a; jp = (sh.dpsi(pm[1])@c)[0]*np.cos(pm[0])
            if d[0]*a*jp+d[1]*jz < 0: ln = ln[::-1]
            q = np.c_[a*np.cos(ln[:, 0]+rot), a*np.sin(ln[:, 0]+rot), ln[:, 1]]
            i0 = np.linalg.norm(q-q[0], axis=1).argmax(); q = np.vstack([dp(q[:i0+1], tol)[:-1], dp(q[i0:], tol)])
            if len(q) > 6: out.append(q)
    return out
NRING = 120
def refine_rings(loops_p, loops_s, D, eta):
    """whole turns leave a ~650 N axial force on the Z coil; move ring pairs by fractions of a millimetre to cancel it (and trim field, leakage)"""
    get = lambda L: np.array([(l[0, 2], np.hypot(*l[0, :2]), np.sign(l[1, 1]*l[0, 0]-l[1, 0]*l[0, 1])) for l in L if l[0, 2] > 0])
    q = np.vstack([get(loops_p), get(loops_s)]); z0, a, sg = q.T; npos = len(get(loops_p)); pts = dsv_points(); zz = np.linspace(0, ZTOP, 41); C = [c for _, c in P.coil_list()]
    def res(z):
        ra, zp = pts.T; b = (sg*(em.ring(a, z, ra[:, None], zp[:, None])[1]-em.ring(a, -z, ra[:, None], zp[:, None])[1])).sum(1)
        br = (sg*(em.ring(a, z, R_EDDY, zz[:, None])[0]-em.ring(a, -z, R_EDDY, zz[:, None])[0])).sum(1)
        F = (-2*2*np.pi*a*sg*em.field(C, a, z)[0]).sum()
        return np.r_[(b/eta-zp)/RD/.02/np.sqrt(len(pts)), br/eta*1e3/20/np.sqrt(len(zz)), F/1e-3, (z-z0)/(.0015*SC)/np.sqrt(len(z))], F
    z = z0.copy()
    for it in range(4):
        r0, F0 = res(z); Jm = np.array([(res(z+1e-5*np.eye(len(z))[i])[0]-r0)/1e-5 for i in range(len(z))]).T; z = z-np.linalg.lstsq(Jm, r0, rcond=None)[0]
    print('  Z rings moved by max %.2f mm; force %.2e -> %.2e N/A'%(1e3*np.abs(z-z0).max(), res(z0)[1], res(z)[1]))
    ph = np.linspace(0, 2*np.pi, NRING+1); mk = lambda a_, z_, s_: np.c_[a_*np.cos(s_*ph), a_*np.sin(s_*ph), np.full(ph.size, z_)]
    R = [[mk(a[i], s_*z[i], s_*sg[i]) for i in idx for s_ in (1, -1)] for idx in (range(npos), range(npos, len(z)))]
    return [sorted(l, key=lambda q: q[0, 2]) for l in R]
if __name__ == '__main__':
    t0 = time.time(); pat = {'units': 'm', 'note': 'closed loops, one turn each, ordered along positive current; leads and turn-to-turn links not drawn'}
    des = {}; ax = np.round(np.arange(-13, 14)*.02*P.DSV/.45, 5); X = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3); flds = {'ax': ax}
    for A in 'XYZ':
        m = 0 if A == 'Z' else 1; r = solve_axis(A); sc, N, D, k, e, st = choose(r, m, CFG[A]['eta'])
        rot = np.pi/2 if A == 'Y' else 0.
        pat[A] = {n: contours(r[n[0]], r['c'+n[0]], D, rot, 3e-4) for n in ('primary', 'shield')}
        if A == 'Z': pat[A]['primary'], pat[A]['shield'] = refine_rings(pat[A]['primary'], pat[A]['shield'], D, 1/D)
        B = wires.bs(*wires.allsegs(pat[A]), X).reshape(27, 27, 27, 3)
        flds['G'+A] = B[..., 2]; flds['conc'+A] = B[..., :2].astype('f4')
        c = 13; g = [(B[14, c, c, 2]-B[12, c, c, 2])/(2*ax[14]), (B[c, 14, c, 2]-B[c, 12, c, 2])/(2*ax[14]), (B[c, c, 14, 2]-B[c, c, 12, 2])/(2*ax[14])]
        print(f"{A}: N {N:.2f} D {D:.0f} A per T/m; eta stream {1e6/D:.2f} step {1e6*abs(k)/D:.2f} dev {100*e:.1f}% stray {1e3*st:.1f} uT/(mT/m) | L {r['LI2']/D**2*1e6:.0f} uH R {r['PI2']/D**2*1e3:.0f} mOhm "
              f"pitch p {1e3*D/r['Jp']:.1f} s {1e3*D/r['Js']:.1f} mm | loops {len(pat[A]['primary'])}+{len(pat[A]['shield'])} pts {sum(map(len, pat[A]['primary']+pat[A]['shield']))} | wires G {np.round(np.array(g)*1e6, 3)} uT/m/A  t={time.time()-t0:.0f}s", flush=True)
        for n in ('p', 's'): des[f'{A}_c{n}'] = r['c'+n]
        des[f'{A}_D'] = D; des[f'{A}_eta'] = max(g, key=abs)
    pat['I_nom_A'] = {A: round(float(G_NOM/abs(des[A+'_eta'])), 1) for A in 'XYZ'}
    for A in 'XYZ':
        for n in ('primary', 'shield'): pat[A][n] = [np.round(l, 5).tolist() for l in pat[A][n]]
    json.dump(pat, open(os.path.join(H, 'patterns.json'), 'w'), separators=(',', ':')); print(pat['I_nom_A'], os.path.getsize(os.path.join(H, 'patterns.json'))/1e6, 'MB')
    np.savez_compressed(os.path.join(H, 'fields.npz'), **flds); np.savez(os.path.join(H, 'design.npz'), LP=LP, LS=LS, **des)
