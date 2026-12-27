"""Second formulation for the birdcage: straight filaments. Neumann integrals with closed-form segment vector
potential, shield (a) by image filaments at b^2/a, (b) by a finite
grid of patch loops with zero normal field; field by Biot-Savart. Plus the hand formula (strip over plane)."""
import sys, os, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path += [H, os.path.join(H, '..', 'gradient')]
import birdcage as bc, wires
from birdcage import N, A, B, CFG, W0, MU0
dphi = 2*np.pi/N
def loop(j, u, v, rad, narc=10):
    """closed filament loop of mesh j, inset u*wr on the rungs and v*we on the rings (|u|,|v|<=.5)"""
    h = dphi/2+u*CFG['wr']/A; zc = CFG['L']/2+v*CFG['we']; t = np.linspace(-h, h, narc+1)+j*dphi
    top = np.c_[rad*np.cos(t), rad*np.sin(t), np.full(t.size, zc)][::-1]; bot = np.c_[rad*np.cos(t), rad*np.sin(t), np.full(t.size, -zc)]
    return np.vstack([bot, top, bot[:1]])                                  # +phi at the bottom ring, flux outward
def Aseg(P1, P2, X):
    l = np.linalg.norm(P2-P1, axis=1); r = np.linalg.norm(X[:, None]-P1, axis=2)+np.linalg.norm(X[:, None]-P2, axis=2)
    return 1e-7*np.log((r+l)/(r-l))@((P2-P1)/l[:, None])
G, WG = np.polynomial.legendre.leggauss(12)
def circ(L, src):
    a, b = L[:-1], L[1:]; X = (a[None]+b[None])/2+(b-a)[None]/2*G[:, None, None]
    V = Aseg(*src, X.reshape(-1, 3)).reshape(len(G), -1, 3); return np.einsum('g,gsk,sk->', WG/2, V, b-a)
def lam1(nf=8, shield=True, narc=10):
    u = (np.arange(nf)+.5)/nf-.5; tot = 0; g = .2235*CFG['wr']/nf          # own-filament offset: GMR of the sub-strip
    rad = [(A, 1.)]+([(B*B/A, -1.)] if shield else [])
    for j in range(N):
        for R, s in rad:
            src = wires.segs([loop(j, a, a, R, narc) for a in u])
            tot += s*np.cos(j*dphi)*sum(circ(loop(0, a, a, A+g, narc), src) for a in u)/nf**2
    return tot
from numba import njit, prange
@njit(parallel=True, fastmath=True, cache=True)
def column(P1, P2, ph, X, nr):
    """radial field at X of each patch (rows of 4 segments) summed over 16 sectors with phase ph"""
    nx, npch = X.shape[0], P1.shape[0]; M = np.zeros((nx, npch), np.complex128)
    for i in prange(nx):
        for p in range(npch):
            for s in range(P1.shape[1]):
                b = 0.
                for q in range(4):
                    ax, ay, az = X[i,0]-P1[p,s,q,0], X[i,1]-P1[p,s,q,1], X[i,2]-P1[p,s,q,2]; cx, cy, cz = X[i,0]-P2[p,s,q,0], X[i,1]-P2[p,s,q,1], X[i,2]-P2[p,s,q,2]
                    na = np.sqrt(ax*ax+ay*ay+az*az); nc = np.sqrt(cx*cx+cy*cy+cz*cz); f = (na+nc)/(na*nc*(na*nc+ax*cx+ay*cy+az*cz))
                    b += ((ay*cz-az*cy)*nr[i,0]+(az*cx-ax*cz)*nr[i,1])*f
                M[i,p] += 1e-7*b*ph[s]
    return M
class Screen:
    """RF shield of FINITE length Ls as a grid of closed square current loops; Br = 0 at every loop centre."""
    def __init__(s, na=10, nz=84, Ls=2.2*CFG['L'], nf=6):
        da = dphi/na; ze = np.linspace(-Ls/2, Ls/2, nz+1); p0 = (np.arange(na)-na/2)*da; zc = (ze[1:]+ze[:-1])/2
        pg, zg = [q.ravel() for q in np.meshgrid(p0, np.arange(nz), indexing='ij')]; j = np.arange(N); s.ph = np.exp(1j*j*dphi)
        c = lambda dp, dz: np.stack([B*np.cos(pg[:, None]+dp*da+j*dphi), B*np.sin(pg[:, None]+dp*da+j*dphi), np.repeat(ze[zg+dz][:, None], N, 1)], -1)
        V = np.stack([c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0)], 2); s.P1, s.P2 = V[:, :, :4].copy(), V[:, :, 1:].copy()
        t = pg+da/2; nr = np.c_[np.cos(t), np.sin(t), 0*t]; X = np.c_[B*np.cos(t), B*np.sin(t), zc[zg]]
        M = column(s.P1, s.P2, s.ph, X, nr); rhs = 0
        for k in range(N):
            for a in (np.arange(nf)+.5)/nf-.5: rhs = rhs+s.ph[k]*np.einsum('ij,ij->i', wires.bs(*wires.segs([loop(k, a, a, A)]), X), nr)/nf
        s.I = np.linalg.solve(M, -rhs); s.nf = nf
    def flux(s, L):
        a, b = L[:-1], L[1:]; X = ((a[None]+b[None])/2+(b-a)[None]/2*G[:, None, None]).reshape(-1, 3); w = (WG[:, None, None]/2*(b-a)[None]).reshape(-1, 3)
        c = (s.I[:, None]*s.ph)[:, :, None]; c = np.broadcast_to(c, s.P1.shape[:3]).ravel(); P1, P2 = s.P1.reshape(-1, 3), s.P2.reshape(-1, 3); tot = 0; d = P2-P1; l = np.linalg.norm(d, axis=1)
        for x, y in zip(X, w):
            r = np.linalg.norm(x-P1, axis=1)+np.linalg.norm(x-P2, axis=1); tot += 1e-7*np.sum(np.log((r+l)/(r-l))/l*(d@y)*c)
        return tot
    def dL(s): return np.mean([s.flux(loop(0, a, a, A, 6)) for a in (np.arange(s.nf)+.5)/s.nf-.5]).real
    def field(s, X):
        c = np.broadcast_to((s.I[:, None]*s.ph)[:, :, None], s.P1.shape[:3]).ravel(); P1, P2 = s.P1.reshape(-1, 3), s.P2.reshape(-1, 3); out = []
        for x in X:
            a, b = x-P1, x-P2; na, nb = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1); f = (na+nb)/(na*nb*(na*nb+np.sum(a*b, 1)))
            out.append(1e-7*(np.cross(a, b)*(f*c)[:, None]).sum(0))
        return np.array(out)
def hand():
    g = B-A; Lp = lambda w: MU0/2/np.pi*np.log(8*g/w+w/4/g); Lr = Lp(CFG['wr'])*CFG['L']; Ls = Lp(CFG['we'])*A*dphi; q = 4*np.sin(dphi/2)**2
    Cn = (CFG['L']/2/Lp(CFG['wr'])+A*dphi/Lp(CFG['we']))/2.998e8**2       # strip-to-shield capacitance per ring node (TEM)
    corr = q*Lr/(1-W0**2*Cn*Lr/2)
    return dict(L_nH=(q*Lr+2*Ls)*1e9, C_pF=2/W0**2/(q*Lr+2*Ls)*1e12, C_node_stray_pF=Cn*1e12, C_with_stray_pF=2/W0**2/(corr+2*Ls)*1e12)
if __name__ == '__main__':
    out = {}; C1, L1 = bc.capacitor()
    out['filaments'] = {f'nf{n}': dict(L_nH=(l := lam1(n))*1e9, C_pF=2/W0**2/l*1e12) for n in (4, 8, 12)}
    out['filaments']['no_shield_C_pF'] = 2/W0**2/lam1(8, False)*1e12; out['hand'] = hand(); C2 = out['filaments']['nf12']['C_pF']
    out['image_method'] = out.pop('filaments'); Lfree = lam1(12, False); out['patches'] = {}
    for na, nz in ((6, 54), (8, 72), (11, 98)):
        sc = Screen(na, nz); l = Lfree+sc.dL(); out['patches'][f'{na}x{nz}_per_sector'] = dict(L_nH=l*1e9, C_pF=2/W0**2/l*1e12)
    C2 = 2/W0**2/l*1e12
    X = np.array([[0, 0, 0.], [.1, 0, 0], [.2, 0, 0], [0, .15, 0], [0, 0, .1], [0, 0, .2], [.15, 0, .15]])*bc.SR; Bt = sc.field(X)
    for j in range(N): Bt = Bt+np.exp(1j*j*dphi)*wires.bs(*wires.segs([loop(j, a, a, A) for a in (np.arange(6)+.5)/6-.5]), X)/6
    F = bc.b_unit(CFG, X); p1, p2 = [np.abs(b[:, 0]-1j*b[:, 1])/2*1e6 for b in (F, Bt)]
    out['B1p_uT_per_A'] = dict(points=X.tolist(), fourier=p1.round(4).tolist(), patches=p2.round(4).tolist(), max_gap_pct=float(100*np.abs(p2/p1-1).max()))
    out['gap_C_patches_vs_fourier_pct'] = 100*(C2/(C1*1e12)-1); out['gap_C_hand_vs_fourier_pct'] = 100*(out['hand']['C_pF']/(C1*1e12)-1)
    f = os.path.join(H, 'rf.json'); d = json.load(open(f)); d['second_method'] = out; json.dump(d, open(f, 'w'), indent=1); print(C1*1e12, json.dumps(out, indent=1))
