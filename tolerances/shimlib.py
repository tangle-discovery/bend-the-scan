"""Passive iron shim: 24 trays x 15 pockets in the gradient assembly, steel strips lying along the bore.
M is set by the local field: strips are thin radially, so M_r = B_r/mu0 (demagnetising factor 1) and the rest
of the saturation moment lies along z. Thickness of every pocket is found by a linear programme."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../analysis/magnet'))
from pertlib import *
from scipy.optimize import linprog
MS = SHIM_MS; RHO = SHIM_RHO
NT, NP = N_TRAY, N_POCKET; R_SH = R_SHIM; PZ = SHIM_PITCH; WPH, WZ = SHIM_W, SHIM_L; TMAX = SHIM_TMAX; TQ = SHIM_LEAF     # all from params.py, shared with cad/
QUICK = bool(os.environ.get('QUICK'))        # QUICK=1: fewer builds, points and rounding steps, for a first look at a remixed design
assert 2*np.pi*(R_SH-SHIM_TMAX) > NT*SHIM_W, f'{NT} trays of {SHIM_W*1e3:.0f} mm do not fit round a {R_SH*1e3:.0f} mm radius: override N_TRAY or SHIM_W in design.json'
DP = (dense(17, 24), sphere(16, 30)) if QUICK else (dense(25, 32), sphere(20, 36))     # points on the imaging sphere
CK = dense(37, 48) if QUICK else dense(61, 72)       # finer points for judging: the fit points alone flatter the result by 1 to 2 ppm
PHI = (np.arange(NT)+.5)*2*np.pi/NT; ZP = (np.arange(NP)-(NP-1)/2)*PZ
def pocket_centres(): F, Z = np.meshgrid(PHI, ZP, indexing='ij'); return F.ravel(), Z.ravel()
def iron_matrix(P, sub=3, dphi=0., dz=0.):
    """dBz (T) at P per metre of thickness in each pocket; dipoles on sub x sub grid over the strip face."""
    F, Z = pocket_centres(); br, _ = field(list(PK.values()), np.full(NP, R_SH), ZP); mr = np.clip(np.tile(br, NT), -MS*.95, MS*.95); mz = np.sqrt(MS**2-mr**2)
    A = np.zeros((len(P), NT*NP)); u = (np.arange(sub)+.5)/sub-.5
    for a in u*WPH/R_SH:
        for b in u*WZ:
            f = F+a+dphi; z = Z+b+dz; d = P[:, None, :]-np.stack([R_SH*np.cos(f), R_SH*np.sin(f), z], -1)[None]
            r = np.linalg.norm(d, axis=2); md = mr*(d[..., 0]*np.cos(f)+d[..., 1]*np.sin(f))+mz*d[..., 2]
            A += (3*md*d[..., 2]/r**5-mz/r**3)/(4*np.pi)
    return A*WPH*WZ/sub**2
def solve(B, A, lam=2e-9, tmax=TMAX, t0=None):
    """min peak |B + A t - c| + lam * total thickness[mm]*... ; returns thickness (m)."""
    n = A.shape[1]; s = 1e6/B0; G = A*1e-3*s; b = (B-B.mean())*s; one = np.ones((len(b), 1))   # ppm, mm
    M = np.block([[G, -one, -one], [-G, one, -one]]); h = np.r_[-b, b]
    r = linprog(np.r_[np.full(n, lam*1e6), 0, 1], M, h, bounds=[(0, tmax*1e3)]*n+[(None, None), (0, None)], method='highs-ipm', options=dict(time_limit=60))
    return r.x[:n]*1e-3
def p12(x): x = x-x.mean(0); x = x*x; x = x*x; return (x*x*x).sum(0)
def quantise(t, B, A, q=TQ, sweeps=6):
    """Round to whole leaves, then coordinate descent on the sphere mean square."""
    k = np.round(t/q).astype(int); s = 1e6/B0; G = A*q*s; G = G-G.mean(0); b = (B-B.mean())*s; e = b+G@k; g2 = (G**2).sum(0)
    for _ in range(sweeps*len(k)):
        gain = [((G.T@e)*d+g2/2) + np.where((k+d < 0) | (k+d > TMAX/q+.5), 1e18, 0) for d in (1, -1)]
        j = np.argmin(np.minimum(*gain)); d = 1 if gain[0][j] < gain[1][j] else -1
        if min(gain[0][j], gain[1][j]) > -1e-9: break
        k[j] += d; e += d*G[:, j]
    e = b+G@k; n = len(k); top = TMAX/q+.5; F = p12      # then work on the worst points: 12th-power norm
    def moves(e, k): return np.r_[np.where(k+1 > top, np.inf, F(e[:, None]+G)), np.where(k < 1, np.inf, F(e[:, None]-G))]
    for _ in range(40 if QUICK else 250):                                          # best single leaf, or best pair starting from the twelve best singles
        f = moves(e, k); a = np.argsort(f)[:12]; best = (f[a[0]], [a[0]])
        for x in a:
            g = moves(e+(1 if x < n else -1)*G[:, x % n], k); g[[x % n, x % n+n]] = np.inf; y = g.argmin()
            if g[y] < best[0]: best = (g[y], [x, y])
        if best[0] >= F(e[:, None])[0]*(1-1e-4): break
        for x in best[1]: d = 1 if x < n else -1; k[x % n] += d; e = e+d*G[:, x % n]
    return k*q
def mass(t): return t.sum()*WPH*WZ*RHO
