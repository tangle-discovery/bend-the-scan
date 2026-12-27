"""The scan: sequence + spins + fields -> k-space -> picture -> correction. Uses the Bloch-computed pulse tables of mri.py."""
from mri import *; import seq
from functools import lru_cache
from scipy import ndimage as ndi
PLANES = dict(axial='xyz', sagittal='yzx', coronal='xzy')       # readout, phase, slice
@lru_cache(None)
def table(flip, T, tbw, phase): return RFTable(np.radians(flip), T*1e-3, tbw, np.radians(phase))
class Machine:
    """F: effective coordinates; dB: main field error (Field, T); extra: function(x,y,z)->T, e.g. susceptibility; tx, rx: B1 maps"""
    def __init__(s, F=LIN, dB=ZERO, extra=None, tx=None, rx=None, name=''): s.F, s.dB, s.extra, s.tx, s.rx, s.name = F, dB, extra, tx, rx, name
IDEAL = Machine(name='perfect')

def magnetisation(p, f, T, sc, v=None):
    """Transverse magnetisation at the echo (before spatial encoding), steady state over TR with perfect spoiling. T rows: PD T1 T2 T2* fat.
    v (phase-encode coordinate) switches on the stored-magnetisation pathway of repeated spin echoes."""
    TR, TE = p['TR']*1e-3, p['TE']*1e-3; r = p['rf']; a = table(*[r[0][k] for k in ('flip', 'T', 'tbw', 'phase')]); cz = a(a.cz, f, sc); cxy = a(a.cxy, f, sc)
    if p['name'] == 'GRE': E = np.exp(-TR/T[:, 1]); return T[:, 0]*(1-E)/(1-cz*E)*cxy*np.exp(-TE/T[:, 3])
    b = table(*[r[1][k] for k in ('flip', 'T', 'tbw', 'phase')]); q = b(b.cz, f, sc); e1 = np.exp(-TE/2/T[:, 1]); e2 = np.exp(-(TR-TE/2)/T[:, 1])
    # Mz: x -> cz x -> 1+(.-1)e1 -> q. -> 1+(.-1)e2 = x
    mz = (1-e2+e2*q*(1-e1))/(1-e2*q*e1*cz)
    if v is not None: return T[:, 0]*echo_all_paths(mz, cxy, cz, q, b(b.dz, f, sc), b(b.ca, f, sc), b(b.cr, f, sc), b(b.cxy, f, sc), e1, e2, np.exp(-TE/2/T[:, 2]), -TP*v/p['fov'])
    return T[:, 0]*mz*np.conj(cxy)*b(b.cr, f, sc)*np.exp(-TE/T[:, 2])

def encode(p, plane, r, T, M, w0=0.):
    """offsets and encoding coordinates of spins r=(x,y,z): f (Hz in the slice pulse), u, v, dB"""
    o, h, s = PLANES[plane]; dB = M.dB(*r)+T[:, 4]*FATHZ/GAMMA
    if M.extra is not None: dB = dB+M.extra(*r)
    return GAMMA*(p['Gs']*1e-3*(M.F[s](*r)-w0)+dB), M.F[o](*r)+dB/(p['Gr']*1e-3), M.F[h](*r), dB
def acquire(p, plane, r, T, M, w0=0., dv=1., direct=False, fcut=3200., stored=True):
    """k-space [ky, kx]. dv: spin volume weight. Free precession is exact, T2 decay across the readout included per tissue."""
    f, u, v, dB = encode(p, plane, r, T, M, w0); k = np.abs(f) < fcut; r = [q[k] for q in r]; T, f, u, v, dB = T[k], f[k], u[k], v[k], dB[k]
    m = dv*magnetisation(p, f, T, np.ones(f.size) if M.tx is None else M.tx(*r), v if stored else None); TE = p['TE']*1e-3
    if M.rx is not None: m = m*M.rx(*r)
    if p['name'] == 'GRE': m = m*np.exp(-2j*np.pi*GAMMA*dB*TE)
    N, Ny, fov = p['N'], p['Ny'], p['fov']; t = pix(N, p['dwell']*1e-3); R2 = 1/T[:, 3 if p['name'] == 'GRE' else 2]
    if direct: return dft_sum(m.real, m.imag, u, v, R2, pix(N, 1/fov), pix(Ny, 1/fov), TE+t, TE)
    K = 0
    for q in np.unique(R2): g = R2 == q; K = K+nufft(m[g], u[g], v[g], 1/fov, 1/fov, N, Ny)*np.exp(-t*q)
    return K

def select(p, plane, M, box, w0=0., d=(.5e-3, .5e-3, 1e-3), blk=(16, 16, 6), margin=3200.):
    """Spin coordinates near the (possibly bent) slice: coarse blocks tested first. box: half extents along readout, phase, slice."""
    o, h, s = PLANES[plane]; st = [np.arange(-b+(q*k)/2, b, q*k) for b, q, k in zip(box, d, blk)]; C = [c.ravel() for c in np.meshgrid(*st, indexing='ij')]; n = dict(zip((o, h, s), C))
    c = [n[k] for k in 'xyz']; dB = M.dB(*c); f = GAMMA*(p['Gs']*1e-3*(M.F[s](*c)-w0)+dB); k = np.abs(f) < margin+GAMMA*p['Gs']*1e-3*7e-3
    off = np.meshgrid(*[(np.arange(b)-(b-1)/2)*q for b, q in zip(blk, d)], indexing='ij')
    q = {a: (n[a][k][:, None]+e.ravel()[None]).ravel() for a, e in zip((o, h, s), off)}; return [q[a] for a in 'xyz']
@lru_cache(None)
def _head(): return head()
def head_spins(p, plane, M, w0=0.):
    V, ax = _head(); r = select(p, plane, M, dict(axial=(.092, .110, .092), sagittal=(.110, .092, .092), coronal=(.092, .092, .110))[plane], w0)
    i = [np.round((q-a[0])/.5e-3).astype(int) for q, a in zip(r, ax)]; k = np.ones(r[0].size, bool)
    for a, v in zip(i, ax): k &= (a >= 0) & (a < v.size)
    L = np.zeros(r[0].size, np.uint8); L[k] = V[i[0][k], i[1][k], i[2][k]]; k = TAB[L, 0] > 0; return [q[k] for q in r], TAB[L[k]]
WATER = np.array([1, .3, .1, .08, 0.])
RODS = np.array([(a, b) for a in np.arange(-.12, .121, .02) for b in np.arange(-.12, .121, .02) if np.hypot(a, b) < .115])
def phantom_spins(p, plane, M, kind, w0=0., half=.09):
    """kind 'rods': 5 mm water rods along the slice axis on a 20 mm lattice (landmarks). 'grid': water disc with 2 mm gaps every 20 mm."""
    r = select(p, plane, M, (.125, .125, half), w0); o, h, s = PLANES[plane]; d = dict(zip('xyz', r)); a, b = d[o], d[h]; R = np.hypot(a, b); m = lambda c: (c+.01) % .02-.01
    k = (np.hypot(m(a), m(b)) < 2.5e-3) & (R < .118) if kind == 'rods' else (R < .115) & ~((np.minimum(np.abs(m(a)), np.abs(m(b))) < 1e-3) & (R < .112)); r = [q[k] for q in r]
    return r, np.tile(WATER, (r[0].size, 1))

# ---------------------------------------------------------------- prediction, measurement, correction
def predict(p, plane, M, a, b, w0=0., slice_bend=True):
    """Where true in-plane point (a,b) lands: slice height w solves W(r)+dB/Gs = w0, then u = U+dB/Gr, v = V."""
    o, h, s = PLANES[plane]; w = np.full(a.shape, float(w0)); mk = lambda w: [dict(zip((o, h, s), (a, b, w)))[k] for k in 'xyz']; g = lambda w: M.F[s](*mk(w))+M.dB(*mk(w))/(p['Gs']*1e-3)-w0
    if slice_bend:
        for _ in range(25): e = g(w); w = np.clip(w-np.clip(e/np.clip((g(w+1e-3)-e)/1e-3, .3, 3), -.01, .01), -.12, .12)
    dB = M.dB(*mk(w)); return M.F[o](*mk(w))+dB/(p['Gr']*1e-3), M.F[h](*mk(w)), w, dB
def landmarks(K, fov, up=4):
    """blob centroids (m) in an up-sampled, Hann-filtered magnitude picture; no knowledge of the fields"""
    ny, nx = K.shape; W = np.outer(.5+.5*np.cos(TP*pix(ny, 1/ny)), .5+.5*np.cos(TP*pix(nx, 1/nx))); Z = np.zeros((ny*up, nx*up), complex); a, b = (ny*up-ny)//2, (nx*up-nx)//2; Z[a:a+ny, b:b+nx] = K*W
    I = np.abs(ifft2c(Z)); pk = ndi.maximum_filter(I, int(13*up)); lab, n = ndi.label(I > .4*np.maximum(pk, .15*np.percentile(I, 99.5))); idx = np.arange(1, n+1)
    A = ndi.sum(I > 0, lab, idx); idx = idx[(A > 6*up*up) & (A < 120*up*up)]; c = np.array(ndi.center_of_mass(I, lab, idx)); return (c[:, ::-1]-np.array([nx*up//2, ny*up//2]))*fov/(nx*up)
def measure(p, plane, M, K, w0=0.):
    """match every rod to the nearest blob. A picture wraps round at the field-of-view edge, so a rod whose neighbour lands within 10 mm of it
    through the wrap is left out: the two blobs merge. returns true (n,2), found (n,2), predicted (n,2)"""
    L = landmarks(K, p['fov']); U, V, w, _ = predict(p, plane, M, RODS[:, 0], RODS[:, 1], w0); P = np.c_[U, V]; D = np.linalg.norm(P[:, None]-L[None], axis=2); j = D.argmin(1); d = D.min(1)
    W = np.abs(P[:, None]-P[None]); W = np.linalg.norm(np.minimum(W, np.abs(p['fov']-W)), axis=2)+np.eye(len(P)); clear = W.min(1) > 10e-3
    n = np.array([D[:, q].argmin() for q in j]); ok = clear & (d < 7e-3) & (n == np.arange(len(P))) & (np.abs(P) < p['fov']/2-4e-3).all(1) & (np.abs(w) < .085); return RODS[ok], L[j[ok]], P[ok]
def correct(I, p, plane, M, w0=0., slice_bend=True, use_b0=True):
    """Pull every true pixel from where the fields sent it; Jacobian restores brightness."""
    N, Ny = p['N'], p['Ny']; d = p['fov']/N; a, b = np.meshgrid(pix(N, d), pix(Ny, d)); m = M if use_b0 else Machine(M.F); U, V, w, _ = predict(p, plane, m, a, b, w0, slice_bend)
    J = np.gradient(U, d, axis=1)*np.gradient(V, d, axis=0)-np.gradient(U, d, axis=0)*np.gradient(V, d, axis=1)
    return np.maximum(ndi.map_coordinates(I, [V/d+Ny//2, U/d+N//2], order=3, cval=0), 0)*np.abs(J)
def picture(K): return np.abs(ifft2c(K))
