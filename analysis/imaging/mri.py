"""Imaging library: computed fields -> spins -> k-space -> picture. SI units.
Axes: x patient left-right (horizontal), y vertical (posterior -> anterior), z along the bore (feet -> head).
Fields are held as solid harmonics about isocentre (r0 = 0.225 m, basis in ../magnet/pertlib.py), so they
satisfy Laplace and can be evaluated at any spin. Effective coordinates X = Bz_Gx(r)/g_x etc. are the places
the gradients SAY a spin is; X = x only for a perfect coil. Phase = -2 pi gamma integral(Gx X + Gy Y + Gz Z + dB) dt."""
import os, sys, json, hashlib, numpy as np, numba as nb
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, '../magnet')]
import pertlib as PL
from params import GAMMA, B0
nb.set_num_threads(min(3, nb.config.NUMBA_NUM_THREADS)); R0 = PL.R0; TP = 2*np.pi
load = lambda p: json.load(open(os.path.join(H, p)))

# ---------------------------------------------------------------- fields
_nmkey = {k: i for i, k in enumerate(PL.nm(16))}
@nb.njit(parallel=True, fastmath=True, cache=True)
def _solid(x, y, z, c, nmax):
    """sum of Schmidt solid harmonics; c in the order of pertlib.nm(nmax). Upward recursion in n for each m."""
    out = np.empty(x.size); off = np.zeros((nmax+1, nmax+1), np.int64); i = 0
    for n in range(nmax+1):
        for m in range(n+1): off[n, m] = i; i += 2 if m else 1
    for p in nb.prange(x.size):
        X, Y, Z = x[p]/R0, y[p]/R0, z[p]/R0; r2 = X*X+Y*Y+Z*Z; s = 0.; cr, ci = 1., 0.; pm = 1.
        for m in range(nmax+1):
            if m: cr, ci = cr*X-ci*Y, cr*Y+ci*X; pm *= np.sqrt((2*m-1)/(2.*m)) if m > 1 else 1.
            a, b = 0., pm                                 # Schmidt P_{m-1}^m, P_m^m (solid)
            for n in range(m, nmax+1):
                o = off[n, m]; s += b*(c[o]*cr+(c[o+1]*ci if m else 0.))
                a, b = b, ((2*n+1)*Z*b-np.sqrt(float(n*n-m*m))*r2*a)/np.sqrt(float((n+1)**2-m*m))
        out[p] = s
    return out
class Field:
    """Bz map as solid harmonics (tesla, or metres for effective coordinates)."""
    def __init__(s, c): s.c = np.array(c, float); s.n = int(round(np.sqrt(s.c.size)))-1
    def __call__(s, x, y, z):
        x, y, z = np.broadcast_arrays(np.asarray(x, float), y, z); return _solid(x.ravel(), y.ravel(), z.ravel(), s.c, s.n).reshape(x.shape)
    def __add__(s, o):
        n = max(s.c.size, o.c.size); return Field(np.pad(s.c, (0, n-s.c.size))+np.pad(o.c, (0, n-o.c.size)))
    def __mul__(s, k): return Field(s.c*k)
    def drop(s, orders):
        """remove whole orders: 0 = centre frequency, 1 = linear (gradient offsets)."""
        n = np.array([k[0] for k in PL.nm(s.n)]); return Field(np.where(np.isin(n, orders), 0, s.c))
ZERO = Field([0.]); LIN = dict(x=Field([0, 0, R0, 0]), y=Field([0, 0, 0, R0]), z=Field([0, R0, 0, 0]))

def fit_map(ax, V, nmax=11, rmax=1.0445*R0):
    """least-squares harmonics of a gridded map inside r < rmax"""
    X = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3); k = np.linalg.norm(X, axis=1) < rmax
    A = PL.basis(X[k], nmax); c, *_ = np.linalg.lstsq(A, V.reshape(-1)[k], rcond=None); e = V.reshape(-1)[k]-A@c
    return c, np.abs(e).max()/np.abs(V.reshape(-1)[k]).max()

def _golay():
    """Stand-in until analysis/gradient/fields.npz lands: Golay saddles (120 deg) and a Maxwell pair, Biot-Savart. T/A."""
    ax = np.arange(-.24, .2401, .04); P = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3)
    def seg(Q):
        a, b = Q[:-1], Q[1:]; m = (a+b)/2; d = b-a; B = np.zeros(len(P))
        for mi, di in zip(m, d): r = P-mi; B += 1e-7*(di[0]*r[:, 1]-di[1]*r[:, 0])/np.linalg.norm(r, axis=1)**3
        return B
    def arc(a, z, p0, p1, n=60): p = np.linspace(p0, p1, n); return np.c_[a*np.cos(p), a*np.sin(p), 0*p+z]
    def saddle(a, c):
        B = 0
        for q in (1, -1):
            for s, cc in ((1, c), (-1, c+np.pi)):         # inner arcs at .389a, outer at 2.57a carry opposite current
                B = B+s*(seg(arc(a, q*.389*a, cc-np.pi/3, cc+np.pi/3))-seg(arc(a, q*2.57*a, cc-np.pi/3, cc+np.pi/3)))
        return B
    s = (len(ax),)*3; z = seg(arc(.359, .866*.359, 0, TP, 90))-seg(arc(.359, -.866*.359, 0, TP, 90))
    return ax, dict(GX=saddle(.345, 0.).reshape(s), GY=saddle(.352, np.pi/2).reshape(s), GZ=z.reshape(s))

def gradients():
    """Effective coordinate fields X, Y, Z (metres), sensitivity g (T/m/A), provenance."""
    f = os.path.join(H, '../gradient/fields.npz'); h = os.path.join(H, 'gradient_harmonics.json')
    if os.path.exists(f) and os.path.exists(h):
        d = json.load(open(h))
        if d['md5'] == hashlib.md5(open(f, 'rb').read()).hexdigest(): return {k: Field(v) for k, v in d['coef_m'].items()}, d['g_T_per_m_per_A'], d['source'], d['fit_rel_max']
    if os.path.exists(f): z = np.load(f); ax = z['ax']; M = {k: z[k] for k in ('GX', 'GY', 'GZ')}; src = 'analysis/gradient/fields.npz'
    else: ax, M = _golay(); src = 'STAND-IN Golay saddles + Maxwell pair (computed, not the machine coil)'
    F, g, fit = {}, {}, {}
    for k, i in (('GX', 2), ('GY', 3), ('GZ', 1)):
        c, fit[k] = fit_map(ax, np.asarray(M[k], float)); g[k] = c[i]/R0; c = c/g[k]; c[np.abs(c) < 1e-9] = 0; F[k[1].lower()] = Field(c)
    if os.path.exists(f):
        json.dump(dict(source=src, md5=hashlib.md5(open(f, 'rb').read()).hexdigest(), note='solid harmonics, order as pertlib.nm(11), r0 0.225 m; metres of effective coordinate',
          g_T_per_m_per_A={k: float(v) for k, v in g.items()}, fit_rel_max={k: float(v) for k, v in fit.items()}, coef_m={k: [float(f'{q:.5g}') for q in v.c] for k, v in F.items()}), open(h, 'w'))
    return F, g, src, fit

def b0_states():
    """Main field error, tesla: nominal / asbuilt / shimmed as solid harmonics, plus per-coil sensitivities (T/mm, T/mrad)."""
    d = load('../magnet/perturb_page.json'); st = {k: Field(np.array(v)*1e-6*B0) for k, v in d['states'].items()}
    return st, {n: {t: Field(np.array(c)*1e-6*B0) for t, c in v.items()} for n, v in d['basis'].items()}, d

# ---------------------------------------------------------------- head phantom (BrainWeb labels via KomaMRI, MIT)
# One change: skin T2 47 ms (as muscle; ASSUMED) instead of the table's 329 ms, which would make a face as bright as water on T2w.
# label: name, PD, T1 s, T2 s, T2* s, fat?     1.5 T values: KomaMRI default_brain_tissue_properties, after BrainWeb tissue_mr_parameters.txt
TISSUE = {0: ('air', 0, 1, .1, .1, 0), 23: ('CSF', 1, 2.569, .329, .058, 0), 46: ('grey matter', .86, .833, .083, .069, 0), 70: ('white matter', .77, .5, .07, .061, 0),
  93: ('fat', 1, .35, .07, .058, 1), 116: ('muscle', 1, .9, .047, .030, 0), 139: ('skin', 1, .569, .047, .030, 0), 162: ('skull', 0, 1, .1, .1, 0), 185: ('vessels', 0, 1, .1, .1, 0),
  209: ('connective/fat', .77, .5, .07, .061, 1), 232: ('dura', 1, 2.569, .329, .058, 0), 255: ('marrow', .77, .5, .07, .061, 0)}
LAB = list(TISSUE); NAMES = [TISSUE[k][0] for k in LAB]
TAB15 = np.array([TISSUE[k][1:] for k in LAB], float)    # PD T1 T2 T2* fat, at 1.5 T
FATHZ15 = -220.                                          # Hz at 1.5 T (KomaMRI)
# T1 grows with field as B0^p. White matter 0.382, grey 0.376, blood 0.340 (Rooney 2007, doi 10.1002/mrm.21122: fits over 0.2 to 7 T); CSF flat (same paper).
# ASSUMED: muscle, skin, dura-side tissue and marrow take the grey matter exponent; fat 0.2. T2 is kept (1.5 and 3 T values differ by less than
# their scatter: assumed); the reversible part of T2* scales with B0, since it comes from field differences inside a voxel.
T1POW = {'white matter': .382, 'grey matter': .376, 'muscle': .376, 'skin': .376, 'marrow': .376, 'fat': .2, 'connective/fat': .2}
def tissue_at(B):
    T = TAB15.copy(); k = B/1.5; T[:, 1] *= np.array([k**T1POW.get(n, 0.) for n in NAMES]); T[:, 3] = 1/(1/T[:, 2]+(1/TAB15[:, 3]-1/T[:, 2])*k); return T
TAB, FATHZ = tissue_at(B0), FATHZ15*B0/1.5
def RF_ETA():
    """uT per sqrt(W), loaded. If rf/ was computed for another field, scale by 1/frequency (sample loss dominates: rf.json)."""
    f = os.path.join(H, '../rf/rf.json'); d = json.load(open(f)); return float(d['eff_loaded_uT_per_sqrtW'])*(1. if abs(d['f0_MHz']*1e6/(GAMMA*B0)-1) < .02 else d['f0_MHz']*1e6/(GAMMA*B0))
def noise(p, eta, NF=1.):
    """sigma of re and im per k-space sample, in units of one voxel of water at equilibrium. Reciprocity: SNR = w M0 V eta / sqrt(2 k T df), so B0 squared at fixed eta, and about B0 once eta falls with frequency."""
    kB, hb, g = 1.380649e-23, 1.054571817e-34, TP*GAMMA; M0 = 6.69e28*g*g*hb*hb*B0/(4*kB*310); V = (p['fov']/p['N'])*(p['fov']/p['Ny'])*p['thick']; s = g*B0*M0*V*eta*1e-6/np.sqrt(2*kB*310/(p['dwell']*1e-3))*10**(-NF/20)
    return 1/s, dict(M0_A_per_m=M0, snr_per_sample=s, snr_water_voxel_full_signal=s*np.sqrt(p['N']*p['Ny']), eta_uT_per_sqrtW=eta, noise_figure_dB=NF, cls='computed from rf eta; noise figure and 310 K assumed; one average, body coil receives')
def head():
    """uint8 tissue index [x,y,z] at 0.5 mm, plus coordinate vectors (m). Isocentre = middle of the volume."""
    import scipy.io as io
    L = io.loadmat(os.path.join(H, 'phantom_src/brain3D.mat'))['data']; lut = np.zeros(256, np.uint8)
    for i, k in enumerate(LAB): lut[k] = i
    V = lut[L].transpose(1, 0, 2)                        # file: [posterior->anterior, left-right, feet->head]
    return V, [(np.arange(n)-(n-1)/2)*.5e-3 for n in V.shape]

# ---------------------------------------------------------------- Bloch
@nb.njit(parallel=True, fastmath=True, cache=True)
def bloch(M, b1x, b1y, dt, f, R1, R2, sc):
    """Rotate/relax every isochromat through a piecewise-constant field. M (N,3); b1 (T) per step; f (steps,N) or (1,N) Hz; sc = B1 scale.
    Left-handed precession dM/dt = gamma M x B, so off-resonance f gives phase -2 pi f t. Full rotation per step (not small-angle)."""
    N = M.shape[0]; ns = b1x.size; g = 2*np.pi*42.577478518e6
    for j in nb.prange(N):
        mx, my, mz = M[j]
        for s in range(ns):
            h = dt[s]; wx = g*b1x[s]*sc[j]; wy = g*b1y[s]*sc[j]; wz = 2*np.pi*f[s if f.shape[0] > 1 else 0, j]
            w = np.sqrt(wx*wx+wy*wy+wz*wz)
            if w > 0:
                nx, ny, nz = wx/w, wy/w, wz/w; a = -w*h; c, q = np.cos(a), np.sin(a); d = (nx*mx+ny*my+nz*mz)*(1-c)
                mx, my, mz = mx*c+(ny*mz-nz*my)*q+nx*d, my*c+(nz*mx-nx*mz)*q+ny*d, mz*c+(nx*my-ny*mx)*q+nz*d
            e2 = np.exp(-h*R2[j]); e1 = np.exp(-h*R1[j]); mx *= e2; my *= e2; mz = 1+(mz-1)*e1
        M[j, 0], M[j, 1], M[j, 2] = mx, my, mz

def sinc_pulse(flip, T=2.56e-3, tbw=4., n=256):
    """Hann-windowed sinc, midpoint samples: returns b1 (T), dt."""
    t = (np.arange(n)+.5)/n-.5; w = np.sinc(tbw*t)*(.5+.5*np.cos(TP*t)); dt = T/n
    return flip/(TP*GAMMA*w.sum()*dt)*w, dt
class RFTable:
    """Response of a pulse against off-resonance and B1 scale, from the Bloch integrator. Phase referred to the pulse centre.
    cxy: Mz=1 -> Mxy;  cz: Mz -> Mz;  cr: Mxy -> conj path (what survives crushers in a spin echo);  dz: Mxy -> Mz (what the 180 stores)."""
    F = np.linspace(-8000, 8000, 3201); S = np.linspace(.4, 1.6, 25)
    def __init__(s, flip, T=2.56e-3, tbw=4., phase=0.):
        b, dt = sinc_pulse(flip, T, tbw); s.T, s.tbw, s.b, s.dt = T, tbw, b, dt; F, S = np.meshgrid(s.F, s.S, indexing='ij'); n = F.size
        h = np.full(b.size, dt); z = np.zeros(n); un = np.exp(1j*TP*F.ravel()*T/2)
        def run(v): M = np.tile(np.array(v, float), (n, 1)); bloch(M, b*np.cos(phase), b*np.sin(phase), h, F.reshape(1, -1), z, z, S.ravel()); return M
        A, X, Y = run([0, 0, 1]), run([1, 0, 0]), run([0, 1, 0])
        s.cxy = ((A[:, 0]+1j*A[:, 1])*un).reshape(F.shape); s.cz = A[:, 2].reshape(F.shape)
        s.dz = (X[:, 2]+1j*Y[:, 2]).reshape(F.shape)*np.exp(-1j*TP*F*T/2)               # Mxy -> Mz: mz += Re(conj(dz) m), m referred to the pulse centre
        s.ca = (((X[:, 0]+1j*X[:, 1])-1j*(Y[:, 0]+1j*Y[:, 1]))/2).reshape(F.shape)*np.exp(1j*TP*F*T)      # Mxy -> Mxy, not conjugated
        s.cr = (((X[:, 0]+1j*X[:, 1])+1j*(Y[:, 0]+1j*Y[:, 1]))/2).reshape(F.shape)      # m+ = a m + b m*;  X: a+b, Y: i(a-b) -> b = (X+iY)/2
    def __call__(s, tab, f, sc):
        u = np.clip((f-s.F[0])/(s.F[1]-s.F[0]), 0, s.F.size-1.001); v = np.clip((sc-s.S[0])/(s.S[1]-s.S[0]), 0, s.S.size-1.001)
        i, j = u.astype(int), v.astype(int); u, v = u-i, v-j
        return (1-u)*((1-v)*tab[i, j]+v*tab[i, j+1])+u*((1-v)*tab[i+1, j]+v*tab[i+1, j+1])

@nb.njit(parallel=True, fastmath=True, cache=True)
def echo_all_paths(mz, cx, cz, q, dz, a, b, c, e1, e2, et, step, nth=16, nit=10):
    """Echo amplitude of a repeated spin echo, every pathway. The 180 stores part of the crushed transverse magnetisation as Mz (dz), and next
    repetition returns it through the 90 and as free decay of the 180 (c). Each spin is followed for nth crusher phases th; phase encoding moves
    th by `step` per repetition. Precession after the 180 undoes th, so the echo is mean(m_after exp(-i th)). mz: start value."""
    o = np.empty(mz.size, np.complex128); W = np.exp(-2j*np.pi*np.arange(nth)/nth)
    for j in nb.prange(mz.size):
        z = np.full(nth, mz[j]); s = 0j; cc, bj, aj = cx[j]*et[j], b[j], a[j]; dj = np.conj(dz[j]); u = np.exp(1j*step[j]*(nit-1)); du = np.exp(-1j*step[j])
        if abs(cx[j]) < 1e-3 and abs(c[j]) < 1e-3: o[j] = 0; continue
        for i in range(nit):
            for k in range(nth):
                w = u*W[k]; m = cc*z[k]*w; l = 1+(cz[j]*z[k]-1)*e1[j]
                if i == nit-1: s += (aj*m+bj*np.conj(m)+c[j]*l)*w
                z[k] = 1-e2[j]+e2[j]*(q[j]*l+(dj*m).real)
            u *= du
        o[j] = s/nth*et[j]
    return o

# ---------------------------------------------------------------- k-space
@nb.njit(parallel=True, fastmath=True, cache=True)
def dft_sum(re, im, u, v, r2, kx, ky, ts, t0):
    """Direct signal equation, no FFT: S(ky,kx) = sum_j m_j exp(-2 pi i (kx u_j + ky v_j)) exp(-(ts-t0) r2_j). O(N Nx Ny)."""
    nx, ny = kx.size, ky.size; R = np.zeros((ny, nx)); I = np.zeros((ny, nx)); n = u.size
    for l in nb.prange(ny):
        for j in range(n):
            p = -2*np.pi*(kx[0]*u[j]+ky[l]*v[j]); d = -2*np.pi*(kx[1]-kx[0])*u[j] if nx > 1 else 0.
            a = np.exp(-(ts[0]-t0)*r2[j]); e = np.exp(-(ts[1]-ts[0])*r2[j]) if nx > 1 else 1.; c, s = a*np.cos(p), a*np.sin(p); cd, sd = e*np.cos(d), e*np.sin(d); x, y = re[j], im[j]
            for i in range(nx): R[l, i] += x*c-y*s; I[l, i] += x*s+y*c; c, s = c*cd-s*sd, c*sd+s*cd
    return R+1j*I
def nufft(m, u, v, dkx, dky, nx, ny, x0=0., y0=0.):
    """same sum without T2 across the window, by finufft (type 1, eps 1e-6). kx=(i-nx/2+x0)dkx, ky=(l-ny/2+y0)dky."""
    import finufft
    if x0 or y0: m = m*np.exp(-2j*np.pi*(x0*dkx*u+y0*dky*v))
    w = lambda q: (q+np.pi) % TP-np.pi
    return finufft.nufft2d1(w(TP*dky*v), w(TP*dkx*u), m.astype(np.complex128), (ny, nx), isign=-1, eps=1e-6, nthreads=2)
def ifft2c(K): return np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(K)))
def pix(n, d): return (np.arange(n)-n//2)*d
