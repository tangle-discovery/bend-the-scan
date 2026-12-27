"""Field of circular winding packs moved off their nominal place, and real solid harmonics.

Harmonics: Bz(r,th,ph) = sum_nm (r/r0)^n S_n^m(cos th) [A_nm cos(m ph) + B_nm sin(m ph)],  r0 = 0.225 m,
S_n^m = Schmidt semi-normalised associated Legendre WITHOUT the Condon-Shortley sign, so S_n^0 = P_n and
A_11 (r/r0) S_1^1 cos(ph) = A_11 x/r0, B_11 -> y/r0, A_10 -> z/r0. Coefficients are in tesla."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from math import factorial
from scipy.special import lpmv
from params import *
from em import field
R0 = DSV/2
C = coil_list(); NAMES = [n for n, _ in C]; PK = dict(C)

def bz_moved(c, P, dx=0., dy=0., dz=0., tx=0., ty=0., dr=0., dh=0., nr=6, nz=12):
    """Bz at points P (N,3) of pack c moved by (dx,dy,dz), tilted tx,ty rad about x,y through its own
    centre, radius grown by dr (turns kept), axial length grown by dh (turns kept)."""
    r1, r2, z1, z2, NI = c; zc = (z1+z2)/2; h = (z2-z1+dh)/2
    k = (r1+dr, r2+dr, -h, h, NI)
    q = P-np.array([dx, dy, zc+dz])
    a = np.hypot(tx, ty)
    if a:
        u = np.array([tx, ty, 0])/a; K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
        M = np.eye(3)+np.sin(a)*K+(1-np.cos(a))*K@K; q = q@M       # M^T q : into the coil frame
    rho = np.hypot(q[:, 0], q[:, 1]); br, bz = field([k], rho, q[:, 2], nr, nz)
    if not a: return bz
    with np.errstate(all='ignore'): e = np.where(rho[:, None] > 1e-9, q[:, :2]/rho[:, None], 0)
    return M[2, 0]*br*e[:, 0]+M[2, 1]*br*e[:, 1]+M[2, 2]*bz

def nm(nmax): return [(n, m, s) for n in range(nmax+1) for m in range(n+1) for s in ((1, -1) if m else (1,))]
def label(n, m, s): return f'{"A" if s > 0 else "B"}{n}_{m}'
def basis(P, nmax, r0=R0):
    r = np.linalg.norm(P, axis=1); ct = np.where(r > 1e-12, P[:, 2]/np.maximum(r, 1e-12), 1.); ph = np.arctan2(P[:, 1], P[:, 0]); o = []
    for n, m, s in nm(nmax):
        N = np.sqrt((2 if m else 1)*factorial(n-m)/factorial(n+m))*(-1)**m
        o.append((r/r0)**n*N*lpmv(m, n, ct)*(np.cos(m*ph) if s > 0 else np.sin(m*ph)))
    return np.array(o).T
def sphere(nt=20, nph=36, R=R0):
    """Gauss x uniform nodes: exact quadrature up to degree 2 nt - 1."""
    x, w = np.polynomial.legendre.leggauss(nt); ph = np.arange(nph)*2*np.pi/nph
    X, F = np.meshgrid(x, ph, indexing='ij'); s = np.sqrt(1-X*X)
    P = R*np.c_[(s*np.cos(F)).ravel(), (s*np.sin(F)).ravel(), X.ravel()]
    return P, (np.repeat(w, nph)/nph/2)
def harm(B, P, W, nmax):
    """Project surface values on S_nm: <S S'> = delta/(2n+1) on the unit sphere."""
    n = np.array([k[0] for k in nm(nmax)]); return (basis(P, nmax).T@(W*B))*(2*n+1)
def pp(B): return (B.max()-B.min())/B0*1e6
def vrms(h, nmax):
    n = np.array([k[0] for k in nm(nmax)]); q = h**2/(2*n+1)*3/(2*n+3); return np.sqrt(q[1:].sum())/B0*1e6
def dense(nt=37, nph=48, R=R0):
    """Even grid that includes both poles (Gauss nodes miss the poles, where the design's own error peaks)."""
    t = np.linspace(0, np.pi, nt)[1:-1]; f = np.arange(nph)*2*np.pi/nph; T, F = np.meshgrid(t, f, indexing='ij')
    return R*np.r_[np.c_[(np.sin(T)*np.cos(F)).ravel(), (np.sin(T)*np.sin(F)).ravel(), np.cos(T).ravel()], [[0, 0, 1], [0, 0, -1]]]
