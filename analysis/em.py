"""Magnetostatics for circular coils: exact ring fields (elliptic integrals), Gauss-Legendre
over rectangular winding packs, and on-axis zonal harmonics. SI units. No fitted constants."""
import numpy as np
from scipy.special import ellipk, ellipe, eval_legendre
MU0 = 4e-7*np.pi

def ring(a, z0, r, z):
    """(Br,Bz) per ampere of a ring radius a at height z0. Broadcasts."""
    r = np.maximum(np.abs(r), 1e-9); dz = z-z0
    p = (a+r)**2+dz**2; q = (a-r)**2+dz**2
    k2 = 4*a*r/p; K = ellipk(k2); E = ellipe(k2)
    c = MU0/(2*np.pi*np.sqrt(p))
    Bz = c*(K+(a*a-r*r-dz*dz)/q*E)
    Br = c*dz/r*(-K+(a*a+r*r+dz*dz)/q*E)
    return Br, Bz

def aphi(a, z0, r, z):
    r = np.maximum(np.abs(r), 1e-9); p = (a+r)**2+(z-z0)**2
    k2 = 4*a*r/p
    return MU0/(np.pi*np.sqrt(k2))*np.sqrt(a/r)*((1-k2/2)*ellipk(k2)-ellipe(k2))

def pack_nodes(c, nr=8, nz=12):
    """c = (r1,r2,z1,z2,NI). Gauss nodes and ampere weights. nr, nz are the least it will use: a long or thick coil gets more, 8 per radius of length.
    A fixed count once made a 1.2 m coil read 21 ppm where the converged answer is 10.6 (validation/evenness.py)."""
    r1, r2, z1, z2, NI = c; nz = max(nz, int(np.ceil(8*(z2-z1)/r1))); nr = max(nr, int(np.ceil(8*(r2-r1)/r1)))
    x, w = np.polynomial.legendre.leggauss(nr); u, v = np.polynomial.legendre.leggauss(nz)
    R = (r1+r2)/2+(r2-r1)/2*x; Z = (z1+z2)/2+(z2-z1)/2*u
    RR, ZZ = np.meshgrid(R, Z, indexing='ij'); W = NI*np.outer(w, v)/4
    return RR.ravel(), ZZ.ravel(), W.ravel()

def field(coils, r, z, nr=8, nz=12):
    r = np.asarray(r, float); z = np.asarray(z, float); s = np.broadcast(r, z).shape
    r = np.broadcast_to(r, s).ravel(); z = np.broadcast_to(z, s).ravel()
    Br = np.zeros(r.size); Bz = np.zeros(r.size)
    for c in coils:
        a, z0, w = pack_nodes(c, nr, nz)
        for i in range(0, r.size, 4000):
            br, bz = ring(a[None], z0[None], r[i:i+4000, None], z[i:i+4000, None])
            Br[i:i+4000] += br@w; Bz[i:i+4000] += bz@w
    return Br.reshape(s), Bz.reshape(s)

def field_split(coils, r, z, m=8, nr=8, nz=12):
    """Accurate inside windings: subdivide each pack m x m."""
    out = []
    for r1, r2, z1, z2, NI in coils:
        R = np.linspace(r1, r2, m+1); Z = np.linspace(z1, z2, m+1)
        out += [(R[i], R[i+1], Z[j], Z[j+1], NI/m/m) for i in range(m) for j in range(m)]
    return field(out, r, z, nr, nz)

def zonal(coils, nmax=20, r0=0.25, nr=8, nz=16):
    """b_n such that Bz(r,th)=sum b_n (r/r0)^n P_n(cos th), in tesla."""
    b = np.zeros(nmax+1)
    for c in coils:
        a, z0, w = pack_nodes(c, nr, nz); R = np.hypot(a, z0); ca = z0/R; s2 = (a/R)**2
        for n in range(nmax+1):
            m = n+1  # P'_m(x) = m (x P_m - P_{m-1})/(x^2-1)
            dP = m*(ca*eval_legendre(m, ca)-eval_legendre(m-1, ca))/(ca*ca-1)
            b[n] += np.sum(w*MU0/(2*R)*s2*dP*(r0/R)**n)
    return b
