"""Stream-function design of the actively shielded X, Y, Z gradient coils.
Current sheets on six cylinders. psi = f(z) cos(m phi); f = sum c_n sin/cos series vanishing at the ends.
Fields, stored energy, resistive loss, stray field and eddy response by Fourier-Bessel integrals (Turner-Bowley form).
Weighted least squares with equality constraints (unit gradient, zero net force in the real main field).
Then contour at whole turns -> closed copper loops. Writes patterns.json, design.npz. SI units."""
import sys, os, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..'))
from scipy.special import iv, kv, ivp, kvp
import params as P, em
MU0 = em.MU0; RHO20 = 1.72e-8
# ---- geometry: everything follows params.py / design.json ----
SC = P.R_GX/.345                                   # size relative to the reference coil: scales grids and penalty weights, not the physics
RD = P.DSV/2; LP, LS = P.L_GRAD/2-.015, P.L_GRAD/2-.010      # imaging radius; winding half lengths leave 15 and 10 mm at the ends
R_EDDY = P.R_BORE_WARM+.020                        # first cold conducting cylinder (radiation shield)
ZTOP = P.L_GRAD/2+.30                              # shield is judged out to here
K = (np.linspace(0, 260, 1301)+1e-3)/SC; DK = K[1]-K[0]; WK = np.full(K.size, DK); WK[0] = WK[-1] = DK/2
NZ = 300; XG, WG = np.polynomial.legendre.leggauss(NZ)

class Sheet:
    """axis 'X' (m=1, f odd in z) or 'Z' (m=0, f even). Lh = half length of the winding."""
    def __init__(s, axis, a, Lh, nb, t):
        s.m = 0 if axis == 'Z' else 1; s.axis, s.a, s.Lh, s.nb, s.t = axis, a, Lh, nb, t
        n = np.arange(1, nb+1); s.q = (n*np.pi if s.m else (n-.5)*np.pi)/Lh
        s.z = Lh*(1+XG)/2; s.wz = Lh*WG/2
        s.J = s.dpsi(s.z)                                   # Jphi = df/dz on z>=0, (nz, nb)
        g = np.cos if s.m else np.sin
        s.Jk = 2*(g(np.outer(K, s.z))*s.wz)@s.J               # half-range transform
    def psi(s, z):
        z = np.atleast_1d(z); g = np.sin if s.m else np.cos
        return g(np.outer(z, s.q))*(np.abs(z) <= s.Lh)[:, None]
    def dpsi(s, z):
        z = np.atleast_1d(z); g = np.cos if s.m else (lambda x: -np.sin(x))
        return s.q*g(np.outer(z, s.q))*(np.abs(z) <= s.Lh)[:, None]
    def bz(s, r, z):
        """Bz amplitude (times cos m phi) at points inside or outside."""
        g = np.cos if s.m else np.sin; kr = np.outer(r, K); rad = np.where((r < s.a)[:, None],
            -K*np.nan_to_num(iv(s.m, kr)*kvp(s.m, K*s.a)), -K*np.nan_to_num(kv(s.m, np.maximum(kr, 1e-9))*ivp(s.m, K*s.a)))
        return MU0*s.a/np.pi*(rad*g(np.outer(z, K))*WK)@s.Jk
    def br_out(s, b, z):
        """Br amplitude (times cos m phi) on cylinder b > a."""
        # Br = -mu0 a K'm(kb) I'm(ka) * k * (J transform); z-parity: m=1 odd, m=0 even
        g = np.sin if s.m else (lambda x: -np.cos(x))
        return MU0*s.a/np.pi*(-K*kvp(s.m, K*b)*ivp(s.m, K*s.a)*g(np.outer(z, K))*WK)@s.Jk
    def loss(s):
        """integral |J|^2 dA (A^2) quadratic form"""
        c = np.pi if s.m else 2*np.pi; M = 2*c*s.a*(s.J.T*s.wz)@s.J
        if s.m: f = s.psi(s.z)/s.a; M = M+2*c*s.a*(f.T*s.wz)@f
        return M

def mutual(s1, s2):
    lo, hi = (s1, s2) if s1.a <= s2.a else (s2, s1)
    M = -2*MU0*lo.a*hi.a*(1 if lo.m == 0 else .5)*(lo.Jk.T*(WK*ivp(lo.m, K*lo.a)*kvp(lo.m, K*hi.a)))@hi.Jk
    return M if lo is s1 else M.T

def force_vec(s):
    """net force per unit coefficient in the main field (x-force for m=1, z-force for m=0), both halves summed"""
    Br, Bz = em.field([c for _, c in P.coil_list()], np.full(NZ, s.a), s.z)
    if s.m == 0: return -2*2*np.pi*s.a*((s.wz*Br)@s.J)      # F = J x B : Fz = -Jphi*Br
    # Fx = int (Jphi Bz) cos phi cos phi ; Jz*Br acts azimuthally: J x B |phi = Jz Br, x-part = -sin phi * Jz Br
    # Jz = -(1/a) dpsi/dphi = f sin(phi)/a
    return 2*np.pi*s.a*((s.wz*Bz)@s.J-(s.wz*Br)@(s.psi(s.z)/s.a))

def dsv_points(R=RD, n=11, nr=5):
    u = np.linspace(0, 1, n); pts = [(R*f*np.sqrt(1-x*x), R*f*x) for f in np.linspace(1/nr, 1, nr) for x in u]
    return np.array(pts)

def solve(axis, ap, as_, Lp, Ls, nbp=14, nbs=14, wL=1e-4, wP=1e-4, wS=.01, tp=4e-3, ts=4e-3, peak=3e-3, mm=4, its=25):
    p, s = Sheet(axis, ap, Lp, nbp, tp), Sheet(axis, as_, Ls, nbs, ts)
    pts = dsv_points(); pts = pts[pts[:, 0] > 1e-3] if p.m else pts[pts[:, 1] > 1e-3]
    B = np.hstack([p.bz(*pts.T), s.bz(*pts.T)]); tgt = pts[:, 0] if p.m else pts[:, 1]
    zz = np.linspace(0, ZTOP, 81); S = np.hstack([p.br_out(R_EDDY, zz), s.br_out(R_EDDY, zz)])
    Lm = np.block([[mutual(p, p), mutual(p, s)], [mutual(s, p), mutual(s, s)]])
    Pm = np.zeros_like(Lm); Pm[:nbp, :nbp] = p.loss()/tp; Pm[nbp:, nbp:] = s.loss()/ts; Pm *= RHO20
    F = np.concatenate([force_vec(p), force_vec(s)])
    h0 = .02*SC; small = np.array([[h0, 0.]]) if p.m else np.array([[0., h0]])
    g0 = np.hstack([p.bz(*small.T), s.bz(*small.T)])[0]/h0
    A = np.vstack([g0*1., F*1e-6]); rhs = np.array([1e-3, 0.])       # design at 1 mT/m
    we = np.ones(len(pts))/len(pts)
    Q1 = wL*Lm/(6e-2*SC**5)+wP*Pm/(1e-2*SC**4)+wS*1e6*(S.T@S)/len(zz)/(.002*SC)**2
    extra = np.zeros_like(Q1); wj = None
    Jrows = np.zeros((2*NZ, nbp+nbs)); Jrows[:NZ, :nbp] = p.J; Jrows[NZ:, nbp:] = s.J
    for it in range(its):
        Q0 = Q1+1e6*(B.T*we)@B/(.01*RD/.225)**2; q = 1e6*B.T@(we*tgt*1e-3)/(.01*RD/.225)**2
        KKT = np.block([[Q0+extra, A.T], [A, np.zeros((2, 2))]]); d = np.sqrt(np.abs(np.diag(KKT))); d[d == 0] = 1; d[-2:] = 1
        c = np.linalg.lstsq(KKT/np.outer(d, d), np.concatenate([q, rhs])/d, rcond=1e-15)[0]/d; c = c[:nbp+nbs]
        e = np.abs(B@c-tgt*1e-3); w = (e/e.max())**mm; we = .6*we+.4*w/w.sum()
        if peak:
            j = np.abs(Jrows@c); w = (j/j.max())**6; wj = w if wj is None else .5*wj+.5*w
            extra = peak*(Jrows.T*wj)@Jrows/NZ/(50.*SC)**2
    c = c/1e-3                                                       # now per 1 T/m
    err = B@c-tgt; r = dict(p=p, s=s, cp=c[:nbp], cs=c[nbp:], LI2=c@Lm@c, PI2=c@Pm@c, F=F@c,
        dev=np.abs(err).max()/RD, stray=np.abs(S@c).max(), Jp=np.abs(p.J@c[:nbp]).max(), Js=np.abs(s.J@c[nbp:]).max())
    return r

