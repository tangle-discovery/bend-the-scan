"""A second look at the magnet that shares no code with the rest: every one of the 13,064 turns is a thin loop, summed with elliptic integrals.
Reads only design.json and the wire spacing. python validation/second_look.py   (a few seconds, numpy and scipy) -> validation/second_look.json"""
import json, os, numpy as np
from scipy.special import ellipk, ellipe
H = os.path.dirname(os.path.abspath(__file__)); D = json.load(open(H+'/../design.json')); PZ, PR = 2.10e-3, 1.50e-3; I = D['I_OP']; MU = 4e-7*np.pi
def turns(shift={}):
    r, z, s, n = [], [], [], []
    for name, N, L, zc, ri, sign in D['COILS']+[D['CENTRE']]:
        for q, tag in ((1, '+'), (-1, '-')) if zc else ((1, ''),):
            Z, R = np.meshgrid(q*zc+shift.get(name+tag, 0)+(np.arange(N)-(N-1)/2)*PZ, ri+(np.arange(L)+.5)*PR)
            r.append(R.ravel()); z.append(Z.ravel()); s.append(np.full(R.size, float(sign))); n += [name+tag]*R.size
    return np.concatenate(r), np.concatenate(z), np.concatenate(s), np.array(n)
def field(T, rho, zed):
    """Bz and Br of all loops at points (rho, z)"""
    a, z0, s, _ = T; Bz, Br = np.zeros(len(rho)), np.zeros(len(rho))
    for i, (p, z) in enumerate(zip(rho, zed)):
        d = z-z0; q = (a+p)**2+d*d; m = 4*a*p/q; K, E = ellipk(m), ellipe(m); g = (a-p)**2+d*d; c = MU*I*s/(2*np.pi*np.sqrt(q))
        Bz[i] = np.sum(c*(K+(a*a-p*p-d*d)/g*E)); Br[i] = np.sum(c*d/p*(-K+(a*a+p*p+d*d)/g*E)) if p > 1e-9 else 0.
    return Bz, Br
def ppm(T, R=D['DSV']/2, n=241):
    t = np.linspace(0, np.pi, n); bz, br = field(T, R*np.sin(t), R*np.cos(t)); b = np.hypot(bz, br); return (b.max()-b.min())/abs(field(T, np.zeros(1), np.zeros(1))[0][0])*1e6
T = turns(); r, z, s, n = T; out = {'turns': len(r), 'wire_km': float(2*np.pi*r.sum()/1e3), 'B0_T': float(field(T, np.zeros(1), np.zeros(1))[0][0])}
out['ppm_45cm'] = float(ppm(T)); out['ppm_45cm_M3_moved_1mm'] = float(ppm(turns({'M3+': 1e-3})))
def pull(name):                                            # what all the other coils do to this one, along the bore
    me, he = n == name, n != name; _, Br = field((r[he], z[he], s[he], None), r[me], z[me]); return float(np.sum(-2*np.pi*r[me]*I*s[me]*Br)/1e3)
out['pull_kN'] = {k: pull(k) for k in ('M3+', 'S1+')}
def line(ax):                                              # 5 gauss
    lo, hi = 1.5, 8.
    for _ in range(40):
        m = (lo+hi)/2; bz, br = field(T, np.array([m if ax == 'r' else 0.]), np.array([m if ax == 'z' else 0.])); lo, hi = (m, hi) if np.hypot(bz, br)[0] > 5e-4 else (lo, m)
    return lo
out['five_gauss_m'] = {'sideways': line('r'), 'along': line('z')}
print(json.dumps(out, indent=1)); json.dump(out, open(H+'/second_look.json', 'w'), indent=1)
