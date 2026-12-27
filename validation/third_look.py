"""The sums of an independent reader, an AI agent that had packed and designed none of this. It imports none of our programs.
Reads design.json, parts.csv, the head's tissue map and the stored list of heat leaks; prints what the README says beside what comes out here.
Taken from the files as they stand: the wire spacing, the masses of the parts, the heat leaks. python validation/third_look.py   (two seconds, numpy and scipy)"""
import csv, json, os, numpy as np
from scipy.special import ellipk, ellipe
H = os.path.dirname(os.path.abspath(__file__))+'/../'; J = lambda f: json.load(open(H+f)); D = J('design.json'); I = D['I_OP']; MU = 4e-7*np.pi; PZ, PR = 2.10e-3, 1.50e-3
packs = [(n+t, N, L, q*z, ri, s) for n, N, L, z, ri, s in D['COILS']+[D['CENTRE']] for q, t in (((1, '+'), (-1, '-')) if z else ((1, ''),))]
def say(what, readme, here): print(f'{what:62s} README {readme:>10s}   here {here}')

# 1. every turn a ring on the axis: the textbook formula for the middle, a series of Legendre polynomials for the rest
def rings(name=None, dz=0.):
    out = []
    for n, N, L, z, ri, s in packs:
        a, b = np.meshgrid(ri+(np.arange(L)+.5)*PR, z+(dz if n == name else 0)+(np.arange(N)-(N-1)/2)*PZ); out.append(np.c_[a.ravel(), b.ravel(), np.full(a.size, s)])
    return np.vstack(out).T
def series(T, top=40, r0=.225):
    a, z, s = T; R = np.hypot(a, z); c = z/R; P = [np.ones_like(c), c]; b = []
    for n in range(2, top+3): P.append(((2*n-1)*c*P[-1]-(n-1)*P[-2])/n)
    for n in range(top+1): b.append(np.sum(MU*I*s/(2*R)*(a/R)**2*(n+1)*(P[n]-c*P[n+1])/(1-c*c)*(r0/R)**n))
    return np.array(b)
def Bz(b, r, c, r0=.225):
    P = [np.ones_like(c), c]
    for n in range(2, len(b)): P.append(((2*n-1)*c*P[-1]-(n-1)*P[-2])/n)
    return sum(b[n]*(r/r0)**n*P[n] for n in range(len(b)))
T = rings(); a, z, s = T; B0 = np.sum(MU*I*s*a**2/2/(a**2+z**2)**1.5); b, b1 = series(T), series(rings('M3+', 1e-3)); c = np.cos(np.linspace(0, np.pi, 2001))
say('turns, and km of wire', '13,064 50.9', f'{len(a):,} {2*np.pi*a.sum()/1e3:.1f}'); say('field at the centre, T', '1.5', f'{B0:.4f}')
say('unevenness over 45 cm as designed, parts in a million', '7.8', f'{np.ptp(Bz(b, .225, c))/B0*1e6:.2f}'); say('the same with one end coil 1 mm off', '810', f'{np.ptp(Bz(b1, .225, c))/B0*1e6:.0f}')

# 2. how far the head moves in the scan: field error over the 5 mT/m that marks the place, side view, only tissue that gives a signal
q = J('analysis/imaging/page_phantom.json'); m = q['maps']['256']; v = np.array(m['sagittal']).reshape(-1, 2); S = np.repeat(v[:, 0], v[:, 1]).reshape(256, 256); x = (np.arange(256)-127.5)*m['d_m']; Y, Z = np.meshgrid(x, -x)
k = (S > 0) & ~np.isin(S, [int(i) for i, t in q['tissues'].items() if t['PD'] == 0]); y, z_ = Y[k], Z[k]; r = np.hypot(y, z_); e = Bz(b1-b, r, z_/r); X = np.c_[np.ones_like(y), y, z_]
say('the scan with that coil 1 mm off: mm out of place at most', '49', f'{np.abs(e-e.mean()).max()/5e-3*1e3:.1f}'); say('the same after the scanner has corrected what it can', '5.7', f'{np.abs(e-X@np.linalg.lstsq(X, e, rcond=None)[0]).max()/5e-3*1e3:.2f}')

# 3. pull and energy from Maxwell's mutual inductance of rings, each coil cut into cells of 12 mm or less
def M(a, za, c, zc): h = (a+c)**2+(za-zc)**2; m = 4*a*c/h; k = np.sqrt(m); return MU*np.sqrt(a*c)*((2/k-k)*ellipk(m)-2/k*ellipe(m))
def cells(p, dz=0.):
    _, N, L, z, ri, s = p; nr, nz = max(2, int(np.ceil(L*PR/.012))), max(2, int(np.ceil(N*PZ/.012))); h, w = N*PZ/nz, L*PR/nr
    a, b = np.meshgrid(ri+(np.arange(nr)+.5)*w, z+dz+(np.arange(nz)-(nz-1)/2)*h); return a.ravel(), b.ravel(), np.full(a.size, s*N*L/a.size), h, w
F = [cells(p) for p in packs]; mutual = lambda A, B: sum(A[2][i]*np.sum(B[2]*M(A[0][i], A[1][i], B[0], B[1])) for i in range(len(A[0])))
i3 = [p[0] for p in packs].index('M3+'); e_ = 5e-4; up, dn = cells(packs[i3], e_), cells(packs[i3], -e_); pull = sum(mutual(up, F[j])-mutual(dn, F[j]) for j in range(len(F)) if j != i3)/(2*e_)*I*I
def own(A):                                                                       # a ring of rectangular section: Maxwell's mean distance of the section from itself
    a, z, n, h, w = A; g = np.exp(.5*np.log(h*h+w*w)-25/12+2/3*(w/h*np.arctan(h/w)+h/w*np.arctan(w/h))-(w*w/h/h*np.log(1+h*h/w/w)+h*h/w/w*np.log(1+w*w/h/h))/12)
    return sum(n[i]*np.sum(np.delete(n*M(a[i], z[i], a, np.where(np.arange(len(a)) == i, z+1e-3, z)), i))+n[i]**2*MU*a[i]*(np.log(8*a[i]/g)-2) for i in range(len(a)))
Lh = sum(own(A) for A in F)+2*sum(mutual(F[i], F[j]) for i in range(len(F)) for j in range(i))
say('pull on an end coil, kN (minus: towards the middle)', '981', f'{pull/1e3:.0f}'); say('energy in the field, MJ', '3.37', f'{Lh*I*I/2e6:.3f}')

# 4. two sums anybody can do with a pencil
P = list(csv.DictReader(open(H+'parts.csv'))); kg = sum(float(p['mass_kg'] or 0) for p in P if not p['id'].startswith('x_') or p['id'] == 'x_helium'); W = J('analysis/cryo/heat.json'); w = sum(W['budget_4K_W'].values())
say('weight of the scanner with its helium, t', '8.1', f'{kg/1e3:.3f}'); say('heat reaching the helium, W, sum of the leaks', '1.38', f'{w:.3f}'); say('what the cold head has to spare, W', '0.18', f"{W['balance']['capacity_at_recondenser_4p05K_W']-w:.3f}")
