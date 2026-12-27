"""What a passing lift, or a passing tram, does at the centre of our magnet. Writes lift_tram.json. Seconds.
A lift is a box of steel sheet. In a weak field it behaves as a dipole m = ALPHA*B, ALPHA in A m2 per tesla.
ALPHA is not guessed from tonnes: it is set from the published measurement of 1000 nT at 5 m with no magnet near
(ISMRM 2020 abstract 4231), taking the driving field as the Earth's 50 uT and the reading as end-on. ALPHA could be off by 2 either way.
The persistent coils keep their flux, so they answer every outside change; that answer is computed by reciprocity:
flux linked by the coils from dipole m at x = m . b(x), b = our magnet's field per ampere at x."""
import json, os, sys; import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/..'); from em import *; from params import *
full = [c for _, c in coil_list()]; bare = [c for n, c in coil_list() if n[0] == 'M']; L = json.load(open(H+'/../magnet/magnet.json'))['L_H']
def self_L(cs):                                                   # energy/I2 scaling for the unshielded set: mutual sum over fine rings
    N = [pack_nodes(c, 6, 10) for c in cs]; a = np.concatenate([n[0] for n in N]); z = np.concatenate([n[1] for n in N]); w = np.concatenate([n[2] for n in N])/I_OP
    M = np.zeros((len(a), len(a)))
    for i in range(len(a)):
        d = np.where(np.arange(len(a)) == i, 3e-3, 0)              # own cell: ring displaced by about half a cell
        M[i] = 2*np.pi*a*aphi(a[i], z[i]+d, a, z)
    return w@M@w
Lf, Lb = self_L(full), self_L(bare); EARTH = 50e-6
ALPHA = 1000e-9*5**3*4*np.pi/(2*MU0)/EARTH                       # A m2 per T
def bf(cs, x, y=0.): br, bz = field(cs, np.array([x]), np.array([y])); return float(br[0]), float(bz[0])
def shift(cs, Lc, r, z, earth=True, own=True):
    """(drop-in shift at centre, shift with the coils' answer), T, from a lift at radius r, height z along the bore."""
    br, bz = bf(cs, r, z); mz = ALPHA*(bz*own); mr = ALPHA*(br*own); 
    if earth: mz += ALPHA*EARTH                                  # worst case: the Earth's share lies along the bore
    d = np.hypot(r, z); direct = MU0/(4*np.pi)*(3*(mr*r+mz*z)*z/d**5-mz/d**3)
    dI = -(mr*br+mz*bz)/I_OP/Lc; b0 = bf(cs, 1e-6)[1]/I_OP; return direct, direct+dI*b0, np.hypot(br, bz)
out = dict(L_check_H=[Lf, L], L_unshielded_H=Lb, alpha_Am2_per_T=ALPHA, equivalent_box_m3=ALPHA*MU0/3); T = {}
for tag, cs, Lc, s in (('shielded', full, L, 1.), ('main coils alone', bare, Lb, 1.)):
    for ax in ('beside', 'end-on'):
        R = []
        for d in (4, 5, 6, 8, 10, 15, 20, 30):
            p = (d, 0.) if ax == 'beside' else (1e-6, float(d)); o = shift(cs, Lc, *p, earth=False); e = shift(cs, Lc, *p, own=False); q = shift(cs, Lc, p[0]*1.05, p[1]*1.05, earth=False)
            R.append(dict(distance_m=d, stray_uT=o[2]*1e6, own_field_nT=o[0]*1e9, earth_nT=e[0]*1e9, own_with_coils_nT=o[1]*1e9, earth_with_coils_nT=e[1]*1e9, exponent_own=float(np.log(abs(o[0]/q[0]))/np.log(1.05))))
        T[f'{tag}, {ax}'] = R; print(tag, ax); [print('  ', {k: float(f'{v:.3g}') for k, v in x.items()}) for x in R]
# uniform outside field along the bore: how much survives at the centre
def uni(cs, Lc): 
    F = sum((w*np.pi*a*a).sum() for a, z, w in (pack_nodes(c) for c in cs))/I_OP; return 1-F/Lc*bf(cs, 1e-6)[1]/I_OP
out['uniform_field_that_survives'] = dict(shielded=uni(full, L), main_coils_alone=uni(bare, Lb)); print(out)
# tram: overhead wire carrying I, rails h below carrying it back except a part f that leaks and does not come back nearby. Straight endless line, magnet at rail height.
# The two parts point different ways: wire against rails gives a field level and square to the rails (1/d2); the missing part gives a vertical field (1/d).
# An earlier version of this file added them together. That was wrong.
I, h, f = 1000., 5., .1; tr = {}; k = MU0/(2*np.pi)
def tram(d, f):
    r2 = d*d+h*h; return k*I*h/r2, abs(k*I*(d/r2-(1-f)/d))         # level and square to the rails, vertical; tesla
for d in (20, 50, 100, 200, 500):
    lev, ver = tram(d, f); tr[d] = dict(level_nT=lev*1e9, vertical_nT=ver*1e9, tube_across_rails_Hz=lev*GAMMA, tube_along_rails_Hz=(lev**2+ver**2)/2/B0*GAMMA, open_magnet_vertical_field_Hz=ver*GAMMA)
out['tram_1000A'] = tr; far = 21e3; out['bauer_1906'] = dict(half_gamma_Hz=.5e-9*GAMMA, distance_m=far, lost_current_needed_A=.5e-9*far/k, field_if_all_came_back_nT=tram(far, 0.)[0]*1e9)
print(json.dumps(tr, indent=0), out['bauer_1906']); out['table'] = T; json.dump(out, open(H+'/lift_tram.json', 'w'), indent=1)
