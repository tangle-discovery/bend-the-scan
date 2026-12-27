"""How the field over the imaging sphere answers to each way a coil can be wrong. Writes sens.npz (response maps) and sensitivity.json.
Units: mm for moves, mrad for tilt. dr = whole coil grows in radius, dh = pack gets longer (same turns), ov = cos 2phi and sin 2phi ovality amplitude."""
import json; from shimlib import *; H = os.path.dirname(os.path.abspath(__file__))
D, (G, W) = DP; P = np.r_[D, G]; nd = len(D); d = 1e-3
KW = dict(dz='dz', dx='dx', dy='dy', tx='tx', ty='ty', dr='dr', dh='dh')
def oval(k, P, ph0, d=1e-3, nseg=144):
    """first-order change for r -> r + d cos 2(phi-ph0): central difference of 3D Biot-Savart polygons on a 2 x 6 node pack."""
    a, h, w = pack_nodes(k, 2, 6); f = (np.arange(nseg)+.5)*2*np.pi/nseg; o = 0
    for s in (1, -1):
        r = a[:, None]+s*d*np.cos(2*(f-ph0)); rp = -2*s*d*np.sin(2*(f-ph0)); X, Y = r*np.cos(f), r*np.sin(f); tx, ty = rp*np.cos(f)-Y, rp*np.sin(f)+X
        for i in range(len(a)):
            dx, dy, dz = P[:, :1]-X[i], P[:, 1:2]-Y[i], P[:, 2:3]-h[i]
            o = o+s*w[i]*1e-7*((tx[i]*dy-ty[i]*dx)/(dx*dx+dy*dy+dz*dz)**1.5).sum(1)*2*np.pi/nseg
    return o/2
def turn_scatter(n, nmax=16):
    """1 s.d. of each zonal term (ppm at the imaging sphere) for 0.1 mm random error of every turn, and of every whole layer in radius."""
    N, L = {c[0]: (c[1], c[2]) for c in COILS+[CENTRE]}[n.rstrip('+-')]; r1, r2, z1, z2, NI = PK[n]
    A, Z = np.meshgrid(r1+(np.arange(L)+.5)*PITCH_R, z1+(np.arange(N)+.5)*PITCH_Z, indexing='ij'); I = NI/N/L; q = 1e-4
    def b(a, z):
        R = np.hypot(a, z); c = z/R; o = []
        for m in range(1, nmax+2): o.append(I*MU0/2/R*(a/R)**2*m*(c*eval_legendre(m, c)-eval_legendre(m-1, c))/(c*c-1)*(R0/R)**(m-1))
        return np.array(o)/B0*1e6
    ga = (b(A+q, Z)-b(A-q, Z))/2; gz = (b(A, Z+q)-b(A, Z-q))/2
    return np.sqrt((ga**2+gz**2).sum((1, 2))), np.sqrt((ga.sum(2)**2).sum(1)), abs(ga.sum((1, 2)))
if __name__ == '__main__':
    from em import *; S = []; lab = []; tab = {}
    for n, k in C:
        for t, kw in KW.items(): S.append((bz_moved(k, P, **{kw: d})-bz_moved(k, P, **{kw: -d}))/2); lab.append(f'{t}_{n}')
        for t, p in (('ovc', 0.), ('ovs', np.pi/4)): S.append(oval(k, P, p)); lab.append(f'{t}_{n}')
    S = np.array(S)/B0*1e6; nom = (sum(bz_moved(k, P) for k in PK.values())/B0-1)*1e6; L = [label(*x) for x in nm(6)]
    np.savez_compressed(H+'/sens.npz', S=S, labels=lab, nom=nom, P=P, W=W, nd=nd)
    Bs = basis(D, 1)
    for l, s in zip(lab, S):
        h = harm(s[nd:], G, W, 6); c1 = np.linalg.lstsq(Bs, s[:nd], rcond=None)[0]; r = s[:nd]-Bs@c1
        tab[l] = dict(ppm_pp=float(np.ptp(s[:nd])), ppm_pp_without_linear_gradient=float(np.ptp(r)), centre_ppm=float(h[0]), harmonics_ppm={a: round(float(x), 2) for a, x in zip(L, h) if abs(x) > .05 and a != 'A0_0'})
    ts = {}
    for n in [x for x in NAMES if '-' not in x]: a, b, c = turn_scatter(n); ts[n] = dict(every_turn_random_ppm_zonal_1_to_6=a[1:7].round(3).tolist(), every_layer_random_ppm_zonal_1_to_6=b[1:7].round(3).tolist(), rss_turn=float(np.sqrt((a[1:]**2).sum())), rss_layer=float(np.sqrt((b[1:]**2).sum())))
    json.dump(dict(units=f'ppm of {B0:g} T over the {DSV*100:g} cm sphere, per mm or per mrad', harmonics=f'Schmidt semi-normalised, r0 = {R0:g} m, see analysis/magnet/pertlib.py', coils=tab, turn_scatter_per_0p1mm=ts), open(H+'/sensitivity.json', 'w'), indent=1)
    for l in lab:
        if '-' not in l: print(l, round(tab[l]['ppm_pp'], 1), round(tab[l]['ppm_pp_without_linear_gradient'], 1), round(tab[l]['centre_ppm'], 1), tab[l]['harmonics_ppm'])
    for n, v in ts.items(): print(n, v)
