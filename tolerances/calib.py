"""What placement error does a real factory achieve? Inferred from the only magnet we have both a full coil table and a
measured bare field for: the 7 T animal magnet of PMC12118741 (96.32 ppm peak to peak MEASURED on a 13 cm sphere before shimming).
Every coil of that table gets independent normal errors: position, radius, length sigma mm; tilt sigma mm of run-out at the coil radius.
The measured value then says which sigma is likely. Writes calib.json."""
import json; from shimlib import *; H = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(7)
ent = {e['id']: e for e in json.load(open(H+'/../refs/published.json'))['entries']}; c = ent['mag_a7_coils']['value']; c = c['coils'] if isinstance(c, dict) else c
K = [(k['r1_m'], k['r2_m'], k['z1_m'], k['z2_m'], k['J_A_m2']*(k['r2_m']-k['r1_m'])*(k['z2_m']-k['z1_m'])) for k in c]
P = dense(19, 24, .065); G, W = sphere(12, 24, .065); Q = np.r_[P, G]; nd = len(P); d = 1e-3; S = []
f = lambda k, **kw: bz_moved(k, Q, nr=6, nz=24, **kw)
for k in K:
    t = d/k[1]                       # 1 mm run-out at the outer radius
    for a in (dict(dz=d), dict(dx=d), dict(dy=d), dict(tx=t), dict(ty=t), dict(dr=d), dict(dh=d)): S.append((f(k, **a)-f(k, **{x: -y for x, y in a.items()}))/2)
S = np.array(S)/7e-6; nom = (sum(f(k) for k in K)/7-1)*1e6; g = np.array([.05, .075, .1, .15, .2, .25, .3, .4, .5, .7, 1.]); n = 4000; X = rng.normal(size=(n, len(S)))
Y = X@S; pub = 96.32; o = {}
for s in g: v = np.ptp((nom+s*Y)[:, :nd], axis=1); o[float(s)] = [float(x) for x in np.percentile(v, (5, 50, 95))]+[float((v < pub).mean())]
med = np.interp(pub, [o[s][1] for s in g], g); lo = np.interp(-.95, [-o[s][3] for s in g], g); hi = np.interp(-.05, [-o[s][3] for s in g], g)
# measured harmonics from the shim currents printed in the paper: amplitude at 65 mm = current x strength
Hm = dict(Z1=.3978*46.4286, X=-.2359*18.5714, Y=-.3978*18.5714, Z2=6.0777*7.5446, ZX=1.3554*2.7161, ZY=-.3609*2.7161, X2Y2=.1955*2.7161, XY=-1.4538*2.7161, Z3=.2828*1.1770)
lab = [label(*x) for x in nm(3)]; fix = np.array([(R0/.065)**x[0] for x in nm(3)]); h = np.array([harm(y[nd:], G, W, 3)*fix for y in S]);   # fix: basis() is scaled to 0.225 m, the paper to 0.065 m
sd = np.sqrt((h**2).sum(0))*med   # 1 s.d. of each harmonic at the inferred sigma
names = dict(Z1='A1_0', X='A1_1', Y='B1_1', Z2='A2_0', ZX='A2_1', ZY='B2_1', X2Y2='A2_2', XY='B2_2', Z3='A3_0')
ml = float(med*np.sqrt(np.mean([(v/sd[lab.index(names[k])])**2 for k, v in Hm.items() if k in ('Z1', 'X', 'Y', 'ZX', 'ZY', 'Z3')])))
r = dict(sigma_mm_from_harmonics_without_Z2=ml, published_bare_ppm_pp_13cm=pub, nominal_table_ppm_pp=float(np.ptp(nom[:nd])), sigma_mm_median=float(med), sigma_mm_90pct_interval=[float(lo), float(hi)], percentiles_by_sigma_mm={str(k): v for k, v in o.items()},
  harmonics_ppm_at_65mm={k: dict(corrected_by_measured_shim_current=round(abs(v), 2), model_1sd=round(float(sd[lab.index(names[k])]), 2)) for k, v in Hm.items()}, note='one magnet, one number: the interval is wide. Harmonic normalisation of the shim coils is taken as printed (T/m^n times 65 mm^n), Cartesian forms differ from Schmidt by factors up to 1.7. X2-Y2 and XY need ovality, which this model leaves out.')
json.dump(r, open(H+'/calib.json', 'w'), indent=1); print(json.dumps(r, indent=1))
