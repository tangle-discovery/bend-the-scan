"""Could the shim limit be an artefact? The five checks of METHOD.md, on the first 8 magnets at the sigma nearest each setting's s50. Adds 'checks' to shim_limit.json."""
import sys, json; import shim_limit as Q; from shim_limit import *; from multiprocessing import Pool
MU = 4e-7*np.pi; M = SHIM_MS/MU; NM = 8
def demag(a, b, c):
    """Demagnetising factor of a rectangular block along c (Aharoni 1998, J. Appl. Phys. 83, 3432); a, b, c half sides."""
    s = np.sqrt; l, at = np.log, np.arctan; ab, bc, ac, r = s(a*a+b*b), s(b*b+c*c), s(a*a+c*c), s(a*a+b*b+c*c)
    return ((b*b-c*c)/(2*b*c)*l((r-a)/(r+a))+(a*a-c*c)/(2*a*c)*l((r-b)/(r+b))+b/(2*c)*l((ab+a)/(ab-a))+a/(2*c)*l((ab+b)/(ab-b))+c/(2*a)*l((bc-b)/(bc+b))+c/(2*b)*l((ac-a)/(ac+a))+2*at(a*b/(c*r))
      +(a**3+b**3-2*c**3)/(3*a*b*c)+(a*a+b*b-2*c*c)/(3*a*b*c)*r+c/(a*b)*(ac+bc)-(ab**3+bc**3+ac**3)/(3*a*b*c))/np.pi
def thick(t, P, g, each=False):
    """ppm at P from blocks of real thickness t (mm), centred on the tray radius; and the field strength (A/m) inside each block"""
    F, Z = S.pocket_centres(); br, bz = field(list(PK.values()), np.full(S.NP, R_SH), S.ZP); br, bz = np.tile(br, S.NT)/MU, np.tile(bz, S.NT)/MU; o = np.zeros((len(P), len(t))) if each else np.zeros(len(P)); Hin = np.full(len(t), np.nan); x3, w3 = np.polynomial.legendre.leggauss(3)
    for j in np.where(t > 1e-3)[0]:          # a plan leaves some pockets at a millionth of a leaf: nothing there
        c = t[j]*1e-3; nr = 2 if c < .012 else 4; xr, wr = np.polynomial.legendre.leggauss(nr); Nr, Nz = demag(S.WPH/2, S.WZ/2, c/2), demag(S.WPH/2, c/2, S.WZ/2); th = np.arctan2(br[j], bz[j])
        for _ in range(200): th = .5*th+.5*np.arctan2(br[j]-Nr*M*np.sin(th), bz[j]-Nz*M*np.cos(th))
        Hin[j] = np.hypot(br[j]-Nr*M*np.sin(th), bz[j]-Nz*M*np.cos(th)); m = M*S.WPH*S.WZ*c/8; mr, mz = m*np.sin(th), m*np.cos(th); er = np.array([np.cos(F[j]), np.sin(F[j]), 0]); ep = np.array([-er[1], er[0], 0]); y = 0
        for a, wa in zip(x3, w3):
            for b, wb in zip(x3, w3):
                for u, wu in zip(xr, wr):
                    d = P-((R_SH+u*c/2)*er+a*S.WPH/2*ep+np.array([0, 0, Z[j]+b*S.WZ/2])); r = np.linalg.norm(d, axis=1); y = y+wa*wb*wu*(3*(mr*d@er+mz*d[:, 2])*d[:, 2]/r**5-mz/r**3)
        y = y*1e-7*1e6/B0
        if each: o[:, j] = y
        else: o += y
    return o, Hin
def thickcase(a):
    s, m, sig = a; r = run(a); g, (A, _, _, B, _, _) = steel(s); w = world(); h = errors(m, sig); fD, fK = w['nD']+w['ED']@h, w['nK']+w['EK']@h; t = np.array(r['plan_mm']); f0 = B@t; f1, H0 = thick(t, w['K'], g); p = []
    for _ in range(4):               # plan again with the blocks' own strength at their present thickness
        f, Hi = thick(t, w['K'], g); p.append(float(np.ptp(fK+f))); E, _ = thick(np.maximum(t, .3), w['D'], g, True); t, st = plan(fD, E/np.maximum(t, .3), g)
    f, Hi = thick(t, w['K'], g); p.append(float(np.ptp(fK+f)))
    return dict(setting=s, magnet=m, sigma=sig, plan_thin=r['plan'], thin_plan_with_thick_blocks=p[0], replanned_with_thick_blocks=p[1:], thickest_mm=float(t.max()), kg_thin=float(np.sum(r['plan_mm'])*1e-3*g['area']*RHO), kg_thick=float(t.sum()*1e-3*g['area']*RHO), lowest_field_inside_A_per_m=float(np.nanmin(Hi)), size_of_change_ppm=float(np.ptp(f1-f0)), steel_field_ppm=float(np.ptp(f0)))
def finefit(a):
    s, m, sig = a; r = run(a); g, (A, _, _, B, _, _) = steel(s); w = world(); n = 3000; i = np.arange(n)+.5; z = 1-2*i/n; f = np.pi*(1+5**.5)*i; q = np.sqrt(1-z*z); P = R0*np.r_[np.c_[q*np.cos(f), q*np.sin(f), z], [[0, 0, 1], [0, 0, -1]]]
    h = errors(m, sig); fP = (sum(bz_moved(k, P) for k in PK.values())/B0-1)*1e6+basis(P, NO)@h; AP = iron_matrix(P)*1e3/B0; t, st = plan(fP, AP, g); return dict(setting=s, magnet=m, sigma=sig, plan_902=r['plan'], plan_3002=float(np.ptp(w['nK']+w['EK']@h+B@t)) if t is not None else None, solver=st)
def thrift(a): r = run(a); q = run((*a, LAM/20)); return dict(setting=a[0], magnet=a[1], sigma=a[2], plan=r['plan'], plan_cheap_steel=q.get('plan'), ppm=r['ppm'], ppm_cheap_steel=q.get('ppm'), kg=r['kg'], kg_cheap_steel=q.get('kg'), full=r['full'], full_cheap_steel=q.get('full'))
if __name__ == '__main__':
    d = json.load(open(H+'/shim_limit.json')); near = {}
    for s, o in d['settings'].items(): v = o['s50_mm']['value'] or o['sigma_mm'][-1]; near[s] = min(o['sigma_mm'], key=lambda x: abs(np.log(x/v)))
    print(near); J = lambda *ss: [(s, m, near[s]) for s in ss for m in range(NM)]
    with Pool(3) as p: ch = dict(sigma=near, thick_blocks=p.map(thickcase, J('base', 'deep', 'no depth limit'), chunksize=8), more_fit_points=p.map(finefit, J('base', 'double pockets'), chunksize=8), thrift=p.map(thrift, J('base', 'deep', 'no depth limit'), chunksize=8))
    ch['cube_demag_should_be_0.3333'] = demag(1, 1, 1); fr = [np.array(r['mm']).max() for r in loadall() if r['setting'] == 'no depth limit' and 'mm' in r and r['sigma'] == near['no depth limit']]; ch['room'] = dict(thickest_strip_mm_median=float(np.median(fr)), gap_between_windings_mm=(R_SX-R_GZ)*1e3)
    d = json.load(open(H+'/shim_limit.json')); d['checks'] = ch; json.dump(d, open(H+'/shim_limit.json', 'w'), separators=(',', ':'))
    for k, v in ch.items():
        if isinstance(v, list): [print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in x.items()}) for x in v]
        else: print(k, v)
