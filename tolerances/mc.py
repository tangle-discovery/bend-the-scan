"""Monte Carlo and worst case of the as-built field, then passive shimming of a sample of builds. Writes mc.json, asbuilt.npz.
Model: every coil has independent normal errors, all with the same sigma in mm: axial place, lateral place x and y, run-out from tilt
(at the coil radius) about x and y, radius, length, ovality (two phases). Turn scatter 0.1 mm per layer is added as zonal noise."""
import json, time, sys; from shimlib import *; H = os.path.dirname(os.path.abspath(__file__)); Zf = np.load(H+'/sens.npz')
S, lab, nom, P, W, nd = Zf['S'], list(Zf['labels']), Zf['nom'], Zf['P'], Zf['W'], int(Zf['nd']); D = P[:nd]; SIG = 0.15
RC = {n: (k[0]+k[1])/2 for n, k in C}; U = np.array([1/RC[l.split('_')[1]] if l[:2] in ('tx', 'ty') else 1. for l in lab])   # mrad per mm of run-out
S = S*U[:, None]; rng = np.random.default_rng(2024); N = 400 if QUICK else 4000; Bs1 = basis(D, 1)
LS = json.load(open(H+'/sensitivity.json'))['turn_scatter_per_0p1mm']; zb = basis(P, 6)[:, [i for i, k in enumerate(nm(6)) if k[1] == 0 and k[0]]]
var = sum(np.array(LS[n if n in LS else n[:-1]+'+']['every_layer_random_ppm_zonal_1_to_6'])**2 for n in NAMES)
def fields(X, Zs): return nom+X@S+Zs@zb.T
ppv = lambda F: np.ptp(F[..., :nd], axis=-1); q = lambda v: [round(float(x), 1) for x in np.percentile(v, (5, 50, 95))]
X0 = rng.normal(size=(N, len(S))); Z0 = rng.normal(size=(N, 6))*np.sqrt(var); F = fields(SIG*X0, Z0); v = ppv(F)
res = dict(sigma_mm=SIG, runs=N, quick=QUICK, B0_T=B0, DSV_m=DSV, as_built_ppm_pp_5_50_95=q(v)); Pr = np.eye(nd)-Bs1@np.linalg.pinv(Bs1); res['as_built_ppm_pp_linear_removed_5_50_95'] = q(np.ptp(F[:, :nd]@Pr.T, axis=1))
con = {}
for t in ('dz', 'dx', 'dy', 'tx', 'ty', 'dr', 'dh', 'ovc', 'ovs'): i = [j for j, l in enumerate(lab) if l.startswith(t+'_')]; con[t] = float(np.sqrt((S[i][:, nd:]**2@(W/W.sum())).sum())*SIG)
res['rms_field_error_ppm_by_kind'] = {k: round(x, 1) for k, x in con.items()}
wc = 0
for j in range(nd): wc = max(wc, (np.abs(S[:, :nd]-S[:, j:j+1]).sum(0)*3*SIG+np.abs(nom[:nd]-nom[j])).max())
res['worst_case_ppm_pp_all_errors_at_3_sigma'] = float(wc)
A = iron_matrix(P); As = A/B0*1e6
ACK, ECK = iron_matrix(CK), basis(CK, 14); NCK = (sum(bz_moved(k, CK) for k in PK.values())/B0-1)*1e6
Adc = (iron_matrix(CK, dphi=5e-4/R_SH)-iron_matrix(CK, dphi=-5e-4/R_SH)); Azc = (iron_matrix(CK, dz=5e-4)-iron_matrix(CK, dz=-5e-4))
BC1 = basis(CK, 1)
def shim(f, two=True):
    """f in ppm on P. Plan with the linear programme, round to whole leaves, then fit with 1% pocket-to-pocket steel error and 0.5 mm
    place error, measure, and correct once. Fitted on D; every ppm returned is judged on the finer grid CK (coil errors carried there by harmonics to order 14)."""
    B = f*B0*1e-6; t = solve(B[:nd], A[:nd]); tq = quantise(t, B[:nd], A[:nd]); o = [t, tq]
    er = 1+.01*rng.normal(size=t.size); r1, r2 = rng.normal(size=t.size)*.5, rng.normal(size=t.size)*.5; dA = Ad*r1+Az*r2; real = lambda k: (A*er+dA)@k
    fc = NCK+ECK@harm(f[nd:]-nom[nd:], P[nd:], W, 14); far = lambda k: fc+(ACK*er+Adc*r1+Azc*r2)@k*1e6/B0; pt = lambda k: float(np.ptp(fc+ACK@k*1e6/B0))
    b1 = B+real(tq); d = solve(b1[:nd]-A[:nd]@tq, A[:nd]); d2 = quantise(d, b1[:nd]-A[:nd]@tq, A[:nd]); b2 = B+real(d2)
    s2 = far(d2); return dict(lp=pt(t), rounded=pt(tq), first_fit=float(np.ptp(far(tq))), second_fit=float(np.ptp(s2)), second_fit_at_fit_points=float(ppv(b2*1e6/B0)), after_linear_removed=float(np.ptp(s2-BC1@np.linalg.lstsq(BC1, s2, rcond=None)[0])), kg=mass(d2), full=int((d2 > TMAX-TQ*.9).sum()), thickest_mm=float(d2.max()*1e3), used=int((d2 > 0).sum()), iron_ppm=float(ppv(real(d2)*1e6/B0)), iron_mean=float((real(d2)[nd:]@W)*1e6/B0)), d2, b2, real, s2*B0*1e-6
Ad = (iron_matrix(P, dphi=5e-4/R_SH)-iron_matrix(P, dphi=-5e-4/R_SH)); Az = (iron_matrix(P, dz=5e-4)-iron_matrix(P, dz=-5e-4))   # per mm
if __name__ == '__main__':
    t0 = time.time()
    if len(sys.argv) > 1 and sys.argv[1] == 'sweep':              # about 10 minutes: writes sweep.json
        G0 = {}; ns = 2 if QUICK else 6
        for s in ((.15, .5, 1.) if QUICK else (.05, .1, .15, .3, .5, 1.)):
            R = [shim(fields(s*X0[i:i+1], Z0[i:i+1])[0])[0] for i in range(ns)]; b = ppv(fields(s*X0, Z0))
            G0[str(s)] = dict(before_5_50_95=q(b), n_shimmed=ns, **{k: [round(float(x), 2) for x in np.percentile([r[k] for r in R], (0, 50, 100))] for k in R[0]}, below_10ppm=int(sum(r['second_fit'] <= 10 for r in R)))
            print(s, G0[str(s)], round(time.time()-t0), flush=True); json.dump(dict(note='same random builds scaled by sigma (mm); min, median, max of the shimmed ones', sweep=G0), open(H+'/sweep.json', 'w'), indent=1)
        sys.exit()
    ax = np.arange(-13, 14)*.02*DSV/.45; X = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3); bs = lambda f, n=14: harm(f[nd:]*B0*1e-6, P[nd:], W, n)
    out = dict(ax=ax); order = np.argsort(v); st = {}
    out['r0'] = R0; E = basis(X, 14); inn = np.linalg.norm(X, axis=1) <= R0*1.0005
    AX = iron_matrix(X)
    for nmz, pc in (('median', .5), ('p95', .95)):
        i = order[int(pc*N)]; r, d2, b2, real, bck = shim(F[i]); bf = E@bs(F[i]-nom); n0 = sum(bz_moved(k, X) for k in PK.values())-B0
        bef = bf+n0; aft = bef+AX@d2; rs = b2-(F[i]*B0*1e-6+A@d2); aft = aft+E@harm(rs[nd:], P[nd:], W, 14)
        out[f'{nmz}_before'] = bef.reshape(27, 27, 27); out[f'{nmz}_after'] = aft.reshape(27, 27, 27); out[f'{nmz}_thickness_mm'] = (d2*1e3).reshape(NT, NP)
        out[f'{nmz}_iron_g'] = (d2*WPH*WZ*RHO*1e3).reshape(NT, NP); ex = {k: float(x) for k, x in zip([f'{l} mm' for l in lab], SIG*X0[i])}
        fe = real(d2); st[nmz] = dict(r, before=float(v[i]), grid_ppm_before=float(np.ptp(bef[inn])/B0*1e6), grid_ppm_after=float(np.ptp(aft[inn])/B0*1e6), half_leaf_ppm=float(np.ptp(NCK+ECK@harm(F[i][nd:]-nom[nd:], P[nd:], W, 14)+ACK@quantise(solve(F[i][:nd]*B0*1e-6, A[:nd]), F[i][:nd]*B0*1e-6, A[:nd], q=TQ/2)*1e6/B0)),
          iron_temperature_ppm_pp_per_K=float(np.ptp(fe[:nd])/B0*1e6*2e-4), iron_temperature_centre_ppm_per_K=float((fe[nd:]@W)/B0*1e6*2e-4), errors_mm=ex)
        dist = {}
        for g in (3, 5, 10, 20):
            for w_, bb in (('before', F[i]*B0*1e-6), ('after', b2)): y = bck if w_ == 'after' else bb[:nd]; y = y-np.median(y); dist[f'{g}mT/m_{w_}'] = dict(max_shift_mm=float(np.abs(y).max()/(g*1e-3)*1e3), rms_shift_mm=float(np.std(bb[nd:])/(g*1e-3)*1e3))
        st[nmz]['picture_shift'] = dist; hs = {}
        for w_, bb in (('before', F[i]*B0*1e-6), ('after', b2)): hs[w_] = [float(f'{x:.4g}') for x in harm(bb[nd:], P[nd:], W, 14)/B0*1e6]
        st[nmz]['harmonics_ppm'] = hs
    out['sigma_mm'] = SIG; np.savez_compressed(H+'/asbuilt.npz', **{k: (a.astype('f4') if hasattr(a, 'dtype') and a.ndim == 3 else a) for k, a in out.items()}); res['builds'] = st
    json.dump(res, open(H+'/mc.json', 'w'), indent=1); print({k: x for k, x in res.items() if k != 'builds'}); [print(k, {a: b for a, b in x.items() if a not in ('errors_mm', 'harmonics_ppm')}) for k, x in st.items()]; print(time.time()-t0)
