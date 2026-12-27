"""How much coil error can steel shims hide, and what stops them? Prediction: PREDICTION.md. Plan of this run: METHOD.md. Outcome: RESULT.md.
Random magnets, every coil misplaced (exact moved-coil fields), shimmed by the same two-fitting routine as tolerances/mc.py:
plan (linear programme), round to 0.1 mm leaves, fit with imperfect steel, measure, correct once. Judged on a finer grid than it was fitted on.
  python analysis/edge/shim_limit.py            all settings, 3 processes, hours; finished runs are kept in $EDGE_WORK and not repeated
  python analysis/edge/shim_limit.py --quick    a taste, written to shim_limit_quick.json: 54 s once, several minutes when the machine is crowded
  python analysis/edge/shim_limit.py --report   only the statistics, from finished runs"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_v] = '1'       # one thread per process, or the matrix library fights the other jobs
import sys, json, time, tempfile, functools; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/../../tolerances')
import shimlib as S, numpy as np, numba as nb; from shimlib import *; from scipy.optimize import linprog; from scipy.linalg import cho_factor, cho_solve
WORK = os.environ.get('EDGE_WORK', os.path.join(tempfile.gettempdir(), 'edge_runs')); SEED = 81000; NMAG = 32; NO = 16; LAM = 2e-3; CT = 2e-4     # LAM: ppm per mm of a full-size leaf; CT: share of magnetism steel loses per kelvin, assumed
S.MS = SHIM_MS = 2.0; S.RHO = RHO = 7850.          # the steel this experiment was planned and run with; params.py has since moved to the steel actually bought
BASE = [.5, .71, 1., 1.41, 2., 2.83, 4.]; MORE = [5.66, 8.]
# pockets along the bore, their pitch, trays, width, length, depth limit mm; slopes: steady gradient currents take the straight part; signs: imaginary strips that push either way
SET = {'base': dict(), 'deep': dict(tmax=20.), 'double pockets': dict(np=30, pitch=SHIM_PITCH/2, wz=SHIM_L/2), 'no depth limit': dict(tmax=np.inf), 'slopes to the gradients': dict(slopes=True), 'both signs': dict(signs=True), 'double trays': dict(nt=48, wph=SHIM_W/2)}
# thought of only after the main table was seen (RESULT.md, deviations): keep measuring and correcting, up to seven fittings, and keep the best one
LATER = {'base, seven fittings': dict(rounds=7), 'deep, seven fittings': dict(rounds=7, tmax=20.), 'no depth limit, seven fittings': dict(rounds=7, tmax=np.inf), 'double pockets and depth, seven fittings': dict(rounds=7, tmax=20., np=30, pitch=SHIM_PITCH/2, wz=SHIM_L/2)}; ALL = {**SET, **LATER}
# ---- magnets
Gs, Wg = sphere(20, 40); LAB = [f'{t}_{n}' for n, _ in C for t in ('dz', 'dx', 'dy', 'tx', 'ty', 'dr', 'dh', 'ovc', 'ovs')]; RC = {n: (k[0]+k[1])/2 for n, k in C}
@functools.lru_cache(None)
def world():
    """fit points (equal area spiral + poles), judge grid, bases, nominal field, ovality and layer responses"""
    n = 900; i = np.arange(n)+.5; z = 1-2*i/n; f = np.pi*(1+5**.5)*i; s = np.sqrt(1-z*z); D = R0*np.r_[np.c_[s*np.cos(f), s*np.sin(f), z], [[0, 0, 1], [0, 0, -1]]]; K = dense(61, 72)
    Zf = np.load(H+'/../../tolerances/sens.npz'); lab = list(Zf['labels']); nd = int(Zf['nd']); ov = {l: harm(Zf['S'][lab.index(l)][nd:], Zf['P'][nd:], Zf['W'], NO) for l in LAB if l[:2] == 'ov'}
    LS = json.load(open(H+'/../../tolerances/sensitivity.json'))['turn_scatter_per_0p1mm']; var = sum(np.array(LS[n if n in LS else n[:-1]+'+']['every_layer_random_ppm_zonal_1_to_6'])**2 for n in NAMES)
    nom = lambda P: (sum(bz_moved(k, P) for k in PK.values())/B0-1)*1e6
    return dict(D=D, K=K, ED=basis(D, NO), EK=basis(K, NO), nD=nom(D), nK=nom(K), hn=harm(nom(Gs), Gs, Wg, NO), ov=ov, sz=np.sqrt(var))
def magnet(m):
    r = np.random.default_rng([SEED, m]); return dict(zip(LAB, r.normal(size=len(LAB)))), r.normal(size=6)
def errors(m, sig):
    """harmonics (ppm, to order 16) of magnet m with coil errors of sig mm, without the design's own part. Exact, but ovality is linear. Layer scatter stays at 0.1 mm."""
    w = world(); x, z = magnet(m); b = 0; h = np.zeros(len(w['hn']))
    for n, k in C:
        kw = {q: sig*1e-3*x[f'{q}_{n}']/(RC[n] if q[0] == 't' else 1) for q in ('dz', 'dx', 'dy', 'tx', 'ty', 'dr', 'dh')}; b = b+bz_moved(k, Gs, **kw)
        for q in ('ovc', 'ovs'): h += sig*x[f'{q}_{n}']*w['ov'][f'{q}_{n}']
    h += harm((b/B0-1)*1e6, Gs, Wg, NO)-w['hn']
    for i, q in enumerate(nm(NO)):
        if q[1] == 0 and 1 <= q[0] <= 6: h[i] += w['sz'][q[0]-1]*z[q[0]-1]
    return h
# ---- steel
def geom(s):
    g = dict(nt=N_TRAY, np=N_POCKET, pitch=SHIM_PITCH, wph=SHIM_W, wz=SHIM_L, tmax=SHIM_TMAX*1e3, slopes=False, signs=False, rounds=2); g.update(ALL[s] if isinstance(s, str) else s)
    S.NT, S.NP, S.WPH, S.WZ = g['nt'], g['np'], g['wph'], g['wz']; S.PHI = (np.arange(S.NT)+.5)*2*np.pi/S.NT; S.ZP = (np.arange(S.NP)-(S.NP-1)/2)*g['pitch']; g['area'] = g['wph']*g['wz']; return g
@functools.lru_cache(2)
def steel(s):
    """ppm per mm on fit and judge points, and its change per mm of misplacement round the bore and along it"""
    g = geom(s); w = world(); u = 1e6/B0*1e-3; q = 5e-4; o = []
    for P in (w['D'], w['K']): o += [iron_matrix(P)*u, (iron_matrix(P, dphi=q/R_SH)-iron_matrix(P, dphi=-q/R_SH))*u, (iron_matrix(P, dz=q)-iron_matrix(P, dz=-q))*u]
    return g, [np.hstack([a, -a]) for a in o] if g['signs'] else o
def interior(b, A, g, lam, itmax=60):
    """Predictor-corrector interior point method for the plan, on the small normal matrix (seconds become tenths). None if it does not close the gap to 0.001 ppm."""
    b = b-b.mean(); n = A.shape[1]; p = len(b); L = world()['ED'][:, 1:4] if g['slopes'] else np.zeros((p, 0)); Q = np.hstack([A, L, -np.ones((p, 1))]); q = Q.shape[1]; N = q+1; tm = g['tmax']; ub = np.isfinite(tm); i, j = np.arange(n), np.arange(N)
    c = np.r_[np.full(n, lam*g['area']/(SHIM_W*SHIM_L)), np.zeros(q-n), 1.]; h = np.r_[-b, b, np.zeros(n), np.full(n, tm) if ub else []]
    def G(x): y = Q@x[:q]; return np.concatenate([y-x[-1], -y-x[-1], -x[:n]]+([x[:n]] if ub else []))
    def GT(z):
        r = np.r_[Q.T@(z[:p]-z[p:2*p]), -z[:2*p].sum()]; r[:n] -= z[2*p:2*p+n]
        if ub: r[:n] += z[2*p+n:]
        return r
    x = np.zeros(N); x[:n] = min(1., tm/2); x[-1] = 1.2*np.abs(Q@x[:q]+b).max(); s = np.maximum(h-G(x), 1e-2); z = 1/s; z /= z[:2*p].sum(); al = lambda v, d: min(1., float((-v[d < 0]/d[d < 0]).min())) if (d < 0).any() else 1.
    for _ in range(itmax):
        rd = GT(z)+c; rp = G(x)+s-h; gap = s@z
        if gap < 1e-3 and np.abs(rp).max() < 1e-6 and np.abs(rd).max() < 1e-5: return np.clip(x[:n], 0, tm)
        w = z/s; v = w[:p]+w[p:2*p]; M = np.empty((N, N)); R = Q*np.sqrt(v)[:, None]; M[:q, :q] = R.T@R; M[:q, -1] = M[-1, :q] = -Q.T@(w[:p]-w[p:2*p]); M[-1, -1] = v.sum(); M[i, i] += w[2*p:2*p+n]+(w[2*p+n:] if ub else 0); M[j, j] *= 1+1e-13
        try: F = cho_factor(M, check_finite=False)
        except np.linalg.LinAlgError: return None
        def step(rc): dx = cho_solve(F, -rd-GT(w*rp-rc/s), check_finite=False); ds = -rp-G(dx); return dx, ds, (-rc-z*ds)/s
        dx, ds, dz = step(s*z); sg = max(0., (s+al(s, ds)*ds)@(z+al(z, dz)*dz)/gap)**3; dx, ds, dz = step(s*z+ds*dz-sg*gap/len(s)); a, d = .995*al(s, ds), .995*al(z, dz); x = x+a*dx; s = s+a*ds; z = z+d*dz
    return None
def plan(b, A, g, lam=LAM):
    """least peak |b + A t - c| + thrift. Returns thickness mm and solver state. A stop on time is tried again another way and never passed off as a failed magnet."""
    t = interior(b, A, g, lam)
    if t is not None: return t, 'ok'
    n = A.shape[1]; one = np.ones((len(b), 1)); L = world()['ED'][:, 1:4] if g['slopes'] else np.zeros((len(b), 0)); k = L.shape[1]; b = b-b.mean(); M = np.block([[A, L, -one, -one], [-A, -L, one, -one]])
    for meth, lim in (('highs-ipm', 300), ('highs-ds', 900)):
        r = linprog(np.r_[np.full(n, lam*g['area']/(SHIM_W*SHIM_L)), np.zeros(k+1), 1], M, np.r_[-b, b], bounds=[(0, None if np.isinf(g['tmax']) else g['tmax'])]*n+[(None, None)]*(k+1)+[(0, None)], method=meth, options=dict(time_limit=lim))
        if r.status == 0 and r.x is not None: return r.x[:n], 'ok, second solver'
    return None, 'solver failed'
@nb.njit(fastmath=True, cache=False)
def _best(e, G, k, top):
    n, p = G.shape; f = np.empty(2*n, np.float32)
    for j in range(n):
        a = np.float32(0); b = np.float32(0); g = G[j]
        for i in range(p):
            x = e[i]+g[i]; x = x*x; x = x*x; a += x*x*x; y = e[i]-g[i]; y = y*y; y = y*y; b += y*y*y
        f[j] = a if k[j]+1 <= top else np.inf; f[n+j] = b if k[j] >= 1 else np.inf
    return f
def leaves(t, b, A, g, q=.1, steps=250):
    """same rounding as tolerances/shimlib.quantise: whole leaves, then one leaf at a time on the mean square, then singles and pairs on the 12th-power norm"""
    P = np.eye(len(b))-1/len(b) if not g['slopes'] else None
    if g['slopes']: L = world()['ED'][:, :4]; cen = lambda X: X-L@np.linalg.lstsq(L, X, rcond=None)[0]
    else: cen = lambda X: X-X.mean(0)
    k = np.round(t/q).astype(np.int64); top = np.inf if np.isinf(g['tmax']) else round(g['tmax']/q); G = cen(A*q); b = cen(b); e = b+G@k; g2 = (G**2).sum(0); GG = G.T@G; c = G.T@e; n = len(k)
    for _ in range(6*n):
        a = np.r_[np.where(k+1 > top, np.inf, c+g2/2), np.where(k < 1, np.inf, -c+g2/2)]; j = int(a.argmin()); 
        if a[j] > -1e-9: break
        d = 1 if j < n else -1; j %= n; k[j] += d; c = c+d*GG[:, j]
    e = b+G@k; sc = 1/np.abs(e).max(); T = np.ascontiguousarray((G.T*sc).astype(np.float32)); e = (e*sc).astype(np.float32); F = lambda e: float((e.astype(float)**12).sum())
    for _ in range(steps):
        f = _best(e, T, k, top); a = np.argsort(f)[:12]; best = (f[a[0]], [a[0]])
        for x in a:
            y = _best(e+(1 if x < n else -1)*T[x % n], T, k, top); y[[x % n, x % n+n]] = np.inf; j = int(y.argmin())
            if y[j] < best[0]: best = (y[j], [x, j])
        if best[0] >= F(e)*(1-1e-4): break
        for x in best[1]: d = 1 if x < n else -1; k[x % n] += d; e = e+d*T[x % n]
    return k*q
def flat(f, P=None):
    """what counts: the field with, for that setting, the straight part taken out"""
    if P is None: return f
    return f-P@np.linalg.lstsq(P, f, rcond=None)[0]
def run(a):
    s, m, sig = a[:3]; lam = a[3] if len(a) > 3 else LAM; draw = a[4] if len(a) > 4 else 0; fn = f'{WORK}/{s}_{m}_{sig}{"" if lam == LAM else f"_lam{lam}"}{f"_draw{draw}" if draw else ""}.json'.replace(' ', '-')
    if os.path.exists(fn): return json.load(open(fn))
    t0 = time.time(); g, (A, Ad, Az, B, Bd, Bz) = steel(s); w = world(); h = errors(m, sig); fD, fK = w['nD']+w['ED']@h, w['nK']+w['EK']@h; L = w['EK'][:, :4] if g['slopes'] else None; pp = lambda f: float(np.ptp(flat(f, L)))
    o = dict(setting=s, magnet=m, sigma=sig, raw=float(np.ptp(fK)), raw_flat=float(np.ptp(flat(fK, w['EK'][:, :4]))))
    t, st = plan(fD, A, g, lam); o['solver'] = [st]; n = A.shape[1]
    if t is not None:
        r = np.random.default_rng([SEED, m, 7+100*draw]); er = 1+.01*r.normal(size=n); r1, r2 = r.normal(size=n)*.5, r.normal(size=n)*.5; o['plan'] = pp(fK+B@t); tq = leaves(t, fD, A, g); o['rounded'] = pp(fK+B@tq)
        real = lambda k: A@(k*er)+Ad@(k*r1)+Az@(k*r2); far = lambda k: B@(k*er)+Bd@(k*r1)+Bz@(k*r2); b1 = fD+real(tq)-A@tq; o['first_fit'] = pp(fK+far(tq)); d, st = plan(b1, A, g, lam); o['solver'].append(st)
        if d is not None:
            d = leaves(d, b1, A, g); by = [o['first_fit'], pp(fK+far(d))]; best = (by[1], d)
            for _ in range(g['rounds']-2):
                b1 = fD+real(d)-A@d; t2, st = plan(b1, A, g, lam); o['solver'].append(st)
                if t2 is None: break
                d = leaves(t2, b1, A, g); by.append(pp(fK+far(d))); best = min(best, (by[-1], d), key=lambda q: q[0])
            d = best[1]; o['ppm_by_fitting'] = by; fe = far(d); e = fK+fe; hh = np.linalg.lstsq(w['EK'], e-w['nK'], rcond=None)[0]+w['hn']
            o.update(ppm=pp(e), ppm_at_fit_points=float(np.ptp(flat(fD+real(d), w['ED'][:, :4] if g['slopes'] else None))), kg=float(d.sum()*1e-3*g['area']*RHO), full=int((d > g['tmax']-1e-6).sum()), thickest_mm=float(d.max()), used=int((d > 0).sum()), pockets=n,
              ppm_per_K=float(np.ptp(fe))*CT, ppm_per_K_without_slope=float(np.ptp(flat(fe, w['EK'][:, :4])))*CT, plan_mm=[round(float(x), 2) for x in t], mm=[round(float(x), 1) for x in d], after=[float(f'{x:.4g}') for x in hh], before=[float(f'{x:.4g}') for x in h+w['hn']])
    o['seconds'] = round(time.time()-t0, 1); os.makedirs(WORK, exist_ok=True); json.dump(o, open(fn+'.t', 'w')); os.replace(fn+'.t', fn); return o
# ---- statistics
def mono(f):          # nearest falling curve (pool adjacent violators)
    v, w = [], []
    for x in f:
        v.append(x); w.append(1)
        while len(v) > 1 and v[-2] < v[-1]: a = v.pop(); b = w.pop(); v[-1] = (v[-1]*w[-1]+a*b)/(w[-1]+b); w[-1] += b
    return np.repeat(v, w)
def s50(sig, F):
    """coil error where the share of good magnets falls through one half, straight line in log sigma. inf: never fell; 0: never above."""
    f = mono(F.mean(0)); i = np.where(f <= .5)[0]
    if not len(i): return np.inf
    i = i[0]
    if i == 0: return 0.
    x = np.log(sig); return float(np.exp(x[i-1]+(f[i-1]-.5)/(f[i-1]-f[i])*(x[i]-x[i-1])))
fl = lambda x: None if x is None or not np.isfinite(x) else float(f'{x:.4g}')
def table(R, key, sig, ms): T = {(r['magnet'], r['sigma']): r.get(key, np.nan) for r in R}; return np.array([[T.get((m, s), np.nan) for s in sig] for m in ms], float)
def report(R, name):
    out = dict(made_by='analysis/edge/shim_limit.py', status='computed; assumed: steel saturates at %g T, thin strips, steel weight errors 1%%, place errors 0.5 mm, steel loses 0.02%% of its magnetism per kelvin'%SHIM_MS, pass_ppm=10, sphere_m=DSV, seed=SEED, thrift_ppm_per_mm=LAM, settings={}); rng = np.random.default_rng(5); boots = {}; ms = sorted({r['magnet'] for r in R}); I = rng.integers(0, len(ms), (4000, len(ms)))
    for s in ALL:
        Q = [r for r in R if r['setting'] == s]
        if not Q: continue
        sig = [x for x in sorted({r['sigma'] for r in Q}) if sum(r['sigma'] == x for r in Q) == len(ms)]; o = dict(sigma_mm=sig, magnets=len(ms), solver_failed=sum('solver failed' in r['solver'] for r in Q), second_solver_used=sum('ok, second solver' in r['solver'] for r in Q)); g = geom(s); o['added_after_results'] = s in LATER; o['geometry'] = {k: fl(v) if isinstance(v, float) else v for k, v in g.items()}
        for key, nme in (('ppm', 's50_mm'), ('plan', 's50_plan_any_thickness_perfect_steel_mm'), ('rounded', 's50_rounded_perfect_steel_mm')):
            T = table(Q, key, sig, ms); F = (T < 10).astype(float); F[np.isnan(T)] = np.nan; F = np.where(np.isnan(F), np.nanmean(F, 0), F); b = np.array([s50(sig, F[i]) for i in I]); boots[s, key] = b
            o[nme] = dict(value=fl(s50(sig, F)), low95=fl(np.quantile(b, .025, method='lower')), high95=fl(np.quantile(b, .975, method='higher')), se=fl(np.std(b)) if np.isfinite(b).all() else None)
            for k in ('value', 'low95'):
                if o[nme][k] == 0: o[nme][k] = None; o[nme][k+'_is_below_mm'] = sig[0]
            if key == 'ppm': o['fraction_under_10ppm'] = [fl(x) for x in F.mean(0)]
        for key in ('raw', 'plan', 'rounded', 'first_fit', 'ppm', 'ppm_at_fit_points', 'kg', 'full', 'used', 'thickest_mm', 'ppm_per_K', 'ppm_per_K_without_slope'): o['median_'+key] = [fl(x) for x in np.nanmedian(table(Q, key, sig, ms), 0)]
        if s == 'base': o['ppm_each'] = [[fl(x) for x in table(Q, 'ppm', sig, ms)[:, i]] for i in range(len(sig))]
        o['ppm_10_90pct'] = [[fl(a) for a in np.nanpercentile(table(Q, 'ppm', sig, ms)[:, i], (10, 90))] for i in range(len(sig))]
        if s in LATER: o['fraction_under_10ppm_by_fitting'] = [[fl(np.mean([min(r['ppm_by_fitting'][:k+1]) < 10 for r in Q if r['sigma'] == x])) for k in range(g['rounds'])] for x in sig]
        # what is left in the magnets that fail: mean square by order and by number of waves round the bore, field over the ball surface
        N = np.array(nm(NO)); bad = [r for r in Q if r.get('ppm', 0) >= 10]; good = [r for r in Q if r.get('ppm', 99) < 10]
        def share(B, k):
            if not B: return None
            v = np.mean([np.array(r[k])**2/(2*N[:, 0]+1) for r in B], 0); v[0] = 0; return dict(n=len(B), rms_ppm_by_order=[fl(np.sqrt(v[N[:, 0] == i].sum())) for i in range(1, NO+1)], rms_ppm_by_waves_round_bore=[fl(np.sqrt(v[(N[:, 1] == i)].sum())) for i in range(0, NO+1)])
        o['left_in_failed'] = share(bad, 'after'); o['left_in_passed'] = share(good, 'after'); near = [r for r in bad if r['ppm'] < 20]; o['left_in_near_misses_10_to_20ppm'] = share(near, 'after'); o['raw_in_failed'] = share(bad, 'before'); out['settings'][s] = o
    base = boots.get(('base', 'ppm'))
    for (s, key), b in boots.items():
        if s != 'base':
            with np.errstate(all='ignore'): r = b/boots['base', key]
            a = out['settings'][s]['s50_mm' if key == 'ppm' else 's50_plan_any_thickness_perfect_steel_mm' if key == 'plan' else 's50_rounded_perfect_steel_mm']; a0 = out['settings']['base']['s50_mm' if key == 'ppm' else 's50_plan_any_thickness_perfect_steel_mm' if key == 'plan' else 's50_rounded_perfect_steel_mm']
            a['ratio_to_base'] = dict(value=fl(a['value']/a0['value']) if a['value'] and a0['value'] and np.isfinite(a['value']) else None, low95=fl(np.nanquantile(r, .025, method='lower')), high95=fl(np.nanquantile(r, .975, method='higher')))
    ex = sorted((r for r in R if r['setting'] == 'base' and r['magnet'] == 0 and 'mm' in r), key=lambda r: r['sigma']); x, z = magnet(0); i14 = sum(1 for q in nm(NO) if q[0] <= 14)
    out['example'] = dict(note='magnet 0, chosen before the run; the same random build scaled. Same harmonics as analysis/magnet/perturb_page.json: orders 0..14, ppm, r0 = sphere radius', labels=[label(*q) for q in nm(14)], r0_m=R0, tray_order='mm[tray][pocket], trays from 7.5 degrees, pockets from -z', pocket_z_m=[fl(q) for q in (np.arange(N_POCKET)-(N_POCKET-1)/2)*SHIM_PITCH], unit_errors={l: fl(v) for l, v in x.items()}, unit_note='multiply by sigma in mm; tx, ty are run-out at the coil radius',
      steps=[dict(sigma_mm=r['sigma'], ppm_before=fl(r['raw']), ppm_after=fl(r['ppm']), kg=fl(r['kg']), full=r['full'], ppm_per_K=fl(r['ppm_per_K']), mm=np.array(r['mm']).reshape(N_TRAY, N_POCKET).tolist(), before=r['before'][:i14], after=r['after'][:i14]) for r in ex])
    old = json.load(open(H+'/'+name)) if os.path.exists(H+'/'+name) else {}
    for k in ('checks', 'rounds', 'verdict', 'left', 'builder'):
        if k in old: out[k] = old[k]
    if name == 'shim_limit.json':          # one sentence per prediction, on the table as planned (one correction). What more rounds do is in 'rounds'
        Z = out['settings']; b, d, p, u = (Z[q] for q in ('base', 'deep', 'double pockets', 'no depth limit')); rd, rp = d['s50_mm']['ratio_to_base'], p['s50_mm']['ratio_to_base']; k1, k0 = (b['median_ppm_per_K'][b['sigma_mm'].index(x)] for x in (1., .15)); vu = u['s50_mm']['value']
        call = lambda ok, sure: ('right' if sure else 'right, but not firmly') if ok else ('wrong' if sure else 'wrong, but not firmly')
        out['verdict'] = [dict(prediction=1, call=call(1.6 <= rd['value'] <= 2.2, rd['low95'] >= 1.6 and rd['high95'] <= 2.2), sentence=f"Twice the depth lets the shims hide {rd['value']:.1f} times the coil error; we predicted 1.6 to 2.2, but 32 magnets only pin it to {rd['low95']:.1f} to {rd['high95']:.1f}."),
          dict(prediction=2, call=call(rp['value'] < 1.15, rp['high95'] < 1.15), sentence=f"Twice as many pockets in the same room gains {100*(rp['value']-1):.0f}%; we predicted under 15%, and the range is {100*(rp['low95']-1):.0f} to {100*(rp['high95']-1):.0f}%."),
          dict(prediction=3, call=call(vu > 3, True), sentence=f"With no limit on depth and one correction, half the magnets already fail at {vu:.1f} mm; we predicted above 3 mm. There is room for the steel, but one round of correction does not get it right."),
          dict(prediction=4, call=call(.6 <= k1 <= .9, True), sentence=f"The error is hidden, not removed: the shimmed field moves {k1:.2f} ppm per kelvin of steel at 1 mm of coil error, against {k0:.2f} at 0.15 mm; we predicted 0.6 to 0.9.")]
    json.dump(out, open(H+'/'+name, 'w'), separators=(',', ':'))
    for s, o in out['settings'].items(): print(s, o['sigma_mm'], 'share', o['fraction_under_10ppm'], '\n   s50', o['s50_mm'], 'plan', o['s50_plan_any_thickness_perfect_steel_mm']['value'], 'rounded', o['s50_rounded_perfect_steel_mm']['value'], 'median ppm', o['median_ppm'], 'kg', o['median_kg'], 'failed solves', o['solver_failed'])
    return out
def loadall(): return [json.load(open(os.path.join(WORK, f))) for f in sorted(os.listdir(WORK)) if f.endswith('.json') and not any(x in f for x in ('_lam', '_draw', 'rounds_'))]
if __name__ == '__main__':
    from multiprocessing import Pool; q = '--quick' in sys.argv
    if q: WORK = tempfile.mkdtemp(); NMAG = 3; J = [(s, m, x) for s in ('base', 'deep') for m in range(3) for x in (.5, 1.)]
    else: J = [(s, m, x) for s in SET for x in ([.15]+BASE if s == 'base' else BASE) for m in range(NMAG)]
    if '--report' not in sys.argv:
        with Pool(3) as p:
            t0 = time.time(); R = []
            for i, r in enumerate(p.imap_unordered(run, J, chunksize=1 if q else 8)):
                R.append(r)
                if i % 50 == 0: print(i, len(J), round(time.time()-t0), flush=True)
            if not q:          # stopping rule of METHOD.md
                for rnd in range(3):
                    K = []; R = loadall()
                    for s in SET:
                        Q = [r for r in R if r['setting'] == s]; sig = sorted({r['sigma'] for r in Q}); F = (table(Q, 'ppm', sig, range(NMAG)) < 10).astype(float).mean(0); f = mono(F); i = np.where(f <= .5)[0]
                        if not len(i): K += [(s, m, x) for x in MORE if x > sig[-1] for m in range(NMAG)][:NMAG]
                        elif i[0] > 0 and sig[i[0]]/sig[i[0]-1] > 1.3: x = round(float(np.sqrt(sig[i[0]]*sig[i[0]-1])), 2); K += [(s, m, x) for m in range(NMAG)]
                    print('round', rnd, sorted({(k[0], k[2]) for k in K}), flush=True)
                    if not K: break
                    p.map(run, K, chunksize=4)
        if '--later' in sys.argv:
            with Pool(3) as p: p.map(run, [(s, m, x) for s, X in zip(LATER, ((.5, .71, .84, 1.), (.71, 1., 1.19, 1.41, 1.68, 2.), (.71, 1., 1.41, 2., 2.83, 4., 5.66), (1., 1.19, 1.41, 1.68, 2.))) for x in X for m in range(NMAG)], chunksize=8)
    R = R if q else loadall(); report(R, 'shim_limit_quick.json' if q else 'shim_limit.json')
