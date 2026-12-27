"""Asked for after the first table was seen: does patience or cleaner work move the limit? See the addendum in METHOD.md.
Every leaf that is added gets its own fresh weight and place error; leaves left alone keep theirs; taking leaves away thins the pile evenly.
Up to five measure-and-correct rounds. Writes 'rounds' into shim_limit.json. Finished runs are kept in $EDGE_WORK."""
import sys, json, os; import shim_limit as Q; from shim_limit import *; from multiprocessing import Pool
ERR = {'as assumed: 0.5 mm, 1%': (.5, .01, 5), 'place 0.25 mm': (.25, .01, 3), 'place 0.1 mm': (.1, .01, 3), 'weight 0.3%': (.5, .003, 3)}      # place mm, weight share, rounds of correction
SIG = {'base': (.5, .71, .84, 1.), 'deep': (.5, .71, 1., 1.19, 1.41, 1.68, 2.), 'no depth limit': (.5, .71, 1., 1.41, 2., 2.83, 4., 5.66)}
LESS = {'base': (.71, .84, 1.), 'deep': (.71, 1., 1.41, 1.68), 'no depth limit': (.71, 1., 1.41, 2., 2.83, 4.)}; ORDER = [list(ERR)[i] for i in (0, 2, 3, 1)]          # cleaner work: fewer coil errors, trimmed for time
def one(a):
    s, e, m, sig = a; fn = f'{WORK}/rounds_{s}_{list(ERR).index(e)}_{m}_{sig}.json'.replace(' ', '-')
    if os.path.exists(fn): return json.load(open(fn))
    pl, wt, nr = ERR[e]; g, (A, Ad, Az, B, Bd, Bz) = steel(s); w = world(); h = errors(m, sig); fD, fK = w['nD']+w['ED']@h, w['nK']+w['EK']@h; n = A.shape[1]; L = w['EK'][:, :4] if g['slopes'] else None; pp_ = lambda f: float(np.ptp(flat(f, L))); rng = np.random.default_rng([SEED, m, 77]); u = g['area']*1e-3*RHO
    t, st = plan(fD, A, g); o = dict(setting=s, errors=e, magnet=m, sigma=sig, solver=[st], plan=pp_(fK+B@t)); k = np.zeros(n); W = np.zeros((3, n)); pp = []; moved = []; new = leaves(t, fD, A, g); o['rounded'] = pp_(fK+B@new)
    for i in range(nr+1):
        d = new-k; z = rng.normal(size=(3, n)); up = d > 0; W = W*np.where(up, 1, np.where(k > 0, new/np.maximum(k, 1e-9), 0)); add = np.where(up, d, 0); W += np.array([add*(1+wt*z[0]), add*pl*z[1], add*pl*z[2]]); k = new; moved.append(float(np.abs(d).sum()*u))
        pp.append(pp_(fK+B@W[0]+Bd@W[1]+Bz@W[2]))
        if i == nr or (i == 1 and o['plan'] > 12): break                            # a magnet whose perfect plan misses by this much cannot be rescued by fitting
        b = fD+A@W[0]+Ad@W[1]+Az@W[2]-A@k; t, st = plan(b, A, g); o['solver'].append(st)
        if t is None: break
        new = leaves(t, b, A, g)
    o.update(ppm_by_round=pp+[pp[-1]]*(nr+1-len(pp)), moved_kg=moved, kg=float(k.sum()*u), thickest_mm=float(k.max())); json.dump(o, open(fn+'.t', 'w')); os.replace(fn+'.t', fn); return o
def dip(a): return run((*a[:3], LAM, a[3]))
def stats(R):
    """s50 against the number of corrections, with ranges from redraws of the magnets; ratio to base at the same number of corrections and the same redraw. Only coil errors that all 32 magnets have finished."""
    I = np.random.default_rng(6).integers(0, NMAG, (4000, NMAG)); O = {}; T = {(r['setting'], r['errors'], r['sigma'], r['magnet']): r for r in R}; B0_ = {}
    for s in SIG:
        O[s] = {}
        for e in ERR:
            xs = [x for x in SIG[s] if all((s, e, x, m) in T for m in range(NMAG))]; nr = ERR[e][2]; c = []
            if len(xs) < 2: continue
            G = [[T[s, e, x, m] for x in xs] for m in range(NMAG)]; best = np.minimum.accumulate(np.array([[r['ppm_by_round'] for r in g] for g in G]), 2); med = lambda f: [fl(np.median([f(g[i]) for g in G])) for i in range(len(xs))]
            for k in range(1, nr+1):
                F = (best[:, :, k] < 10).astype(float); b = np.array([s50(xs, F[i]) for i in I]); v = s50(xs, F); B0_[s, e, k] = (v, b); c.append(dict(corrections=k, s50_mm=fl(v) or None, low95=fl(np.quantile(b, .025, method='lower')) or None, high95=fl(np.quantile(b, .975, method='higher')), share=[fl(y) for y in F.mean(0)], median_ppm=[fl(y) for y in np.median(best[:, :, k], 0)]))
                if s != 'base' and ('base', e, k) in B0_: v0, b0 = B0_['base', e, k]; ok = b0 > 0; q = b[ok]/b0[ok]; c[-1]['ratio_to_base'] = [fl(v/v0), fl(np.quantile(q, .025, method='lower')), fl(np.quantile(q, .975, method='higher'))]
            O[s][e] = dict(sigma_mm=xs, place_mm=ERR[e][0], weight_share=ERR[e][1], by_corrections=c, share_perfect_plan=[fl(np.mean([g[i]['plan'] < 10 for g in G])) for i in range(len(xs))], share_rounded=[fl(np.mean([g[i]['rounded'] < 10 for g in G])) for i in range(len(xs))], median_kg=med(lambda r: r['kg']), median_thickest_mm=med(lambda r: r['thickest_mm']), solver_failed=sum('solver failed' in r['solver'] for g in G for r in g))
            print(s, '|', e, xs, '| perfect plan', O[s][e]['share_perfect_plan']); [print('    corrections', y['corrections'], 's50', y['s50_mm'], y['low95'], y['high95'], y['share'], y.get('ratio_to_base', '')) for y in c]
    return O
def dipstats(T):
    I = np.random.default_rng(6).integers(0, NMAG, (4000, NMAG)); P = np.array([r['ppm'] < 10 for r in T]).reshape(3, 4, NMAG).astype(float); sh = P.mean(2); dd = P.mean(1); b = dd[:, I].mean(2); q = lambda x: [fl(np.quantile(x, y)) for y in (.025, .975)]
    return dict(what='deep trays, two fittings, four independent draws of the fitting errors on the same 32 magnets', sigma_mm=[.5, .71, 1.], share_by_draw=sh.tolist(), share=sh.mean(1).tolist(), range95=[q(x) for x in b], drop_0p5_to_0p71=dict(value=fl((dd[0]-dd[1]).mean()), range95=q((dd[0]-dd[1])[I].mean(1))), rise_0p71_to_1=dict(value=fl((dd[2]-dd[1]).mean()), range95=q((dd[2]-dd[1])[I].mean(1))))
def save(**k): d = json.load(open(H+'/shim_limit.json')); d.update(k); json.dump(d, open(H+'/shim_limit.json', 'w'), separators=(',', ':'))
if __name__ == '__main__':
    if '--report' in sys.argv: save(rounds=stats([json.load(open(f'{WORK}/{f}')) for f in os.listdir(WORK) if f.startswith('rounds_') and f.endswith('.json')])); sys.exit()
    J = [(s, e, m, x) for e in ORDER for s in SIG for x in (SIG if e == ORDER[0] else LESS)[s] for m in range(NMAG)]; D = [('deep', m, x, d) for x in (.5, .71, 1.) for d in range(4) for m in range(NMAG)]
    with Pool(int(os.environ.get('EDGE_PROCS', 3))) as p:
        O = stats(p.map(one, J, chunksize=8)); save(rounds=O); O['dip'] = dipstats(p.map(dip, D, chunksize=8)); print(O['dip']); save(rounds=O)
