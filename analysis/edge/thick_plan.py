"""Can piles of real thickness do what the thin strips of 'no depth limit' promise? checks.py planned again with each block's strength at its last thickness, and for thick piles that never settled.
Here each step uses the true slope (how a block's field changes when one more mm is added to it), no pile may change by more than a set amount per step, and a step that makes things worse is taken back and halved.
Piles may fill the 59 mm between the gradient windings and no more. Writes checks.thick_piles into shim_limit.json.   python thick_plan.py .84 2"""
from checks import *; CAP = 59.; T_END = time.time()+60*float(os.environ.get('EDGE_MINUTES', 30))
def lp(b, J, lo, hi):
    n = len(lo); one = np.ones((len(b), 1)); b = b+J@lo; c = b.mean(); r = linprog(np.r_[np.full(n, LAM), 0, 1], np.block([[J, -one, -one], [-J, one, -one]]), np.r_[c-b, b-c], bounds=[*zip(np.zeros(n), hi-lo), (None, None), (0, None)], method='highs-ipm', options=dict(time_limit=60)); return None if r.x is None else lo+r.x[:n]
def newton(a):
    s, m, sig = a; r = run(a); g = steel(s)[0]; w = world(); h = errors(m, sig); fD, fK = w['nD']+w['ED']@h, w['nK']+w['EK']@h; t = np.minimum(np.array(r['plan_mm']), CAP); ev = lambda t: float(np.ptp(fD+thick(t, w['D'], g)[0])); p = ev(t); tr = [p]; R_ = 20.; J = None
    for i in range(14):
        if J is None: u = np.maximum(t, .3); E0, _ = thick(u, w['D'], g, True); d = np.maximum(.02*u, .1); E1, _ = thick(u+d, w['D'], g, True); J = (E1-E0)/d; b = fD+E0.sum(1)-J@u
        n = lp(b, J, np.maximum(t-R_, 0), np.minimum(t+R_, CAP))
        if n is None or time.time() > T_END: break
        q = ev(n)
        if q < p-.05: t, p, J = n, q, None; tr.append(p)
        else: R_ /= 3
        if R_ < 1 or p < 5: break
    return dict(setting=s, magnet=m, sigma=sig, thickness_limit_mm=CAP, plan_thin_no_limit=r['plan'], best_with_real_blocks=float(np.ptp(fK+thick(t, w['K'], g)[0])), steps_at_fit_points=tr, thickest_mm=float(t.max()), at_the_limit=int((t > .999*CAP).sum()), kg=float(t.sum()*1e-3*g['area']*RHO), out_of_time=bool(time.time() > T_END))
if __name__ == '__main__':
    X = [float(x) for x in (sys.argv[1:] or ['.84'])]
    with Pool(int(os.environ.get('EDGE_PROCS', 3))) as p:
        for q in p.imap(newton, [('no depth limit', m, x) for x in X for m in range(NM)]):
            print({k: (round(v, 2) if isinstance(v, float) else [round(y, 1) for y in v] if isinstance(v, list) else v) for k, v in q.items() if k != 'setting'}, flush=True)
            d = json.load(open(H+'/shim_limit.json')); c = d.setdefault('checks', {}); c['thick_piles'] = [z for z in c.get('thick_piles', []) if (z['magnet'], z['sigma']) != (q['magnet'], q['sigma']) and 'steps_at_fit_points' in z]+[q]; json.dump(d, open(H+'/shim_limit.json', 'w'), separators=(',', ':'))
