"""What is left in magnets that fail, by harmonic order. Reads the finished runs in $EDGE_WORK, writes 'left' into shim_limit.json. Every figure in RESULT.md's section on leftovers comes from here."""
from shim_limit import *; import glob
N = nm(NO); od = np.array([q[0] for q in N]); az = np.array([abs(q[1]) for q in N]); des = np.array([np.sqrt((world()['hn'][od == l]**2).sum()) for l in range(1, NO+1)])
R = [json.load(open(f)) for f in glob.glob(WORK+'/*.json') if not any(x in f for x in ('_lam', '_draw', 'rounds_', 'seven'))]
by = lambda q, k: [round(float(np.median([np.sqrt((np.array(r[k])[od == l]**2).sum()) for r in q])), 2) for l in range(1, NO+1)]
slow = lambda q: round(float(np.median([(np.array(r['after'])[(od > 0) & (az <= 3)]**2).sum()/(np.array(r['after'])[od > 0]**2).sum() for r in q])), 2)
O = dict(what='median over magnets of the root sum square of the coefficients of each order 1 to 16, ppm at 225 mm', design_alone=des.round(2).tolist(), groups=[])
for s, xs in (('base', (.5, .84, 1., 2.)), ('deep', (1.19, 2.)), ('no depth limit', (.84, 2., 4.))):
    for x in xs:
        q = [r for r in R if r['setting'] == s and r['sigma'] == x]
        for t, f in (('perfect plan fails', lambda r: r['plan'] >= 10), ('only the steelwork fails', lambda r: r['ppm'] >= 10 > r['plan']), ('passes', lambda r: r['ppm'] < 10)):
            p = [r for r in q if f(r)]
            if p: O['groups'].append(dict(setting=s, sigma_mm=x, group=t, magnets=len(p), before=by(p, 'before'), after=by(p, 'after'), share_of_leftover_with_up_to_3_waves_round_the_bore=slow(p))); o = O['groups'][-1]; print(s, x, t, len(p), 'slow', o['share_of_leftover_with_up_to_3_waves_round_the_bore'], '\n   before', o['before'], '\n   after ', o['after'])
d = json.load(open(H+'/shim_limit.json')); d['left'] = O; json.dump(d, open(H+'/shim_limit.json', 'w'), separators=(',', ':'))
