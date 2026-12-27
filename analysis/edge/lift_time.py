"""How a slow outside field gets into our magnet, second by second: currents in every metal shell, in the magnet, and in the proposed loop. -> lift_time.json. About 20 s.
Each shell is cut into thin rings (round, no holes; seams in the cold shield are tried separately). Magnet and loop are closed on themselves without resistance. M dI/dt + R I = -F dB/dt, solved by its own decay times.
A PROPOSAL where it speaks of the loop. Teaching design, not a medical device."""
import json, os, sys
for k_ in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k_] = '1'          # one thread: on a busy computer several made this 30 times slower
import numpy as np; from scipy.linalg import eigh
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/..'); from em import *; from params import *
f4 = lambda v: float(f'{float(v):.4g}'); HZ = GAMMA*1e-9; LL = json.load(open(H+'/lift_loop.json')); ST = {p['id']: p for p in json.load(open(H+'/../cryo/stack.json'))['parts']}
# resistivity at working temperature, ohm m. Steels: usual handbook values. Aluminium: assumed from its grade, with a low and a high case, because nobody has measured our sheets
RHO = {'300K': 7.3e-7, '4K': 5.3e-7}; AL = {'Al 1100-O': dict(low=1.5e-9, mid=2.4e-9, high=3.9e-9), 'Al 6061-T6': dict(low=1.3e-8, mid=1.6e-8, high=2.2e-8)}
WHO = ['VV_BORE', 'VV_SHELL', 'VV_END', 'RS_BORE', 'RS_SHELL', 'RS_END', 'HV_BORE', 'HV_SHELL', 'HV_END', 'F_CENTRE', 'F_THRUST', 'F_M3TUBE', 'WEB', 'S1_TUBE', 'BAND_M1', 'BAND_M2', 'BAND_M3', 'BAND_S1']
WHICH = []                                                        # part of each ring, in order
def shells(step=.02):
    r, z, dr, dz, mat, st = [], [], [], [], [], []; WHICH.clear()
    for i in WHO:
        p = ST[i]
        for sg in ((1, -1) if p['mirror'] else (1,)):
            a, b = p['r_out']-p['r_in'], p['z2']-p['z1']; n, m = max(1, round(a/step)), max(1, round(b/step))
            for j in range(n):
                for k in range(m): r.append(p['r_in']+(j+.5)*a/n); z.append(sg*(p['z1']+(k+.5)*b/m)); dr.append(a/n); dz.append(b/m); mat.append(p['material']); st.append(p['stage']); WHICH.append(i)
    return [np.array(v) for v in (r, z, dr, dz)]+[mat, st]
def mutual(r1, z1, r2, z2): return 2*np.pi*r1[:, None]*aphi(r2[None], z2[None], r1[:, None], z1[:, None])
CL = [c for _, c in coil_list()]; N_ = [pack_nodes(c) for c in CL]; a, zz, w = (np.concatenate([n[i] for n in N_]) for i in range(3)); w = w/I_OP
L1 = json.load(open(H+'/../magnet/magnet.json'))['L_H']; F1 = (w*np.pi*a*a).sum(); b1 = field(CL, np.array([1e-6]), np.array([0.]))[1][0]/I_OP
P3 = LL['loop']['three_pairs']['pairs']; GMR = .2235*(WIRE_Z+WIRE_R); lay = ((3, .022, 3, .018), (4, .044/3, 5, .018), (4, .020, 5, .012))
lr, lz = map(np.array, zip(*[(q['r_m']+(i-(nl-1)/2)*d, s*(q['z_m']+(j-(nt-1)/2)*e)) for q, (nl, d, nt, e) in zip(P3, lay) for i in range(nl) for j in range(nt) for s in (1, -1)]))
_G = {}
def geometry(step, extra):
    if (step, extra) in _G: return _G[step, extra]
    r, z, dr, dz, mat, st = shells(step)
    if extra:                                                                       # one more cold sleeve: radius, half length, thickness, resistivity
        ra, ha, ta, _ = extra; m = round(2*ha/step); r = np.r_[r, np.full(m, ra)]; z = np.r_[z, -ha+(np.arange(m)+.5)*2*ha/m]; dr = np.r_[dr, np.full(m, ta)]; dz = np.r_[dz, np.full(m, 2*ha/m)]; mat = mat+['sleeve']*m; st = st+['4K']*m
    n = len(r); g = .2235*(dr+dz); zz_ = z[:, None]-z[None]; same = np.eye(n, dtype=bool)
    M = 2*np.pi*r[:, None]*aphi(r[None], np.where(same, z[None]+g, z[None]), r[:, None], z[:, None]); M = (M+M.T)/2
    F = np.pi*r*r; b = ring(r, z, 1e-9, 0.)[1]
    ALL = [((a, zz, w), F1, b1), ((lr, lz, np.ones(len(lr))), np.pi*(lr**2).sum(), ring(lr, lz, 1e-9, 0.)[1].sum())]       # circuits without resistance: magnet, loop
    C = np.array([(mutual(r, z, k[0][0], k[0][1])*k[0][2]).sum(1) for k in ALL])
    _G[step, extra] = r, dr, dz, mat, st, M, F, b, ALL, C, WHICH+['sleeve']*(n-len(WHICH)); return _G[step, extra]
M12 = float(w@mutual(a, zz, lr, lz)@np.ones(len(lr)))
def system(loop, al, step=.02, extra=None, seam={}):
    r, dr, dz, mat, st, M, F, b, ALL, C, wh = geometry(step, extra); K = ALL[:2 if loop else 1]; C = C[:len(K)]; S = np.zeros((len(K),)*2)
    R = np.array([extra[3] if m == 'sleeve' else AL[m][al] if m in AL else RHO[s] for m, s in zip(mat, st)])*2*np.pi*r/(dr*dz)*np.array([seam.get(i, 1.) for i in wh])
    for i, k in enumerate(K):
        for j, q in enumerate(K): S[i, j] = L1 if i == j == 0 else (LL['hand_check']['matrix_H'][1][1] if i == j else M12)
    Fk = np.array([k[1] for k in K]); bk = np.array([k[2] for k in K]); X = np.linalg.solve(S, np.c_[Fk, C])
    left = 1-bk@X[:, 0]; Mr = M-C.T@X[:, 1:]; Fr = F-C.T@X[:, 0]; br = b-bk@X[:, 1:]                                     # flux keepers taken out: they answer at once
    lam, V = eigh(np.diag(R), (Mr+Mr.T)/2); c = -(br@V)*(V.T@Fr); q = (lam < 2000) & (abs(c) > 1e-7); return left, c[q], lam[q]        # what is gone in half a millisecond is left out
def step_(s, t): l, c, lam = s; return l+(c[None]*np.exp(-np.asarray(t, float)[:, None]*lam[None])).sum(1)
T = np.array([.01, .03, .1, .2, .3, .5, .7, 1, 1.5, 2, 3, 4, 5, 7, 10, 13, 20, 30, 45, 60, 100])
def visit(s, hold, rise):
    """largest field inside while something comes in `rise` seconds, stays `hold`, and goes again"""
    l, c, lam = s; t = np.linspace(0, 2*rise+hold+30, 1500); h = lambda t: np.where(t > 0, l*np.maximum(t, 0)+((c/lam)[None]*(1-np.exp(-np.maximum(t, 0)[:, None]*lam[None]))).sum(1), 0.)
    return float(np.abs((h(t)-h(t-rise)-h(t-rise-hold)+h(t-2*rise-hold))/rise).max())
o = dict(what=__doc__.split('\n')[0], cls='computed; resistivity of the two aluminium grades at 50 K assumed, with a low and a high case', assumed=dict(steel_ohm_m=RHO, aluminium_ohm_m=AL, holes='none, and in `ours` and `with_three_pair_loop` no seams either. The cold shield is drawn with seams: bore tube slit lengthwise with a glass strip, end plates in two halves, outer shell rolled as three staves with blind rivets (parts.csv). See `seams`'))
for nm, lp in (('ours', 0), ('with_three_pair_loop', 1)):
    q = {}
    for al in ('mid', 'low', 'high'):
        s = system(lp, al); y = step_(s, T); hold = np.array([0, 1, 2, 3, 5, 8, 13, 20, 40]); big = np.argsort(-abs(s[1]))[:4]
        q[al] = dict(left_after_s=dict(zip(map(str, T), map(f4, y))), left_in_the_end=f4(s[0]), slowest_decays=[dict(share=f4(s[1][i]), seconds=f4(1/s[2][i])) for i in big], comes_in_2_s_stays_s=dict(zip(map(str, hold), [f4(visit(s, h, 2.)) for h in hold])))
        q[al]['half_way_s'] = f4(np.interp(s[0]/2, step_(s, np.geomspace(1e-3, 60, 800)), np.geomspace(1e-3, 60, 800))) if not lp else None
        q[al]['most_left'] = f4(max(step_(s, np.geomspace(1e-3, 200, 3000)))); q[al]['most_left_at_s'] = f4(np.geomspace(1e-3, 200, 3000)[np.argmax(step_(s, np.geomspace(1e-3, 200, 3000)))])
    o[nm] = q
q = o['seams'] = dict(why='the shield as drawn has seams, and how well a riveted joint conducts at 50 K is given nowhere: found by a hostile reader after the first version', cases={})
NO = 1e7                                                                                 # as good as no current round
for nm, sm in (('no seams at all', {}), ('bore tube and end plates let no current round, outer shell like solid metal', dict(RS_BORE=NO, RS_END=NO)), ('the same, seams double the resistance of the outer shell', dict(RS_BORE=NO, RS_END=NO, RS_SHELL=2.)), ('no current round any part of the shield', dict(RS_BORE=NO, RS_END=NO, RS_SHELL=NO))):
    s = system(0, 'mid', seam=sm); g = np.geomspace(1e-3, 60, 800); y = step_(s, g); q['cases'][nm] = dict(half_way_s=f4(np.interp(s[0]/2, y, g)), left_after_1_s=f4(step_(s, [1.])[0]), left_after_5_s=f4(step_(s, [5.])[0]), lag_s=f4(np.interp(.632*s[0], y, g)))
c2 = system(0, 'mid', .012); o['finer_rings'] = dict(left_after_1_s=[o['ours']['mid']['left_after_s']['1.0'], f4(step_(c2, [1.])[0])], left_after_5_s=[o['ours']['mid']['left_after_s']['5.0'], f4(step_(c2, [5.])[0])])
# Can this kind of thing make the maker's curve, weakest at 10 to 16 s and better again after a minute? Try one sleeve of very pure cold metal, everywhere it could sit, with the loop
best = []
for ra in (.49, .565, .70, .84):                                          # free of every other shell
    for ha in (.2, .35, .49):
        for rho in (1.5e-10, 5e-10):
            s = system(1, 'mid', .035, (ra, ha, .005, rho)); tt = np.geomspace(.05, 400, 1500); y = step_(s, tt); i = int(np.argmax(y)); best.append(dict(radius_m=ra, half_length_m=ha, resistivity=rho, most_left=f4(y[i]), at_s=f4(tt[i]), left_in_the_end=f4(s[0]), hump=f4(y[i]/s[0]-1)))
best.sort(key=lambda q: -q['hump']); o['can_a_cold_sleeve_make_the_hump'] = dict(tried=len(best), what='5 mm of copper or aluminium so pure that it conducts 100 or 30 times better than warm, at 4 K, at four radii and three lengths, with the three-pair loop', most_hump=best[:3], maker='peak 2.3 times its value after 75 s')
print(json.dumps({k: (v if k in ('finer_rings', 'can_a_cold_sleeve_make_the_hump', 'seams') else {a: q['left_after_s'] for a, q in v.items()}) for k, v in o.items() if isinstance(v, dict) and k != 'assumed'})[:3500]); json.dump(o, open(H+'/lift_time.json', 'w'), indent=1)
