"""python dense/assemble.py [sub ...]   builds the modules in dense/parts, writes dense/export/<sub>.npz (whole) and dense/export/cut/<sub>.npz (quarter cut away), prints the count.
python dense/assemble.py check sub   looks for floating pieces and for pieces that run into each other (own and others')."""
import sys, os, json, math, time, glob, importlib, traceback, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H+'/parts']; import kit as K, layout as L; from manifold3d import Manifold, Mesh, CrossSection
def tri(m): q = m.to_mesh(); return np.asarray(q.vert_properties, 'f4')[:, :3], np.asarray(q.tri_verts, 'i4')
def save(path, items):
    D = {'meta': json.dumps([{k: i[k] for k in ('id', 'mat', 'n', 'name', 'why')} for i in items])}
    for i in items: D[i['id']+'|V'], D[i['id']+'|F'], D[i['id']+'|C'], D[i['id']+'|T'] = i['V'], i['F'], i['C'], np.asarray(i['T'], 'f4')
    np.savez(path+'.tmp.npz', **D); os.replace(path+'.tmp.npz', path)
def wedge(a, b): p = [(0, 0)]+[(4000*math.cos(math.radians(a+(b-a)*i/24)), 4000*math.sin(math.radians(a+(b-a)*i/24))) for i in range(25)]; return CrossSection([np.array(p)]).extrude(12000).translate((0, 0, -6000))
def cutaway(p, V, F):
    ab = L.CUT[p['cut']] if isinstance(p['cut'], str) else p['cut']; out = []; z = np.zeros(len(F), 'u1'); base = dict(id=p['id'], mat=p['mat'], name=p['name'], why=p['why'])
    if ab is None: return [dict(base, V=V, F=F, C=z, T=p['T'], n=len(p['T']))]
    a, b = ab; keep = []; W = None; size = float((V.max(0)-V.min(0)).max())
    for i, T in enumerate(p['T']):
        X = V@T[:3, :3].T+T[:3, 3]; an = np.degrees(np.arctan2(X[:, 1], X[:, 0])) % 360; ins = (an > a) & (an < b); c = X.mean(0); ca = math.degrees(math.atan2(c[1], c[0])) % 360
        if not ins.any(): keep.append(T); continue
        if ins.all(): continue
        if size < 110:
            if not a < ca < b: keep.append(T)
            continue
        W = W or wedge(a, b); s = K.put(p['solid'], T)-W
        if s.is_empty(): continue
        v, f = tri(s); C = np.zeros(len(f), 'u1')
        for q in (a, b): t = np.array([-math.sin(math.radians(q)), math.cos(math.radians(q)), 0]); C |= np.all(abs(v[f]@t) < .02, axis=1).astype('u1')
        out.append(dict(base, id='%s~%d' % (p['id'], i), V=v, F=f, C=C, T=np.eye(4)[None], n=1))
    if keep: out.append(dict(base, V=V, F=F, C=z, T=np.array(keep), n=len(keep)))
    return out
def keepfits(n, fits):
    import fcntl
    with open(H+'/export/fits.lock', 'w') as l: fcntl.flock(l, fcntl.LOCK_EX); p = H+'/fits.json'; D = json.load(open(p)) if os.path.exists(p) else {}; D[n] = sorted([list(x) for x in fits]); json.dump(D, open(p, 'w'), indent=0)
def one(n):
    t = time.time()
    try:
        s = importlib.import_module(n).build(); W, C = [], []
        for p in s.parts:
            V, F = tri(p['solid']); W.append(dict(id=p['id'], mat=p['mat'], name=p['name'], why=p['why'], V=V, F=F, C=np.zeros(len(F), 'u1'), T=p['T'], n=len(p['T']))); C += cutaway(p, V, F)
        os.makedirs(H+'/export/cut', exist_ok=True); save(H+'/export/%s.npz' % n, W); keepfits(n, s.fits); save(H+'/export/cut/%s.npz' % n, C)
        return n, len(W), sum(w['n'] for w in W), sum(len(w['F'])*w['n'] for w in W), sum(len(w['F']) for w in W), time.time()-t, ''
    except Exception as e: return n, 0, 0, 0, 0, time.time()-t, traceback.format_exc().strip().split('\n')[-1]+' | '+' '.join(x.strip() for x in traceback.format_exc().split('\n') if '/parts/' in x)[-160:]
def load(n):
    Z = np.load(H+'/export/%s.npz' % n); o = []
    for m in json.loads(str(Z['meta'])):
        s = Manifold(Mesh(Z[m['id']+'|V'], Z[m['id']+'|F'].astype('u4')))
        for i, T in enumerate(Z[m['id']+'|T']): X = Z[m['id']+'|V']@T[:3, :3].T+T[:3, 3]; o.append((n, m['id'], i, m['mat'], s, T, X.min(0), X.max(0)))
    return o
def check(n, limit=90):
    s = importlib.import_module(n).build(); fits = {frozenset(x) for x in s.fits}; mine = load(n); rest = [x for f in glob.glob(H+'/export/*.npz') for x in ([] if os.path.basename(f)[:-4] == n else load(os.path.basename(f)[:-4]))]; al = mine+rest; lo, hi = np.array([x[6] for x in al]), np.array([x[7] for x in al]); t = time.time(); hit, loose, seen, skip = {}, {}, 0, 0
    soft = {'weld', 'solder'}; bolts = {'bolt', 'bolt_black', 'zinc'}; cache = {}
    def placed(i):
        if i not in cache: cache[i] = K.put(al[i][4], al[i][5])
        return cache[i]
    for i in range(len(mine)):
        if time.time()-t > limit: skip = len(mine)-i; break
        near = np.where(np.all((lo < hi[i]+1.5) & (hi > lo[i]-1.5), axis=1))[0]; touch = False; seen += 1
        for j in near:
            if j == i or (j < i and touch): continue
            a, b = al[i], al[j]
            if a[1] == b[1] and a[0] == b[0] and a[3] in ('foil', 'net'): touch = True; continue
            v = (placed(i) ^ placed(j)).volume()
            if v > 0: touch = True
            elif not touch: touch = placed(i).min_gap(placed(j), 1.5) < 1.45
            if v > 30 and not ({a[3], b[3]} & soft) and frozenset((a[1], b[1])) not in fits: k = ('bolt in solid metal, no hole: ' if {a[3], b[3]} & bolts else 'RUNS INTO: ')+a[1]+' / '+b[0]+'.'+b[1]; h = hit.setdefault(k, [0, 0.]); h[0] += 1; h[1] = max(h[1], v)
        if not touch: loose[al[i][1]] = loose.get(al[i][1], 0)+1
    print('%s: %d pieces looked at, %d not reached in the time' % (n, seen, skip)); print('FLOATING:', loose or 'none')
    for k, (c, v) in sorted(hit.items(), key=lambda q: (q[0][0] == 'b', -q[1][1]))[:30]: print('%s  x%d, up to %.0f mm3' % (k, c, v))
    if not hit: print('nothing runs into anything')
if __name__ == '__main__':
    a = sys.argv[1:]; os.nice(6)
    if a and a[0] == 'check': os.execv(sys.executable, [sys.executable, H+'/clash.py', 'only='+a[1], 'seconds=30'])      # the fast check, same question
    os.environ['SLOT_PRIO'] = '1'; sys.path.insert(0, H); from slot import slot; _s = slot('geo'); _s.__enter__()          # two builds or checks at a time (see slot.py); waits its turn
    N = a or sorted(os.path.basename(f)[:-3] for f in glob.glob(H+'/parts/[a-z]*.py')); 
    if len(N) == 1: R = [one(N[0])]
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(min(4, len(N))) as ex: R = list(ex.map(one, N))
    for r in R: print('%-10s %4d kinds %6d pieces %9d triangles (%d stored) %5.1f s %s' % r)
    if len(R) > 1: print('ALL        %4d kinds %6d pieces' % (sum(r[1] for r in R), sum(r[2] for r in R))); json.dump([dict(sub=r[0], kinds=r[1], pieces=r[2], error=r[6]) for r in R], open(H+'/count.json', 'w'), indent=1)
