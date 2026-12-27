"""python dense/clash.py [seconds=60] [only=sub,sub] [jobs=2]
Collisions and floating pieces of the whole machine in one go, from dense/export. Every pair of pieces whose boxes meet is looked at once;
pairs that repeat with the same relative position (bolt in its hole, 200 times) are measured once. Says how much it did not reach."""
import sys, os, json, glob, time, importlib, numpy as np, multiprocessing as mp
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H+'/parts']
O = dict(x.split('=') for x in sys.argv[1:] if '=' in x); LIM = float(O.get('seconds', 60)); ONLY = set(O['only'].split(',')) if 'only' in O else None; J = int(O.get('jobs', 2))
SOFT = {'weld', 'solder', 'foil', 'net', 'foam', 'silicone', 'alu_tape', 'copper_tape', 'tie_black', 'tie_white'}; BOLT = {'bolt', 'bolt_black', 'zinc'}
G = []; P = []                                                          # shapes (sub, id, mat, V, F), pieces (shape, T)
def load():
    for f in sorted(glob.glob(H+'/export/*.npz')):
        n = os.path.basename(f)[:-4]; Z = np.load(f)
        for m in json.loads(str(Z['meta'])):
            G.append((n, m['id'], m['mat'], Z[m['id']+'|V'], Z[m['id']+'|F']))
            for T in Z[m['id']+'|T']: P.append((len(G)-1, T.astype(float)))
def shape(i, C={}):
    from manifold3d import Manifold, Mesh
    if i not in C: C[i] = Manifold(Mesh(G[i][3], G[i][4].astype('u4')))
    return C[i]
def work(q):
    a = shape(q[0]); b = shape(q[1]).transform(np.frombuffer(q[2]).reshape(3, 4)); v = (a ^ b).volume(); g = 0.
    if v <= 0: g = a.min_gap(b, 1.5)
    return v, g
def boxes():
    """Box of every piece in x, y, z and in radius and angle (rings and shells are thin there); kept per module until its export changes."""
    C = H+'/export/boxes'; os.makedirs(C, exist_ok=True); names = [G[g][0] for g, _ in P]; out = []; k = 0
    while k < len(P):
        n = names[k]; e = k
        while e < len(P) and names[e] == n: e += 1
        c = '%s/%s_%d_%d.npy' % (C, n, os.stat(H+'/export/%s.npz' % n).st_mtime_ns, e-k)
        try: B = np.load(c)
        except Exception:
            B = np.empty((e-k, 10), 'f4')
            for i in range(k, e):
                g, T = P[i]; X = G[g][3]@T[:3, :3].T+T[:3, 3]; Y = X[:, :2]; m = Y.mean(0); t = np.arctan2(m[1], m[0]); F = G[g][4]
                e0 = Y[F.ravel()]; d = Y[F[:, (1, 2, 0)].ravel()]-e0; q = np.clip(-(e0*d).sum(1)/np.maximum((d*d).sum(1), 1e-9), 0, 1)
                w = np.arctan2(Y[:, 1], Y[:, 0])-t; w = abs((w+np.pi) % (2*np.pi)-np.pi).max()
                B[i-k] = (*X.min(0), *X.max(0), np.hypot(*(e0+q[:, None]*d).T).min(), np.hypot(Y[:, 0], Y[:, 1]).max(), t, w if w < 2.6 else 7.)
            for o in glob.glob('%s/%s_*' % (C, n)): os.remove(o)
            np.save(c, B)
        out.append(B); k = e
    B = np.concatenate(out); return B[:, :3], B[:, 3:6], B[:, 6], B[:, 7], B[:, 8], B[:, 9]
def main():
    t0 = time.time(); load(); lo, hi, r0, r1, th, sp = boxes()
    sub = np.array([G[g][0] for g, _ in P]); own = np.array([ONLY is None or s in ONLY for s in sub]); order = np.argsort(lo[:, 0]); L0 = lo[order]; uniq = {}; PA, PB = [], []; gi = np.array([g for g, _ in P]); TT = np.array([T for _, T in P])
    for r, k in enumerate(order):                                        # sweep along x
        e = np.searchsorted(L0[:, 0], hi[k, 0]+1.5); c = order[r+1:e]
        if not len(c): continue
        c = c[(lo[c, 1] < hi[k, 1]+1.5) & (hi[c, 1] > lo[k, 1]-1.5) & (lo[c, 2] < hi[k, 2]+1.5) & (hi[c, 2] > lo[k, 2]-1.5) & (own[c] | own[k])]
        c = c[(r0[c] < r1[k]+1.5) & (r1[c] > r0[k]-1.5)]; w = abs((th[c]-th[k]+np.pi) % (2*np.pi)-np.pi); c = c[w < sp[c]+sp[k]+1.5/max(1., r0[k])+.002]
        PA.append(np.where(gi[c] >= gi[k], k, c)); PB.append(np.where(gi[c] >= gi[k], c, k))
    A = np.concatenate(PA) if PA else np.zeros(0, int); B = np.concatenate(PB) if PB else A; np_ = len(A); Ti = np.linalg.inv(TT)
    R = np.round(np.einsum('nij,njk->nik', Ti[A], TT[B]), 3)[:, :3].reshape(-1, 12)+0. if np_ else np.zeros((0, 12))
    for a, b, r in zip(A.tolist(), B.tolist(), R): uniq.setdefault((int(gi[a]), int(gi[b]), r.tobytes()), []).append((a, b))
    Q = sorted(uniq, key=lambda q: len(G[q[0]][4])+len(G[q[1]][4])-4000*(len(uniq[q]) > 8)); print('%d pieces, %d pairs of boxes meet, %d different ones, %.0f s to find them' % (len(P), np_, len(Q), time.time()-t0), flush=True)
    touch = np.zeros(len(P), bool); known = np.zeros(len(P), bool)+True; hit = {}; done = 0; t1 = time.time()
    with mp.get_context('fork').Pool(J) as pool:
        for q, (v, g) in zip(Q, pool.imap(work, Q, chunksize=24)):
            done += 1; A, B = G[q[0]], G[q[1]]
            if v > 0 or g < 1.45:
                for a, b in uniq[q]: touch[a] = touch[b] = True
            if v > 30 and not ({A[2], B[2]} & SOFT): k = ('BOLT ' if {A[2], B[2]} & BOLT else 'HIT  ')+'%s.%s / %s.%s' % (A[0], A[1], B[0], B[1]); h = hit.setdefault(k, [0, 0.]); h[0] += len(uniq[q]); h[1] = max(h[1], v)
            if time.time()-t1 > LIM: pool.terminate(); break
    for q in Q[done:]:
        for a, b in uniq[q]: known[a] = known[b] = False
    fits = json.load(open(H+'/fits.json')) if os.path.exists(H+'/fits.json') else {}          # pairs the builders declare as pressed, glued or screwed together
    fits = {frozenset(x) for l in fits.values() for x in l}; base = lambda i: i.split('~')[0]; dropped = 0
    for k in list(hit):
        x, y = [z.split('.', 1)[1] for z in k[5:].split(' / ')]
        if frozenset((base(x), base(y))) in fits: hit.pop(k); dropped += 1
    print('%d kinds of overlap left out because a builder declared the fit' % dropped)
    print('%d of %d different pairs measured in %.0f s' % (done, len(Q), time.time()-t1)); loose = {}
    for k in np.where(~touch & known & own)[0]: s = G[P[k][0]]; loose.setdefault(s[0], {}).setdefault(s[1], 0); loose[s[0]][s[1]] += 1
    for s in sorted(loose): print('FLOATING %s: %d pieces: %s' % (s, sum(loose[s].values()), ', '.join('%s x%d' % x for x in sorted(loose[s].items(), key=lambda x: -x[1])[:14])))
    r = {}
    for k, (c, v) in hit.items(): a, b = [x.split('.')[0] for x in k[5:].split(' / ')]; r.setdefault((a, b), []).append((v, c, k))
    json.dump(dict(pieces=len(P), pairs=len(Q), measured=done, floating=loose, hits={k: v for k, v in hit.items()}), open(H+'/clash.json', 'w'), indent=0)
    for (a, b), l in sorted(r.items(), key=lambda x: (x[0][0] == x[0][1], -max(l[0] for l in x[1]))): print('%s / %s: %d kinds of overlap; largest: %s' % (a, b, len(l), '; '.join('%s x%d %.0f mm3' % (k[5:], c, v) for v, c, k in sorted(l, reverse=True)[:4])))
if __name__ == '__main__':
    os.nice(6); from slot import slot
    with slot('geo'): main()
