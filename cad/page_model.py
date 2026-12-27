"""Writes export/page_model.json, the light model for the page: revolve profiles where a part is round, small meshes where not."""
import base64, json, math, os
import numpy as np
import layout as L

def basis(d):
    d = np.asarray(d, float); d = d/np.linalg.norm(d); a = np.array([0, 0, 1.]) if abs(d[2]) < .9 else np.array([1., 0, 0])
    u = np.cross(a, d); u /= np.linalg.norm(u); return u, np.cross(d, u), d

def grid(P, closeu):                      # P: (nu, nv, 3) quads, v always closed
    nu, nv, _ = P.shape; F = []
    for i in range(nu if closeu else nu-1):
        for j in range(nv):
            a, b, c, d = i*nv+j, i*nv+(j+1) % nv, ((i+1) % nu)*nv+(j+1) % nv, ((i+1) % nu)*nv+j
            F += [(a, b, c), (a, c, d)]
    return P.reshape(-1, 3), F

def hexa(c, U, V, W):                     # centre, half vectors
    c = np.asarray(c, float); V8 = [c+i*U+j*V+k*W for k in (-1, 1) for j in (-1, 1) for i in (-1, 1)]
    F = [(0, 2, 1), (1, 2, 3), (4, 5, 6), (5, 7, 6), (0, 1, 4), (1, 5, 4), (2, 6, 3), (3, 6, 7), (0, 4, 2), (2, 4, 6), (1, 3, 5), (3, 7, 5)]
    if np.dot(np.cross(U, V), W) < 0: F = [f[::-1] for f in F]
    return np.array(V8), F

def tube(p0, p1, r, ri, n):
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float); u, v, d = basis(p1-p0)
    t = np.arange(n)*2*math.pi/n; e = np.outer(np.cos(t), u)+np.outer(np.sin(t), v)
    if ri <= 0:
        V = np.vstack([p0+r*e, p1+r*e, p0, p1]); F = []
        for j in range(n):
            k = (j+1) % n; F += [(j, k, n+k), (j, n+k, n+j), (2*n, k, j), (2*n+1, n+j, n+k)]
        return V, F
    P = np.stack([p0+ri*e, p0+r*e, p1+r*e, p1+ri*e]); V, F = grid(P, True); return V, [f[::-1] for f in F]

def mesh(pr):
    k = pr[0]
    if k == 'tube': r = pr[3]; return tube(pr[1], pr[2], r, pr[4], 28 if r > .09 else 18 if r > .03 else 10)
    if k == 'bolt':
        _, p, d, dia, Lb, h = pr[:6]; p, d = np.array(p), np.array(d); V, F = tube(p-d*(pr[6] if len(pr) > 6 else dia), p, h/2, 0, 6); V2, F2 = tube(p, p+d*Lb, dia/2, 0, 6)   # head and shank
        return np.vstack([V, V2]), list(F)+[tuple(x+len(V) for x in f) for f in F2]
    if k == 'box':
        _, c, s, a = pr; ca, sa = math.cos(math.radians(a)), math.sin(math.radians(a))
        return hexa(c, np.array([ca, sa, 0])*s[0]/2, np.array([-sa, ca, 0])*s[1]/2, np.array([0, 0, 1.])*s[2]/2)
    if k == 'bar':
        _, p0, p1, w, t, up = pr; p0, p1 = np.array(p0), np.array(p1); d = p1-p0; up = np.array(up, float); up /= np.linalg.norm(up)
        n = np.cross(d, up); n /= np.linalg.norm(n); return hexa((p0+p1)/2, d/2, up*w/2, n*t/2)
    if k == 'arc':
        _, r1, r2, z1, z2, a1, a2 = pr; n = max(2, int(abs(a2-a1)/6)+1); t = np.radians(np.linspace(a1, a2, n)); c, s = np.cos(t), np.sin(t)
        rz = [(r1, z1), (r2, z1), (r2, z2), (r1, z2)]
        P = np.stack([np.stack([r*c, r*s, 0*c+z], 1) for r, z in rz], 1); V, F = grid(P, False); F = [f for f in F]
        m = len(V); F += [(0, 1, 2), (0, 2, 3), (m-4, m-2, m-3), (m-4, m-1, m-2)]
        return V, F
    if k == 'lathe':
        _, p0, d, prof = pr; u, v, d = basis(d); n = 32 if max(q[0] for q in prof) > .05 and len(prof) < 60 else 24 if len(prof) >= 60 else 14; t = np.arange(n)*2*math.pi/n; e = np.outer(np.cos(t), u)+np.outer(np.sin(t), v)
        P = np.stack([np.array(p0)+h*d+r*e for r, h in prof]); V, F = grid(P, True); return V, F
    if k == 'elbow':
        _, p0, d0, d1, R, r, ri = pr; p0, d0, d1 = (np.array(x, float) for x in (p0, d0, d1)); b = np.cross(d0, d1); t = np.arange(20)*math.pi/10; rows = []
        for q, rr in [(q, r) for q in np.linspace(0, math.pi/2, 9)] + [(q, max(ri, 1e-5)) for q in np.linspace(math.pi/2, 0, 9)]:
            c = p0+R*d1+R*(math.sin(q)*d0-math.cos(q)*d1); n = math.cos(q)*d1-math.sin(q)*d0; rows.append(c+rr*(np.outer(np.cos(t), n)+np.outer(np.sin(t), b)))
        return grid(np.stack(rows), True)
    if k == 'skin':
        _, g, th = pr; G = np.array(g); na, nz, _ = G.shape; R = np.hypot(G[..., 0], G[..., 1])[..., None]; I = G*np.concatenate([(R-th)/R, (R-th)/R, np.ones_like(R)], 2)
        V = np.vstack([G.reshape(-1, 3), I.reshape(-1, 3)]); o = na*nz; F = []; q = lambda a, b, c, d: F.extend([(a, b, c), (a, c, d)])
        for i in range(na-1):
            for j in range(nz-1): a = i*nz+j; q(a, a+nz, a+nz+1, a+1); q(o+a, o+a+1, o+a+nz+1, o+a+nz)
            for j in (0, nz-1): a = i*nz+j; q(a, o+a, o+a+nz, a+nz) if j == 0 else q(a, a+nz, o+a+nz, o+a)
        for i in (0, na-1):
            for j in range(nz-1): a = i*nz+j; q(a, a+1, o+a+1, o+a) if i == 0 else q(a, o+a, o+a+1, a+1)
        return V, F
    if k == 'rev': raise ValueError
def signed(V, F): F = np.array(F); a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]; return np.einsum('ij,ij->', a, np.cross(b, c))/6

def pack(prims):
    Vs, Fs, o = [], [], 0
    for p in prims:
        V, F = mesh(p); F = np.array(F)
        if signed(V, F) < 0: F = F[:, ::-1]
        Vs.append(V); Fs.append(F+o); o += len(V)
    V, F = np.vstack(Vs), np.vstack(Fs); lo, hi = V.min(0), V.max(0); off = (lo+hi)/2; sc = max((hi-lo).max()/2, 1e-6)/32000
    b = lambda a: base64.b64encode(a.tobytes()).decode()
    return dict(scale=float('%.8g' % sc), offset=[round(float(x), 6) for x in off], pos=b(np.round((V-off)/sc).astype('<i2')), idx=b(F.astype('<u2' if o < 65536 else '<u4')), idx_type='u16' if o < 65536 else 'u32')

def order_from_build():
    try:
        B = json.load(open(os.path.join(L.ROOT, 'build.json'))); st = sorted(B['steps'], key=lambda s: s.get('start_h', 0))
        return {s['id']: i for i, s in enumerate(st)}
    except Exception: return {}

STEPS = ['former_main', 'wind_main', 'impreg', 'tie', 'wind_s0', 'wind_s1', 's1_fit', 'joints', 'he_close', 'mli_he', 'shield', 'mli_shield', 'pin_straps', 'vac_shell', 'suspend', 'vac_close', 'turret', 'coldhead', 'vent', 'feet',
         'grad_wind', 'grad_vpi', 'grad_in', 'shim', 'rf_shield', 'rf_coil', 'covers', 'table']

def main(path=None):
    A, D = L.build(); od = order_from_build(); out, ex = [], []; rd = lambda x: round(x, 5)
    for p in A:
        q = dict(id=p.id, name=p.name, group=p.group, color=p.color, build_step=od.get(p.step, STEPS.index(p.step)), step_id=p.step, explode=[round(x, 3) for x in p.explode], count=p.count,
                 why=p.info.get('why', ''), material=p.info.get('mat', ''))
        if p.info.get('external'): q['drawn_from'] = p.info['external']; ex.append(q); continue
        pp = p.info.get('page_prims') or p.prims; rev = [pr for pr in pp if pr[0] == 'rev']; oth = [pr for pr in pp if pr[0] != 'rev']
        if rev:
            if p.info.get('page_split'):       # gradient body: split so the shim slots show in the section
                P = D.P; h = D.L_g/2; rt = (P.R_GZ+P.R_SX)/2; hs = min(.022, P.R_SX-P.R_GZ-.035)/2+.001
                rev = [L.Ring(D.g_ri, rt-hs, -h, h), L.Ring(rt+hs, D.g_ro, -h, h)]
            rv = [[[rd(r), rd(z)] for r, z in pr[1]] for pr in rev]
            if p.inst and p.inst[0][10] < 0: rv = [[[r, -z] for r, z in reversed(g)] for g in rv]
            if len(rv) == 1: q['revolve'] = rv[0]
            else: q['revolves'] = rv
        else:
            q['mesh'] = pack(oth)
            if p.inst: q['instances'] = [[round(x, 6)+0.0 for x in m] for m in p.inst]
        if p.info.get('page_note'): q['note'] = p.info['page_note']
        out.append(q)
    J = dict(units='m', axes='z along bore, +z patient end; y up; isocentre at origin', floor_y=round(D.floor, 4), parts=out, external_parts=ex,
             turret_axis=[round(x, 5) for x in D.d], note='external_parts: drawn by the page from params (coil_*) and patterns.json (grad_X/Y/Z). Light model from cad/layout.py; bolt holes and wall ports are only in the STEP.')
    path = path or os.path.join(L.HERE, 'export/page_model.json'); json.dump(J, open(path, 'w'), separators=(',', ':'))
    print(len(out), 'parts,', os.path.getsize(path)//1024, 'kB'); return J
if __name__ == '__main__': main()
