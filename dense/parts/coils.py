"""The nine superconducting coils. Coils come in pairs (patient and service end): one solid, two places. Local z = 0 is the middle of the coil.
Every coil ends in one sawn plane at the quarter cut, flush with the sawn steel beside it, all wire ends in it; the pocket is full up to its rim."""
from kit import *
import random
N = 180; A0, B0 = L.CUT['coil']; MID = (A0+B0)/2; RND = random.Random(11)
FAM = dict(M1=(4, 4, 4), M2=(4, 4, 4, 4), M3=(6,)*6, S1=(6, 5, 5, 5, 5), S0=(4, 4))
WORD = dict(M1='main coil 1', M2='main coil 2', M3='main coil 3', S1='shield coil 1', S0='centre shield coil')
PATH = dict(M1p=(90, 543.8, 13.8), M1m=(-90, 543.8, -13.8), M2p=(110, 545.2, 224.4), M2m=(-110, 545.2, -224.4), M3p=(28, 567, 535.7), M3m=(-56, 567, -535.7), S1p=(-28, 839.5, 535.7), S1m=(56, 839.5, -535.7), S0=(0, 842, -20.3))  # where the old bus starts
FONT = {'M': '10001 11011 10101 10101 10001 10001 10001', 'S': '01111 10000 10000 01110 00001 00001 11110', 'P': '11110 10001 10001 11110 10000 10000 10000', '0': '01110 10001 10011 10101 11001 10001 01110', '1': '00100 01100 00100 00100 00100 00100 01110', '2': '01110 10001 00001 00010 00100 01000 11111', '3': '11110 00001 00001 01110 00001 00001 11110', ' ': '00000 '*7}
def j(s): return RND.uniform(-s, s)
def seg(ri, ro, z0, z1, a0, a1): return arc(ri, ro, z0, z1, a0, a1, N)
def ridged(ri, ro, w, n, zones, d=.27):
    """ring with one rounded ridge per turn on the outside, only in the angle zones where it can be seen; plain between"""
    p = w/n; q = [(ri, -w/2)]
    for i in range(n): z = -w/2+i*p; q += [(ro-d, z), (ro-.25*d, z+.2*p), (ro, z+.5*p), (ro-.25*d, z+.8*p)]
    q += [(ro-d, w/2), (ri, w/2)]; o = []; zones = sorted(zones)
    for (a, b), (c, _) in zip(zones, zones[1:]+[(zones[0][0]+360, 0)]):
        o.append(rev(q, N, b-a).rotate((0, 0, a)))
        if c-b > .1: o.append(seg(ri, ro-d, -w/2, w/2, b-2, c+2))
    return union(o)
FLIP = at(rx=180)
def side(s, a, T=None):
    """place a part drawn at angle 0 that points towards growing angles: s = 0 at the upper cut edge a, s = 1 the mirror place at the lower edge"""
    M = at(rz=a) if s == 0 else at(rz=2*MID-a)@FLIP
    return M if T is None else M@T
def lay(s, r, lift=None, edge=4.):
    """flat part (x along the way round, y axial, z out) onto radius r, lifted by lift(x)"""
    def f(v): q = r+v[:, 2]+(lift(v[:, 0]) if lift else 0); return np.c_[q*np.cos(v[:, 0]/r), q*np.sin(v[:, 0]/r), v[:, 1]]
    return warp(s, f, edge)
def curve(pts, n=40):
    """soft curve through (angle, r, z) points"""
    from scipy.interpolate import PchipInterpolator
    p = np.array(pts, float); t = np.r_[0, np.cumsum(np.hypot(np.hypot(np.diff(p[:, 0])*9, np.diff(p[:, 1])), np.diff(p[:, 2])))]; q = PchipInterpolator(t, p)(np.linspace(0, t[-1], n)); return np.array([pol(b, a, c) for a, b, c in q])
def text(s, h):
    u = h/7; o = []
    for k, ch in enumerate(s):
        for i, row in enumerate(FONT[ch].split()):
            for m, c in enumerate(row):
                if c == '1': o.append(box(u*1.02, u*1.02, .5, ((k*6+m-len(s)*3+.5)*u, (3-i)*u, 0)))
    return union(o)
WIRE = [(-.95, -.45), (-.75, -.65), (.75, -.65), (.95, -.45), (.95, .45), (.75, .65), (-.75, .65), (-.95, .45)]
END = [(-.98, -.42), (-.72, -.68), (.72, -.68), (.98, -.42), (.98, .42), (.72, .68), (-.72, .68), (-.98, .42)]
def rows(n, p, seed, y0, y1, var, smear=.07):
    """the cut ends of one layer: part's z = out of the cut face, x = radial, y = along the coil. A few are smeared by the saw"""
    r = random.Random(seed); W, C = [], []
    for i in range(n):
        y = (i-(n-1)/2)*p+r.uniform(-.06, .06); x = r.uniform(-.08, .08); h = y1+r.uniform(-var, var); s = CrossSection([np.array([(v, u) for u, v in END])[::-1]]).extrude(h-y0).translate((x, y, y0))
        if r.random() < smear: s = s+box(1.5, 1.7, .13, (x-.45, y+r.uniform(-.1, .1), h-.09))
        W.append(s); C.append(Manifold.cylinder(.35, .46, .46, 8).translate((x+.12, y, h-.32)))
    return union(W), union(C)
def twist(P, off=1.3, pitch=34., r=1.15):
    """two strands twisted round a path"""
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; u = np.linspace(0, d[-1], int(d[-1]/4.5)+2); X = np.c_[[np.interp(u, d, P[:, i]) for i in range(3)]].T; T = np.gradient(X, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]
    A = np.zeros_like(X); h = np.eye(3)[np.argmin(abs(T[0]))]; A[0] = np.cross(T[0], h); A[0] /= np.linalg.norm(A[0])
    for i in range(1, len(X)): A[i] = A[i-1]-T[i]*(A[i-1]@T[i]); A[i] /= np.linalg.norm(A[i])
    B = np.cross(T, A); f = 2*math.pi*u/pitch
    return [sweep(X+off*(np.cos(f+g)[:, None]*A+np.sin(f+g)[:, None]*B), circ(r, 7)) for g in (0, math.pi)]

def coil(S, key, names, show=False):
    """show: the one coil with folded-out heater ends on its band"""
    f = key[:2]; r1, r2, za, zb, n, nl = L.COILS[names[0]]; w = zb-za; t = L.BAND[f]; places = [at(z=(L.COILS[q][2]+L.COILS[q][3])/2) for q in names]
    packs = FAM[f]; p = w/n; tl = (r2-r1)/nl; word = WORD[f]+{'p': ', patient end', 'm': ', service end'}.get(key[2:], ''); mine = []; K = len(packs)
    def add(id_, solid, mat, Ts=None, name='', why='', cut='none'):
        Ts = [np.eye(4)] if Ts is None else Ts; S.add(key+'_'+id_, solid, mat, [P@T for P in places for T in (Ts if isinstance(Ts, list) else [Ts])], word+', '+name, why, cut); mine.append(key+'_'+id_)
    both = lambda a: (a, 2*MID-a)
    ac = 140.8 if f[0] == 'M' else 138.85; al = ab = aw = ac; ak = [ac]*K; far = A0-8.; r0 = r2+.75+t; rb = max(r0, dict(M1=547., M2=552., M3=562., S1=906.5, S0=880.)[f]-.4)   # rb = rim of the pocket
    Rk = [r1+sum(packs[:k+1])*tl for k in range(K)]
    vis = lambda a: [(132, 142), (198, 208)]                             # on the 2 degree grid of all rings, so that facets lie on facets
    # ---- winding packs, cloth between, resin faces
    for k in range(K):
        lo, hi = (Rk[k-1] if k else r1), Rk[k]-(tl if k == K-1 else .2)
        add('pack%d' % (k+1), ridged(lo, hi, w, n, vis(ak[k])), 'copper_bar', None, 'winding pack %d of %d' % (k+1, K), '%d layers of %d turns, NbTi wire in a copper channel, 2.0 x 1.4 mm, wet wound in epoxy' % (packs[k], n), both(ak[k]))
        add('face%d' % (k+1), box(hi-lo-.02+(tl if k == K-1 else .2), w-.05, .3, ((tl if k == K-1 else .2)/2, 0, -.05)), 'resin', [frame(pol((lo+hi)/2, a), np.array(pol(1, a+(90 if s == 0 else -90))), pol(1, a)) for s, a in enumerate(both(ak[k]))], 'epoxy between the wires, pack %d' % (k+1), 'fills every gap so that no wire can move')
        if k < K-1:
            add('cloth%d' % (k+1), seg(Rk[k]-.2, Rk[k], -w/2+.3, w/2-.3, 0, 360), 'resin', None, 'glass cloth over pack %d' % (k+1), 'keeps the layers apart and carries the resin in', both(ak[k]))
    add('last', ridged(r2-tl, r2, w, n, vis(al)), 'copper_bar', None, 'last layer', 'the outermost layer, one ridge per turn', both(al))
    # ---- wire ends on every cut face
    V = [rows(n, p, 5+i, -.3, .6, .14, .04) for i in range(2)]; T = [[], []]; l = 0
    for k in range(K):
        for m in range(packs[k]):
            for s, a in enumerate(both(ak[k])): r = r1+(l+.5)*tl; T[(l+s) % 2].append(frame(np.array(pol(r+j(.04), a, j(.08))), pol(1, a+(90 if s == 0 else -90)), pol(1, a))@at(z=j(.03)))
            l += 1
    for i in range(2): add('ends%s' % 'ab'[i], V[i][0], 'copper_bar', T[i], 'wire ends, one row per layer', '%d wires side by side; the copper carries the current if the coil quenches' % n); add('cores%s' % 'ab'[i], V[i][1], 'nickel', T[i], 'superconductor in the wire ends', 'NbTi insert soldered into the groove of the copper channel')
    # ---- ground insulation, end cheeks, outer wrap
    for i in range(2): add('liner%d' % (i+1), seg(r1-.92+.46*i, r1-.48+.46*i, -w/2, w/2, 0, 119.8), 'kapton' if i else 'resin', [at(rz=34+60*i+120*q) for q in range(3)], 'ground insulation, %s sheet' % ('inner', 'outer')[i], 'three sheets of 120 degrees, joints covered by the other layer; stands 5 kV to the former (assumed)', both(ac))
    ch = seg(r1-1, r0, w/2, w/2+.95, 0, 119.7)-union([box(r2-r1+6, 3, 1, ((r1+r2)/2+3, 0, w/2)).rotate((0, 0, 2.5+4.95*q)) for q in range(24)]); add('cheek', ch, 'resin', [M@at(rz=17+120*q) for M in (np.eye(4), FLIP) for q in range(3)], 'end cheek', 'G-10 sheet with radial channels that let the resin in and the air out', both(ac))
    add('wrap', seg(r2+.02, r2+.73, -w/2+.1, w/2-.1, 0, 360), 'resin', None, 'outer glass wrap', 'insulates the coil from heater and steel band', both(aw))
    # ---- quench heaters
    zh = (-w/4, w/4) if w > 60 else (0.,); ah = ac-.1; Lt = math.radians(2.7)*r2; rh = r2+.32; lift = None                                                         # the foil lies inside the resin wrap
    add('heater', seg(rh, rh+.22, -10, 10, 0, 360), 'kapton', [at(z=z) for z in zh], 'quench heater foil', '20 mm strip under the band: warms the whole coil at once when one spot goes normal', both(ah))
    aL = math.degrees((Lt-4)/r2); top = rb+1.4
    if show:
        HT = [side(s, far-3.2, at(z=z)) for s in (0, 1) for z in zh]; rh = rb+.02
        add('heater_tail', lay(box(Lt, 20, .22, (Lt/2, 0, .11)), rh, lift), 'kapton', HT, 'quench heater, folded-out end', 'polyimide film with a printed steel track')
        q = []; x0, ns = 2., 5; dx = (Lt-11)/ns
        for i in range(ns): q += [box(1.3, 14, .12, (x0+dx*i, 0, .28)), box(dx+1.3, 1.3, .12, (x0+dx*(i+.5), 6.35*(-1)**i, .28))]
        add('heater_track', lay(union(q+[box(1.3, 7, .12, (x0+dx*ns, -3.8, .28))]), rh, lift), 'steel_rolled', HT, 'printed heater track', '316L foil, 25 micron, drawn thicker here (assumed)')
        add('heater_pad', lay(box(6, 6, .2, (Lt-4, -4.6, .31))+box(6, 6, .2, (Lt-4, 4.6, .31)), rh, lift), 'copper_tape', HT, 'solder pads of the heater', 'join the leads to the thin track')
        pass
        add('heater_solder', union([ball(1.7, 10).scale((.7, 1., 1.3)).translate((rh+.7, 0, y)).rotate((0, 0, aL)) for y in (-4.6, 4.6)]), 'solder', HT, 'solder on the heater pads', 'joins lead and pad')
        for i, c in enumerate(('kapton', 'pvc_black')):
            y = 4.6*(1-2*i); add('heater_lead%d' % (i+1), sweep(curve([(aL-.02, rh+1.5, y), (aL-.35, rh+2.4, y), (aL-.9, rb+.9, y*.9), (0, top-.35, y*.6), (-3, top-.35, y*.35), (-9, top-.35, 1.3*(1-2*i)), (-24, top-.35, 1.3*(1-2*i))], 34), circ(.85, 7)), c, HT, 'heater lead', 'runs back over the band to the heater supply')
    else:
        for i, c in enumerate(('kapton', 'pvc_black')): y = 1.3*(1-2*i); add('heater_lead%d' % (i+1), sweep(curve([(1.2, rb-.6, y), (.4, rb-.1, y), (-.5, rb+1.0, y), (-1.6, rb+.9, y), (-7, rb+.9, y), (-20, rb+.9, y)], 26), circ(.85, 7)), c, [side(s, far, at(z=z)) for s in (0, 1) for z in zh], 'heater lead', 'comes up through a gap in the band and runs back to the heater supply')
    # ---- steel band, single band wires, clips, solder
    wb = w-4.4; nb = int(wb/2.1); add('band', ridged(r2+.75, r0, wb, nb, [(84, 256)], .22) if rb-r0 < .3 else seg(r2+.75, r0, -wb/2, wb/2, 0, 360), 'steel_ground', None, 'steel band', '%d layers of 2 x 1 mm steel wire, wound under tension; holds the coil against its own field' % t, both(ab))
    if rb-r0 >= .3:
        wc = w+1.5; nc = int(wc/2.1); add('band_cover', ridged(r0+.03, rb, wc, nc, [(84, 256)], .22), 'steel_ground', None, 'cover layers of the steel band', 'fill the pocket up to the rim; the thickness follows from the rim height (assumed)', both(ab))
    if key[:2] == 'M3':
        g = 1 if key == 'M3p' else -1; z0, z1 = sorted((g*(w/2+1.0), g*(w/2+4.85))); add('end_ring', seg(499, rb, z0, z1, 0, 360)-union([box(60, 131.6, 12, (566.2, 0, (z0+z1)/2)).rotate((0, 0, g*(22.5*i+5.6))) for i in range(16)]), 'resin', None, 'pressure ring under the keeper', 'glass-epoxy ring, 4 mm: passes the force of the coil to the keeper; 16 open places for the taper wedges of the former (assumed)', both(ac))
    sol = [side(s, far-3, at(rz=-1.0)) for s in (0, 1)]+[at(rz=20+30*i) for i in range(12) if not 128 < 20+30*i < 212]; zz = np.linspace(-wb/2+1, wb/2-1, max(6, int(wb/3))); add('solder', sweep(np.c_[0*zz+rb+.05, 0*zz, zz], [(3*math.cos(b), .5*math.sin(b)) for b in np.arange(8)*math.pi/4], up='axis', scale=1+.13*(np.arange(len(zz)) % 3-1)), 'solder', sol, 'solder strip across the band', 'locks the turns to each other so that a broken wire cannot run back')
    nc = max(2, int(wb/26)); clip = lay(box(9, 13, .55, (0, 0, .3), 1.2)+box(1.2, 13, 1.1, (4.4, 0, .1)), rb+.02, edge=3.); add('clip', clip, 'steel_rolled', [M@at(rz=-.72*550/r2+j(.05), z=(i-(nc-1)/2)*wb/nc+j(.8)) for M in [m@at(rz=.95) for m in sol] for i in range(nc)], 'band end clip', 'holds the last turns while the solder sets')
    # ---- wedges and resin at the edges
    we = lay(plate([(0, 0), (72, 0), (72, .95), (0, 2.05)], t-.1, z0=.05), r2+.75, edge=6.); dw = math.degrees(72/r2); add('wedge', we.translate((0, 0, -w/2+.02)), 'resin', [M@at(rz=5+24*i) for M in (np.eye(4), FLIP) for i in range(15)], 'taper wedge between band and cheek', 'pushed in from the side until the coil sits tight', both(ab))
    fa = 24-dw-.4; add('fillet', rev([(r2+.72, -w/2), (r2+.75, -w/2+2.15), (r0-.03, -w/2+2.15), (r0-.03, -w/2)], N, fa).rotate((0, 0, dw+.2)), 'resin', [M@at(rz=5+24*i) for M in (np.eye(4), FLIP) for i in range(15)], 'resin fillet', 'epoxy that fills the corner between band and cheek', both(ab))
    drip = lay(ball(1, 12).scale((4.5, 1.1, .55)), rb-.1, edge=3.); add('drip', drip, 'resin', [M@at(rz=RND.uniform(60, 280), z=w/2-RND.uniform(2.6, 5)) for M in (np.eye(4), FLIP) for i in range(16)], 'resin run', 'resin that crept onto the band', both(ab))
    # ---- voltage taps
    if f != 'S0':
        for k in range(K-1):
            a0 = 129.6-1.5*k; z = -w/2+5.2; add('tap%d' % (k+1), lay(box(4.6, 2.8, .16, (0, 0, .1))+ball(1, 8).scale((1.3, .9, .6)).translate((-.8, 0, .3)), rb, edge=3.), 'brass', at(rz=a0, z=z), 'voltage tap %d' % (k+1), 'measures the voltage of this pack; finds a quench')
            add('tap_wire%d' % (k+1), sweep(curve([(a0-.05, rb+.8, z), (a0-.5, rb+1.1, z), (a0-2, rb+.62, -w/2+7+1.25*k), (a0-6, rb+.62, -w/2+10+1.25*k), (102, rb+.62, -w/2+10+1.25*k)], 34), circ(.55, 7)), ('pvc_black', 'kapton')[k % 2], None, 'voltage tap wire %d' % (k+1), 'to the quench detector')
        # ---- thermometer on the band, with its four thin wires
        zt = w*.02-(17 if f != 'M1' else 15); xt = [P0@at(z=zt) for P0 in (at(rz=far-1), at(rz=2*MID-far+1))]
        add('thermo', lay(box(9, 5.2, 1.1, (0, 0, .6), 1), rb+.02)+cyl(1.6, -4, 4, n=14).rotate((90, 0, 0)).rotate((0, 0, 0)).translate((rb+2.3, 0, 0)), 'brass', xt, 'thermometer', 'resistance thermometer in a brass foot, glued to the band (assumed place)')
        add('thermo_tape', lay(box(3, 13, .16, (0, 0, 1.25))+box(3, .3, 1.2, (0, 6.4, .65))+box(3, .3, 1.2, (0, -6.4, .65)), rb+.02), 'kapton', xt, 'tape over the thermometer', 'holds it while the glue sets')
        for i, c in enumerate(('pvc_black', 'kapton')): add('thermo_wire%d' % (i+1), sweep(curve([(-.4, rb+2.3, .7*(1-2*i)), (-.9, rb+1.6, 1.1*(1-2*i)), (-1.6, rb+.6, .55*(1-2*i)), (-6, rb+.5, .5*(1-2*i)+2), (-20, rb+.5, .5*(1-2*i))], 26), circ(.45, 6)), c, [xt[0], xt[1]@FLIP], 'thermometer wire', 'thin wire, so that little heat comes in')
    # ---- crossover on top of the band: the start of the winding comes back over the turns
    xz = w/2-7 if w > 60 else 14; X = curve([(105, rb+.75, xz), (110, rb+.75, xz-1), (114, rb+.75, xz*.5), (119, rb+.75, -xz*.5), (123, rb+.75, -xz+1), (128, rb+.75, -xz)], 50); add('jog', sweep(X, WIRE, up='axis'), 'copper_bar', [np.eye(4), at(rz=.9)], 'crossover jog', 'takes the wire from one end of the coil to the other')
    add('jog_wedge', lay(plate([(0, -xz*.45), (0, xz*.45), (-34, xz*.45)], 1.4, z0=.05), rb, edge=8.), 'resin', [at(rz=114.7), at(rz=118.9)@FLIP], 'filler wedge beside the crossover', 'backs the wire where it leaves its row')
    add('strap', lay(box(5, 26, .25, (0, 0, 1.62))+box(5, .3, 1.7, (0, 12.9, .8))+box(5, .3, 1.7, (0, -12.9, .8)), rb+.02, edge=4.), 'kapton', [at(rz=a, z=z) for a, z in ((107, xz-3), (126, 3-xz))] if w > 60 else [at(rz=126.5)], 'polyimide strap', 'holds the crossover down')
    # ---- number tag on each coil
    for q, P in zip(names, places):
        s = q[:2]+{'p': ' P', 'm': ' M'}.get(q[2:], ''); pl = plate([(-17, -9), (17, -9), (17, 9), (-17, 9)], .6, [(-14.5, 0, 1.2), (14.5, 0, 1.2)], r=2); TG = [P@at(rz=far-1, z=w*.02), P@at(rz=2*MID-far+1, z=w*.02)]
        S.add('tag_'+q, lay(pl.rotate((0, 0, 90)), rb+.08), 'brass', TG, 'number tag '+q, 'says which coil this is', 'none'); S.add('tagtext_'+q, lay(text(s, 8.5).rotate((0, 0, 90)), rb+.75, edge=6.), 'paint_dark', TG, 'stamped number '+q, 'read while the coils are stacked', 'none'); mine.extend(('tag_'+q, 'tagtext_'+q))
    for a in range(len(mine)):
        for b in range(a, len(mine)): S.fit(mine[a], mine[b])

def leads(S):
    zt = -160.; CL = []
    for q, (x, y, z) in PATH.items():
        r1, r2, za, zb, n, nl = L.COILS[q]; sg = 1 if z > 0 else -1; rb = max(r2+.75+L.BAND[q[:2]], dict(M1=547., M2=552., M3=562.).get(q[:2], 0)-.4); web = abs(z) > 500; X = math.copysign(67, x) if q in ('M3m', 'S1m') else x; m1 = q[0] == 'M'
        P = [(x, y, z)]+([(x, 703.5, z), (X, 703.5, sg*468.7), (X, 785, sg*468.7)] if web else [(x, 785, z)])+[(X, 785, zt), (X, 819, zt)]
        if m1:
            ze = min(abs(za), abs(zb))+11; a0 = math.degrees(math.atan2(y, x)); d = 1 if x < 0 else -1; P = [pol(rb+4.2, a0-d*2.4, sg*ze), pol(rb+4.4, a0-d*.6, sg*ze), (x, max(y+3, math.sqrt((rb+7)**2-x*x)), z)]+P[1:]
            CL.append(frame(pol(rb+.1, a0-d*3.4, sg*ze), pol(1, a0-d*3.4), pol(1, a0-d*3.4+90)))
            for i in (0, 1):
                zq = sg*ze+(-2.2, 2.2)[i]; pts = [(a0-d*2.3, rb+4.2, sg*ze+(-1.3, 1.3)[i]), (a0-d*3.4, rb+4.2, zq), (a0-d*5.2, rb+3.6, zq), (a0-d*8.5, rb+.85, zq+(-1, 2)[i]), (a0-d*13, rb+.85, zq+(-2, 9)[i])]
                S.add('lead_%s%d' % (q, i+1), sweep(curve(pts, 26), circ(1.05, 8)), 'copper_bar', None, 'lead of coil '+q, ('start', 'finish')[i]+' of the winding, goes to the joint block', 'none')
        else: continue
        for i, D in enumerate(twist(smooth_path(P[:3]+[(x, P[2][1]+16, z)], 8.))): S.add('pair_%s%d' % (q, i+1), D, ('copper_tape', 'kapton')[i], None, 'lead pair of coil %s, %s' % (q, ('bare', 'wrapped')[i]), 'twisted so that the fields cancel; the bus takes over from here', 'none')
        ids = ['%s_%s%d' % (h, q, c) for c in (1, 2) for h in ('pair', 'lead')]
        for a in ids:
            for b in ids+['exit_block', 'exit_cover']: S.fit(a, b)
    hl = [(10, 6.8, 1.3), (-10, 6.8, 1.3), (10, -6.8, 1.3), (-10, -6.8, 1.3)]; o = [(-13, -9), (13, -9), (13, 9), (-13, 9)]; gr = union([cyl(1.15, -20, 20, n=12).rotate((0, 90, 0)).translate((0, v, 4.15)) for v in (-2.2, 2.2)])
    S.add('exit_block', plate(o, 4.3, hl, r=1.5)-gr, 'g10', CL, 'lead exit block', 'the two leads leave the coil through its grooves', 'none'); S.add('exit_cover', plate(o, 3, hl, z0=4.4, r=1.5)-gr, 'g10', CL, 'cover of the lead exit block', 'clamps the leads', 'none')
    S.add('exit_washer', washer(2.5, .4, 2.6).translate((0, 0, 7.4)), 'brass', [B@at(x, y) for B in CL for x, y, _ in hl], 'washer M2.5', 'spreads the load on the G-10', 'none'); S.add('exit_screw', bolt(2.5, 7.2, 'button').translate((0, 0, 7.8)), 'brass', [B@at(x, y, rz=RND.uniform(0, 60)) for B in CL for x, y, _ in hl], 'brass screw M2.5', 'holds the cover; brass is not magnetic', 'none')
def build():
    S = Sub('coils', 'coil')
    for f in ('M1', 'M2'): coil(S, f, [f+'p', f+'m'])
    for q in ('M3p', 'M3m', 'S1p', 'S1m', 'S0'): coil(S, q, [q], show=q == 'M3p')
    leads(S); return S
