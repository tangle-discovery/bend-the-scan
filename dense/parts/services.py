"""Services behind the scanner: shielded wall, filter panel, gradient and radio cables, trays, cooling water, helium flex lines, quench pipes to the wall, compressor, small wall units.
World coordinates: the wall faces +z at W. Sizes without another source are assumed (normal metric sizes for such rooms)."""
from kit import *
from collections import defaultdict
import random
W = float(L.WALL['z']); FL = L.FLOOR; XS = [-4036, -3500, -2460, -1420, -380, 660, 1700, 2600, 2996]; BAY = (5, 1); BXC = 1180.; XM = -520.; XW = 7032.; YS = [-960, 440, 1840, 2340]
A = 'assumed size'
# ------------------------------------------------------------------ helpers
def begin():
    global S, P, R, FACES; FACES = []; S = Sub('services', 'none'); P = defaultdict(list); R = random.Random(11)
def scr(k, p, d=(0, 0, 1)): P[k].append(frame(np.asarray(p, float), d)@at(rz=R.uniform(0, 360)))
def hb(p, d=(0, 0, 1), k='m8', nut=0):
    """bolt with washer; nut > 0: also washer and nut at that depth behind the seat"""
    d = np.asarray(d, float); d = d/np.linalg.norm(d); p = np.asarray(p, float); t = .16*float(k[1:]); scr('washer_'+k, p, d); scr('bolt_'+k, p+t*d, d)
    if nut: scr('washer_'+k, p-nut*d, -d); scr('nut_'+k, p-(nut+t)*d, -d)
def fr(x0, y0, x1, y1, pitch):
    """places along a rectangle"""
    o = []
    for a, b in (((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))):
        n = max(1, round(math.dist(a, b)/pitch)); o += [(a[0]+(b[0]-a[0])*i/n, a[1]+(b[1]-a[1])*i/n) for i in range(n)]
    return o
def Yf(x, y, z): return frame((x, y, z), (0, 1, 0), (1, 0, 0))
def Xf(x, y, z): return frame((x, y, z), (1, 0, 0), (0, 0, 1))
def rect(w, h): return [(-w/2, -h/2), (w/2, -h/2), (w/2, h/2), (-w/2, h/2)]
def move(s, *a, **k): return put(s, at(*a, **k))
UNI = [(-20.5, 0), (20.5, 0), (20.5, 41), (11, 41), (11, 34), (13.5, 34), (13.5, 38.5), (18, 38.5), (18, 2.5), (-18, 2.5), (-18, 38.5), (-13.5, 38.5), (-13.5, 34), (-11, 34), (-11, 41), (-20.5, 41)]
def strut(l, slots=True):
    """slotted channel 41 x 41 along z, back at y = 0, open side +y"""
    s = plate(UNI, l)
    return s-union([box(13, 8, 28, (0, 1, z)) for z in np.arange(25, l-15, 50)]) if slots else s
G = dict(A='0026 2640 1232', B='0006 0636 3645 4543 4333 3303 3342 4241 4130 3000', C='4506 4506', D='0006 0626 2644 4442 4220 2000', E='0006 0646 0333 0040', F='0006 0646 0333', G='4536 3616 1605 0501 0110 1030 3041 4143 4323', H='0006 4046 0343', I='2026', J='4641 4130 3010 1001', K='0006 0246 1340', L='0600 0040', M='0006 0623 2346 4640', N='0006 0640 4046',
 O='1001 0105 0516 1636 3645 4541 4130 3010', P='0006 0636 3645 4544 4433 3303', Q='1001 0105 0516 1636 3645 4541 4130 3010 2240', R='0006 0636 3645 4544 4433 3303 2340', S='0110 1030 3041 4142 4233 3313 1304 0405 0516 1636 3645', T='2026 0646', U='0601 0110 1030 3041 4146', V='0620 2046', W='0610 1023 2330 3046', X='0046 0640', Y='2023 2306 2346', Z='0646 4600 0040')
G['C'] = '4536 3616 1605 0501 0110 1030 3041'; G.update({'0': G['O'], '1': '2026 2614 1030', '2': '0516 1636 3645 4544 4400 0040', '3': '0516 1636 3645 4544 4433 3342 4241 4130  3010 1001 2333', '4': '3036 3602 0242', '5': '4606 0603  0333 3342 4241 4130  3010 1001', '6': '3616 1604 0401 0110 1030 3041 4142 4233 3303', '7': '0646 4620', '8': '1333 3344 4445 4536 3616 1605 0504 0413 1302 0201 0110 1030 3041 4142 4233', '9': '1030 3042 4245 4536 3616 1605 0504 0413 1343', '-': '1333', '.': '2021', '>': '0343 4325 4321', '<': '0343 0325 0321', '!': '2021 2326', '/': '0046', '+': '0343 2125'})
def text(s, h, t=.25, w=None):
    """printed line, centred, as raised strokes"""
    k = h/6; w = w or .95*k; Q = []; x = 0
    for ch in s.upper():
        for g in G.get(ch, '').split():
            a, b = np.array([int(g[0])*k+x, int(g[1])*k]), np.array([int(g[2])*k+x, int(g[3])*k]); d = (b-a)/np.linalg.norm(b-a)*w/2; n = np.array([-d[1], d[0]]); Q.append(CrossSection([np.array([a-d-n, b+d-n, b+d+n, a-d+n])]))
        x += 5.8*k if ch != ' ' else 3.6*k
    c = CrossSection.batch_boolean(Q, m3.OpType.Add); b = c.bounds(); return c.translate((-(b[0]+b[2])/2, -h/2)).extrude(t)
def label(id_, w, h, lines, M, th=0., mat='label', ink='plastic_black', frame_=True, name='', tilt=None):
    """sticker with printed lines [(text, height, y), ...] at M (z = out of the surface)"""
    M = M@at(rz=R.uniform(-1.2, 1.2) if tilt is None else tilt); S.add(id_, plate(rect(w, h), .5, r=min(w, h)*.08), mat, M, name or 'Label: '+' '.join(q[0] for q in lines), 'tells people what it is')
    T = [text(s, hh).translate((0, y, .45)) for s, hh, y in lines]
    if frame_: T.append((plate(rect(w-4, h-4), .25, r=2)-plate(rect(w-6.5, h-6.5), 1, z0=-.3, r=1.5)).translate((0, 0, .45)))
    S.add(id_+'_print', union(T), ink, M, 'Print on '+id_, 'readable text')
def cableset(id_, items, r, mat, name, why, k=10, n=70):
    """several cables as separate kinds of one family"""
    for i, p in enumerate(items): S.add('%s_%d' % (id_, i+1), cable(p, r, n, k), mat, None, '%s %d' % (name, i+1), why)
def relax(curves, r, gap=.6, it=70, n=420, hold=8):
    """pushes neighbouring cables apart until none runs through another; both ends stay where they are"""
    from scipy.spatial import cKDTree
    X = np.array([spline(c, n) for c in curves]); m = len(X); own = np.repeat(np.arange(m), n); w = np.clip((np.minimum(np.arange(n), n-1-np.arange(n))-hold)/14, 0, 1)[None, :, None]; D0 = 2*r+gap; ker = np.hanning(17); ker /= ker.sum()
    for _ in range(it):
        Q = X.reshape(-1, 3); q = cKDTree(Q).query_pairs(D0, output_type='ndarray'); q = q[own[q[:, 0]] != own[q[:, 1]]]
        if not len(q): break
        d = Q[q[:, 0]]-Q[q[:, 1]]; l = np.linalg.norm(d, axis=1)[:, None]; d = np.where(l > .2, d/np.maximum(l, .2), (0, 1, 0)); f = (D0-l)*.5*d; F = np.zeros_like(Q); c = np.zeros((len(Q), 1)); np.add.at(F, q[:, 0], f); np.add.at(F, q[:, 1], -f); np.add.at(c, q[:, 0], 1); np.add.at(c, q[:, 1], 1); F = (F/np.maximum(c, 1)).reshape(m, n, 3)
        for i in range(m):
            for k in range(3): F[i, :, k] = np.convolve(F[i, :, k], ker, 'same')
        X = X+1.9*F*w
    return X
# ------------------------------------------------------------------ wall
FP = (-1360., 490., 920., 1000.)                                                                    # filter panel: x0, y0, width, height
QX = ((0., 2088.), (-757.6, 2088.))                                                                 # where the quench pipes pass the wall
def wall():
    def pan(w, h, holes, z0, z1, g=2.):
        c = CrossSection([np.array(rect(w-g, h-g))])
        for q in holes: c = c-(CrossSection([np.array([(q[0], q[1]), (q[2], q[1]), (q[2], q[3]), (q[0], q[3])], float)]) if len(q) == 4 else CrossSection.circle(q[2], 60).translate((q[0], q[1])))
        return c.extrude(z1-z0).translate((0, 0, z0))
    kinds = defaultdict(list)
    for i in range(len(XS)-1):
        for j in range(3):
            if (i, j) == BAY: continue
            cx, cy = (XS[i]+XS[i+1])/2, (YS[j]+YS[j+1])/2; h = YS[j+1]-YS[j]; ho = ()
            if (i, j) == (3, 1): ho = ((FP[0]+25-cx, FP[1]+25-cy, FP[0]+FP[2]-25-cx, FP[1]+FP[3]-25-cy),)
            for q in QX:
                if XS[i] < q[0] < XS[i+1] and j == 2: ho = ((q[0]-cx, q[1]-cy, 101.),)
            for v in GR:
                if XS[i] < v[0] < XS[i+1] and YS[j] < v[1] < YS[j+1]: ho = ho+((v[0]-265-cx, v[1]-95-cy, v[0]+265-cx, v[1]+95-cy),)
            kinds[(XS[i+1]-XS[i], h, ho)].append(at(cx, cy, W))
    for n, ((w, h, ho), M) in enumerate(kinds.items()):
        t = 'abcdefghijklmnopqrstuvwxyz'[n]
        f = pan(w, h, ho, -1.5, 0).refine_to_length(65); ph = n*1.7; FACES.append('wall_face_'+t)
        def bulge(v, w=w, h=h, ph=ph, ho=ho):
            e = np.clip((np.minimum(w/2-abs(v[:, 0]), h/2-abs(v[:, 1]))-28)/150, 0, 1); e = e*e*(3-2*e)
            for u in ho: b = u if len(u) == 4 else (u[0]-u[2], u[1]-u[2], u[0]+u[2], u[1]+u[2]); e = e*np.clip((np.hypot(np.maximum(np.maximum(b[0]-v[:, 0], v[:, 0]-b[2]), 0), np.maximum(np.maximum(b[1]-v[:, 1], v[:, 1]-b[3]), 0))-65)/60, 0, 1)
            q = e*(1.0+.75*np.sin(v[:, 0]/125+ph)*np.cos(v[:, 1]/170+2*ph)+.35*np.sin(v[:, 0]/90-v[:, 1]/140+3*ph)); return np.c_[v[:, :2], v[:, 2]+np.where(v[:, 2] > -.5, np.maximum(q, 0), 0)]
        S.add('wall_face_'+t, f.warp_batch(bulge), 'copper_tape', M, 'Copper sheet of the shielded wall', 'conducting skin of the radio-frequency room, slightly dented; '+A)
        S.add('wall_core_'+t, pan(w, h, ho, -39.5, -1.5, 6), 'wood', M, 'Plywood behind the copper', 'stiff backing, screwed to the studs; '+A)
        S.add('wall_back_'+t, pan(w, h, ho, -41, -39.5), 'zinc', M, 'Outer sheet', 'second conducting skin; '+A)
    # seams: copper lap strip, solder bead on both edges, a row of screws with washers
    def bead(a, b, horiz):
        n = max(6, int((b-a)/22)); u = np.linspace(a, b, n+1); wob = np.array([R.uniform(-.5, .5) for _ in u]); q = np.c_[u, wob, 0*u] if horiz else np.c_[wob, u, 0*u]
        return sweep(q, [(3.5*math.cos(t*math.pi/4), .6*math.sin(t*math.pi/4)) for t in range(8)], scale=[R.uniform(.88, 1.12) for _ in u], up=(0, 0, 1))
    ex = lambda x: 30 if x == XS[0] else -30 if x == XS[-1] else 0
    for j in range(3):
        h = YS[j+1]-YS[j]; n = round(h/150); ys = [(-h/2+(k+.5)*h/n) for k in range(n)]
        S.add('lap_v%d' % j, plate(rect(60, h-1), .8, [(0, y, 1.95) for y in ys]), 'copper_tape', [at(x+ex(x), (YS[j]+YS[j+1])/2, W) for x in XS], 'Copper lap strip, upright seam', 'closes the gap between two sheets for radio waves; '+A)
        S.add('solder_v%d' % j, bead(-h/2+34, h/2-34, False), 'solder', [at(x+ex(x)+q, (YS[j]+YS[j+1])/2+R.uniform(-3, 3), W+.6) for x in XS for q in (-30, 30)], 'Soldered seam, upright', 'joins strip and sheet all along; '+A)
        for x in XS: [scr('seam_screw', (x+ex(x)+R.uniform(-1, 1), (YS[j]+YS[j+1])/2+y, W+.8)) for y in ys]
    ey = lambda y: 30 if y == YS[0] else -30 if y == YS[3] else 0; done = {}
    for i in range(len(XS)-1): done.setdefault(XS[i+1]-XS[i], []).append((XS[i]+XS[i+1])/2)
    for n, (w, cx) in enumerate(done.items()):
        m_ = round((w-140)/150); xs = [(k-m_/2)*(w-140)/m_ for k in range(m_+1)]; H = [(x, y+ey(y)) for x in cx for y in YS]; t = 'abcdef'[n]
        S.add('lap_h_'+t, plate(rect(w-62, 60), .8, [(x, 0, 1.95) for x in xs]), 'copper_tape', [at(x, y, W) for x, y in H], 'Copper lap strip, level seam', 'closes the gap between two sheets; '+A)
        S.add('solder_h_'+t, bead(-w/2+34, w/2-34, True), 'solder', [at(x+R.uniform(-3, 3), y+q, W+.6) for x, y in H for q in (-30, 30)], 'Soldered seam, level', 'joins strip and sheet; '+A)
        for x, y in H: [scr('seam_screw', (x+q, y+R.uniform(-1, 1), W+.8)) for q in xs]
    # frame: plinth, end posts, top rail
    S.add('wall_plinth', box(XW, 95, 40, (XM, FL+50.5, W-20)), 'paint_dark', None, 'Wall plinth', 'carries the panels, stands on an insulating strip; '+A)
    S.add('plinth_cap', box(XW, 14, 8, (XM, FL+88, W+4)), 'alu_milled', None, 'Plinth rail', 'covers the lower edge; '+A)
    S.add('plinth_isolator', box(XW, 3, 30, (XM, FL+1.5, W-20)), 'rubber', None, 'Insulating strip under the wall', 'the shield touches earth at one point only', )
    for k in range(24): scr('screw_m6', (-3980+k*300, FL+88, W+8))
    S.add('wall_top_rail', box(XW, 60, 90, (XM, 2371, W-20)), 'alu_milled', None, 'Wall top rail', 'ties panels and ceiling beams; '+A)
    # behind the panels: studs, noggings, wool, block wall
    st = plate([(-25, 0), (25, 0), (25, 90), (12, 90), (12, 88.5), (23.5, 88.5), (23.5, 1.5), (-23.5, 1.5), (-23.5, 88.5), (-12, 88.5), (-12, 90), (-25, 90)], 3280)-union([put(cyl(16, -5, 5, n=20), frame((0, 0, z), (0, 1, 0))) for z in range(300, 3200, 400)])
    SX = [-4005, -3500, -2980, -2460, -1940, -1420, -900, -380, 140, 660, 1180, 1700, 2150, 2600, 2965]
    S.add('stud', st, 'zinc', [frame((x, FL+100, W-41-90), (0, 1, 0), (-1, 0, 0)) for x in SX], 'Steel stud 50 x 90', 'holds the shield panels off the building wall; '+A)
    S.add('nogging', box(468, 45, 45), 'wood', [at(BXC+q*260, y+q*15, W-108) for y in (775, 1435) for q in (-1, 1)], 'Timber nogging', 'screw ground between the studs; '+A)
    S.add('track_bottom', box(XW-20, 40, 92, (XM, FL+80, W-41-46)), 'zinc', None, 'Floor track for the studs', 'line of the stud wall; '+A); S.fit('stud', 'track_bottom')
    wo = box(452, 560, 60).refine_to_length(38).warp_batch(lambda v: np.c_[v[:, 0]+4*np.sin(v[:, 1]/23), v[:, 1]+5*np.sin(v[:, 0]/31), v[:, 2]+7*np.sin(v[:, 0]/37)*np.cos(v[:, 1]/41)])
    S.add('wool_batt', wo, 'sglass', [at(BXC-260, 1064, W-101), at(BXC+260, 482, W-101), at(BXC-260, 455, W-101, 0, 0, 1)], 'Mineral wool batt', 'damps the gradient noise in the wall; '+A); [S.fit('wool_batt', q) for q in ('nogging', 'stud', 'block')]
    B = []
    for r in range(11):
        for c in range(4): B.append(at(500+(200 if r % 2 else 0)+c*400+R.uniform(-1, 1), 200+r*200, W-190-R.uniform(0, 3)))
    S.add('block', box(388, 188, 98), 'concrete', B, 'Concrete block 390 x 190 x 100', 'building wall behind the shield, seen through the open bay; '+A)
    S.add('mortar', box(1640, 2230, 80, (BXC, 1200, W-196))-union([put(box(388.4, 188.4, 98.4), M) for M in B]), 'concrete', None, 'Mortar bed', 'joints between the blocks', ); S.fit('block', 'mortar')
    # services in the open bay
    S.add('bay_conduit', union([pipe([(x, 330, W-54), (x, 1200, W-54), (x+30, 1300, W-54), (x+30, 1900, W-54)], 10, 0, 60, 14) for x in (BXC+70, BXC+100)])-box(90, 90, 50, (BXC+85, 1000, W-58)), 'plastic_black', None, 'Conduits in the wall', 'lighting and sensor wires; '+A)
    S.add('bay_box', box(90, 90, 50, (BXC+85, 1000, W-58), 6), 'plastic_white', None, 'Box in the wall', 'joint of the conduits; '+A); S.fit('bay_box', 'bay_conduit')
    S.add('bay_edge', union([box(1040-44, 14, 41, (BXC, y, W-20.5)) for y in (448, 1832)]+[box(14, 1370, 41, (x, 1140, W-20.5)) for x in (BXC-491, BXC+491)])-box(980, 1340, 60, (BXC, 1140, W-20)), 'copper_tape', None, 'Bare copper edge of the open bay', 'finger strip seat for the missing panel; '+A)
    f = box(5, 30, 1.2); S.add('finger_strip', union([box(970, 8, 1.2, (0, -12, 0))]+[put(f, at(-480+8*k, 5, 3, 25)) for k in range(121)]), 'bronze', [at(BXC, 456+14, W-8), at(BXC, 1824-14, W-8, 0, 0, 180)], 'Spring finger strip', 'makes contact all along the removed panel; '+A); S.fit('finger_strip', 'bay_edge')
GR = ((-900., 1690.), (-2980., 1690.))                                                              # ventilation grilles, centre
def grilles():
    hc = (CrossSection([np.array(rect(526, 186))])-CrossSection.batch_boolean([CrossSection([np.array([(5.6*math.cos(math.radians(60*k))+-235+i*10, 5.6*math.sin(math.radians(60*k))+-80+j*11.4+(5.7 if i % 2 else 0)) for k in range(6)])]) for i in range(48) for j in range(15)], m3.OpType.Add)).extrude(45)
    M = [at(x, y, W) for x, y in GR]
    S.add('honeycomb', hc.translate((0, 0, -44)), 'alu_sheet', M, 'Honeycomb of waveguides', 'lets air through and keeps radio waves out: each cell is far narrower than the wave; '+A)
    S.add('grille_frame', plate(rect(620, 280), 7.2, [(x, y, 3.3) for x, y in fr(-296, -126, 296, 126, 74)], .8, 6)-box(520, 180, 40), 'alu_milled', M, 'Grille frame', 'clamps the honeycomb to the shield; '+A)
    S.add('grille_gasket', (plate(rect(614, 274), .8)-box(530, 190, 9)), 'copper_braid', M, 'Mesh gasket under the frame', 'electrical contact all round', ); S.fit('grille_gasket', 'grille_frame')
    S.add('grille_slat', put(box(518, 26, 1.5), at(0, 0, 7.5, 38)), 'alu_sheet', [m@at(0, y, 0) for m in M for y in range(-75, 80, 25)], 'Air slat', 'turns the air away from people; '+A); S.fit('grille_slat', 'grille_frame')
    for x, y in GR: [scr('screw_m6', (x+a, y+b, W+8)) for a, b in fr(-296, -126, 296, 126, 74)]
# ------------------------------------------------------------------ filter panel
Z0 = W+7.                                                                                            # front face of the brass plate
CANS = [(130+103*c, 575+130*r) for r in range(3) for c in range(8)]                                  # places on the panel, from its lower left corner
NC = [(75+64*c, 372+56*r) for r in range(2) for c in range(13)]
def fp(u, v, z=0.): return (FP[0]+u, FP[1]+v, Z0+z)
def filterpanel():
    w, h = FP[2:]; c0 = np.array([FP[0]+w/2, FP[1]+h/2]); edge = [(x, y) for x, y in fr(14, 14, w-14, h-14, 40)]
    ho = [(u-w/2, v-h/2, 2.7) for u, v in edge]+[(u-w/2, v-h/2, 9) for u, v in CANS]+[(u-w/2, v-h/2, 8.2) for u, v in NC]
    S.add('fp_gasket', plate(rect(w+8, h+8), 2, z0=0)-box(w-50, h-50, 9), 'copper_braid', at(*c0, W), 'Mesh gasket, filter panel', 'contact between brass plate and shield all round; '+A)
    S.add('fp_plate', plate(rect(w, h), 5, ho, 2.), 'brass', at(*c0, W), 'Filter panel', 'every wire into the room passes this plate through a filter; '+A)
    
    for u, v in edge: scr('panel_screw', fp(u, v))
    # filter cans
    M = [at(*fp(u, v)) for u, v in CANS]
    S.add('can', rev([(0, -26), (8, -26), (8, 0), (31, 0), (31, 5), (25, 5), (25, 72), (23, 75), (9, 75), (9, 78), (0, 78)], 32), 'nickel', M, 'Filter can', 'feed-through capacitors and coil: keeps radio noise of the wire outside; '+A)
    S.add('can_nut', ngon(6, 44, -9, -5.0)-cyl(8, -20, 0, n=16), 'brass', M, 'Lock nut of the filter can', 'clamps the can to the plate', ); S.fit('can_nut', 'can')
    S.add('can_ring', ring(24.8, 26.6, 9, 14, 32), 'paint_blue', M[:8]+M[16:20], 'Colour ring', 'marks the circuit group'); S.fit('can_ring', 'can')
    S.add('can_ring_r', ring(24.8, 26.6, 9, 14, 32), 'paint_red', M[8:16]+M[20:], 'Colour ring, red', 'marks the circuit group'); S.fit('can_ring_r', 'can')
    S.add('can_insulator', rev([(3, 78), (8.5, 78), (8.5, 81), (6.5, 82), (6.5, 84), (7.5, 85), (7.5, 87), (3, 88)], 18), 'ceramic', M, 'Ceramic feed-through', 'insulates the terminal')
    S.add('can_stud', cyl(2.5, 78, 101, n=10), 'brass', M, 'Terminal stud M5', 'takes the ring lug')
    S.add('can_lug', union([ring(2.6, 5.4, 88.2, 89.4, 14), box(4, 8, 1.2, (0, -8, 88.8)), cyl(2.6, 0, 9, n=10).rotate((90, 0, 0)).translate((0, -9, 89.5))]), 'solder', M, 'Ring lug', 'ends the wire')
    S.add('can_term_nut', nut(5, 4).translate((0, 0, 89.6)), 'brass', M, 'Terminal nut M5', 'holds the lug')
    S.fit('can_stud', 'can'); S.fit('can_stud', 'can_term_nut'); S.fit('can_stud', 'can_lug')
    for k, mt in enumerate(('pvc_black', 'pvc_red', 'pvc_blue', 'pvc_green')):
        q = cable([(0, -10, 89.5), (0, -20, 91), (1.5*k-2, -44-3*k, 82-4*k), (2*k-3, -60, 50), (2*k-3, -62, 24)], 2.5, 18, 8)
        S.add('can_tail_'+mt[4:], q, mt, [m for i, m in enumerate(M) if (i*7+i//8) % 4 == k], 'Wire from the filter can', 'goes down into the wiring duct'); S.fit('can_tail_'+mt[4:], 'can_lug'); S.fit('can_tail_'+mt[4:], 'duct_h'); S.fit('can_tail_'+mt[4:], 'duct_h_lid')
    S.add('can_no', union([text('F', 9, .3).translate((-4, 0, 0)), text('1', 9, .3).translate((5, 0, 0))]).translate((0, 36, 0)), 'plastic_black', M, 'Stamped filter mark', 'names the circuit')
    # slotted wiring ducts
    def duct(l):
        s = box(l, 40, 45, (0, 0, 22.5))-box(l+2, 36, 45, (0, 0, 24.5)); return s-union([box(6, 60, 32, (x, 0, 30)) for x in np.arange(-l/2+10, l/2-5, 12)])
    S.add('duct_h', duct(820), 'plastic_white', [at(*fp(490, 508+130*r)) for r in range(3)], 'Slotted wiring duct', 'gathers the wires below each row of filters; '+A)
    S.add('duct_h_lid', box(820, 43, 1.6, (0, 0, 46))+box(820, 1.5, 5, (0, 21.5, 44))+box(820, 1.5, 5, (0, -21.5, 44)), 'plastic_white', [at(*fp(490, 508)), at(*fp(508, 638, 1.5), 0, 0, .7)], 'Duct lid', 'snaps over the duct; the top one is left off'); S.fit('duct_h_lid', 'duct_h')
    S.add('duct_v', duct(500), 'plastic_white', at(*fp(50, 740), 0, 0, 90), 'Slotted wiring duct, upright', 'leads the wires up to the tray; '+A); S.fit('duct_v', 'duct_h')
    for r in range(3): [scr('screw_m4', fp(100+195*k, 508+130*r, 2)) for k in range(5)]
    # N connectors, some with cap, some with cable
    M = [at(*fp(u, v)) for u, v in NC]
    S.add('n_flange', plate(rect(25, 25), 2.5, [(x, y, 1.7) for x in (-9, 9) for y in (-9, 9)], r=2), 'nickel', M, 'N connector flange', 'bolted to the brass, earths the coax screen; standard 25.4 mm pattern')
    S.add('n_body', union([cyl(8, -14, 2.6, n=20), stud(15.6, 2.4, 14)]), 'nickel', M, 'N connector body', 'coax feed-through'); S.fit('n_body', 'n_flange')
    for u, v in NC: [scr('screw_m3', fp(u+x, v+y, 2.5)) for x in (-9, 9) for y in (-9, 9)]
    cap = [m for i, m in enumerate(M) if i in (1, 4, 9, 12, 16, 20, 21, 25)]
    S.add('n_cap', rev([(8, 6), (10.5, 6), (10.5, 20), (9.5, 21), (0, 21), (0, 15), (8, 15)], 20), 'brass', cap, 'Shorting cap', 'closes an unused connector for radio waves'); S.fit('n_cap', 'n_body')
    # gradient filter boxes
    for i, c in enumerate('XYZ'):
        o = at(*fp(170+290*i, 205))
        S.add('gbox_'+c.lower(), box(250, 215, 150, (0, 0, 75), 6)-box(240, 205, 146, (0, 0, 76), 3)-union([put(cyl(20.5, -20, 20, n=28), Yf(x, -105, 80)) for x in (-58, 58)]), 'alu_milled', o, 'Gradient filter box '+c, 'holds the big coils and capacitors that filter the %s gradient supply; %s' % (c, A))
        label('gbox_label_'+c.lower(), 92, 62, [('GRADIENT', 9, 10), (c, 26, -24)], o@at(0, 52, 154.5), mat='paint_yellow')
    B = [at(*fp(170+290*i, 205)) for i in range(3)]
    S.add('gbox_lid', plate(rect(262, 227), 4, [(x, y, 2.7) for x, y in fr(-122, -104, 122, 104, 81)], 150.5, 8)-union([box(4, 70, 20, (x, -40, 150)) for x in range(-96, 97, 12)]), 'alu_sheet', B, 'Box lid with air slots', 'closed screen over the filter', )
    S.add('gbox_seal', plate(rect(250, 215), 1.5, z0=149.4, r=6)-box(240, 205, 400), 'copper_braid', B, 'Mesh under the lid', 'electrical contact all round')
    [S.fit('gbox_seal', 'gbox_'+c) for c in 'xyz']
    S.add('gbox_coil', union([ring(38, 48, 25+13*k, 35+13*k, 36) for k in range(6)]+[box(8, 10, 75, (43, 0, 62))]), 'copper_bar', [b@at(x, 25, 5) for b in B for x in (-58, 58)], 'Filter choke', 'copper turns for the full gradient current, seen through the slots; '+A)
    S.add('gbox_core', cyl(37.8, 3, 110, 8, 28), 'g10', [b@at(x, 25, 0) for b in B for x in (-58, 58)], 'Choke former', 'holds the choke to the box'); S.fit('gbox_core', 'gbox_coil')
    for b in B: [scr('screw_m5', (b@at(x, y, 154.5))[:3, 3]) for x, y in fr(-122, -104, 122, 104, 81)]
    gz = [b@Yf(x, -107.5, 80)@at(rx=180) for b in B for x in (-58, 58)]                             # gland axis points down
    S.add('gland_nut_in', ngon(6, 52, -10, -5.2)-cyl(20, -20, 9, n=24), 'brass', gz, 'Gland lock nut M40', 'inside the box')
    S.add('gland_body', union([cyl(20, -12, .1, n=28), ngon(6, 55, 0, 12) ^ cyl(30.5, 0, 12, n=30), cyl(21, 11.9, 24, n=28)])-cyl(13.2, -20, 40, n=20), 'brass', gz, 'Cable gland M40', 'grips cable and screen'); S.fit('gland_nut_in', 'gland_body')
    S.add('gland_cap', (ngon(6, 52, 14, 34) ^ rev([(0, 14), (29, 14), (29, 27), (19, 34), (0, 34)], 30))-cyl(21.0, 10, 24.2, n=28)-cyl(14, 10, 40, n=24), 'brass', gz, 'Gland cap nut', 'squeezes the rubber ring')
    S.add('gland_rubber', rev([(12.5, 25), (14, 25), (14, 38), (12.5, 39)], 24), 'rubber', gz, 'Gland rubber', 'seals and stops chafing'); S.fit('gland_rubber', 'gland_cap')
    # earth bar
    S.add('earth_bar', plate(rect(800, 30), 6, [(-380+40*k, 0, 4.2) for k in range(20)]), 'copper_bar', at(*fp(460, 48, 28)), 'Earth bar', 'the single earth point of the room; '+A)
    S.add('earth_standoff', ngon(6, 19, 0, 28)-cyl(4.2, 5, 40), 'brass', [at(*fp(460+x, 48)) for x in (-380, -140, 140, 380)], 'Stand-off', 'joins bar and panel')
    for x in (-380, -140, 140, 380): hb(fp(460+x, 48, 34))
    ly = [k for k in range(20) if k not in (0, 6, 13, 19) and k % 3 != 1]; lug = (cyl(9, 0, 3, n=20)+box(11, 24, 3, (0, -16, 1.5))+cyl(6, 0, 22, n=14).rotate((90, 0, 0)).translate((0, -26, 4.5)))-cyl(4.3, -5, 9, n=14)
    S.add('earth_lug', lug, 'solder', [at(*fp(80+40*k, 48, 34), 0, 0, R.uniform(-8, 8)) for k in ly], 'Cable lug 25 mm2', 'ends an earth cable')
    for k in ly: hb(fp(80+40*k, 48, 37), nut=9)
    for i, k in enumerate(ly):
        x, y, z = fp(80+40*k, 48, 38.5); e = -1548+i*8.; S.add('earth_cable_%d' % (i+1), cable([(x, y-30, z), (x, y-62, z+2), (x+.3*(e-x), y-130-5*i, z-8), (e, 215-i*9, W+20+14*(i % 3)), (e, 90, W+16+14*(i % 3))], 4.6, 26, 8), 'pvc_green', None, 'Earth cable %d' % (i+1), 'ties a part of the room to the earth bar'); S.fit('earth_cable_%d' % (i+1), 'earth_lug'); S.fit('earth_cable_%d' % (i+1), 'earth_trunk')
    S.add('earth_trunk', box(126, 1070, 50, (-1500, -430, W+26.6), 0), 'plastic_white', None, 'Trunking for the earth cables', 'leads down to the floor duct; '+A)
    # top row: blind plates, fibre plate, sub-D plate
    bh = [(x, y, 2.7) for x, y in fr(-50, -34, 50, 34, 34)]; BP = [fp(150+135*k, 930) for k in range(6)]
    S.add('blind_plate', plate(rect(118, 86), 3, bh, 0, 5), 'brass', [at(*p) for p in BP[1:4]], 'Blind plate', 'closes a spare opening; '+A)
    S.add('fibre_plate', plate(rect(118, 86), 3, bh+[(-36+24*k, y, 6) for k in range(4) for y in (-13, 13)], 0, 5), 'copper_bar', at(*BP[0]), 'Plate with waveguide tubes', 'fibres pass, radio waves do not', )
    S.add('fibre_tube', cyl(6, 0, 70, 4.4, 16)+ring(5.5, 9, 3, 7, 6), 'brass', [at(BP[0][0]-36+24*k, BP[0][1]+y, BP[0][2]) for k in range(4) for y in (-13, 13)], 'Waveguide tube', 'long narrow brass tube, blocks radio waves; '+A); S.fit('fibre_tube', 'fibre_plate')
    dd = CrossSection([np.array([(-18, 5), (18, 5), (16, -5), (-16, -5)])]).offset(1.5, m3.JoinType.Round, 2, 16)
    S.add('subd_plate', plate(rect(118, 86), 3, bh, 0, 5)-union([dd.extrude(9).translate((x, y, -3)) for x in (-27, 27) for y in (-14, 14)]), 'alu_milled', [at(*p) for p in BP[4:]], 'Plate with filtered sub-D connectors', 'monitor and sensor signals; '+A)
    SD = [at(p[0]+x, p[1]+y, p[2]) for p in BP[4:] for x in (-27, 27) for y in (-14, 14)]
    S.add('subd_shell', (dd.extrude(9)+plate(rect(50, 13), 1, [(-21.6, 0, 1.6), (21.6, 0, 1.6)], 3, 2))-dd.offset(-1.1).extrude(9).translate((0, 0, 4)), 'nickel', SD, 'Sub-D connector', '25 poles', ); S.fit('subd_shell', 'subd_plate')
    S.add('subd_pins', union([cyl(.6, 3, 8, n=6).translate((-15+2.6*k, y, 0)) for k in range(12) for y in (-2, 2)]), 'copper_bar', SD, 'Contact pins', 'gilt pins'); S.fit('subd_pins', 'subd_shell')
    hd = (box(48, 14, 34, (0, 0, 26), 3)+cone(7, 5, 43, 62, 14)); S.add('subd_hood', hd-dd.offset(.1).extrude(12), 'plastic_black', [SD[k] for k in (0, 1, 3, 4, 6)], 'Sub-D hood', 'holds the cable clamp')
    for p in BP: [scr('panel_screw', (p[0]+x, p[1]+y, p[2]+3)) for x, y, _ in bh]
# ------------------------------------------------------------------ cooling water
DN = lambda x, y, z: frame((x, y, z), (0, -1, 0), (1, 0, 0))                                        # pipe axis down, part's y to the front
WX = [-1070+125*k for k in range(6)]; ZH = W+72.; ZB = W+152.; YS_, YR_ = 60., -180.
def gauge(x, y, z, d=(0, 0, 1)): P['gauge'].append(frame((x, y, z), d, (1, 0, 0))@at(rz=R.uniform(-4, 4)))
def water():
    for id_, y, x0, x1, c in (('header_supply', YS_, -1205, -320, 'supply'), ('header_return', YR_, -1180, -260, 'return')):
        off = 0 if c == 'supply' else 62
        pts = [(x0, y, ZH), (x1, y, ZH)] if c == 'supply' else [(x0, y, ZH), (x1, y, ZH), (x1, y, W-40)]
        S.add(id_, pipe(pts, 27, 24.5, 45, 36)+union([pipe([(x+off, y, ZH+22), (x+off, y, ZB), (x+off, y-60, ZB)], 11, 0, 24, 18) for x in WX]), 'steel_rolled', None, 'Water header, '+c, 'shares the cooling water between six circuits; '+A)
        S.add(id_+'_band', union([ring(27.2, 28.6, -14, 14, 40).transform(Xf(x, y, ZH)[:3]) for x in (-1008+off, -508+off)]), 'paint_blue' if c == 'supply' else 'paint_red', None, 'Colour band, '+c, 'blue brings cold water, red takes warm water away')
        S.add(id_+'_weld', union([weld_ring(12, 0, 5, 3.).transform(frame((x+off, y, ZH+27), (0, 0, 1))[:3]) for x in WX]), 'weld', None, 'Welds of the branches, '+c, 'join branch and header')
    S.add('header_cap', rev([(0, 0), (30, 0), (30, 22), (26, 26), (0, 30)], 32), 'brass', [Xf(-320, YS_, ZH), frame((-1180, YR_, ZH), (-1, 0, 0))], 'End cap', 'closes the header')
    S.add('main_sleeve', ring(28, 60, 0, 6, 40), 'steel_turned', [at(-1360, YS_, W), at(-260, YR_, W)], 'Wall collar', 'covers the pipe hole in the shield', )
    S.add('main_supply', pipe([(-1360, YS_, W-40), (-1360, YS_, ZH), (-1306, YS_, ZH)], 27, 24.5, 45, 36), 'steel_rolled', None, 'Supply pipe from the wall', 'cold water comes in; '+A)
    # filter housing
    S.add('wfilter_head', cyl(58, -14, 34, n=40).transform(frame((-1256, YS_, ZH), (0, -1, 0))[:3])+put(ngon(6, 62, -51, 51), Xf(-1256, YS_, ZH)), 'paint_blue', None, 'Filter head', 'holds the bowl, inlet and outlet; '+A)
    S.add('wfilter_ring', put(cyl(62, 26, 52, 52.5, 40)+union([box(8, 5, 26, (0, 62, 39)).rotate((0, 0, 30*k)) for k in range(12)]), DN(-1256, YS_, ZH)), 'plastic_black', None, 'Screw ring of the filter bowl', 'opened to change the insert'); S.fit('wfilter_ring', 'wfilter_head')
    S.add('wfilter_bowl', put(rev([(48, 36), (52, 36), (50, 190), (44, 206), (0, 210), (0, 206), (42, 202), (46, 188)], 40), DN(-1256, YS_, ZH)), 'glass', None, 'Filter bowl', 'see-through, shows the dirt'); S.fit('wfilter_bowl', 'wfilter_ring')
    S.add('wfilter_insert', put(rev([(14, 34.2)]+[(33-(k % 2)*2.5, 36+k*5) for k in range(32)]+[(14, 196)], 36), DN(-1256, YS_, ZH)), 'net', None, 'Filter insert', 'wound thread holds back particles over 50 um')
    for x in (-970, -430):
        P['strut_v'].append(frame((x, -420, W+.5), (0, 1, 0), (-1, 0, 0)))
        for y in (-395, -45, 140): hb((x, y, W+4), k='m8')
        for y in (YS_, YR_): P['clamp27'].append(frame((x, y, ZH), (1, 0, 0), (0, 1, 0)))
    S.add('clamp27', clamp(27.2, 24, 3, 18), 'zinc', P.pop('clamp27'), 'Pipe clamp 54', 'holds the header to the slotted channel; '+A); S.fit('clamp27', 'header_supply'); S.fit('clamp27', 'header_return'); S.fit('clamp27', 'strut_v')
    # a line of valve, flow meter, hose tail in every branch
    V = [(x, YS_-60, ZB) for x in WX]+[(x+62, YR_-60, ZB) for x in WX]; D = [DN(*v) for v in V]
    S.add('valve_body', union([ngon(6, 30, 0, 16), ngon(6, 30, 44, 60), rev([(0, 14), (13, 14), (19, 22), (20, 30), (19, 38), (13, 46), (0, 46)], 28), cyl(8, 0, 32, n=16).rotate((-90, 0, 0)).translate((0, 0, 30))]), 'brass', D, 'Ball valve DN15', 'shuts one circuit; '+A)
    lever = plate([(-7, -10), (7, -10), (9, 20), (9, 84), (0, 92), (-9, 84), (-9, 20)], 3, r=2)
    lv = put(lever, frame((0, 32, 30), (0, 1, 0), (1, 0, 0)))                                       # lies on the stem, points along -z (up)
    S.add('valve_lever_blue', lv, 'pvc_blue', [D[k]@at(rz=0) for k in (0, 1, 2, 3, 5)], 'Valve handle, blue', 'in line with the pipe means open'); S.add('valve_lever_red', lv, 'pvc_red', D[6:11], 'Valve handle, red', 'in line with the pipe means open')
    S.add('valve_lever_shut', put(lever, frame((0, 32, 30), (0, 1, 0), (0, 0, 1))), 'pvc_red', [D[4], D[11]], 'Valve handle, shut', 'across the pipe means shut')
    S.add('valve_nut', nut(6).rotate((-90, 0, 0)).translate((0, 35, 30)), 'zinc', D, 'Nut on the valve stem', 'holds the handle'); 
    F = [d@at(0, 0, 60) for d in D[:6]]
    S.add('flow_tube', cyl(15, 18, 112, 11, 28), 'glass', F, 'Flow meter tube', 'shows the litres per minute; '+A)
    S.add('flow_ends', union([ngon(8, 36, 0, 20)-cyl(15, 18, 30, n=28), ngon(8, 36, 110, 130)-cyl(15, 100, 112, n=28)])+box(5, 5, 110, (17.2, -9, 65)), 'plastic_black', F, 'Flow meter ends', 'seal the tube'); S.fit('flow_tube', 'flow_ends')
    S.add('flow_float', rev([(0, 0), (4, 3), (9.6, 12), (9.6, 16), (0, 16)], 20), 'paint_red', [f@at(1, 0, 50+R.uniform(-9, 14)) for f in F], 'Float', 'rides up with the flow'); S.fit('flow_float', 'flow_tube')
    S.add('flow_scale', union([box(8 if k % 5 else 14, .5, 1, (0, 14.9, 28+4*k)) for k in range(20)]), 'plastic_white', F, 'Scale lines', 'litres per minute'); S.fit('flow_scale', 'flow_tube')
    T = [f@at(0, 0, 130) for f in F]+[d@at(0, 0, 60) for d in D[6:]]
    S.add('hose_tail', rev([(6, 0), (15, 0), (15, 10), (9.6, 12)]+[(9.4+.9*(k % 2), 14+3*k) for k in range(12)]+[(6, 50)], 20)^ngon(6, 27, 0, 60), 'brass', T, 'Hose tail', 'barbed end, holds the hose')
    S.add('hose_clip', ring(14.2, 15.4, -5, 5, 28)+box(11, 8, 11, (0, 18.5, 0))+put(cyl(3.4, -9, 9, n=12), frame((1, 20, 0), (1, 0, 0))), 'steel_rolled', [t@at(0, 0, 32, 0, 0, R.uniform(0, 360)) for t in T], 'Worm drive hose clip', 'clamps the hose on its tail')
    HP = []
    for i, t in enumerate(T):
        x, y, z = t[:3, 3]; y -= 17; e = -1110+i*70; red = i > 5; HP.append([(x, y, z), (x, y-60, z+1), (x+.45*(e-x), -640-14*(i % 4), z+30+22*(i % 3)), (e, -880, W+185), (e, -990, W+180)]); S.fit('hose_%d' % (i+1), 'hose_tail'); S.fit('hose_%d' % (i+1), 'hose_clip')
        P['tag'].append(at(e if 0 else x, y-46, z+14.5, 0, 0, R.uniform(-9, 9)))
    for i, c in enumerate(relax(HP, 14, 1., 90, 220, 4)): S.add('hose_%d' % (i+1), sweep(c[np.linspace(0, 219, 48).round().astype(int)], circ(14, 14)), 'rubber' if i > 5 else 'cable_grey', None, 'Cooling hose %d, %s' % (i+1, 'return' if i > 5 else 'supply'), 'to gradient coil, amplifiers and compressor, through the floor duct')
    S.add('hose_tag', plate(rect(24, 15), .8, r=2)+ring(14.1, 15, -3, 3, 20).rotate((90, 0, 0)).translate((0, 0, -14.5)), 'paint_yellow', P.pop('tag'), 'Hose tag', 'number of the circuit')
    for x, y in ((-1130, YS_), (-380, YS_), (-320, YR_)): gauge(x, y+82, ZH+6); P['gauge_stem'].append(frame((x, y+26, ZH), (0, 1, 0)))
    S.add('gauge_stem', cyl(6, 0, 30, n=14)+ngon(6, 17, 8, 22), 'brass', P.pop('gauge_stem'), 'Gauge connection', 'leads the pressure to the gauge')
    label('label_water', 260, 46, [('COOLING WATER  > SUPPLY', 12, -5)], at(-710, 165, W+2), name='Label: cooling water')
# ------------------------------------------------------------------ floor duct
def floorduct():
    U = [(-120, 0), (120, 0), (120, 84), (117, 84), (117, 3), (-117, 3), (-117, 84), (-120, 84)]
    S.add('floor_duct_x', plate(U, 1250).transform(frame((-1220, FL, W+180), (1, 0, 0), (0, 0, -1))[:3])-box(240, 100, 20, (-95, FL+60, W+300)), 'zinc', None, 'Floor duct along the wall', 'hoses and cables run in it, people walk over it; '+A)
    S.add('floor_duct_z', plate(U, 850-20).translate((-95, FL, W+300)), 'zinc', None, 'Floor duct to the magnet', 'leads to the service end; '+A)
    b = plate([(-11, 0), (-6, 2.6), (6, 2.6), (11, 0), (6, -2.6), (-6, -2.6)], 1.6)
    def cheq(w, l): return box(w, l, 4, (0, 0, 2))+union([b.rotate((0, 0, 45 if (i+j) % 2 else -45)).translate((x, y, 3.9)) for i, x in enumerate(np.arange(-w/2+14, w/2-10, 21)) for j, y in enumerate(np.arange(-l/2+14, l/2-10, 21))])
    up = lambda x, z, a=0: frame((x, FL+84, z), (0, 1, 0), (1, 0, 0))@at(rz=a)
    S.add('chequer_z', cheq(244, 270), 'alu_sheet', [up(-95+R.uniform(-2, 2), W+300+137+274*k, R.uniform(-.5, .5)) for k in range(3)], 'Chequer plate cover', 'closes the duct; '+A)
    S.add('chequer_x', cheq(300, 95), 'alu_sheet', [up(-1068+304*k, W+248) for k in range(4)], 'Chequer plate cover, narrow', 'leaves a slot for the hoses')
    S.add('chequer_edge', box(1216, 6, 56, (-612, FL+87, W+88)), 'rubber', None, 'Rubber edge of the slot', 'keeps the hoses from chafing')
    for k in range(3): [scr('screw_m6', (-95+x, FL+89.4, W+300+137+274*k+z), (0, 1, 0)) for x in (-112, 112) for z in (-122, 122)]
    for k in range(4): [scr('screw_m6', (-1068+304*k+x, FL+89.4, W+248+36), (0, 1, 0)) for x in (-140, 140)]
# ------------------------------------------------------------------ heavy cables from the magnet to the wall
PX, PZ = -1500., -1500.                                                                             # cable post
GE = [(-271.6, 220.3), (-293.4, 213.2), (-344.5, 55.1), (-360.6, 37.9), (-325.9, -124.5), (-331.7, -147.8)]   # where the gradient builder's six cables end, z = -918
def bundle_ties(id_, path, w, h, idx, name):
    """flat lacing bands round a bundle: rounded frame w x h"""
    T = np.gradient(path, axis=0); s = plate(rect(w+5, h+5), 5, z0=-2.5, r=11)-plate(rect(w+.6, h+.6), 9, z0=-4.5, r=10)
    S.add(id_, s+box(9, 6, 7, (w/2-14, h/2+4, 0))+box(3, 34, 4, (w/2-14, h/2+16, 0)), 'plastic_black', [frame(path[i], T[i], np.cross((0, 1, 0), T[i])) for i in idx], name, 'keeps the bundle together')
def power():
    ends = [fp(170+290*i+x, 205-107.5-20, 80) for i in range(3) for x in (-58, 58)]; mats = ['pvc_red', 'pvc_red', 'rubber', 'rubber', 'pvc_black', 'pvc_black']; C = []
    for i, g in enumerate(GE):
        g = np.array(g); o = np.array(GE[i^1]); c = (g+o)/2; u = (g-c)/np.linalg.norm(g-c); s0 = c+15*u; e = ends[i^1]; dx, dy = (16, -16)[i % 2], (36, 0, -36)[i//2]
        jt = lambda q: R.uniform(-q, q)
        p = [(*s0, -965), (*s0, -1005), (s0[0]-75-dx, s0[1]-6, -1085-dx), (-760, .4*s0[1]-75+.9*dy+jt(9), -1165-dx+jt(4)), (-1230, -45+dy+jt(4), -1262-dx), (PX+dx, 60+dy, PZ+75), (PX+dx, 60+dy, PZ-75), (PX+75+dx, -120+dy+jt(9), PZ-320+dx), (.5*PX+.5*e[0], -70+dy+jt(16), W+235+dx), (e[0]-50, e[1]-250, W+172+dx+jt(8)), (e[0], e[1]-80, e[2]), (e[0], e[1]-30, e[2]), (e[0], e[1]+25, e[2])]
        S.add('grad_cable_%d' % (i+1), cable(p, 12.5, 130, 16), mats[i], None, 'Gradient power cable '+'XXYYZZ'[i]+'+-'[i % 2], 'up to 600 A for the gradient coil; 25 mm over all, '+A); C.append(spline(p, 130))
        [S.fit('grad_cable_%d' % (i+1), q) for q in ('gland_cap', 'gland_rubber', 'gland_body', 'grad_plug_x', 'grad_plug_y', 'grad_plug_z')]
        w = spline(p, 400); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(w, axis=0), axis=1))]; al = lambda t: frame([np.interp(t, d, w[:, k]) for k in range(3)], [np.interp(t+4, d, w[:, k])-np.interp(t-4, d, w[:, k]) for k in range(3)])
        for t in (70+9*(i % 2), 1010+11*i, d[-1]-190-13*i): P['mk_'+'xyz'[i//2]].append(al(t))                  # colour sleeves
        for t in (112+9*(i % 2), d[-1]-150-13*i): P['mk_no'].append(al(t))
        P['heat'].append(al(d[-1]-75)); t0, t1 = ((190, 760), (230, 700), (260, 640), (d[-1]-900, d[-1]-420), (240, 560), (d[-1]-1000, d[-1]-560))[i]   # spiral wrap where the cable could rub
        u = np.linspace(t0, t1, int((t1-t0)/17*10)); X = np.c_[[np.interp(u, d, w[:, k]) for k in range(3)]].T; Tn = np.gradient(X, axis=0); Tn /= np.linalg.norm(Tn, axis=1)[:, None]; e1 = np.cross(Tn, (.1, 1, .05)); e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(Tn, e1); f = u/17*2*math.pi
        S.add('spiral_wrap_%d' % (i+1), sweep(X+13.4*(np.cos(f)[:, None]*e1+np.sin(f)[:, None]*e2), [(-1.1, -3.6), (1.1, -3.6), (1.1, 3.6), (-1.1, 3.6)], up=None) if False else sweep(X+13.7*(np.cos(f)[:, None]*e1+np.sin(f)[:, None]*e2), circ(1.5, 6)), 'cable_grey' if i % 3 else 'plastic_black', None, 'Spiral wrap %d' % (i+1), 'keeps the cable from rubbing on edges'); S.fit('spiral_wrap_%d' % (i+1), 'grad_cable_%d' % (i+1))
        if i % 2 == 0:
            q = 'xyz'[i//2]; M = frame((c[0], c[1], -912), (0, 0, -1), (u[0], u[1], 0)); mt = 'plastic_black'
            S.add('grad_plug_'+q, box(62, 36, 74, (0, 0, 37), 9)-union([cyl(9.8, -1, 40, n=20).translate((k*12, 0, 0)) for k in (-1, 1)]+[cyl(12.5, 30, 80, n=20).translate((k*15, 0, 0)) for k in (-1, 1)]+[box(80, 1.2, 1.2, (0, y, 37)) for y in (-18, 18)]), mt, M, 'Cable coupling '+q.upper(), 'joins the leads of the coil and the wall cables; opened when the coil is taken out; '+A)
            for k in (-22, 0, 22): P['screw_m4'].append(M@frame((k, 18, 50), (0, 1, 0))); P['screw_m4'].append(M@frame((k, 18, 14), (0, 1, 0)))
            [S.fit('grad_plug_'+q, 'power_cable_%s_%d' % (q, k)) for k in (1, 2)]; S.fit('grad_plug_'+q, 'screw_m4')
    for q, mt in (('x', 'pvc_red'), ('y', 'pvc_green'), ('z', 'pvc_blue')): S.add('marker_'+q, rev([(12.5, -16), (13.2, -16), (13.5, -14), (13.5, 14), (13.2, 16), (12.5, 16)], 24), mt if q != 'x' else 'plastic_white', P.pop('mk_'+q), 'Colour sleeve '+q.upper(), 'names the axis of the cable'); [S.fit('marker_'+q, 'grad_cable_%d' % (k+1)) for k in range(6)]
    S.add('cable_flag', rev([(12.5, -9), (13.1, -9), (13.1, 9), (12.5, 9)], 24)+box(1, 30, 17, (0, 27, 0)), 'paint_yellow', P.pop('mk_no'), 'Cable flag', 'number of the cable, the same at both ends'); S.add('heat_sleeve', rev([(12.5, -38), (13.6, -38), (14.4, -34), (14.4, 34), (13.6, 38), (12.5, 38)], 24), 'rubber', P.pop('heat'), 'Shrink sleeve', 'seals the cable end below the gland'); [S.fit(b, 'grad_cable_%d' % (k+1)) for k in range(6) for b in ('cable_flag', 'heat_sleeve')]
    mid = np.mean(C, 0)
    pick = [int(np.argmin(abs(mid[:, 2]-z))) for z in (-1405, -1350, -1595, -1660)]+[int(np.argmin(np.linalg.norm(mid-np.array(q), axis=1))) for q in ((-1150, -48, -1240), (-1270, -40, -1275), (-1370, -5, -1330))]; bundle_ties('grad_tie', mid, 60, 100, pick, 'Cable tie, wide')
    # post with glass-laminate clamp blocks
    S.add('post', strut(1547).transform(frame((PX, FL+23, PZ+58), (0, 1, 0), (1, 0, 0))[:3]), 'zinc', None, 'Cable post, slotted channel', 'carries the heavy cables half way to the wall; '+A)
    S.add('post_foot', plate(rect(200, 200), 10, [(x, y, 6.5) for x in (-75, 75) for y in (-75, 75)], r=10).transform(frame((PX, FL+13, PZ+38), (0, 1, 0), (1, 0, 0))[:3]), 'zinc', None, 'Foot plate of the post', 'bolted to the floor')
    S.add('post_gusset', union([plate([(0, 0), (70, 0), (0, 110)], 6).transform(frame((PX+q*20.5, FL+23, PZ+38+3*q), (0, 0, q), (q, 0, 0))[:3]) for q in (-1, 1)]), 'zinc', None, 'Gussets', 'stiffen the foot')
    for x in (-75, 75):
        for z in (-75, 75): scr('washer_m10', (PX+x, FL+23, PZ+38+z), (0, 1, 0)); scr('anchor_m10', (PX+x, FL+24.6, PZ+38+z), (0, 1, 0))
    rods = union([put(cyl(4.3, -30, 30, n=14), Yf(x, 0, 0)) for x in (-44, 44)]); hl = lambda y: union([cyl(12.6, -30, 30, n=24).translate((16*k, y, 0)) for k in (-1, 1)])
    S.add('clamp_block', box(112, 35.4, 40)-hl(-18)-hl(18)-rods, 'g10', [at(PX, y, PZ-4) for y in (42, 78)], 'Cable clamp block', 'glass laminate, grips the cables; '+A)
    S.add('clamp_block_end', box(112, 18, 40)-hl(-9)-rods, 'g10', [at(PX, 105, PZ-4), at(PX, 15, PZ-4, 0, 0, 180)], 'Outer clamp block', 'closes the clamp')
    S.add('clamp_back', box(170, 130, 12, (PX, 60, PZ+22+3)), 'alu_milled', None, 'Back plate of the clamp', 'joins clamp and post')
    S.add('clamp_foot', box(170, 5, 70, (PX, 3.5, PZ-4+0)) + box(170, 40, 5, (PX, -14, PZ+28.5))-box(170.5, 130.2, 12.2, (PX, 60, PZ+25)), 'zinc', None, 'Angle under the clamp', 'carries the weight'); S.fit('clamp_foot', 'clamp_back')
    for x in (-44, 44): hb((PX+x, 114, PZ-4), (0, 1, 0), 'm8'); P['rod8'].append(frame((PX+x, 0, PZ-4), (0, 1, 0)))
    S.add('clamp_rod', stud(8, -12, 128), 'zinc', P.pop('rod8'), 'Threaded rod M8', 'pulls the blocks together'); S.fit('clamp_rod', 'bolt_m8'); S.fit('clamp_rod', 'clamp_foot'); S.fit('clamp_rod', 'washer_m8')
    [S.fit('grad_cable_%d' % (i+1), b) for i in range(6) for b in ('clamp_block', 'clamp_block_end')]
def coax():
    # radio coax: eight cables from the body coil and the receive chain over the post to the N connectors
    use = [0, 2, 3, 5, 6, 7, 8, 10]; pos = [(0, 0)]+[(14.5*math.cos(math.radians(51.4*k)), 14.5*math.sin(math.radians(51.4*k))) for k in range(7)]; C = []
    for i, n in enumerate(use):
        dx, dy = pos[i]; u, v = NC[n]; e = fp(u, v)
        if i == 0: q = (-316.5, 26., -737.); p = [(-316.5, 26, -745), (-317, 26, -800), (-322, 30, -930), (-410, 90, -1040)]
        elif i == 1: q = (-26., -316.5, -737.); p = [(-26, -316.5, -745), (-26, -317, -800), (-40, -318, -930), (-190, -260, -1060), (-420, -60, -1100)]
        else: x = -174-14*(i-2); y = -math.sqrt(293**2-x*x); q = (x, y, -480.-18*i); p = [q, (x, y, -640), (x-3, y+.4, -735), (x-30, y+16, -860), (x-110, y+90, -1010-8*i), (-440, 45+1.6*dy, -1095-1.6*dx)]
        p += [(-800, 330+dy, -1190-dx), (-1200, 385+dy, -1290-dx), (PX+dx, 330+dy, PZ+60), (PX+dx, 330+dy, PZ-70), (PX+60+dx, 250+dy, PZ-280+dx), (.45*PX+.55*e[0]+5*i, 330+5*i, W+330-6*i), (e[0]+3*(i-4), e[1]-70, W+215), (e[0], e[1]-6, e[2]+110), (e[0], e[1], e[2]+66), (e[0], e[1], e[2]+34)]
        C.append(p); S.fit('coax_%d' % (i+1), 'n_plug'); S.fit('coax_%d' % (i+1), 'coax_end'); S.fit('coax_%d' % (i+1), 'coax_boot')
        P['ce' if i < 2 else 'cw'].append(frame(q, (0, 0, -1)))
    C = relax(C, 5.2)
    for i, c in enumerate(C): S.add('coax_%d' % (i+1), sweep(c[np.linspace(0, len(c)-1, 150).round().astype(int)], circ(5.2, 10)), 'pvc_black' if i % 3 else 'cable_grey', None, 'Coaxial cable %d' % (i+1), 'radio pulse to the body coil or signal from it; 10.3 mm cable')
    C = C[:, np.linspace(0, C.shape[1]-1, 130).round().astype(int)]
    M = [at(*fp(*NC[n])) for n in use]
    S.add('n_plug', union([rev([(8.1, 5), (10.4, 5), (10.4, 20), (8.1, 20)], 24)+union([box(1, 1, 14, (10.3, 0, 12.5)).rotate((0, 0, 20*k)) for k in range(18)]), rev([(0, 15), (8.4, 15), (8.4, 24), (7, 25), (7, 38), (0, 38)], 20)]), 'nickel', M, 'N plug', 'knurled nut and body on the coax'); S.fit('n_plug', 'n_body')
    S.add('coax_boot', rev([(5.2, 36), (7.8, 36), (7.4, 60), (6, 68), (5.2, 68)], 16), 'rubber', M, 'Bend protection', 'keeps the coax from kinking'); S.fit('coax_boot', 'n_plug')
    S.add('coax_end', union([cyl(3.4, 0, 4, n=12), cyl(7.5, 3.6, 16, n=18), ngon(6, 14, 16, 26), cyl(6.4, 26, 40, n=16)]), 'brass', P.pop('ce'), 'Coax coupling at the body coil', 'joins the feed of the body coil to the wall cable'); S.fit('coax_end', 'coax_cable')
    S.add('coax_plug_w', union([box(17, 13, 34, (0, 0, -12), 3), cyl(6.6, 4, 26, n=16)])-box(11, 7, 10, (0, 0, -28)), 'plastic_white', P.pop('cw'), 'Coil plug', 'takes a receive coil; lies in the bore until the table is in'); [S.fit('coax_%d' % (i+1), 'coax_plug_w') for i in range(8)]
    mid = np.mean(C, 0); bundle_ties('coax_tie', mid, 40, 40, [int(np.argmin(abs(mid[:, 2]-z))) for z in (-1130, -1240, -1360, -1430, -1600, -1700, -1790)], 'Cable tie, coax')
    s = clamp(20.5, 30, 4, 14); S.add('coax_clamp', s, 'g10', at(PX, 330, PZ-6-0, 0, 0, 0)@at(0, 0, 0, 0, 0, 0), 'Coax clamp', 'holds the coax bundle on the post'); [S.fit('coax_%d' % (i+1), 'coax_clamp') for i in range(8)]
    S.add('coax_arm', box(80, 6, 90, (PX, 330-27.6, PZ+8)), 'zinc', None, 'Arm under the coax clamp', 'joins clamp and post'); S.fit('coax_arm', 'post')
    # small coax from the other connectors into the duct above
    use = [13, 14, 15, 17, 18, 19, 22, 23, 24]; M = [at(*fp(*NC[n])) for n in use]
    q = cable([(0, 0, 14), (0, 0, 40), (0, 22, 52), (0, 60, 30), (0, 72, 22)], 3, 20, 8); S.add('jumper', q, 'cable_grey', M, 'Thin coax to the duct', 'test and lock signals'); S.fit('jumper', 'duct_h'); S.fit('jumper', 'jumper_plug'); S.fit('jumper', 'n_body')
    S.add('jumper_plug', rev([(8.1, 6), (10.2, 6), (10.2, 18), (5, 22), (5, 32), (0, 32), (0, 14.5), (8.1, 14.5)], 18), 'nickel', M, 'N plug, thin cable', ''); S.fit('jumper_plug', 'n_body')
# ------------------------------------------------------------------ trays, fibres, looms
TY, TZ = 1886., W+215.
def trays():
    U = [(-150, 0), (150, 0), (150, 60), (136, 60), (136, 58.5), (148.5, 58.5), (148.5, 1.5), (-148.5, 1.5), (-148.5, 58.5), (-136, 58.5), (-136, 60), (-150, 60)]
    s = plate(U, 1190)
    s = s-union([box(14, 9, 26, (x+(20 if k % 2 else 0), 0, 26+38*k)) for k in range(31) for x in (-120, -80, -40, 0, 40, 80)])
    s = s-union([box(400, 9, 24, (0, 34, 60+120*k)) for k in range(10)])
    XT = [-3990+1200*k for k in range(4)]
    S.add('tray', s, 'zinc', [frame((x, TY, TZ), (1, 0, 0), (0, 0, -1)) for x in XT], 'Perforated cable tray 300 x 60', 'carries all cables along the wall; '+A)
    S.add('tray_splice', box(160, 34, 2)-union([cyl(3.3, -5, 5, n=12).translate((x, 0, 0)) for x in (-60, -25, 25, 60)]), 'zinc', [at(x+1195, TY+30, TZ+151+q*0) for x in XT[:3] for q in (1,)], 'Splice plate', 'joins two lengths of tray')
    for x in XT[:3]: [scr('screw_m6', (x+1195+q, TY+30, TZ+152)) for q in (-60, -25, 25, 60)]
    BX = [-3900+582*k for k in range(9)]
    S.add('tray_arm', strut(352), 'zinc', [at(x, TY-41, W+8) for x in BX], 'Bracket arm, slotted channel', 'carries the tray; '+A)
    S.add('tray_arm_plate', plate(rect(60, 140), 7, [(0, 52, 5.5), (0, -52, 5.5)], .8, 5), 'zinc', [at(x, TY-20, W) for x in BX], 'Wall plate of the bracket', 'spreads the load on the wall')
    S.add('tray_arm_cap', box(43, 43, 4, (0, 20.5, 354))+box(37, 30, 12, (0, 19.5, 347)), 'plastic_black', [at(x, TY-41, W+8) for x in BX], 'End cap', 'covers the sharp end'); S.fit('tray_arm_cap', 'tray_arm')
    for x in BX: hb((x, TY+32, W+7.8), k='m10'); hb((x, TY-72, W+7.8), k='m10'); [scr('screw_m6', (x, TY+1.5, TZ+z), (0, 1, 0)) for z in (-95, 95)]
    # cables lying in the tray
    k = 0
    for i in range(15):
        r = (3.2, 4.5, 6.5, 5.2, 8)[i % 5]; z = TZ-126+17.5*i; x0, x1 = (-3970, 780) if i % 3 else (-3970+90*i, 640); y = TY+1.5+r
        xs = np.linspace(x0, x1, 15); p = [(x, y+(.6 if j % 2 else .1), z+R.uniform(-4, 4)) for j, x in enumerate(xs)]
        S.add('tray_cable_%02d' % (i+1), cable(p, r, 110, 9), ('pvc_black', 'cable_grey', 'pvc_black', 'plastic_white', 'pvc_blue', 'pvc_red', 'cable_grey')[i % 7], None, 'Cable in the tray %d' % (i+1), 'supply, control and monitor wires')
        for j in range(15): 
            if i != j: S.fit('tray_cable_%02d' % (i+1), 'tray_cable_%02d' % (j+1))
        S.fit('tray_cable_%02d' % (i+1), 'tray')
    # upright ladder from the panel to the tray
    lx = FP[0]+50; 
    for i in range(9):
        r = (4, 5.5, 3.2)[i % 3]; x = lx-22+5.5*i; z = Z0+20+7*(i % 3); S.add('riser_%d' % (i+1), cable([(x, FP[1]+930-30*i, z), (x, FP[1]+1010, z), (x+2*(i-4), 1640, W+38+6*(i % 3)), (x+3*(i-4), 1800, W+42+6*(i % 3)), (x+3*(i-4), 1908+5*(i % 3), W+76), (x+14*(i-4)+60, TY+16+4*(i % 3), TZ-100+22*i)], r, 60, 9), ('cable_grey', 'pvc_black', 'pvc_blue')[i % 3], None, 'Riser %d' % (i+1), 'from the filter panel up to the tray')
        for b in ['duct_v', 'tray', 'riser_clamp']+['tray_cable_%02d' % (j+1) for j in range(15)]+['riser_%d' % (j+1) for j in range(9) if j != i]: S.fit('riser_%d' % (i+1), b)
    S.add('riser_clamp', union([box(130, 18, 5, (lx, y, W+26)) for y in (1560, 1700)])+union([box(16, 18, 26, (lx+q, y, W+13)) for y in (1560, 1700) for q in (-57, 57)]), 'zinc', None, 'Cable rail', 'the risers are tied to it; '+A)
    for i in range(6):                                                                              # glass fibres in orange and yellow
        k = (0, 1, 3, 4, 6, 7)[i]; x, y, z = (BPX-36+24*(k//2), FP[1]+930+(-13 if k % 2 == 0 else 13), Z0+70); q = i-2.5
        S.add('fibre_%d' % (i+1), cable([(x, y, z-50), (x, y, z), (x, y+22+2*i, z+42+4*i), (x-6, y+100, z+22), (-1290+7*q, 1620, W+40), (-1290+7*q, 1800, W+46), (-1300+9*q, 1925, W+82), (-1330+30*q, 1936, TZ-60), (-1500, 1922+2*i, TZ+10*q), (-2300, 1919, TZ+30+12*q), (-3100, 1917, TZ+24+12*q), (-3900, 1917, TZ+20+12*q)], 1.8, 130, 8), 'paint_yellow' if i % 3 == 0 else 'fibre_orange' if 'fibre_orange' in L.MATS else 'pvc_red', None, 'Glass fibre %d' % (i+1), 'optical data and trigger lines')
        for b in ['tray', 'fibre_clip', 'fibre_tube']+['tray_cable_%02d' % (j+1) for j in range(15)]: S.fit('fibre_%d' % (i+1), b)
    S.add('fibre_clip', box(60, 12, 12, (0, 0, 40))+union([box(8, 12, 40, (q, 0, 20)) for q in (-26, 26)]), 'plastic_white', [at(-1290, y, W) for y in (1640, 1770)], 'Fibre clip', 'keeps the bend wide')
    # sensor loom from the tray end hanging to the magnet
    a = [(-1150, 1922, TZ), (-1150, 1925, W+420), (-1149, 1840, W+560), (-1110, 1450, -1540), (-1010, 1300, -1230), (-890, 1275, -990), (-765, 1318, -845)]; C = []
    for i in range(6):
        ox, oy = 9*math.cos(i*1.05)*(i > 0), 9*math.sin(i*1.05)*(i > 0); f = [1, 1, 1.4, 1.3, 1.1, 1, 1]; e = (MBO@np.array([-MB[2]/2-4, 35-14*i, 30, 1]))[:3]; g = e+np.array([-45, -8, 0]); e = e+np.array([8, 1.4, 0])
        p = [(-1150-40+16*i, 1896+6*(i % 2), TZ-90+30*i)]+[(x+ox*q, y+(oy if j > 1 else abs(oy)*.8), z+oy*(j > 1)*.7) for j, ((x, y, z), q) in enumerate(zip(a[1:6], f))]+[g, e]
        S.add('loom_%d' % (i+1), cable(p, (4.2, 3.4, 3, 4.2, 3, 3.4)[i], 110, 8), ('cable_grey', 'pvc_black', 'pvc_blue', 'cable_grey', 'pvc_green', 'pvc_black')[i], None, 'Sensor cable %d' % (i+1), 'temperature, helium level and coil monitor lines'); C.append(spline(p, 110)); P['sc'].append(MBO@frame((-MB[2]/2-3.8, 35-14*i, 30), (-1, 0, 0)))
        for q in ['tray', 'loom_plug', 'loom_edge']+['tray_cable_%02d' % (j+1) for j in range(15)]+['loom_%d' % (j+1) for j in range(6)]: S.fit('loom_%d' % (i+1), q)
    S.add('loom_plug', union([ngon(6, 13, 4, 9), cyl(6, 0, 16, n=16), ngon(8, 12.4, 16, 24)]), 'nickel', P.pop('sc'), 'Cable gland M12', 'lets a sensor cable into the box')
    x, y, w = MB; o = MBO                                                                             # on the channel that carries the quench pipes, faces the wall
    S.add('monitor_box', box(w, 110, 56, (0, 0, 28), 6)-box(w-8, 102, 52, (0, 0, 30), 3), 'paint_grey', o, 'Magnet monitor box', 'gathers temperature, level and pressure sensors; '+A)
    S.add('monitor_lid', plate(rect(w, 110), 3, [(q*(w/2-8), r*47, 2.4) for q in (-1, 1) for r in (-1, 1)], 56, 6), 'alu_sheet', o, 'Lid', 'closes the box')
    for q in (-1, 1):
        for r in (-1, 1): P['screw_m4'].append(o@at(q*(w/2-8), r*47, 59))
    S.fit('screw_m4', 'monitor_box'); label('label_monitor', 90, 40, [('MAGNET', 9, 6), ('MONITOR', 9, -13)], o@at(0, 0, 59))
    mid = np.mean(C, 0); bundle_ties('loom_tie', mid, 26, 26, [int(np.argmin(abs(mid[:, 1]-y))) for y in ()]+[int(np.argmin(np.linalg.norm(mid-np.array(q), axis=1))) for q in ((-1140, 1760, -1700), (-1125, 1600, -1630), (-1110, 1450, -1540), (-1060, 1360, -1370), (-1010, 1300, -1230), (-950, 1280, -1110), (-890, 1275, -990))], 'Cable tie, loom')
    S.add('loom_edge', box(130, 5, 30, (-1150, TY+63, TZ+150))+box(130, 60, 4, (-1150, TY+34, TZ+155)), 'plastic_black', None, 'Edge guard', 'protects cables that leave the tray'); S.fit('loom_edge', 'tray')
BPX = FP[0]+150; MB = (-553.7, 1379.3, 150.); MBO = at(MB[0], MB[1], -765.8, rz=10)@at(rx=180)
# ------------------------------------------------------------------ water hoses of the gradient coil, from the floor duct
def gradhoses():
    for i, (g, t) in enumerate((((-90.4, -408.9), 'supply'), ((-78.6, -342.0), 'return'))):
        x = -95+(-32 if i == 0 else 32)
        p = [(*g, -882.), (*g, -925.), (g[0]-4, g[1]-70, -985-26*i), (g[0]-6, -780, -1005-30*i), (x, -985, -1075-10*i), (x, FL+30, -1190), (x+5, FL+24, -1500), (x, FL+23, -1750), (x, FL+23, -1950)]
        S.add('main_hose_%s_2' % t, cable(p, 12, 110, 14), 'cable_grey', None, 'Main hose of the gradient coil, '+t, 'from the floor duct to the coil'); S.fit('main_hose_%s_2' % t, 'hose_joint'); P['hj'].append(at(*g, -875.6, rx=180))
    S.add('hose_joint', rev([(7, 0), (11, 0), (11, 6), (14.5, 6), (15, 7), (15, 9.5), (13.6, 10), (13.6, 15), (14.4, 16), (14.4, 21), (13.6, 22), (13.6, 32), (13, 34), (12.05, 34), (12.05, 6.5), (7, 6.5)], 28), 'brass', P.pop('hj'), 'Hose coupling', 'pressed on both hose ends'); S.fit('hose_joint', 'main_hose_supply'); S.fit('hose_joint', 'main_hose_return')
# ------------------------------------------------------------------ quench pipes
def quench():
    ro = L.QUENCH['ro']; Y = QX[0][1]; paths = []
    p1 = L.QUENCH['n1'][-1]; p2 = np.array(L.QUENCH['n2'][-1]); d2 = np.array(pol(1, 110)); k = (Y-152*1.0-p2[1])/d2[1]
    paths.append([np.array(p1, float), np.array([0, Y, -1050.]), np.array([0, Y, W-90])]); c2 = p2+d2*((Y-p2[1])/d2[1]); paths.append([p2, c2, np.array([c2[0], c2[1], W-90])])
    fl = flange(ro, 122.5, 16, 12, 212, 12.5)
    for n, path in enumerate(paths):
        t = 'ab'[n]; o, c, e = path; d = (c-o)/np.linalg.norm(c-o); zf = -1330.; x, y = c[0], c[1]
        S.add('q_elbow_'+t, pipe([o+d*4, c, (x, y, zf+17)], ro, ro-2.5, 152, 48), 'steel_rolled', None, 'Quench elbow '+t.upper(), 'turns the escaping helium gas towards the wall; DN150')
        F = frame(o, d, (0, 0, 1)); P['qf'] += [F@at(0, 0, 2.5), F@at(0, 0, -18.5)]; P['qg'].append(F@at(0, 0, -2.5)); P['qf'] += [at(x, y, zf+1.5), at(x, y, zf-19.5)]; P['qg'].append(at(x, y, zf-3.5+.0))
        for M, up, dn in ((F, 18.5, -18.5), (at(x, y, zf), 17.5, -19.5)):
            for a in range(12):
                q = M@at(*pol(106, 30*a)); hb((q@at(0, 0, up))[:3, 3], q[:3, 2], 'm12', nut=up-dn)
        # straight spools, dielectric break
        z1, z2 = -1640., -1760.
        S.add('q_spool1_'+t, cyl(ro, z1-10, zf-3.6, ro-2.5, 48).translate((x, y, 0)), 'steel_rolled', None, 'Quench spool 1 '+t.upper(), 'straight length; DN150')
        S.add('q_spool2_'+t, cyl(ro, W-90, z2+10, ro-2.5, 48).translate((x, y, 0)), 'steel_rolled', None, 'Quench spool 2 '+t.upper(), 'passes the wall and goes on outdoors; DN150')
        S.add('q_break_'+t, rev([(ro+.2, -95), (ro+6, -95), (ro+6, -30), (ro+12, -24), (ro+12, 24), (ro+6, 30), (ro+6, 95), (ro+.2, 95), (ro+.2, 48), (ro-2.5, 48), (ro-2.5, -48), (ro+.2, -48)], 60).translate((x, y, (z1+z2)/2)), 'rubber', None, 'Dielectric break '+t.upper(), 'keeps the room shield and the magnet apart electrically')
        for z in (z1+25, z1+5, z2-25, z2-5): P['qb'].append(at(x, y, z, 0, 0, 70+15*n))
        # lagging with white jacket and bands
        for s, za, zb in ((1, z1+45, zf-55), (2, W+45, z2-45)):
            S.add('q_foam%d_%s' % (s, t), cyl(114, za, zb, ro+.2, 60).translate((x, y, 0)), 'foam', None, 'Lagging, closed-cell foam', 'stops air from freezing on the pipe; 38 mm')
            S.add('q_jacket%d_%s' % (s, t), (cyl(115.4, za+9, zb-9, 114.1, 72)+box(30, 1.4, zb-za-18, (0, 115.6, (za+zb)/2))).rotate((0, 0, 60)).translate((x, y, 0)), 'paint_white', None, 'Jacket of the lagging', 'protects the foam, lap joint at the side')
            for z in np.linspace(za+30, zb-30, 3 if s == 1 else 4): P['qband'].append(at(x, y, z, 0, 0, 50))
        # elbow lagging
        q = smooth_path([o+d*44, c, (x, y, zf+62)], 152); S.add('q_foam_elbow_'+t, sweep(q, circ(112, 40))-sweep(q if False else np.vstack([q[0]+(q[0]-q[1])*.5, q, q[-1]+(q[-1]-q[-2])*.5]), circ(ro+.3, 48)), 'foam', None, 'Lagging of the elbow', 'black foam, cut in segments')
        # sleeve through the wall
        P['qs'].append(at(x, y, W)); 
        for a in range(12): hb((x+138*math.cos(math.radians(30*a+15)), y+138*math.sin(math.radians(30*a+15)), W+8), k='m8')
        # hangers
        for z in (-1452., -2050.): P['qh'].append(at(x, y, z)); P['rod12'].append(frame((x, y+122, z), (0, 1, 0)))
        label('label_quench_'+t, 170, 40, [('HELIUM GAS  >', 13, -6)], at(x, y, -1530 if n else -1540)@at(rz=-28 if n else -150)@frame((0, 0, 0), (0, 1, 0), (0, 0, -1 if n else 1))@at(0, 0, 118.2) if False else frame(np.array([x, y, -1950.])+np.array(pol(116.2, -50 if n == 0 else 200)), pol(1, -50 if n == 0 else 200), (0, 0, 1)), mat='paint_yellow')
    S.add('q_flange', fl, 'steel_turned', P.pop('qf'), 'Flange DN150', 'joins two lengths of the quench pipe'); S.add('q_gasket', ring(ro-2, 98, 0, 5, 60), 'rubber', P.pop('qg'), 'Flange gasket', 'seals'); 
    for t in 'ab':
        for q in ('q_elbow_', 'q_spool1_'): S.fit('q_flange', q+t); S.fit('q_gasket', q+t)
        S.fit('q_band_clamp', 'q_break_'+t); [S.fit('q_hanger', 'q_%s_%s' % (q, t)) for q in ('jacket1', 'jacket2', 'foam1', 'foam2')]
    S.add('q_band_clamp', ring(ro+6, ro+7.2, -6, 6, 60)+box(26, 12, 13, (0, ro+13, 0))+put(cyl(4, -18, 18, n=12), frame((3, ro+14, 0), (1, 0, 0))), 'steel_rolled', P.pop('qb'), 'Worm drive band', 'clamps the rubber sleeve on the pipe')
    S.add('q_jacket_band', ring(115.5, 116.3, -6, 6, 72)+box(20, 3, 13, (0, 117, 0)), 'steel_rolled', P.pop('qband'), 'Jacket band', 'steel strap round the jacket')
    [S.fit('q_jacket_band', 'q_jacket%d_%s' % (s, t)) for s in (1, 2) for t in 'ab']
    S.add('q_sleeve', union([ring(ro+1, 100, -120, 36, 60)-ring(ro-1, 97, -130, -2, 60)-ring(ro+1, 97, 10, 40, 60), flange(99, 158, 8, 12, 276, 9, 0, 15)]), 'brass', P.pop('qs'), 'Waveguide sleeve with flange', 'long metal tube round the pipe: gas goes out, radio waves do not come in; '+A)
    h = ring(116.4, 119.4, -18, 18, 72)+box(44, 5, 36, (0, 121.5, 0))+union([box(9, 34, 36, (q*122, 0, 0)) for q in (-1, 1)]); S.add('q_hanger', h-cyl(6.3, -30, 30).rotate((90, 0, 0)).translate((0, 121, 0)), 'zinc', P.pop('qh'), 'Pipe hanger, two halves', 'hangs the quench pipe from the ceiling frame; '+A)
    R12 = P.pop('rod12'); S.add('q_rod', stud(12, 0, 2301-(Y+122)+38), 'zinc', R12, 'Threaded rod M12', 'height is set with the nuts'); S.fit('q_rod', 'q_hanger'); S.fit('q_rod', 'ceiling_strut'); S.fit('q_rod', 'nut_m12'); S.fit('q_rod', 'washer_m12')
    for M in R12:
        x, y, z = M[:3, 3]; P['nut_m12'].append(frame((x, y+2.2, z), (0, 1, 0))); yy = 2300
        P['washer_m12'].append(frame((x, yy, z), (0, -1, 0))); P['nut_m12'].append(frame((x, yy-2, z), (0, -1, 0)))
    # ceiling frame of the room, cut off in front
    S.add('ceiling_strut', strut(1700).transform(frame((-1500, 2300, 0), (1, 0, 0), (0, 0, -1))[:3]), 'zinc', [at(0, 0, z) for z in (-1452., -2050.)], 'Slotted channel under the ceiling', 'carries the quench pipes; '+A)
    S.add('ceiling_beam', box(60, 60, 1105, (0, 2371, W+577.6))-box(52, 52, 1140, (0, 2371, W+577.6)), 'alu_milled', [at(x) for x in (-1480, -380, 180)], 'Ceiling beam of the room', 'fixed to the top rail of the wall; '+A)
    S.fit('ceiling_beam', 'wall_top_rail')
# ------------------------------------------------------------------ helium lines and compressor
CX, CZ = 1900., -1940.; CW, CH, CD = 760., 900., 520.; CB = FL+110.                                 # compressor cabinet
HEL = [((256.8, 1939.1, -1100.), (0, 0, -1)), ((205., 1957.1, -1100.), (0, 0, -1))]                        # where the hoses of the cold head end, and their direction 
def helium_lines():
    star = [((15+.8*(k % 2))*math.cos(k*math.pi/18), (15+.8*(k % 2))*math.sin(k*math.pi/18)) for k in range(36)]; tops = []
    for i, (p, d) in enumerate(HEL):
        p, d = np.array(p), np.array(d, float); x = CX-60+120*i; t = ('supply', 'return')[i]
        q = [p+d*62, p+d*130, (p[0]+40, 1905+12*i, -1500), (430+20*i, 1790+30*i, -1850), (800, 1700+38*i, W+140), (1300+40*i, 1692+40*i, W+105), (x-150, 1640+40*i, W+88), (x, 1450+30*i, W+62), (x, 1000, W+60), (x, 700, W+60), (x, 330, W+72), (x, 130, CZ-CD/2+90), (x, CB+CH+78, CZ-CD/2+90)]
        c = spline(q, 260); S.add('he_flex_'+t, sweep(c, star, twist=1500), 'braided_hose', None, 'Helium flex line, '+t, 'steel-braided corrugated hose, 20 bar helium between compressor and cold head; about 32 mm')
        S.add('he_band_'+t, union([ring(15.9, 17.2, -13, 13, 32).transform(frame(c[j], c[j+1]-c[j-1])[:3]) for j in (14, 120, 244)]), 'paint_yellow' if i == 0 else 'pvc_green', None, 'Colour band, '+t, 'yellow is supply, green is return')
        tops.append((x, CB+CH+78., CZ-CD/2+90)); P['hc'] += [at(x, y, W+60)@frame((0, 0, 0), (0, 1, 0), (-1, 0, 0)) for y in (1300, 1000, 700)]; P['hu0'].append(frame(p+d*32.3, d))
        S.fit('he_flex_'+t, 'he_clamp'); S.fit('he_flex_'+t, 'he_union')
    S.add('he_union', union([ngon(6, 46, 0, 26), ngon(6, 41, 30, 52), ngon(6, 32, -26, 0), cyl(15.2, -40, 74, n=30), cyl(23, 52, 62, n=30)]), 'nickel', [frame((x, y-38, z), (0, 1, 0)) for x, y, z in tops], 'Self-sealing helium coupling', 'three spanner sizes: 32, 41, 46 mm; stays tight when opened')
    S.add('he_start', union([ngon(6, 41, 0, 12), cyl(17, 12, 60, n=30)]+[ring(16.5, 18, 20+9*k, 25+9*k, 30) for k in range(4)]), 'nickel', P.pop('hu0'), 'Coupling half of the wall line', 'screwed to the hose of the cold head'); [S.fit('he_start', q) for q in ('he_flex_supply', 'he_flex_return', 'hose_nut_end')]
    S.add('he_clamp', clamp(16.2, 26, 4, 16), 'zinc', P.pop('hc'), 'Hose clamp', 'holds the flex line on the wall rail'); S.fit('he_clamp', 'he_rail')
    S.add('he_rail', strut(360).transform(frame((0, 0, 0), (1, 0, 0), (0, 1, 0))[:3]), 'zinc', [at(CX-180, y, W-1) for y in (1300, 1000, 700)], 'Wall rail for the flex lines', 'slotted channel; '+A)
    S.add('he_rail_foot', box(6, 70, 41, (0, 0, 20.5)), 'zinc', [at(CX+q*160, y, W) for q in (-1, 1) for y in (1300, 1000, 700)], 'Rail foot', 'spacer to the wall')
def compressor():
    x0, x1, z0, z1, y1 = CX-CW/2, CX+CW/2, CZ-CD/2, CZ+CD/2, CB+CH; o = at(CX, CB, CZ)
    S.add('comp_frame', union([box(36, CH, 36, (a, CH/2, b)) for a in (-CW/2+20, CW/2-20) for b in (-CD/2+20, CD/2-20)]+[box(CW-4, 36, 36, (0, y, b)) for y in (18, CH-18) for b in (-CD/2+20, CD/2-20)]+[box(36, 36, CD-4, (a, y, 0)) for y in (18, CH-18) for a in (-CW/2+20, CW/2-20)]), 'paint_dark', o, 'Cabinet frame', 'square tube 36 mm; '+A)
    S.add('comp_floor', box(CW-10, 5, CD-10, (0, 38.5, 0))-union([box(36.4, 90, 36.4, (a, 38, b)) for a in (-CW/2+20, CW/2-20) for b in (-CD/2+20, CD/2-20)]), 'zinc', o, 'Cabinet floor', 'carries the capsule'); S.fit('comp_floor', 'comp_frame')
    def louvre(w, h, n):
        s = plate(rect(w, h), 2, [(a*(w/2-12), b*(h/2-12), 3.3) for a in (-1, 1) for b in (-1, 1)], r=8); L_, H_ = [], []
        for k in range(n):
            y = -h/2+70+k*(h-140)/(n-1)
            for a in (-1, 1):
                H_.append(box(w/2-60, 17, 9, (a*w/4, y, 1))); L_.append(plate([(0, 0), (10, -14), (11.2, -13), (1.4, 1.6), (0, 1.6)], w/2-60).transform(frame((a*w/4-(w/2-60)/2, y+9, 1), (1, 0, 0), (0, 0, 1))[:3]))
        return s-union(H_)+union(L_)
    side = louvre(CD-8, CH-8, 16); S.add('comp_side', side, 'paint_grey', [frame((CX+q*CW/2, CB+CH/2, CZ), (q, 0, 0), (0, 0, -q)) for q in (-1, 1)], 'Side panel with louvres', 'lets the heat of the capsule out')
    fr_ = louvre(CW-8, 590, 11); S.add('comp_front', fr_, 'paint_grey', at(CX, CB+299, z1), 'Front panel with louvres', 'taken off for service')
    S.add('comp_front_top', plate(rect(CW-8, 290), 2, [(-240, 30, 33), (-140, 30, 33), (-30, 40, 0.1), (190, 20, 27)][:2]+[(a*(CW/2-16), b*133, 3.3) for a in (-1, 1) for b in (-1, 1)]), 'paint_white', at(CX, CB+CH-151, z1), 'Control panel', 'gauges, hour counter and switches')
    for q in (-1, 1):
        for a in (-1, 1):
            for b in (-1, 1): scr('screw_m6', (CX+q*(CW/2+2), CB+CH/2+b*(CH/2-16), CZ+a*(CD/2-16)), (q, 0, 0))
    for a in (-1, 1):
        for y in (CB+16, CB+582, CB+CH-284, CB+CH-18): scr('screw_m6', (CX+a*(CW/2-16), y, z1+2))
    S.add('comp_back', plate(rect(CW-8, CH-8), 2, [(120*k-240, 0, 40) for k in range(5)]), 'paint_grey', at(CX, CB+CH/2, z0-2), 'Back panel', 'closes the cabinet')
    S.add('comp_top', box(CW, 3, CD, (0, CH+1.5, 0))-union([put(cyl(18, -20, 20, n=30), Yf(q, CH, -CD/2+90)) for q in (-60, 60)])-union([box(90, 20, 4, (160+a, CH, 40+14*k)) for k in range(12) for a in (-60, 60)]), 'paint_grey', o, 'Cabinet top', 'carries the helium couplings'); S.fit('he_union', 'comp_top')
    # inside: capsule, oil separator, adsorber, pipework, heat exchanger: seen through the louvres
    S.add('comp_capsule', put(rev([(0, 0), (120, 0), (132, 14), (132, 150), (136, 150), (136, 162), (132, 162), (132, 400), (100, 440), (40, 455), (0, 455)], 60), Yf(CX-150, CB+60, CZ+60)), 'paint_dark', None, 'Scroll compressor capsule', 'pumps the helium; '+A)
    S.add('comp_feet', union([box(300, 6, 40, (0, 0, a)) for a in (-100, 100)]+[put(cyl(16, 3, 16, n=20), Yf(b, 0, a)) for a in (-100, 100) for b in (-125, 125)]), 'rubber', at(CX-150, CB+44, CZ+60), 'Rubber feet', 'keep the shaking off the cabinet')
    S.add('comp_separator', put(rev([(0, 0), (62, 0), (70, 10), (70, 480), (50, 505), (0, 510)], 40), Yf(CX+120, CB+41, CZ+130)), 'steel_rolled', None, 'Oil separator', 'takes the oil out of the helium')
    S.add('comp_adsorber', put(rev([(0, 0), (52, 0), (58, 8), (58, 560), (40, 580), (0, 585)], 40), Yf(CX+280, CB+41, CZ+150)), 'paint_blue', None, 'Oil adsorber', 'charcoal, last trace of oil; changed every few years')
    S.add('comp_pipes', union([pipe([(CX-150, CB+500, CZ+60), (CX-150, CB+640, CZ+60), (CX+120, CB+640, CZ+130), (CX+120, CB+540, CZ+130)], 9, 0, 35, 14), pipe([(CX+60, CB+560, CZ+130) if False else (CX+120, CB+530, CZ+110), (CX+120, CB+700, CZ+110), (CX+280, CB+700, CZ+150), (CX+280, CB+610, CZ+150)], 9, 0, 35, 14)]), 'copper_bar', None, 'Hot gas pipes', 'copper tube 18 mm'); [S.fit('comp_pipes', q) for q in ('comp_capsule', 'comp_separator', 'comp_adsorber')]
    S.add('comp_exchanger', union([box(300, 3, 100, (0, 14*k, 0)) for k in range(14)]+[box(6, 200, 110, (q, 91, 0)) for q in (-147, 147)]+[put(cyl(8, -160, 160, n=14), Xf(0, 21+28*k, z)) for k in range(6) for z in (-28, 28)]), 'copper_bar', at(CX-100, CB+44, CZ-170), 'Heat exchanger', 'cooling water takes the heat away')
    # wheels
    cz = [at(CX+a*(CW/2-60), CB, CZ+b*(CD/2-60), 0, R.uniform(0, 360)) for a in (-1, 1) for b in (-1, 1)]
    S.add('caster_plate', box(84, 5, 84, (0, -2.5, 0))+put(cyl(26, 5, 20, n=30), frame((0, 0, 0), (0, -1, 0))), 'zinc', cz, 'Caster head', 'ball bearing, turns')
    S.add('caster_fork', union([box(5, 74, 40, (q*20, -56, 14)) for q in (-1, 1)]+[box(45, 5, 44, (0, -22, 6))])-put(cyl(5, -40, 40, n=16), Xf(0, -70, 22)), 'zinc', cz, 'Caster fork', 'holds the wheel'); S.fit('caster_fork', 'caster_plate')
    S.add('caster_wheel', put(rev([(5, -15), (30, -15), (36, -13), (40, -8), (40, 8), (36, 13), (30, 15), (5, 15)], 40), Xf(0, -70, 22)), 'rubber', cz, 'Wheel 80 mm', 'lets the unit roll out for service')
    S.add('caster_axle', put(cyl(5, -28, 28, n=14)+ngon(6, 16, 22.6, 29)+ngon(6, 16, -29, -22.6), Xf(0, -70, 22)), 'bolt', cz, 'Axle bolt', 'M10'); S.fit('caster_axle', 'caster_fork'); S.fit('caster_axle', 'caster_wheel')
    # control panel
    for x in (-240, -140): gauge(CX+x, CB+CH-151+30, z1+12)
    S.add('comp_hours', box(64, 34, 14, (0, 0, 6), 3), 'plastic_black', at(CX-30, CB+CH-111, z1+2), 'Hour counter', 'running time of the capsule'); label('comp_hours_dial', 48, 18, [('018462', 9, -4.5)], at(CX-30, CB+CH-111, z1+15), mat='screen', ink='plastic_white', frame_=False, name='Hour counter display')
    S.add('comp_switch', rev([(0, 0), (30, 0), (30, 5), (22, 8), (22, 24), (20, 26), (0, 26)], 36)+box(9, 40, 14, (0, 0, 30), 2), 'paint_red', at(CX+190, CB+CH-131, z1+2, 0, 0, 40), 'Main switch', 'turn to switch off, can be locked')
    S.add('comp_switch_plate', box(80, 80, 1.6, (0, 0, .8), 5), 'paint_yellow', at(CX+190, CB+CH-131, z1+2), 'Yellow field of the main switch', ''); S.fit('comp_switch', 'comp_switch_plate')
    S.add('comp_lamp', rev([(0, 0), (12, 0), (12, 4), (9, 5), (9, 11), (6, 14), (0, 15)], 24), 'led_green', [at(CX+60, CB+CH-111, z1+2), at(CX+95, CB+CH-111, z1+2)], 'Running lamp', 'green: helium pressure in order')
    label('comp_label', 260, 40, [('HELIUM COMPRESSOR', 15, -7)], at(CX-120, CB+CH-240, z1+2)); label('comp_warn', 120, 60, [('20 BAR HELIUM', 9, 8), ('HOT SURFACE', 9, -15)], at(CX+190, CB+CH-240, z1+2), mat='paint_yellow')
    S.add('comp_handle', pipe([(-60, 0, 0), (-60, 0, 38), (60, 0, 38), (60, 0, 0)], 6, 0, 16, 14), 'steel_turned', [at(CX, CB+545, z1+2), frame((CX-CW/2-2, CB+780, CZ), (-1, 0, 0), (0, 0, 1)), frame((CX+CW/2+2, CB+780, CZ), (1, 0, 0), (0, 0, 1))], 'Handle', 'for pulling the unit and the panel')
    # its water: two hoses to wall valves
    for i in range(2):
        x = CX-240+120*i; S.add('comp_hose_%d' % (i+1), cable([(x, 260, W+72), (x, 200, W+72), (x-6, 60, W+86), (x-4, CB+640, W+60), (x, CB+CH/2+40, W+90), (x, CB+CH/2, z0-46), (x, CB+CH/2, z0-10)], 11, 60, 12), 'cable_grey', None, 'Compressor water hose %d' % (i+1), 'cooling water to the heat exchanger')
        P['cwv'].append(DN(x, 320, W+72)); P['cwp'].append(at(x, 340, W)); P['cwt'].append(at(x, CB+CH/2, z0-2, rx=180))
        S.fit('comp_hose_%d' % (i+1), 'comp_water_tail'); S.fit('comp_hose_%d' % (i+1), 'comp_valve')
    S.add('comp_valve', union([ngon(6, 30, 0, 16), ngon(6, 30, 44, 60), rev([(0, 14), (13, 14), (19, 22), (20, 30), (19, 38), (13, 46), (0, 46)], 28), cyl(8, 0, 36, n=16).rotate((-90, 0, 0)).translate((0, 0, 30)), box(14, 4, 80, (0, 35, 0))]), 'brass', P.pop('cwv'), 'Valve for the compressor water', 'shuts the water before the unit rolls out')
    S.add('comp_wall_pipe', pipe([(0, 0, -39), (0, 0, 72), (0, -20, 72)], 11, 8.5, 18, 20)+ring(10, 34, 0, 5, 30), 'copper_bar', P.pop('cwp'), 'Wall pipe with collar', 'water from the building')
    S.add('comp_water_tail', cyl(16, -4, 0, n=24)+ngon(6, 30, 0, 12)+cyl(13.5, 12, 34, n=20), 'brass', P.pop('cwt'), 'Water connection', 'on the back of the unit')
# ------------------------------------------------------------------ small units on the wall
def units():
    # power distribution with open door and rows of breakers
    x, y, w, h, d = -1900., -270., 480., 760., 160.; o = at(x, y, W+1.5)
    S.add('pdu_box', box(w, h, d, (0, 0, d/2), 5)-box(w-6, h-6, d, (0, 0, d/2+2), 3), 'paint_grey', o, 'Power distribution box', 'sheet steel 1.5 to 2 mm; '+A)
    S.add('pdu_rail', union([box(w-30, 35, 1.5, (0, 0, 60)), box(w-30, 5, 7, (0, 15, 57)), box(w-30, 5, 7, (0, -15, 57))]+[box(20, 30, 58, (q, 0, 30)) for q in (-170, 170)]), 'zinc', [o@at(0, 230-150*k) for k in range(4)], 'DIN rail', '35 mm rail for the breakers'); S.fit('pdu_rail', 'breaker')
    br = box(17.4, 84, 44, (0, 0, 83), 1)+box(17.4, 45, 18, (0, 0, 112), 1); BK = [o@at(-168+17.8*i, 230-150*k, 0) for k in range(3) for i in range(20) if not (k == 2 and i > 14)]
    S.add('breaker', br-cyl(4, 60, 200, n=12).translate((0, 35, 0))-cyl(4, 60, 200, n=12).translate((0, -35, 0)), 'plastic_white', BK, 'Circuit breaker, 18 mm', 'one for each supply'); on = [m for i, m in enumerate(BK) if i not in (7, 21, 38, 50)]; off = [m for i, m in enumerate(BK) if i in (7, 21, 38, 50)]
    S.add('breaker_lever', box(9, 16, 12, (0, 6, 126), 1.5), 'plastic_black', on, 'Breaker lever, on', 'up is on'); S.add('breaker_lever_off', box(9, 16, 12, (0, -6, 126), 1.5), 'paint_red', off, 'Breaker lever, off', 'down is off')
    S.add('breaker_screw', cyl(3.6, 98, 104, n=12)-box(8, 1.2, 4, (0, 0, 104)), 'zinc', [m@at(0, q) for m in BK for q in (-35, 35)], 'Terminal screw', 'clamps the wire'); S.fit('breaker_screw', 'breaker')
    q = cable([(0, 35, 90), (0, 48, 92), (0, 62, 80), (0, 74, 56), (0, 78, 40)], 2, 14, 7)
    for k, mt in enumerate(('pvc_black', 'pvc_blue', 'pvc_red')): S.add('pdu_wire_%d' % (k+1), q, mt, [m for i, m in enumerate(BK) if i % 3 == k], 'Wire to a breaker', 'comes out of the wiring duct'); S.fit('pdu_wire_%d' % (k+1), 'breaker'); S.fit('pdu_wire_%d' % (k+1), 'pdu_duct')
    s = box(w-40, 28, 50, (0, 0, 27))-box(w, 24, 50, (0, 0, 29))-union([box(6, 60, 30, (a, 0, 40)) for a in np.arange(-w/2+30, w/2-26, 12)]); S.add('pdu_duct', s, 'plastic_white', [o@at(0, 230-150*k+78) for k in range(4)], 'Wiring duct', 'between the rows')
    S.add('pdu_terminal', box(7.4, 46, 38, (0, 0, 80), 1)-cyl(2, 60, 200, n=10).translate((0, 14, 0))-cyl(2, 60, 200, n=10).translate((0, -14, 0)), 'cable_grey', [o@at(-166+7.8*i, -220) for i in range(40)], 'Terminal block', 'spring terminals for outgoing cables'); S.fit('pdu_terminal', 'pdu_rail')
    hx, a = x-w/2, 108; D = at(hx, y, W+d)@at(ry=-a)
    S.add('pdu_door', box(w, h, 18, (w/2, 0, 9), 4)-box(w-6, h-6, 18, (w/2, 0, 7.4), 3), 'paint_grey', D, 'Door, open', 'normally locked'); S.add('pdu_hinge', cyl(5, -25, 25, n=16).rotate((90, 0, 0)), 'zinc', [at(hx-4, y+q, W+d+1) for q in (-280, 280)], 'Hinge', ''); [S.fit('pdu_hinge', b) for b in ('pdu_door', 'pdu_box')]
    label('pdu_plan', 300, 400, [('CIRCUIT LIST', 16, 160)]+[('%02d  MAGNET ROOM  16 A' % (k+1), 9, 130-22*k) for k in range(13)], D@at(w/2, 40, 16.3)@at(0, 0, 0, 0, 0, 0)@at(ry=0) if False else D@at(w/2, 40, 16.0, ry=180), name='Circuit list in the door')
    label('pdu_warn', 90, 60, [('230 V', 18, -1), ('MAINS', 9, -20)], at(x, y+h/2+40, W+1.8), mat='paint_yellow')
    # junction boxes with glands and conduits
    JB = [(-1580, 1000), (-1720, 700), (-2700, 900), (440, 1450), (60, 1200), (-3250, 1200)]; M = [at(a, b, W+1.6) for a, b in JB]
    S.add('jbox', box(130, 130, 62, (0, 0, 31), 8), 'plastic_white', M, 'Junction box', 'joins wires; '+A); S.add('jbox_lid', box(126, 126, 8, (0, 0, 66), 10), 'cable_grey', M, 'Lid of the junction box', 'sealed')
    for a, b in JB: [scr('screw_m4', (a+q*52, b+r*52, W+71.6)) for q in (-1, 1) for r in (-1, 1)]
    S.add('jbox_gland', union([ngon(6, 24, 0, 8), cyl(10, 8, 20, n=20), ngon(8, 21, 12, 20)]), 'plastic_black', [m@frame((q, r*65, 32), (0, r, 0)) for m in M for q in (-32, 32) for r in (-1, 1)], 'Cable gland M20', 'seals the wire')
    for i, (a, b) in enumerate(JB):
        S.add('jbox_wire_%d' % (i+1), union([pipe([(a+q, b+80, W+33.6), (a+q, b+130, W+33.6), (a+q*.5, b+230, W+16), (a+q*.5, TY-160, W+16), (a+q*.5, TY-70, W+50), (a+q*.5, TY+78, W+50), (a+q*.5, TY+72, W+92), (a+q*.5, TY+32, W+100)], 5, 0, 22, 9) for q in (-32, 32)]), 'cable_grey', None, 'Wires up to the tray %d' % (i+1), 'supply of small units'); S.fit('jbox_wire_%d' % (i+1), 'jbox_gland'); S.fit('jbox_wire_%d' % (i+1), 'tray')
        for y_ in np.arange(b+200, TY-100, 260): P['saddle'].append(at(a, y_, W))
    S.add('wire_saddle', box(60, 14, 5, (0, 0, 24))+box(10, 14, 22, (0, 0, 11)), 'plastic_white', P.pop('saddle'), 'Wire saddle', 'keeps the wires in line'); [S.fit('wire_saddle', 'jbox_wire_%d' % (i+1)) for i in range(6)]
    # oxygen monitor with lamp
    o = at(-240, 1250, W+1.6)
    S.add('o2_box', box(170, 220, 60, (0, 0, 30), 10), 'paint_white', o, 'Oxygen monitor', 'warns when helium pushes the air out; '+A); S.add('o2_screen', box(110, 56, 3, (0, 50, 61), 4), 'screen', o, 'Display', 'oxygen in the room air'); S.add('o2_value', text('20.9', 30).translate((0, 50, 62.5)), 'led_green', o, 'Reading 20.9 percent', 'normal air')
    S.add('o2_keys', union([box(20, 14, 5, (-40+27*k, -10, 62), 3) for k in range(4)]), 'plastic_black', o, 'Keys', 'test, reset, mute, menu'); S.add('o2_sensor', rev([(0, 60), (22, 60), (22, 66), (18, 70), (18, 74), (0, 74)], 28)-union([cyl(1.6, 68, 80, n=8).translate(pol(q, 45*k)) for q in (7, 13) for k in range(8)]), 'steel_turned', o@at(0, -66), 'Sensor head', 'sintered steel, air passes'); 
    S.add('o2_lamp_foot', cyl(34, 0, 26, n=32), 'plastic_black', o@frame((0, 110, 30), (0, 1, 0)), 'Foot of the warning lamp', ''); S.add('o2_lamp', rev([(0, 26), (30, 26), (30, 70), (24, 84), (0, 88)], 36), 'pvc_red', o@frame((0, 110, 30), (0, 1, 0)), 'Warning lamp', 'flashes red below 19 percent')
    label('o2_label', 160, 44, [('OXYGEN', 13, 2), ('BELOW 19 LEAVE ROOM', 7, -14)], at(-240, 1105, W+1.8), mat='paint_yellow')
    # magnet rundown button
    o = at(-240, 830, W+1.6)
    S.add('run_box', box(130, 170, 70, (0, 0, 35), 8), 'paint_yellow', o, 'Magnet rundown unit', 'stops the magnet field in an emergency; '+A); S.add('run_collar', ring(23, 38, 70, 78, 40), 'plastic_black', o@at(0, 10), 'Collar', 'guards the button'); S.add('run_button', rev([(0, 69), (12, 69), (12, 84), (28, 86), (30, 92), (26, 102), (0, 106)], 40), 'paint_red', o@at(0, 10), 'Rundown button', 'press: heaters quench the coils')
    S.add('run_cover', (box(104, 108, 50, (0, 10, 95), 8)-box(98, 102, 50, (0, 10, 92), 6)), 'glass', o, 'See-through flap', 'against a push by mistake'); label('run_label', 116, 26, [('MAGNET RUNDOWN', 9, -4)], o@at(0, -64, 70), name='Label: magnet rundown')
    # bulkhead lamps
    M = [at(-2980, 1330, W+1.6), at(262, 1660, W+1.6)]
    S.add('lamp_base', box(300, 130, 34, (0, 0, 17), 40), 'paint_grey', M, 'Wall lamp', 'lights the space behind the magnet; '+A); S.add('lamp_tube', box(230, 26, 12, (0, 0, 40), 10), 'led_white', M, 'Light strip', ''); S.add('lamp_glass', (box(276, 108, 46, (0, 0, 57), 44)-box(268, 100, 46, (0, 0, 53), 40)), 'glass', M, 'Glass of the lamp', '')
    S.add('lamp_guard', union([pipe([(x, -62, 34), (x, -62, 86), (x, 62, 86), (x, 62, 34)], 2.6, 0, 20, 10) for x in (-90, -30, 30, 90)]+[pipe([(-146, 0, 34), (-146, 0, 86), (146, 0, 86), (146, 0, 34)], 2.6, 0, 20, 10)]), 'zinc', M, 'Wire guard', 'protects the glass')
    # warning signs
    label('sign_magnet', 260, 180, [('CAUTION', 26, 40), ('STRONG MAGNET', 17, 4), ('ALWAYS ON', 17, -30), ('KEEP STEEL AWAY', 13, -64)], at(-215, 1560, W+1.8), mat='paint_yellow', name='Sign: strong magnet'); label('sign_helium', 220, 130, [('QUENCH PIPE', 18, 22), ('EXTREMELY COLD GAS', 11, -8), ('DO NOT BLOCK', 11, -36)], at(-1060, 2080, W+1.8), mat='paint_yellow', name='Sign: quench pipe')
# ------------------------------------------------------------------ common hardware
def hardware():
    d = {'seam_screw': (bolt(3.4, 20, 'button'), 'brass', 'Seam screw', 'presses the lap strip on its frame, one every 150 mm'), 'panel_screw': (bolt(5, 16, 'button'), 'bolt', 'Panel screw M5', 'closes the panel tightly for radio waves'), 'screw_m3': (bolt(3, 8, 'csk') if False else bolt(3, 8, 'button'), 'bolt', 'Screw M3', ''),
         'screw_m4': (bolt(4, 10, 'button'), 'zinc', 'Screw M4', ''), 'screw_m5': (bolt(5, 12, 'socket'), 'bolt', 'Screw M5', ''), 'screw_m6': (bolt(6, 14, 'button'), 'zinc', 'Screw M6', ''),
         'bolt_m8': (bolt(8, 24), 'zinc', 'Bolt M8', ''), 'bolt_m10': (bolt(10, 30), 'zinc', 'Bolt M10', ''), 'anchor_m10': (bolt(10, 24.4), 'zinc', 'Floor anchor M10', 'holds the post on the floor board'), 'bolt_m12': (bolt(12, 58), 'bolt', 'Bolt M12', 'flange bolt'), 'nut_m8': (nut(8), 'zinc', 'Nut M8', ''), 'nut_m12': (nut(12), 'zinc', 'Nut M12', '')}
    for k in (8, 10, 12): d['washer_m%d' % k] = (washer(k), 'zinc', 'Washer M%d' % k, 'spreads the load')
    for k in list(P):
        if k in d: s, m, n, w = d[k]; S.add(k, s, m, P.pop(k), n, w or 'holds parts on the wall and on their frames')
    G_ = P.pop('gauge')
    S.add('gauge_case', rev([(0, -14), (30, -14), (33, -10), (33, 14), (35, 15), (35, 20), (31.5, 20), (31.5, 0), (0, 0)], 48)+box(12, 24, 12, (0, -36, -6)), 'steel_turned', G_, 'Pressure gauge, case 63 mm', 'shows the pressure'); S.add('gauge_dial', cyl(31.3, 0, 1, n=48), 'label', G_, 'Dial', '')
    S.add('gauge_marks', union([box(1 if k % 5 else 1.8, 4 if k % 5 else 7, .3, (0, 26 if k % 5 else 24.5, 1.15)).rotate((0, 0, 135-k*9)) for k in range(31)]+[text('BAR', 6).translate((0, -13, 1))]), 'plastic_black', G_, 'Scale', ''); S.add('gauge_needle', (plate([(-1.6, -9), (1.6, -9), (.4, 24), (-.4, 24)], .8, z0=2.4)+cyl(3.5, 1, 4, n=14)), 'paint_red', [g@at(rz=R.uniform(-60, 60)) for g in G_], 'Needle', ''); S.add('gauge_glass', cyl(31.4, 15, 17, n=48), 'glass', G_, 'Glass', '')
def build():
    begin(); wall(); grilles(); filterpanel(); water(); floorduct(); power(); coax(); trays(); gradhoses(); quench(); helium_lines(); compressor(); units()
    S.add('strut_v', strut(590), 'zinc', P.pop('strut_v'), 'Wall channel', 'carries the water headers; '+A)
    hardware()
    for f in FACES:
        for p in list(S.parts):
            if p['mat'] in ('label',) or p['id'].split('_')[0] in ('sign', 'label', 'jbox', 'pdu', 'o2', 'run', 'lamp', 'q', 'main', 'he', 'comp', 'tray', 'earth', 'wire', 'fibre', 'riser', 'wall', 'grille', 'lap', 'strut', 'fp', 'fan', 'bolt', 'washer') and not p['id'].startswith('wall_face'): S.fit(p['id'], f)
    if P: print('left over:', {k: len(v) for k, v in P.items()})
    drill(); return S
def drill():
    """holes for screws and bolts in single parts and in repeated plates"""
    H = []
    for p in S.parts:
        k = p['id']; q = {'seam_screw': (3.4, 20), 'panel_screw': (5, 16), 'screw_m3': (3, 8), 'screw_m4': (4, 10), 'screw_m5': (5, 12), 'screw_m6': (6, 14), 'bolt_m8': (8, 24), 'bolt_m10': (10, 30), 'bolt_m12': (12, 58)}.get(k)
        if q: H += [(T, q) for T in p['T']]
    O = np.array([T[:3, 3] for T, _ in H]); D = np.array([T[:3, 2] for T, _ in H]); ln = np.array([q[1] for _, q in H]); hw = ('screw', 'bolt', 'nut', 'washer', 'can', 'n_', 'solder', 'q_flange')
    for p in S.parts:
        if len(p['T']) != 1 or p['id'].endswith('screw') or p['id'].startswith(hw) or p['mat'] in ('foam',): continue
        T = p['T'][0]; b = np.array(p['solid'].transform(T[:3]).bounding_box()); a = np.minimum(O, O-D*ln[:, None]); c = np.maximum(O, O-D*ln[:, None]); i = np.where(np.all((c > b[:3]-1) & (a < b[3:]+1), axis=1))[0]
        if not len(i): continue
        I = np.linalg.inv(T); p['solid'] = p['solid']-union([cyl(H[j][1][0]/2+.2, -H[j][1][1]-.6, .4, n=12).transform((I@H[j][0])[:3]) for j in i])
