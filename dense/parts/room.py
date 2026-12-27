"""The room on installation day: copper-lined walls, one panel out, opening for the magnet, floor boards, track plates, machine skates, tools.
Everything is drawn in a floor frame (x right, y = -bore axis, z up from the floor) and turned into the machine axes by F(). All room sizes are assumed: normal building and workshop sizes."""
from kit import *
from collections import defaultdict
import random
A = 'assumed size'; G0 = at(y=L.FLOOR)@at(rx=-90)
def F(x=0, y=0, z=0, rz=0, rx=0, ry=0): return G0@at(x, y, z, rx, ry, rz)
def begin():
    global S, P, R, N; S = Sub('room', 'none'); P = defaultdict(list); R = random.Random(7); N = np.random.default_rng(7)
def add(id_, s, mat, M, name='', why=''): S.add(id_, s, mat, M, name, (why+'; ' if why else '')+A)
def j(a): return R.uniform(-a, a)
def rect(w, h): return [(-w/2, -h/2), (w/2, -h/2), (w/2, h/2), (-w/2, h/2)]
def rb(sx, sy, sz, c=(0, 0, 0), r=2.):
    """block with all edges chamfered"""
    r = min(r, .3*min(sx, sy, sz)); return Manifold.batch_hull([Manifold.cube(q, True) for q in ((sx-2*r, sy-2*r, sz), (sx, sy-2*r, sz-2*r), (sx-2*r, sy, sz-2*r))]).translate(c)
def mv(s, *a, **k): return put(s, at(*a, **k))
def zx(s): return put(s, at(ry=90))                     # own z axis -> x
def zy(s): return put(s, at(rx=-90))                    # own z axis -> y
def tube(a, b, r, ri=0, n=None):
    """straight bar or tube from a to b"""
    a, b = np.array(a, float), np.array(b, float); l = np.linalg.norm(b-a); return put(cyl(r, 0, l, ri, n), frame(a, b-a))
def scr(k, M): P[k].append(M@at(rz=R.uniform(0, 360)))
def hb(k, M, nut=0):
    """bolt on washer; nut > 0: washer and nut at that depth behind"""
    d = float(k); t = .16*d; scr('washer_m'+k, M); scr('bolt_m'+k, M@at(z=t))
    if nut: B = M@at(z=-nut)@at(rx=180); scr('washer_m'+k, B); scr('nut_m'+k, B@at(z=t))
def hardware():
    lib = dict(panel_screw=(rev([(0, -9), (1.4, -9), (1.4, 0), (3, 0), (2.8, .9), (1.8, 1.6), (0, 1.8)], 10)-box(4, .8, 1.2, (0, 0, 1.8)), 'brass', 'Screw in the copper lining', 'presses the sheet on the plywood'),
        panel_washer=(cyl(8, 0, .8, 1.8, 14), 'zinc', 'Washer under the lining screw', 'spreads the load on the soft copper'),
        board_screw=(rev([(0, -14), (1.8, -14), (1.8, -3), (4.4, 0), (0, 0)], 10)-box(5, 1.1, 2, (0, 0, 0))-box(1.1, 5, 2, (0, 0, 0)), 'zinc', 'Countersunk screw', 'holds the board down'),
        drywall_screw=(rev([(0, -10), (1.6, -10), (1.8, -2), (4.2, 0), (0, 0)], 10)-box(4.6, 1, 1.6, (0, 0, 0)), 'bolt_black', 'Plasterboard screw', 'holds the board on the studs'),
        rivet=(rivet(4.8), 'alu_milled', 'Rivet', 'joins the thin sections'))
    for d in (6, 8, 10, 12, 16): lib['bolt_m%d' % d] = (bolt(d, 2.0*d), 'zinc', 'M%d bolt' % d, 'normal hardware'); lib['washer_m%d' % d] = (washer(d), 'zinc', 'M%d washer' % d, 'under head or nut'); lib['nut_m%d' % d] = (nut(d), 'zinc', 'M%d nut' % d, 'normal hardware')
    for k, M in P.items(): s, m, n, w = lib[k]; add(k, s, m, M, n, w)
# ---------------------------------------------------------------- printed things
SEG = {'0': 'abcdef', '1': 'bc', '2': 'abged', '3': 'abgcd', '4': 'fgbc', '5': 'afgcd', '6': 'afgedc', '7': 'abc', '8': 'abcdefg', '9': 'abcdfg', '-': 'g', ' ': ''}
def lines(w, h, n, t=.25, th=1.2, seed=1):
    """rows of short strokes, text seen from a distance"""
    r = random.Random(seed); q = []
    for i in range(n):
        y = h/2-(i+.5)*h/n; x = -w/2; e = w/2-r.uniform(0, .35)*w
        while x < e: l = r.uniform(.05, .16)*w; q.append(CrossSection([np.array([(x, y-th/2), (min(x+l, e), y-th/2), (min(x+l, e), y+th/2), (x, y+th/2)])])); x += l+.02*w
    return CrossSection.batch_boolean(q, m3.OpType.Add).extrude(t)
def tri_sign(s):
    c = s/math.sqrt(3); p = [(c*math.cos(math.radians(a)), c*math.sin(math.radians(a))) for a in (90, 210, 330)]; return p
# ---------------------------------------------------------------- walls
def RW(y, z, w=0, rz=0): return G0@frame((3000-w, y, z), (-1, 0, 0), (0, -1, 0))@at(rz=rz)          # on the right wall, u towards the patient end, v up, z into the room
def LW(y, z, w=0, rz=0): return G0@frame((-4040+w, y, z), (1, 0, 0), (0, 1, 0))@at(rz=rz)            # on the left wall
def sheet(w, h, t=.8, amp=2.4, seed=0):
    """copper sheet between its screws: shallow bulges, flat at the edge"""
    r = np.random.default_rng(seed); a = r.uniform(.4, 1, 5)*amp/2; f = r.uniform(.35, 1.5, (5, 2)); p = r.uniform(0, 6.28, (5, 2)); s = Manifold.cube((w, h, t), True).refine_to_length(65)
    def g(v): u = v[:, 0]/w*2; q = v[:, 1]/h*2; e = np.sin(np.clip(1-abs(u), 0, .4)/.4*math.pi/2)**2*np.sin(np.clip(1-abs(q), 0, .25)/.25*math.pi/2)**2; b = sum(a[i]*(1+np.sin(f[i, 0]*math.pi*u+p[i, 0])*np.sin(f[i, 1]*math.pi*q+p[i, 1]))/2.5 for i in range(5)); return np.c_[v[:, :2], v[:, 2]+t/2+e*b]
    return s.warp_batch(lambda v: g(np.asarray(v)))
def bead(l, w=7, h=.6):
    """flat soldered seam along y: hand-made, so it wanders a little and is not equally wide everywhere"""
    n = max(8, int(l/22)); t = np.linspace(0, l, n+1); k = R.uniform(0, 6); return sweep(np.c_[.6*np.sin(t/170+k)+.3*np.sin(t/47+k), t, 0*t], [(-w/2, -.7), (w/2, -.7), (w/2, .1), (w*.3, h*.8), (0, h), (-w*.3, h*.8), (-w/2, .1)], up=(0, 0, 1), scale=1+.06*np.sin(t/31+k)+.04*np.sin(t/12))
def lining(at_, ys, H, zs, tag, skip=()):
    """copper sheets, lapped, soldered, screwed. ys: seams; zs: level seams; at_: placement on that wall"""
    k = 0
    for i in range(len(ys)-1):
        if i in skip: continue
        w = abs(ys[i]-ys[i+1]); c = (ys[i]+ys[i+1])/2
        for a, b in zip(zs, zs[1:]): k += 1; add('%s_sheet_%d' % (tag, k), sheet(w+16, b-a+10, .7, 1.7, k*7+len(tag)), 'copper_tape', at_(c, (a+b)/2, .1+.8*(i % 2)), 'Copper sheet of the wall lining', 'keeps radio waves out of the room and in')
        add('%s_ply_%d' % (tag, i), rb(w-3, H-6, 12, (0, H/2, -6.2), 1), 'plywood', at_(c, 0, 0), 'Plywood under the copper', 'ground for the screws')
        add('%s_lseam_%d' % (tag, i), mv(bead(w-14), -(w-14)/2, 0, 1.6, 0, 0, -90), 'solder', [at_(c, a+j(2)) for a in zs[1:-1]], 'Soldered level seam', 'joins two sheets over the whole length')
        for a in zs[1:-1]:
            for q in range(round(w/150)): scr('panel_screw', at_(c-w/2+(q+.5)*150+j(5), a+15+j(2), 1.6))
    M = []
    for i, y in enumerate(ys):
        near = [q for q in (i-1, i) if 0 <= q < len(ys)-1 and q not in skip]
        if not near: continue
        if 0 < i < len(ys)-1 and len(near) == 2: M.append(at_(y+j(1.5), 20, 1.6))
        for q in near:
            s = 1 if ys[min(q+1, len(ys)-1)] > ys[q] else -1; o = (26 if q == i else -26)*s
            if len(near) == 2 and q != i: continue
            for a in range(round(H/150)): scr('panel_screw', at_(y+o*.6+j(2), 75+a*150+j(6), 1.6))
    add('%s_seam' % tag, bead(H-40), 'solder', M, 'Soldered upright seam', 'closes the lap between two copper sheets')
def right_wall():
    H = 3050; ys = [2300-600*k for k in range(12)]+[-4600]; lining(RW, ys, H, (0, 1000, 2010, H), 'r', skip=(4, 5))
    st = rb(45, 90, H-90, (0, 0, 0), 2); zc = H/2; Y = []
    for y in ys[:-1]: Y += [y-23 if y == 2300 else y, y-300 if y > -4300 else -4577]
    add('stud', st, 'wood', [F(3060, y+j(2), zc, j(.25)) @ at(rz=90) for y in Y], 'Wooden stud 45 x 90', 'carries the lining and the plasterboard')
    add('stud_plate', rb(90, 6890, 45, (0, 0, 0), 2), 'wood', [F(3060, -1150, 22.5), F(3060, -1150, H-22.5)], 'Sill and head plate', 'ties the studs to floor and ceiling')
    nog = rb(90, 254, 45, (0, 0, 0), 2); add('nogging', nog, 'wood', [F(3060, -550+dy, z+j(25)) for dy, z in ((300, 880), (0, 820), (-300, 900), (-600, 830), (300, 1660), (0, 1690), (-300, 1624), (-600, 1700), (300, 2420), (0, 2380), (-300, 2440), (-600, 2390))], 'Timber nogging', 'keeps the studs apart and takes screws')
    pb = rb(12.5, 1196, H-10, (0, 0, 0), 1); add('plasterboard', pb, 'paint_grey', [F(3112, 2300-600-1200*k, H/2) for k in (0, 1, 3, 4)], 'Plasterboard behind the studs', 'fire lining towards the corridor'); add('plasterboard_low', rb(12.5, 596, 640, (0, 0, 0), 1), 'paint_grey', F(3112, -400, 325), 'Plasterboard, lower part', 'the part above is still out: daylight between the studs'); add('plasterboard_top', rb(12.5, 596, 1030, (0, 0, 0), 1), 'paint_grey', F(3112, -400, 2530), 'Plasterboard, upper part', 'above the open field'); add('plasterboard_half', rb(12.5, 596, H-10, (0, 0, 0), 1), 'paint_grey', F(3112, -1000, H/2), 'Plasterboard, half width', 'closes the field beside the open one')
    # finishing panels over the copper, white, on aluminium battens
    c = [(-90, 210), (210, 810), (810, 1410), (1410, 2010), (2010, 2286)]; k = 0; add('batten', rb(40, 2440, 18, (0, 0, 0), 1), 'alu_milled', [RW(y, 1330, 11.8) for y in (-70, 210, 510, 810, 1110, 1410, 1710, 2010, 2266)], 'Batten over the copper', 'keeps the finishing panels off the shield'); S.fits += [('batten', q) for q in ('panel_screw', 'panel_washer', 'r_seam', 'wall_panel_screw')]
    for a, b in c: k += 1; add('wall_panel_%d' % k, rb(b-a-4, 1212, 10, (0, 0, 0), 1.5), 'paint_grey', [RW((a+b)/2, z, 26, j(.12)) for z in (718, 1934)], 'Primed wall panel', 'finished wall in front of the copper'); [scr('panel_screw', RW(y, z+dz, 31.1)) for y in (a+20, b-20) for z in (718, 1934) for dz in (-570, -190, 190, 570)]; S.fits += [('panel_screw', 'wall_panel_%d' % k), ('batten', 'wall_panel_%d' % k)]
    add('skirting', rb(2370, 90, 14, (0, 0, 0), 3), 'paint_grey', RW(1100, 58, 9.6), 'Skirting board', 'covers the lower edge of the lining'); S.fits += [('skirting', 'panel_screw'), ('skirting', 'panel_washer'), ('skirting', 'r_seam')]
    add('box_rail', rb(20, 253, 46, (0, 0, 0), 2), 'wood', F(3069.5, -850, 1050), 'Batten for the wall box', 'between two studs')
    for y in (-130, -370, -430, -670, -730, -970, -1030, -1270):
        for z in list(range(100, 640, 130))+(list(range(2060, 3000, 200)) if y > -700 else list(range(800, 3000, 220))): scr('drywall_screw', G0@frame((3105.6, y+(8 if y in (-430, -1270) else 0)*0+j(5), z+j(9)), (-1, 0, 0)))
    wo = box(80, 246, 726).refine_to_length(60).warp_batch(lambda v: np.c_[v[:, 0]*(.86+.12*np.sin(v[:, 1]/33)*np.cos(v[:, 2]/47)), v[:, 1]+4*np.sin(v[:, 2]/39), v[:, 2]+6*np.sin(v[:, 1]/29)]); add('wool', wo, 'sglass', [F(3066, -550, 418), F(3066, -1150, 418)], 'Mineral wool batt', 'sound damping, half fitted'); S.fit('wool', 'stud'); S.fit('wool', 'nogging'); S.fit('wool', 'plasterboard'); S.fit('wool', 'stud_plate')
    add('wall_conduit', union([pipe([(3040+dx*.2, -860+dx, 1090), (3040+dx*.2, -860+dx, 1592)], 10, 0, 0, 14) for dx in (0, 24)]), 'plastic_black', F(), 'Conduit in the wall', 'lamp and sensor wires'); add('wall_box', rb(45, 90, 90, (0, 0, 0), 5)-box(40, 74, 74, (-10, 0, 0)), 'plastic_white', F(3036.8, -848, 1050), 'Empty wall box', 'waits for a socket')
    add('wall_wire', union([cable([(3063, -842+dy, 1062), (3040, -840+dy, 1060), (3012, -838+dy*2, 1062), (2985, -832+dy*3, 1040-dz), (2978, -826+dy*3, 985-dz)], 1.6, 24, 6) for dy, dz in ((-6, 0), (0, 14), (6, 5))]), 'pvc_blue', F(), 'Loose wires out of the box', 'not yet connected'); S.fit('wall_wire', 'box_rail'); S.fit('wall_conduit', 'wall_box'); S.fit('wall_conduit', 'nogging'); S.fit('wall_wire', 'wall_box')
    # the sheet and the board that still have to go in
    s = mv(sheet(860, 1900, .8, 5, 91), 0, 950, 0).warp_batch(lambda v: np.c_[np.asarray(v)[:, 0], np.asarray(v)[:, 1], np.asarray(v)[:, 2]-34*np.sin(np.clip(np.asarray(v)[:, 1]/1900, 0, 1)*math.pi)]); add('spare_sheet', s, 'copper_tape', G0@frame((2735, -2690, 14), (-1, .0, .13), (0, -1, 0)), 'Copper sheet, waiting', 'goes into the open bay')
    add('spare_ply', rb(880, 1500, 12, (0, 750, 0), 1), 'plywood', G0@frame((2772, -2660, 14), (-1, .0, .135), (0, -1, 0)), 'Plywood panel, waiting', 'goes into the open bay')
    # return piece at the corner to the back wall
    add('corner_bead', mv(weld([(0, 0, 20), (0, 0, H-20)], 7, False, 14), 2994, 2296, 0), 'solder', F(), 'Soldered corner', 'closes the corner')
def left_wall():
    """concrete block wall with the raw opening for the magnet: y from -1500 to 900, 2400 high"""
    H = 3050; bl = rb(98, 392, 192, (0, 0, 0), 4); hf = rb(98, 192, 192, (0, 0, 0), 4); B, C = [], []
    for r in range(15):
        z = 100+200*r; y = -4600+(200 if r % 2 else 0)
        if r % 2: C.append(F(-4145, -4600+98, z))
        while y+400 <= 2320:
            if r == 12 and y+400 > -1700 and y < 1100: y += 400; continue
            if z > 2580 or y+400 <= -1500 or y >= 900: B.append(F(-4145+j(1.2), y+200+j(1), z, j(.3)))
            elif y < -1500 and y+400 > -1500 and y+200 <= -1500: C.append(F(-4145+j(2), y+98, z, j(1.2)))
            elif y < 900 <= y+200: C.append(F(-4145+j(2), y+302, z, j(1.2)))
            y += 400
    add('block', bl, 'concrete', B, 'Concrete block 390 x 190 x 100', 'outer wall'); add('half_block', hf, 'concrete', C, 'Cut block at the opening', 'raw edge of the opening')
    T = [M@at(rz=R.uniform(0, 360)) for M in []]
    lump = Manifold.sphere(1, 10).warp_batch(lambda v: np.asarray(v)*(1+.25*np.sin(np.asarray(v)[:, :1]*5+np.asarray(v)[:, 1:2]*7))*np.array([42, 26, 12])); add('mortar', lump, 'concrete', [F(-4140+j(12), (-1512 if k % 2 else 912)+j(6), 200*(1+k//2)-0+j(3), j(40)) for k in range(22)], 'Broken mortar at the edge', 'left from cutting the wall open'); S.fit('mortar', 'half_block'); S.fit('mortar', 'block')
    BE = [(-4597, 6900, 200*q) for q in (13, 14)]+[(a, l, 200*q) for q in range(1, 12) for a, l in ((-4597, 3090), (902, 1396))]+[(-4597, 2880, 2400), (1110, 1190, 2400)]; [add('mortar_bed_%d' % l, rb(88, l, 8.4, (0, l/2, 0), .8), 'concrete', [F(-4145, a, z) for a, m, z in BE if m == l], 'Mortar bed', 'joint of the block wall') for l in sorted({q[1] for q in BE})]
    for q in {q[1] for q in BE}: S.fits += [('mortar_bed_%d' % q, x) for x in ('block', 'half_block', 'mortar')]
    h, b, tf, tw = 160, 82, 7.4, 5; I = plate([(-b/2, -h/2), (b/2, -h/2), (b/2, -h/2+tf), (tw/2, -h/2+tf), (tw/2, h/2-tf), (b/2, h/2-tf), (b/2, h/2), (-b/2, h/2), (-b/2, h/2-tf), (-tw/2, h/2-tf), (-tw/2, -h/2+tf), (-b/2, -h/2+tf)], 2780)
    add('lintel', I, 'paint_grey', [G0@frame((x, -1690, 2510), (0, 1, 0), (1, 0, 0)) for x in (-4153, -4067)], 'Steel lintel', 'carries the wall over the opening'); add('lintel_spacer', tube((-4117, 0, 0), (-4113, 0, 0), 14), 'steel_rolled', None, 'x') if False else None
    add('lintel_pad', rb(110, 260, 26, (0, 0, 0), 2), 'steel_rolled', [F(-4130, -1600, 2417), F(-4130, 1000, 2417)], 'Bearing plate', 'spreads the load of the lintel')
    for y in (-1300, -700, -100, 500): M = G0@frame((-4067+2.5, y, 2510), (1, 0, 0)); hb('12', M, 5)
    add('lintel_rod', cyl(6, -84, 0, n=14), 'steel_rolled', [G0@frame((-4075+2.4, y, 2500), (1, 0, 0)) for y in ()], '') if False else None
    # steel props and timber frame
    pr = rev([(0, 0), (30, 0), (30, 1500), (33, 1502), (33, 1640), (24, 1642), (24, 2414), (0, 2414)], 28)-cyl(20, -5, 2380, n=20)-union([zx(cyl(7, -40, 40, n=12)).translate((0, 0, z)) for z in range(1700, 2340, 110)]); Q = [(-4080, y) for y in (-1410, 810)]
    add('prop', pr, 'paint_dark', [F(x, y, 8, R.uniform(0, 90)) for x, y in Q], 'Steel prop', 'carries the lintel until the wall is closed'); add('prop_plate', rb(120, 120, 8, (0, 0, 0), 2), 'paint_dark', [F(x, y, z) for x, y in Q for z in (4, 2426)], 'Prop plate', 'foot and head of the prop'); add('prop_nut', rev([(24.4, 0), (42, 0), (42, 34), (24.4, 34)], 24)+union([mv(zx(cyl(6, 40, 95, n=10)), rz=a) for a in (0, 180)]).translate((0, 0, 17)), 'steel_cast', [F(x, y, 1650, R.uniform(0, 180)) for x, y in Q], 'Prop nut with handles', 'sets the height'); add('prop_pin', zx(cyl(6, -60, 60, n=12))+mv(ball(9, 12), 60), 'steel_turned', [F(x, y, 1700, 0) for x, y in Q], 'Prop pin', 'holds the inner tube'); S.fit('prop_pin', 'prop'); S.fit('prop_nut', 'prop')
    add('jamb', rb(120, 45, 2400, (0, 0, 0), 3), 'wood', [F(-4140, -1470, 1201, .3), F(-4140, 870, 1201, -.3)], 'Timber jamb', 'covers the raw edge while the magnet passes'); add('jamb_head', rb(118, 2300, 45, (0, 0, 0), 3), 'wood', F(-4115, -300, 2378-0), 'Timber head', 'under the lintel') if False else None
    # plastic sheet, rolled up at the head
    t = np.linspace(0, 9*2*math.pi, 200); r = 22+t*.95; prof = np.r_[np.c_[r*np.cos(t), r*np.sin(t)], np.c_[(r-1.6)*np.cos(t), (r-1.6)*np.sin(t)][::-1]]; add('film_roll', CrossSection([prof if True else prof]).extrude(2320, 40, 14).translate((0, 0, -1160)), 'plastic_white', G0@frame((-3925, -300, 2440), (0, 1, 0), (0, 0, 1)), 'Plastic sheet, rolled up', 'dust curtain of the opening'); add('film_batten', rb(22, 2380, 45, (0, 0, 0), 2), 'wood', F(-4014.6, -300, 2560), 'Batten', 'holds the plastic sheet'); add('film_flap', box(1.2, 2300, 120).refine_to_length(60).warp_batch(lambda v: np.c_[np.asarray(v)[:, 0]+-5*(1+np.sin(np.asarray(v)[:, 1]/130))*.0*(np.asarray(v)[:, 2] < 0), np.asarray(v)[:, 1:]]), 'plastic_white', F(-4002.6, -300, 2520), 'Plastic sheet, upper edge', 'dust curtain')
    add('film_tie', ring(74, 77, -9, 9, 40), 'pvc_red', [G0@frame((-3925, y, 2440), (0, 1, 0), (0, 0, 1)) for y in (-1150, -480, 260, 720)], 'Tie round the roll', 'keeps the curtain up'); S.fit('film_tie', 'film_roll'); S.fit('film_flap', 'film_roll'); S.fit('film_flap', 'film_batten')
    # lined part of the wall beside the opening
    lining(LW, [-4600, -3700, -2800, -1900], H, (0, 1000, 2010, H), 'l'); lining(LW, [1300, 2300], H, (0, 1000, 2010, H), 'm')
    add('lath', rb(38, 48, H-10, (0, 0, 0), 2), 'wood', [F(-4040-32, y, H/2) for y in (-4570, -4150, -3700, -3250, -2800, -2350, -1925, 1325, 1800, 2270)], 'Wall lath', 'carries the lining on the block wall')
# ---------------------------------------------------------------- ceiling
def ceiling():
    z = 2975; tee = plate([(-12, 0), (12, 0), (12, 1.5), (1.2, 1.5), (1.2, 30), (3, 30), (3, 36), (-3, 36), (-3, 30), (-1.2, 30), (-1.2, 1.5), (-12, 1.5)], 1)
    add('ceiling_runner', tee.scale((1, 1, 6800)), 'paint_white', [G0@frame((x, -4550, z), (0, 1, 0), (-1, 0, 0)) for x in (1200, 1800, 2400)], 'Ceiling runner', 'carries the ceiling panels'); add('ceiling_cross', tee.scale((1, 1, 576.4)), 'paint_white', [G0@frame((x+11.8, -4500+600*k, z), (1, 0, 0), (0, 1, 0)) for x in (1200, 1800, 2400) for k in range(12)], 'Ceiling cross bar', 'keeps the runners apart')
    add('ceiling_edge', plate([(0, 0), (24, 0), (24, 1.5), (1.5, 1.5), (1.5, 30), (0, 30)], 6850), 'paint_white', G0@frame((2996, -4570, z-3), (0, 1, 0), (-1, 0, 0)), 'Wall angle of the ceiling', 'edge of the ceiling frame'); S.fit('ceiling_edge', 'ceiling_cross')
    p = rb(588, 588, 14, (0, 0, 0), 2)-union([cyl(4, -8, -4, n=8).translate((x, y, 0)) for x in range(-240, 241, 60) for y in range(-240, 241, 60)]); add('ceiling_panel', p, 'plastic_white', [F(x+j(1), -4200+600*k+j(1), z+1.5+7.1, 0) for x, k in ((2100, 9), (2700, 9), (2700, 10), (2100, 10), (2700, 8), (1500, 10), (2700, 0), (2700, 1), (2100, 0))], 'Ceiling panel', 'the first few are in')
# ---------------------------------------------------------------- floor
def floor():
    c = [(-4200, -1500), (-1480, 1220), (1240, 3400)]; Y = [(-4600, -2300), (-2280, 0), (20, 2300)]; k = 0
    for y0, y1 in ((-4600, -1160), (-1156, 2290)):
        for x0, x1 in ((-4200, -1404), (-1400, 1396), (1400, 3400)): k += 1; add('slab_%d' % k, rb(x1-x0, y1-y0, 160, ((x0+x1)/2, (y0+y1)/2, -80), 5), 'concrete', F(), 'Concrete slab', 'carries the magnet')
    add('slab_joint', rb(4, 6890, 60, (0, 0, 0), .5), 'rubber', [F(x, -1155, -36) for x in (-1402, 1398)], 'Joint filler', 'lets the slab move')
    holes = union([box(256, 276, 9, (x, y, 0)) for x in (-600, 600) for y in (-380, 380)]+[box(660, 1800, 9, (0, -2160, 0)), box(430, 190, 9, (0, -1226, 0))])
    X = [-2520+840*k for k in range(7)]; T = [(-3380, 0)]
    for i, x in enumerate(X):
        s = rb(832, 4760, .5, (x, -1222, .25), .1)-holes
        for n, q in enumerate(s.decompose()): add('floor_foil_%d%s' % (i+1, 'abc'[n]), q, 'copper_tape', F(), 'Copper foil on the floor', 'radio-frequency shield below the finished floor')
    m = -2160
    for i in range(6):
        x = X[i]+420; s = rb(52, 4750, .4, (x, -1222, .72), .1)-holes; add('floor_tape_%d' % (i+1), s, 'copper_tape', F(), 'Copper tape over the floor seam', 'joins two foils')
        for sd in (-1, 1):
            for n, (a, b) in enumerate([(-3570, -40), (30, 1140)]): 
                if abs(x) < 340: a = max(a, -1240) if a < 0 else a
                add('floor_bead_%d%s%d' % (i+1, 'lr'[sd > 0], n), weld([(x+sd*26, a, .8), (x+sd*26, b, .8)], 5, False, 16), 'solder', F(), 'Solder line on the floor', 'joins tape and foil')
    # boards, cut to size, scuffed corners, never quite in line
    BD = [(-1470, -310, 1220, 1240, .5), (-1466, 750, 1220, 770, -.6), (-2708, -690, 1200, 2420, -.7), (-2712, 830, 1190, 540, .8), (1468, -1105, 1220, 2290, -.6), (1466, 700, 1220, 1220, .5), (2538, -640, 890, 2430, .4), (575, -1180, 430, 1230, 1.3), (-612, -1040, 370, 900, -1.2), (-2690, -2690, 1220, 1500, 1.4), (2560, 960, 840, 660, -.9), (-1420, -2830, 1220, 1330, -.8), (1468, -2960, 1220, 1360, .5), (2545, -2970, 890, 2060, -.3)]
    for i, (x, y, w, l, a) in enumerate(BD):
        s = rb(w, l, 12, (0, 0, 6), 1.2)
        for q in range(5):                                                                              # worn corners and dents
            sx, sy = R.choice((-1, 1)), R.choice((-1, 1)); s = s-cyl(R.uniform(10, 30), 4+j(3), 20, n=12).translate((sx*(w/2+R.uniform(0, 8)), sy*R.uniform(.1, .5)*l, 0))
        s = s-union([box(R.uniform(60, 220), 1.6, 2, (0, 0, 12.2)).rotate((0, 0, R.uniform(0, 180))).translate((j(w*.3), j(l*.4), 0)) for q in range(6)]); M = F(x, y, .95, a); add('board_%d' % (i+1), s, 'plywood', M, 'Protective plywood board', 'spreads the load and saves the copper'); S.fit('board_screw', 'board_%d' % (i+1))
        for u in (-1, 0, 1):
            n = max(2, round(l/380))
            for v in range(n+1):
                if u == 0 and v % 2: continue
                scr('board_screw', M@at(u*(w/2-28)+j(8), -l/2+30+v*(l-60)/n+j(9), 12.05))
        for q in range(3): S.fit('board_screw', 'slab_%d' % (q+1))
    S.fits += [('board_screw', 'slab_%d' % k) for k in range(1, 7)]+[('board_screw', 'floor_foil_%d%s' % (i, q)) for i in range(1, 8) for q in 'abc']+[('board_screw', 'floor_tape_%d' % i) for i in range(1, 7)]
    # steel track from the opening to the feet
    s = plate(rect(1240, 240), 8, [(x, y, 9) for x in (-590, 590) for y in (-90, 90)], r=6)-union([box(R.uniform(100, 500), 1.2, 1, (j(200), j(100), 8)).rotate((0, 0, j(4))) for q in range(8)]); add('track_plate', s, 'steel_rolled', [F(x, y+j(5), 13.1, j(.6)) for y in (-380, 380) for x in (-1482, -2735)], 'Steel track plate', 'path of the skates')
    lk = plate(rect(150, 40), 5, [(-55, 0, 5), (55, 0, 5)], r=5)
# ---------------------------------------------------------------- machine skates and jacks
def skates():
    fr = box(300, 12, 84, (0, 102, 0))+box(300, 12, 84, (0, -102, 0))+box(12, 200, 60, (-144, 0, 8))+box(12, 200, 60, (144, 0, 8))+rb(300, 216, 12, (0, 0, 46), 2)
    fr = mv(fr, 0, 0, 62)-union([zy(cyl(10.2, -120, 120, n=20)).translate((x, 0, 42)) for x in (-96, -32, 32, 96)])-union([zy(cyl(16, 90, 120, n=20)).translate((x, 0, 84)) for x in (-64, 64)])
    ear = union([box(10, 26, 50, (-155, y, 62))-zy(cyl(8.2, -20, 20, n=16)).translate((-160, y, 70)) for y in (-34, 34)]); lug = union([rb(46, 12, 46, (-172, y, 62), 3)-zy(cyl(8.3, -20, 20, n=16)).translate((-180, y, 62)) for y in (-26, 26)]); fr = fr+lug
    PL = [F(-622, -25, 1.05, 186), F(-618, 745, 1.05, 172), F(1300, -1500, 13.1, 90), F(1020, -1560, 13.1, 96)]
    add('skate_frame', fr, 'pvc_green', PL, 'Machine skate, frame', 'carries a quarter of the magnet on rollers')
    ro = zy(rev([(10.4, -80), (36, -80), (38, -77), (38, 77), (36, 80), (10.4, 80)], 36)); X = (-96, -32, 32, 96); ro = zy(rev([(10.4, -80), (28, -80), (30, -77), (30, 77), (28, 80), (10.4, 80)], 32))
    add('skate_roller', ro, 'steel_turned', [M@at(x, 0, 42-11.9, 0, 0, 0)@at() for M in PL for x in X], 'Skate roller', 'rolls on the track'); add('skate_axle', zy(chamfer_cyl(10, -118, 118, 1.5)), 'steel_ground', [M@at(x, 0, 42-11.9) for M in PL for x in X], 'Roller axle', 'carries the roller')
    add('skate_clip', zy(ring(7, 15, 0, 2.5, 20))-box(6, 10, 20, (0, 0, 12)), 'steel_rolled', [M@at(x, 112 if s > 0 else -114.5, 30.1) for M in PL for x in X for s in (-1, 1)], 'Axle clip', 'keeps the axle in'); S.fit('skate_clip', 'skate_axle')
    add('skate_turntable', rev([(14, 0), (78, 0), (80, 2), (80, 14), (76, 18), (14, 18)], 60), 'steel_turned', [M@at(z=114-0) for M in PL], 'Turntable', 'lets the skate steer under load'); d = rev([(0, 0), (70, 0), (72, 2), (72, 9), (70, 11), (0, 11)], 48)-union([box(6, 150, 5, (x, 0, 11)) for x in (-50, -30, -10, 10, 30, 50)]); add('skate_pad', d, 'rubber', [M@at(z=132, rz=R.uniform(0, 90)) for M in PL], 'Rubber pad', 'does not slip on the foot')
    add('skate_pin', cyl(7.8, -36, 36, n=16)+chamfer_cyl(13, 33, 40, 1.5), 'steel_ground', [M@at(-180, 0, 62)@at(rx=90) for M in PL], 'Pin of the steering bar', 'joint of the bar'); add('skate_label', plate(rect(110, 30), .6, r=3), 'label', [M@at(0, -108.1, 66)@at(rx=90) for M in PL]+[M@at(0, 108.1, 66)@at(rx=-90, ry=180)@at() for M in PL][:0], 'Load label', 'says how much the skate carries'); add('skate_print', lines(96, 22, 3, .3, 3, 3), 'plastic_black', [M@at(0, -108.7, 66)@at(rx=90) for M in PL], 'Print on the label', 'readable text')
    for M in PL:
        for a in range(4): scr('bolt_m8', M@at(z=132-.1)@at(*pol(0, 0))@at(110*(1 if a in (0, 1) else -1), 80*(1 if a in (0, 2) else -1), -18-.0)); 
    # steering bar on two skates
    bar = pipe([(0, 0, 0), (0, 0, 900)], 13, 9, 0, 20)+rb(20, 38, 60, (0, 0, -10), 3)+pipe([(0, -90, 900), (0, 90, 900)], 11, 0, 0, 18)-zy(cyl(8.3, -40, 40, n=16)).translate((0, 0, -20)); g = zy(rev([(11.1, 0), (15, 1), (16, 6), (14, 14), (16, 22), (14, 30), (16, 38), (14, 46), (16, 54), (15, 60), (11.1, 60)], 20))
    for i, (M, t) in enumerate(((PL[2], -62), (PL[3], -80))): B = M@at(-180, 0, 62)@at(ry=t)@at(0, 0, 20); P['_bar'].append(B); P['_grip'] += [B@at(0, 32, 900), B@at(0, -92, 900)]
    add('steering_bar', bar, 'paint_dark', P.pop('_bar'), 'Steering bar', 'pulls and steers the skate'); add('steering_grip', g, 'rubber', P.pop('_grip'), 'Grip', 'for the hands')
    # toe jacks: body, piston with toe, wheels, pump lever, handle, hose
    J = [F(2400, -3150, 13.1, 171), F(2400, -3400, 13.1, 165)]
    b = rb(150, 170, 26, (20, 0, 13), 3)+rb(96, 120, 190, (30, 0, 115), 8)+union([rb(110, 14, 120, (20, y, 70), 4) for y in (-66, 66)]); add('jack_body', b-cyl(26, 60, 300, n=32).translate((30, 0, 0)), 'paint_dark', J, 'Hydraulic toe jack, body', 'lifts the foot of the magnet to free the skates')
    add('jack_piston', chamfer_cyl(25.6, 62, 250, 2), 'steel_ground', [M@at(30) for M in J], 'Jack piston', 'polished and oiled'); S.fit('jack_piston', 'jack_body')
    t = rb(120, 104, 24, (20, 0, 262), 4)+rb(20, 104, 232, (-34, 0, 152), 3)+rb(78, 96, 24, (-72, 0, 48), 4); add('jack_toe', t, 'steel_cast', J, 'Jack toe and head', 'goes under the load'); S.fit('jack_toe', 'jack_body')
    add('jack_socket', tube((86, 40, 60), (128, 40, 92), 15, 11.2, 20)+rb(40, 34, 40, (88, 40, 52), 4), 'steel_cast', J, 'Pump socket', 'takes the handle'); S.fit('jack_socket', 'jack_body'); add('jack_handle', tube((104, 40, 73.8), (640, 40, 482), 11, 8, 20), 'zinc', J, 'Pump handle', 'pumps the jack up'); S.fit('jack_handle', 'jack_socket'); add('jack_grip', tube((560, 40, 421.2), (643, 40, 484.4), 14, 11, 20), 'rubber', J, 'Handle grip', 'for the hand'); S.fit('jack_grip', 'jack_handle')
    add('jack_valve', tube((78, -38, 60), (112, -38, 60), 6, 0, 14)+zx(ngon(12, 26, 0, 9)).translate((112, -38, 60)), 'brass', J, 'Release valve', 'lets the load down slowly'); S.fit('jack_valve', 'jack_body')
    for M in J: 
        for y in (-73.1, 73.1): hb('10', M@at(20, y, 100)@at(rx=90 if y < 0 else -90))
    S.fits += [('bolt_m10', 'jack_body'), ('bolt_m8', 'skate_frame')]
# ---------------------------------------------------------------- tools
def toolbox():
    M = F(2060, -2600, 13.1, 24); w, d, h = 520, 230, 210; t = 2
    b = rb(w, d, h, (0, 0, h/2), 8)-box(w-2*t, d-2*t, h, (0, 0, h/2+t)); b = b+box(w+6, 6, 8, (0, d/2, h-6))+box(w+6, 6, 8, (0, -d/2, h-6)); add('toolbox', b, 'paint_dark', M, 'Toolbox', 'open, in use')
    tr = rb(w-30, 104, 42, (0, 0, 21), 5)-box(w-34, 100, 60, (0, 0, 32))+union([box(1.6, 102, 34, (x, 0, 18)) for x in (-160, -60, 70, 150)]); TR = [M@at(0, -150, 262, 0), M@at(0, 150, 262, 0), M@at(0, -205, 330), M@at(0, 205, 330)]; add('tray', tr, 'paint_grey', TR, 'Tray of the toolbox', 'keeps small tools in order')
    ln = rb(22, 4, 190, (0, 0, 80), 1.2)-zy(cyl(4.2, -9, 9, n=12)).translate((0, 0, 0))-zy(cyl(4.2, -9, 9, n=12)).translate((0, 0, 160)); add('tray_link', ln, 'steel_rolled', [M@at(s*(w/2+3.2+(q % 2)*4.2-0), sy*(60+q*62), 150+q*52, 0, 0, 90)@at(ry=sy*s*(22)) for s in (-1, 1) for sy in (-1, 1) for q in (0, 1)], 'Tray link', 'swings the tray out'); S.fit('tray_link', 'toolbox'); S.fit('tray_link', 'tray'); add('tray_pin', zy(cyl(4, -23, 23, n=12)), 'zinc', [M@at(s*(w/2+3.2+(q % 2)*4.2-0), sy*(60+q*62), 150+q*52, 0, 0, 90)@at(ry=sy*s*(22))@at(z=e) for s in (-1, 1) for sy in (-1, 1) for q in (0, 1) for e in (0, 160)], 'Pin of the tray link', 'joint of the trays'); S.fits += [('tray_pin', q) for q in ('tray_link', 'tray', 'toolbox')]
    hd = pipe([(-w/2+20, 0, 214), (-w/2+20, 0, 300), (w/2-20, 0, 300), (w/2-20, 0, 214)], 7, 0, 30, 14); add('box_handle', hd, 'steel_rolled', [M@at(0, s*(d/2+12), 6)@at(rx=s*-28)@at(z=-60) for s in ()] or M@at(0, 0, -100), 'Handle of the toolbox', 'carries the box')
    # spanners in four sizes, sockets, screwdrivers, hammer, pliers
    def spanner(d):
        l = 12*d; o = plate([(-l/2, -.42*d), (l/2, -.42*d), (l/2, .42*d), (-l/2, .42*d)], .42*d, z0=-.21*d)-box(l*.7, .4*d, .2*d, (0, 0, .21*d))-box(l*.7, .4*d, .2*d, (0, 0, -.21*d)); h1 = cyl(1.1*d, -.3*d, .3*d, n=28).translate((-l/2-.5*d, 0, 0))-box(2.2*d, 1.02*d, 2*d, (-l/2-1.3*d, 0, 0)).rotate((0, 0, 0)); h2 = cyl(.85*d, -.35*d, .35*d, n=28).translate((l/2+.5*d, 0, 0))-cyl(.56*d, -d, d, n=12).translate((l/2+.5*d, 0, 0)); return o+h1+h2
    for i, d_ in enumerate((13, 17, 19, 24, 30)): add('spanner_%d' % d_, spanner(d_), 'nickel', [[TR[0]@at(-40+i*8, -34+i*16, 9+.3*d_, 0, 0, j(5))], [TR[0]@at(20, -10, 9+.3*d_+16, 0, 0, 8)], [M@at(-60, 20, 14, 0, 0, 12)], [F(-1060, -700, 13.2+7.4, 20)], [F(-1560, -600, 13.2+9.2, 8)]][i], 'Spanner %d mm' % d_, 'turns the bolts of the feet')
    so = lambda d: rev([(0, 0), (.72*d, 0), (.72*d, 1.5*d), (0, 1.5*d)], 24)-ngon(6, 1.02*d, .7*d, 2*d)-box(9.6, 9.6, 1.2*d, (0, 0, 0))
    for d_ in (10, 13, 16, 18, 21, 24): add('socket_%d' % d_, so(d_), 'nickel', [TR[1]@at(-225+d_*17-120, -20+j(4), 2.2)]+([F(-1430+d_*9, -660+d_*2, 13.1)] if d_ > 15 else []), 'Socket %d mm' % d_, 'fits the ratchet')
    dr = rev([(0, 0), (3, 0), (3, 90), (9, 92), (13, 100), (11, 112), (14, 130), (14, 170), (10, 186), (0, 188)], 14); add('screwdriver', dr, 'plastic_black', [TR[2]@at(-230, -30+q*22, 14)@at(ry=90)@at(rz=j(5)) for q in range(3)]+[TR[3]@at(-150+q*4, -28+q*26, 15)@at(ry=90) for q in range(3)]+[F(-1480, -760, 27, 20)@at(ry=90)], 'Screwdriver', 'for the lining')
    add('hammer_head', rb(110, 26, 26, (0, 0, 0), 4)+zx(chamfer_cyl(14, 48, 66, 2)), 'steel_cast', M@at(60, -30, 180, 8, 0, 20), 'Hammer head', 'steel, stays outside once the magnet is on'); add('hammer_shaft', put(rev([(0, 0), (10, 0), (9, 120), (13, 250), (12, 290), (0, 292)], 16).scale((1, .8, 1)), at(rx=90)), 'wood', M@at(60, -30, 180, 8, 0, 20)@at(0, 8, 0)@at(rz=180), 'Hammer shaft', 'ash'); S.fit('hammer_head', 'hammer_shaft'); S.fit('hammer_shaft', 'toolbox')
    # torque wrench on the board
    T = F(-1300, -560, 13.3+13, -10); add('torque_wrench', zx(rev([(0, 0), (11, 0), (11, 260), (13, 262), (13, 300), (17, 306), (16, 330), (17, 352), (16, 376), (17, 400), (14, 420), (0, 422)], 24))+zx(cyl(0.1, 0, 1, n=8)), 'steel_ground', T, 'Torque wrench', 'tightens the foot bolts to the drawing'); add('torque_head', rev([(0, -13), (22, -13), (25, -10), (25, 10), (22, 13), (0, 13)], 32)+rb(36, 20, 20, (18, 0, 0), 3)+box(12.5, 12.5, 24, (0, 0, -20+4)), 'nickel', T@at(-22), 'Ratchet head', 'holds the socket'); S.fit('torque_wrench', 'torque_head'); S.fit('torque_head', 'board_1'); add('torque_scale', ring(13.1, 13.5, 0, 34, 24), 'label', T@at(264)@at(ry=90), 'Torque scale', 'shows the set value')
    # tape rolls and copper tape
    tp = lambda w: rev([(38, 0), (52, 0), (53, .6), (53, w-.6), (52, w), (38, w)], 60); co = lambda w: ring(35, 38, -.5, w+.5, 48)
    add('tape_roll', tp(48), 'vinyl', [F(-1290, -860, 13.2), M@at(-150, 30, 4)], 'Black tape roll', 'holds the boards'); add('duct_tape', tp(48), 'paint_yellow', [F(2250, -3540, 13.2), TR[3]@at(120, 0, 5)], 'Yellow marking tape', 'marks the way of the magnet'); add('tape_core', co(48), 'wood', [F(-1290, -860, 13.7), M@at(-150, 30, 4.5), F(2250, -3540, 13.7), TR[3]@at(120, 0, 5.5)], 'Card core', 'inside the roll')
    cr = rev([(40, 0), (86, 0), (86, 60), (40, 60)], 72); CR = [F(2420, -1680, 13.1+954.4, 3)@at(-250, 400), F(2550, -2920, 13.3), F(2330, -2950, 13.3), F(2556, -2914, 13.3+61.5)]; add('copper_roll', cr, 'copper_tape', CR, 'Roll of copper tape', 'for the seams of the shield'); add('copper_core', ring(35, 40, -1, 61, 40), 'wood', [m@at(z=.5+.6) for m in CR], 'Card core of the copper roll', 'inside the roll'); t = np.linspace(0, 1, 40); add('copper_tail', sweep(np.c_[86+240*t, -2-40*t**2, 31+0*t], [(-.4, -28), (.4, -28), (.4, 28), (-.4, 28)], up=(0, 0, 1)), 'copper_tape', [CR[2]@at(rz=200)], 'Loose end of the tape', 'just used'); S.fit('copper_tail', 'copper_roll')
    # box of screws
    B = F(-1110, -850, 13.2, -14); add('screw_box', rb(180, 120, 62, (0, 0, 31), 2)-box(176, 116, 80, (0, 0, 42)), 'wood', B, 'Box of screws', 'card box, open'); add('screw_box_lid', rb(182, 122, 1.8, (0, 0, 0), .4), 'wood', B@at(0, 108, 24, 0)@at(rx=-24), 'Lid of the box', 'torn open')
    ws = put(rev([(0, -22), (1.8, -18), (1.8, -3), (4.4, 0), (0, .2)], 8), at()); M_ = []
    for q in range(150): M_.append(B@at(j(76), j(46), R.uniform(6, 40), R.uniform(60, 120), R.uniform(0, 30), R.uniform(0, 360)))
    for q in range(16): M_.append(F(-1110+j(160), -845+j(72), 13.0+3.4, R.uniform(0, 360))@at(rx=84))
    add('loose_screw', ws, 'zinc', M_, 'Loose screw', 'for boards and lining'); S.fit('loose_screw', 'loose_screw'); S.fit('loose_screw', 'screw_box')
def rigging():
    # ratchet strap in a heap, shackles, slings
    def web(pts, w=50, t=2.2, n=140): return sweep(spline(pts, n), [(-t/2, -w/2), (t/2, -w/2), (t/2, w/2), (-t/2, w/2)], up=(0, 0, 1))
    a = np.linspace(0, 6.5*2*math.pi, 200); rr = 42+a*2.0; add('strap_coil', sweep(np.c_[rr*np.cos(a)*1.1, rr*np.sin(a), 0*a], [(-1.1, -24), (1.1, -24), (1.1, 24), (-1.1, 24)], up=(0, 0, 1)), 'cable_grey', [F(1700, -3420, 13.2+25, 0), F(1230, -900, 13.2+25, 40)], 'Lashing strap, coiled', 'held the magnet on the lorry')
    b = rb(150, 60, 6, (0, 0, 3), 1)-box(110, 40, 20, (10, 0, 0))+union([rb(120, 4, 36, (0, y, 18), 1.2) for y in (-28, 28)]); BU = [F(-735, -960, 13.4, 80), F(1390, -800, 13.4, -30)]; add('ratchet_frame', b, 'zinc', BU, 'Ratchet buckle, frame', 'tightens the strap'); add('ratchet_wheel', zy(union([ngon(9, 38, y, y+3) for y in (-24, 21)]+[cyl(10, -31, 31, n=16)])), 'zinc', [M@at(20, 0, 24) for M in BU], 'Ratchet wheel', 'nine teeth'); S.fit('ratchet_wheel', 'ratchet_frame'); add('ratchet_lever', union([rb(130, 4, 24, (45, y, 0), 1.2) for y in (-34, 34)])+rb(22, 72, 20, (112, 0, 0), 5), 'zinc', [M@at(20, 0, 28)@at(ry=-24) for M in BU], 'Ratchet lever', 'long handle'); S.fit('ratchet_lever', 'ratchet_wheel'); S.fit('ratchet_lever', 'ratchet_frame')
    sh = pipe([(-26, 0, 0), (-26, 0, 34), (-34, 0, 60), (0, 0, 104), (34, 0, 60), (26, 0, 34), (26, 0, 0)], 9, 0, 22, 16)+union([zx(cyl(17, x-8, x+8, 0, 24)) for x in (-26, 26)])-zx(cyl(10, -50, 50, n=20)); SH = [F(-170, -1000, 18, 10)@at(rx=90), F(-40, -1040, 18, 75)@at(rx=90), F(640, -1330, 30.1, -40)@at(rx=90)]; SH = [m@at(y=0) for m in SH]; add('shackle', sh, 'zinc', SH, 'Bow shackle', 'joined sling and lifting eye'); add('shackle_pin', zx(cyl(9.6, -40, 38, n=20)+ngon(6, 26, 38, 50)), 'zinc', SH, 'Shackle pin', 'screwed into the bow'); S.fit('shackle', 'shackle_pin')
    # crate with straps
    C = F(2420, -1680, 13.1, 3); w, d, h = 780, 1050, 845; pl = rb(w, 92, 18, (0, 0, 0), 1.5); q = [C@at(0, -d/2+48+k*106.2+j(1.5), 100, 0, 0, j(.3)) for k in range(10)]+[C@at(0, -d/2+48+k*106.2+j(1.5), 100+h, 0, 0, j(.4)) for k in range(10)]; add('crate_slat', pl, 'wood', q, 'Crate board, top and bottom', 'transport crate of the covers hardware')
    sd = rb(18, d, 92, (0, 0, 0), 1.5); add('crate_side', sd, 'wood', [C@at(s*(w/2-10), j(2), 158+k*104.5+j(1.5), j(.2)) for s in (-1, 1) for k in range(8)], 'Crate board, side', 'transport crate'); en = rb(w-38.6, 18, 92, (0, 0, 0), 1.5); add('crate_end', en, 'wood', [C@at(0, s*(d/2-10), 158+k*104.5+j(1.5), 0, j(.2)) for s in (-1, 1) for k in range(8)], 'Crate board, end', 'transport crate')
    add('crate_batten', rb(20, 70, 800, (0, 0, 0), 2), 'wood', [C@at(s*(w/2+10), y, 530) for s in (-1, 1) for y in (-420, 0, 420)], 'Crate batten', 'ties the boards'); add('crate_runner', rb(90, d, 90.4, (0, 0, 0), 3), 'wood', [C@at(x, 0, 45.4) for x in (-330, 0, 330)], 'Crate runner', 'room for the forks')
    for s in (-1, 1):
        for y in (-420, 0, 420):
            for k in range(8):
                for e in (-20, 20): scr('board_screw', C@at(s*(w/2+20.1), y+e+j(3), 158+k*104.5+j(9))@at(ry=90*s))
    for m in ('crate_batten', 'crate_side', 'crate_slat'): S.fit('board_screw', m)
    st = (rb(w+46, 32, h+148-40, (0, 0, 0), 3)-box(w+44, 50, h+106, (0, 0, 0))); add('crate_strap', st, 'paint_dark', [C@at(0, y, 90+h/2+7) for y in (-210, 230)], 'Steel strap round the crate', 'keeps it closed'); S.fit('crate_strap', 'crate_runner'); S.fit('crate_strap', 'crate_slat'); add('strap_seal', rb(46, 34, 5, (0, 0, 0), 1), 'zinc', [C@at(100, y, 90+h/2+7+(h+108)/2) for y in (-210, 230)], 'Strap seal', 'crimped'); S.fit('strap_seal', 'crate_strap')
    # cable drum
    D = F(2500, 930, 416, 12); fl = zy(rev([(45, 0), (400, 0), (403, 3), (403, 22), (400, 25), (45, 25)], 72)); add('drum_flange', fl, 'plywood', [D@at(y=185), D@at(y=-210)], 'Flange of the cable drum', 'rolls on the floor'); add('drum_core', zy(cyl(170, -185, 185, 45, 48)), 'wood', D, 'Core of the cable drum', 'carries the cable'); a = np.linspace(0, 11*2*math.pi, 11*44); 
    for q in range(3): add('drum_cable_%d' % (q+1), sweep(np.c_[(184+27*q)*np.cos(a), (-150 if q % 2 == 0 else 150)*(1-a/a[-1]*2), (184+27*q)*np.sin(a)], circ(13.2, 8)), 'pvc_black', D, 'Cable on the drum, layer %d' % (q+1), 'power cable for the compressor'); 
    S.fits += [('drum_cable_1', 'drum_core'), ('drum_cable_1', 'drum_cable_2'), ('drum_cable_2', 'drum_cable_3')]
    for y, r_ in ((210, -90), (-210, 90)):
        for q in range(6): x, z, _ = pol(110, 60*q); hb('12', D@at(x, y, z)@at(rx=r_))
    S.fits += [('bolt_m12', 'drum_flange'), ('bolt_m12', 'drum_core')]
def ladder():
    """step ladder, two legs of box section, six treads"""
    Lm = F(2692, -3480, 15.5, 89)@at(rx=5); h = 1750; a = 0; rail = lambda x0, y0, x1: tube((0, 0, 0), (1, 0, 0), 1)
    def leg(x, y0, s): s_ = rb(26, 62, 1800, (0, 0, 900), 3)-box(22, 58, 1900, (0, 0, 900)); return s_
    FR = [Lm@at(x, 34, 24) for x in (-215, 215)]; BK = [Lm@at(x, -34, 24) for x in (-250, 250)]
    add('ladder_rail', leg(0, 0, 1), 'alu_sheet', FR+BK, 'Ladder rail', 'box section, thin wall'); add('ladder_foot', rb(36, 74, 50, (0, 0, 3), 6), 'rubber', FR+BK, 'Ladder foot', 'ribbed rubber'); S.fit('ladder_foot', 'ladder_rail')
    tr = rb(404, 84, 22, (0, 0, 0), 2)-box(410, 78, 16, (0, 0, -5))-union([box(380, 3, 4, (0, y, 11)) for y in range(-34, 35, 8)]); add('ladder_tread', tr, 'alu_milled', [Lm@at(0, 34, 24)@at(0, 0, 250+260*k)@at(rx=-14) for k in range(6)], 'Ladder tread', 'ribbed step'); S.fit('ladder_tread', 'ladder_rail')
    add('ladder_brace', rb(474, 3, 34, (0, 0, 0), 1), 'alu_sheet', [Lm@at(0, -34, 24)@at(0, -33, 300+420*k) for k in range(4)], 'Ladder brace', 'keeps the back legs square'); add('ladder_top', rb(520, 260, 34, (0, 0, 0), 9), 'plastic_black', Lm@at(0, 0, 1842), 'Ladder top', 'holds tools'); S.fit('ladder_top', 'ladder_rail')
    for M in FR:
        s = -1 if M is FR[0] else 1
        for k in range(6):
            for e in (-20, 20): scr('rivet', M@at(s*13, e, 250+260*k)@at(ry=90*s))
    for x in (-250, 250):
        for k in range(4):
            for e in (-9, 9): scr('rivet', Lm@at(0, -34, 24)@at(x*.93, -34.5, 300+420*k+e)@at(rx=90))
    add('ladder_strut', union([tube((x, 34, 700), (x, -34, 700), 5, 0, 12) for x in (-233, 233)]), 'steel_rolled', Lm, 'Spreader', 'keeps the ladder from sliding apart'); S.fit('ladder_strut', 'ladder_rail'); S.fits += [('rivet', 'ladder_rail'), ('rivet', 'ladder_tread'), ('rivet', 'ladder_brace')]
    # work light on a tripod
    T = F(1400, -4030, .5, 260); 
    for k in range(1): add('tripod_leg', tube((0, 0, 760), (560, 0, 12), 13, 11, 18)+tube((40, 0, 706), (40.1, 0, 707), 1), 'zinc', [T@at(rz=120*q+10) for q in range(3)], 'Tripod leg', 'steel tube'); add('tripod_shoe', put(cyl(17, -2, 40, 0, 18), frame((560, 0, 12), (-560, 0, 748))), 'rubber', [T@at(rz=120*q+10) for q in range(3)], 'Rubber shoe', 'saves the floor'); S.fit('tripod_shoe', 'tripod_leg'); add('tripod_strut', tube((26, 0, 330), (330, 0, 319+0), 6, 0, 12), 'zinc', [T@at(rz=120*q+10) for q in range(3)], 'Tripod strut', 'spreads the legs'); S.fit('tripod_strut', 'tripod_leg')
    add('tripod_mast', cyl(17, 250, 1200, 14, 24)+cyl(12, 1100, 1720, 0, 20), 'zinc', T, 'Mast', 'slides up'); add('tripod_hub', rev([(17.2, 730), (34, 730), (38, 736), (38, 790), (34, 796), (17.2, 796)], 28)+rev([(17.2, 312), (28, 312), (28, 346), (17.2, 346)], 24)+rev([(12.2, 1190), (24, 1190), (24, 1236), (12.2, 1236)], 24), 'plastic_black', T, 'Clamping collars', 'lock the mast'); S.fit('tripod_hub', 'tripod_leg'); S.fit('tripod_hub', 'tripod_mast'); S.fit('tripod_hub', 'tripod_strut'); add('tripod_knob', tube((36, 0, 0), (62, 0, 0), 5, 0, 10)+zx(ngon(5, 34, 60, 78)), 'plastic_black', [T@at(rz=70)@at(z=762), T@at(rz=95)@at(-14, 0, 1213)], 'Knob', 'turned by hand'); S.fit('tripod_knob', 'tripod_hub')
    add('lamp_bar', rb(620, 30, 30, (0, 0, 1735), 3), 'zinc', T, 'Lamp bar', 'carries both lamps'); S.fit('lamp_bar', 'tripod_mast'); LH = [T@at(x, -20, 1850, 14+j(5), 0, j(8)) for x in (-190, 190)]; hz = rb(250, 60, 190, (0, 0, 0), 8)-box(222, 40, 162, (0, -20, 0))+union([rb(240, 26, 4, (0, 38, z), 1) for z in range(-80, 81, 16)]); add('lamp_housing', hz, 'paint_dark', LH, 'Lamp housing', 'cooling fins on the back'); add('lamp_glass', box(224, 4, 164, (0, -24, 0)), 'glass', LH, 'Lamp glass', 'toughened'); S.fit('lamp_glass', 'lamp_housing'); add('lamp_reflector', rb(216, 3, 156, (0, -4, 0), .8), 'alu_sheet', LH, 'Reflector', 'spreads the light'); add('lamp_led', rb(18, 2, 18, (0, 0, 0), .5), 'label', [m@at(x, -6.4, z) for m in LH for x in (-75, -25, 25, 75) for z in (-45, 0, 45)], 'Light source', 'switched off, daylight is enough'); S.fit('lamp_led', 'lamp_reflector')
    add('lamp_yoke', pipe([(-134, 0, 0), (-134, 0, -108), (134, 0, -108), (134, 0, 0)], 6, 0, 16, 12), 'steel_rolled', [T@at(x, -20, 1852) for x in (-190, 190)], 'Lamp yoke', 'tilts the lamp'); S.fit('lamp_yoke', 'lamp_bar'); S.fit('lamp_yoke', 'lamp_housing'); add('lamp_guard', union([tube((x, -31.4, -90), (x, -31.4, 90), 1.8, 0, 8) for x in range(-105, 106, 30)]+[tube((-118, -31.4, z), (118, -31.4, z), 1.8, 0, 8) for z in (-90, -30, 30, 90)]), 'zinc', LH, 'Wire guard', 'protects the glass'); add('lamp_cable', cable([(-190, 40, 1840), (-120, 60, 1660), (20, 40, 1500), (30, 30, 900), (60, 80, 300), (300, 300, 8), (520, 160, 8), (430, -160, 8), (180, -260, 8), (-160, -420, 8)], 5, 120, 8), 'pvc_black', T, 'Lamp cable', 'to the socket')
def pump():
    M = F(1300, -2950, 13.1, -80)
    add('trolley_deck', rb(520, 760, 4, (0, 0, 190), 1)+union([rb(520, 4, 40, (0, y, 208), 1) for y in (-378, 378)]+[rb(4, 760, 40, (x, 0, 208), 1) for x in (-258, 258)])+union([rb(30, 700, 26, (x, 0, 176), 2) for x in (-180, 180)]), 'paint_grey', M, 'Trolley deck', 'carries the vacuum pump'); add('trolley_handle', pipe([(-235, 360, 190), (-235, 400, 960), (235, 400, 960), (235, 360, 190)], 15, 12, 60, 20), 'zinc', M, 'Trolley handle', 'pushes the trolley'); S.fit('trolley_handle', 'trolley_deck'); W = [M@at(x, y, 0, 0, 0, j(60)) for x in (-205, 205) for y in (-310, 310)]
    add('castor_wheel', zy(rev([(8, -16), (44, -16), (62, -20), (75, -14), (75, 14), (62, 20), (44, 16), (8, 16)], 36)).translate((36, 0, 75)), 'rubber', W, 'Castor wheel', 'rolls on the boards'); add('castor_fork', union([rb(60, 4, 96, (22, y, 116), 1.5) for y in (-24, 24)])+rb(70, 52, 5, (8, 0, 161.5), 1)+cyl(24, 160, 186-23, 0, 24)+zy(cyl(7, -30, 30, n=14)).translate((36, 0, 75)), 'zinc', W, 'Castor fork', 'turns under the deck'); S.fit('castor_fork', 'castor_wheel'); add('castor_plate', rb(80, 80, 5, (0, 0, 165.5), 1)+cyl(20, 150, 188, 0, 20), 'zinc', W, 'Castor plate', 'bolted under the deck'); S.fit('castor_plate', 'castor_fork'); S.fit('castor_plate', 'trolley_deck'); S.fit('castor_fork', 'trolley_deck')
    # rotary pump: motor with fins, lantern, oil case, sight glass, inlet flange, exhaust filter, gas ballast
    mo = zy(rev([(0, 0), (88, 0), (92, 5), (92, 230), (86, 238), (0, 238)], 48)); mo = mo+union([zy(box(4, 22, 210, (0, 0, 120))).rotate((0, 0, 0)).translate((0, 0, 0)) for _ in ()] or [put(rb(3.2, 208, 24, (0, 124, 98), .8), at(ry=q*15)) for q in range(24)]); PM = M@at(-60, 50, 322); add('pump_motor', mo, 'paint_dark', PM, 'Pump motor with fins', 'drives the vacuum pump'); add('pump_fan', zy(rev([(0, 238), (104, 238), (108, 244), (108, 290), (96, 304), (0, 304)], 48))-union([zy(cyl(5, 290, 310, n=10)).translate((*pol(r_, q*360/n_)[:1], 0, pol(r_, q*360/n_)[1])) for r_, n_ in ((24, 6), (46, 12), (68, 18), (86, 24)) for q in range(n_)]), 'plastic_black', PM, 'Fan cover', 'cools the motor'); S.fit('pump_fan', 'pump_motor')
    add('pump_box', rb(110, 90, 60, (0, 110, 128), 8), 'plastic_black', PM, 'Terminal box', 'motor connection'); S.fit('pump_box', 'pump_motor'); ca = rb(230, 330, 230, (0, -175, 0), 16)+rb(250, 24, 250, (0, -14, 0), 6)+rb(250, 20, 250, (0, -334, 0), 6)+rb(190, 280, 16, (0, -175, -118), 3); add('pump_case', ca, 'paint_grey', PM, 'Pump oil case', 'cast housing'); S.fit('pump_case', 'pump_motor'); add('pump_sight', rev([(0, 0), (30, 0), (30, 8), (22, 12), (0, 12)], 32), 'glass', PM@at(-60, -344, -40)@at(rx=90), 'Oil sight glass', 'shows the level'); add('pump_sight_ring', ring(30.2, 38, 0, 14, 32), 'brass', PM@at(-60, -344, -40)@at(rx=90), 'Ring of the sight glass', 'screwed in')
    for x in (-112, 112):
        for z in (-112, 112): hb('8', PM@at(x, -344, z)@at(rx=90))
    add('pump_feet', union([rb(210, 30, 52, (0, y, -151.5), 3) for y in (-290, -60)]), 'rubber', PM@at(z=63.5-0), 'Rubber feet', 'keep the noise off the floor') if False else add('pump_feet', union([rb(210, 30, 4, (0, y, 0), 1) for y in (-290, -60)]), 'rubber', PM@at(z=-127.9), 'Rubber feet', 'keep the noise off the floor'); S.fit('pump_feet', 'pump_case'); S.fit('pump_feet', 'trolley_deck')
    add('pump_inlet', cyl(20, 110, 165, 17, 28)+ring(17, 27.5, 162, 170, 36), 'steel_turned', PM@at(40, -110), 'Inlet stub DN40', 'takes the vacuum hose'); S.fit('pump_inlet', 'pump_case'); add('inlet_clamp', ring(27.6, 36, 158, 176, 36)-box(8, 40, 40, (0, -34, 167))+zx(cyl(4, -26, 26, n=12)).translate((0, -40, 167))+union([rb(8, 18, 16, (x, -38, 167), 1.5) for x in (-9, 9)]), 'alu_milled', PM@at(40, -110), 'Clamp ring', 'closes the vacuum joint'); S.fit('inlet_clamp', 'pump_inlet'); add('pump_filter', rev([(0, 114), (22, 114), (22, 140), (48, 146), (52, 152), (52, 290), (44, 302), (0, 306)], 36), 'paint_dark', PM@at(-55, -240), 'Exhaust filter', 'catches the oil mist'); S.fit('pump_filter', 'pump_case')
    # hose: from the inlet round the handle, blanked end hangs ready
    p = [(-20, -60, 476), (-20, -60, 560), (0, -150, 700), (140, -160, 760), (215, 60, 800), (190, 330, 1010), (60, 402, 992), (-40, 440, 700), (60, 445, 480), (170, 440, 660), (90, 432, 880)]; q = spline(p, 420); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; add('vacuum_hose', sweep(q, circ(23, 14), scale=1-.09*(1-np.cos(2*math.pi*d/14))), 'steel_rolled', M, 'Corrugated vacuum hose', 'pumps the vacuum vessel; end blanked until it is needed'); S.fits += [('vacuum_hose', x) for x in ('trolley_handle', 'pump_inlet', 'inlet_clamp', 'vacuum_hose')]; e = q[-1]-q[-2]; add('hose_blank', ring(0, 27.5, 0, 8, 36) if False else cyl(28, -4, 12, 0, 36)+cyl(34, 1, 8, 0, 36), 'steel_turned', M@frame(q[-1], e), 'Blank flange', 'keeps dust out of the hose'); S.fit('hose_blank', 'vacuum_hose'); S.fit('hose_blank', 'trolley_handle')
    add('pump_gauge', rb(70, 60, 110, (0, 0, 0), 6), 'plastic_black', M@at(150, 200, 275, 0, 0, 20), 'Vacuum gauge', 'reads the pressure'); add('gauge_screen', rb(46, 2, 26, (0, 0, 0), .5), 'screen', M@at(150, 200, 275, 0, 0, 20)@at(0, -30.6, 24), 'Gauge screen', 'number display'); S.fit('gauge_screen', 'pump_gauge'); add('pump_plate', data_plate(80, 45), 'label', PM@at(-115.6, -160, 40)@at(ry=-90)@at(rz=90), 'Rating plate', 'volts and speed'); add('pump_cable', cable([(-60+40, 160+30, 433), (20, 200, 500), (150, 260, 330), (300, 300, 230), (330, 420, 26), (100, 620, 14), (-300, 700, 14), (-420, 900, 14)], 6, 90, 8), 'pvc_black', M, 'Pump cable', 'to the socket')
def dewar():
    M = F(2590, 130, 13.1, 200); r = 330
    add('dewar_body', rev([(0, 175), (150, 178), (260, 205), (r, 280), (r, 980), (322, 1050), (270, 1140), (180, 1205), (95, 1235), (62, 1240), (62, 1330), (0, 1330)], 96), 'steel_rolled', M, 'Helium dewar', 'liquid helium for the first fill'); add('dewar_band', ring(r+.2, r+3, 0, 46, 96), 'paint_dark', [M@at(z=z) for z in (330, 900)], 'Band', 'marks helium'); add('dewar_flange', ring(20, 88, 1330, 1346, 48)+ring(20, 70, 1346, 1358, 48), 'steel_turned', M, 'Neck flange', 'closed joint')
    for q in range(8): hb('8', M@at(*pol(78, 45*q)[:2], 1346))
    S.fits += [('bolt_m8', 'dewar_flange'), ('bolt_m8', 'dewar_body')]; add('dewar_neck', cyl(24, 1330, 1560, 18, 32)+cyl(36, 1500, 1516, 0, 32), 'steel_turned', M, 'Neck tube', 'takes the transfer line'); S.fit('dewar_neck', 'dewar_flange'); S.fit('dewar_neck', 'dewar_body'); vb = zx(rev([(0, 0), (9, 0), (9, 40), (15, 42), (15, 74), (9, 76), (9, 110), (12, 112), (12, 124), (0, 124)], 18))+cyl(8, 0, 52, 0, 16).translate((58, 0, 0)); V = [M@at(20, 0, 1420, 0, 0, a) for a in (20, 140)]+[M@at(20*0, 0, 1475, 0, 0, 260)]; V = [M@at(rz=a)@at(20, 0, z) for a, z in ((20, 1420), (140, 1430), (260, 1475))]; add('dewar_valve', vb, 'brass', V, 'Valve', 'fill, gas and pressure build-up'); S.fit('dewar_valve', 'dewar_neck'); add('valve_wheel', rev([(20, 50), (26, 47), (30, 52), (26, 58), (20, 56)], 28)+union([box(44, 7, 5, (0, 0, 53)).rotate((0, 0, a)) for a in (0, 60, 120)])+cyl(8, 48, 60, 0, 14), 'pvc_blue', [v@at(58) for v in V], 'Valve wheel', 'turned by hand'); S.fit('valve_wheel', 'dewar_valve')
    add('dewar_gauge', put(rev([(0, 0), (31, 0), (33, 3), (33, 22), (30, 24), (28, 22), (0, 22)], 36), at(rx=90)), 'steel_turned', M@at(rz=310)@at(75, 0, 1450), 'Pressure gauge', 'shows the dewar pressure'); add('gauge_dial', put(cyl(27.8, 22.1, 22.8, 0, 32), at(rx=90)), 'label', M@at(rz=310)@at(75, 0, 1450), 'Dial', 'zero to one bar'); add('gauge_stem', tube((18, 0, 1405), (76, 0, 1405), 5.5, 0, 12)+tube((75, -10, 1400), (75, -10, 1430), 6, 0, 12), 'brass', M@at(rz=310), 'Gauge stem', 'connects the gauge'); S.fit('gauge_stem', 'dewar_neck'); S.fit('gauge_stem', 'dewar_gauge')
    add('dewar_ring', pipe([(300*math.cos(t), 300*math.sin(t), 1290) for t in np.linspace(0, 2*math.pi*.999, 60)], 14, 0, 0, 14)+union([tube((*pol(300, a)[:2], 1290), (*pol(290, a)[:2], 1090), 10, 0, 14) for a in (30, 120, 210, 300)]), 'steel_rolled', M, 'Guard ring', 'handle and guard of the neck'); S.fit('dewar_ring', 'dewar_body'); add('dewar_base', ring(150, 300, 150, 176, 60)+union([rb(140, 60, 26, (*pol(290, a)[:2], 163), 3) if False else put(rb(160, 70, 26, (270, 0, 163), 3), at(rz=a)) for a in (45, 135, 225, 315)]), 'paint_dark', M, 'Base ring', 'carries the wheels'); S.fit('dewar_base', 'dewar_body'); D = [M@at(rz=a)@at(310, 0, -0, 0, 0, j(70)) for a in (45, 135, 225, 315)]
    add('dewar_wheel', zy(rev([(8, -15), (48, -16), (60, -13), (60, 13), (48, 16), (8, 15)], 32)).translate((28, 0, 60)), 'plastic_black', D, 'Dewar wheel', 'rolls to the machine'); add('dewar_fork', union([rb(50, 4, 90, (18, y, 92), 1.5) for y in (-21, 21)])+rb(62, 46, 5, (6, 0, 134), 1)+cyl(16, 130, 152, 0, 20)+zy(cyl(7.8, -27, 27, n=14)).translate((28, 0, 60)), 'zinc', D, 'Wheel fork', 'turns under the base'); S.fit('dewar_fork', 'dewar_wheel'); S.fit('dewar_fork', 'dewar_base')
def small():
    # broom, bucket, first aid, signs, drawings
    Bm = F(2872, -861, 13.6, 0)@at(ry=5.5)@at(rx=5.5); add('broom_stick', cyl(12, 75, 1450, 0, 16), 'wood', Bm, 'Broom stick', 'ash'); add('broom_head', rb(60, 400, 40, (0, 0, 78), 6), 'wood', Bm, 'Broom head', 'beech'); S.fit('broom_stick', 'broom_head'); add('broom_tuft', rev([(0, -62), (9, -60), (5, 0), (0, 0)], 8), 'pvc_red', [Bm@at(x, y, 58.5, j(5), j(5)) for x in (-16, 0, 16) for y in range(-180, 181, 24)], 'Bristle tuft', 'sweeps the floor'); S.fit('broom_tuft', 'broom_tuft')
    B = F(1710, -2040, 13.1, 40); add('bucket', rev([(0, 0), (105, 0), (140, 250), (146, 252), (146, 258), (137, 258), (102, 4), (0, 4)], 48), 'paint_dark', B, 'Bucket', 'for swarf and offcuts'); add('bucket_handle', sweep(np.array([(148*math.cos(t), 60*math.sin(t)*1.0, 240+130*math.sin(t)*-.2+0*t) for t in np.linspace(0, math.pi, 40)]), circ(2.5, 8)), 'zinc', B, 'Bucket handle', 'wire'); S.fit('bucket_handle', 'bucket'); add('offcut', rb(120, 14, 24, (0, 0, 0), 1), 'copper_bar', [B@at(j(14), j(14), 16+24.2*q, 0, 0, R.uniform(0, 180)) for q in range(5)], 'Copper offcut', 'thrown into the bucket'); S.fit('offcut', 'offcut')
    f = RW(125, 1480, 34.8, 1); add('first_aid', rb(380, 280, 120, (0, 0, 62), 14), 'pvc_green', f, 'First-aid box', 'on every site'); add('aid_cross', rb(110, 34, 1.4, (0, 0, 122.7), .4)+rb(34, 110, 1.4, (0, 0, 122.7), .4), 'label', f, 'White cross', 'marks the box'); S.fit('aid_cross', 'first_aid'); add('aid_latch', rb(40, 22, 10, (0, 0, 0), 3), 'plastic_white', [f@at(x, 141, 90) for x in (-120, 120)], 'Latch', 'closes the box'); S.fit('aid_latch', 'first_aid')
    SG = [RW(68, 1930, 34.8, -1.5), RW(420, 1915, 34.8, 1.2), LW(-2200, 1700, 3.2, 1), RW(-1450, 1890, 3.2, 2)]; T = tri_sign(230); add('sign_plate', plate(rect(280, 380), 1.5, [(x, y, 2.5) for x in (-128, 128) for y in (-178, 178)], r=12), 'label', SG, 'Warning sign', 'strong magnetic field'); add('sign_triangle', plate(T, .5, r=10), 'plastic_black', [m@at(0, 38, 1.5) for m in SG], 'Black edge of the triangle', 'warning sign'); add('sign_yellow', plate(tri_sign(192), .5, r=8), 'paint_yellow', [m@at(0, 38, 2.0) for m in SG], 'Yellow field', 'warning sign'); mg = (arc(16, 34, 0, .5, 180, 360)+box(18, 34, .5, (-25, 17, .25))+box(18, 34, .5, (25, 17, .25))); add('sign_magnet', mg, 'plastic_black', [m@at(0, 28, 2.5) for m in SG], 'Magnet symbol', 'strong field'); add('sign_text', lines(220, 80, 4, .4, 9, 5), 'plastic_black', [m@at(0, -120, 1.5) for m in SG], 'Text on the sign', 'no metal beyond this point')
    for m in SG:
        for x in (-128, 128):
            for y in (-178, 178): scr('panel_screw', m@at(x, y, 1.6))
    # board with printed drawings, leaning against the wall
    D = RW(-1090+590, 1500, 6, 0); D = G0@frame((2935, -170+0, 700), (-1, 0, .07), (0, -1, 0)); D = RW(480-900+720, 1370, 4, -.6); D = G0@frame((2850, 900, 620), (-1, 0, .16), (0, -1, 0)); D = F(1010, -1950, 0, 0)@at(0, 0, 900)@at(rx=75, rz=0)@at() if False else RW(-1590, 1380, 9.6, -.8)
    add('drawing_board', rb(700, 520, 12, (0, 0, 0), 2), 'plywood', D, 'Board for the drawings', 'hung on the wall'); add('drawing', plate(rect(420, 297), .4), 'label', [D@at(-118, 80, 6.1, 0, 0, 1.5)], 'Drawing, side view', 'installation plan'); add('drawing_small', plate(rect(210, 297), .4), 'label', [D@at(220, 70, 6.1, 0, 0, -2), D@at(215, -110, 6.6, 0, 0, 4), D@at(-200, -140, 6.6, 0, 0, -1)], 'Sheet of the plan', 'list of parts')
    lw = lambda r_: ring(r_-1, r_+1, 0, .3, 64); dr = union([lw(100), lw(92), lw(46), lw(40), lw(70)]+[box(230, 1.6, .3, (0, 0, .15)), box(1.6, 230, .3, (0, 0, .15)), box(150, 2, .3, (0, -112, .15))]+[box(1.4, 60, .3, (130+q*22, 0, .15)) for q in range(3)]+[box(60, 1.4, .3, (152, 30-q*12, .15)) for q in range(6)]+[(box(404, 281, .3, (0, 0, .15))-box(400, 277, 2)) if True else None]); add('drawing_lines', dr.translate((0, 0, 0)), 'plastic_black', D@at(-118, 80, 6.6, 0, 0, 1.5), 'Lines of the drawing', 'magnet seen from the end'); add('drawing_text', lines(170, 250, 22, .3, 3, 9), 'plastic_black', [D@at(220, 70, 6.6, 0, 0, -2), D@at(215, -110, 7.1, 0, 0, 4), D@at(-200, -140, 7.1, 0, 0, -1)], 'Text of the plan', 'steps of the installation'); S.fits += [('drawing_text', 'drawing_small'), ('drawing_small', 'drawing_small')]; add('drawing_pin', rev([(0, -6), (.8, -6), (.8, 0), (6, 0), (5, 3), (3, 4), (3, 9), (5, 11), (0, 12)], 12), 'pvc_red', [D@at(x, y, 7.4) for x, y in ((-315, 215), (80, 222), (130, 205), (315, 200), (125, 26), (310, 30), (-290, -5), (-110, 0))], 'Drawing pin', 'holds the paper'); S.fits += [('drawing_pin', q) for q in ('drawing_board', 'drawing', 'drawing_small', 'drawing_lines', 'drawing_text')]
    # plan on the floor board, pencil, cup, gloves
    E = F(-1740, -700, 13.3, 96); add('floor_plan', sheet(420, 594, .5, 3, 5), 'label', E, 'Plan on the floor', 'just looked at'); add('floor_plan_lines', lines(360, 90, 7, .4, 3, 4).translate((0, -200, 1.2)), 'plastic_black', E, 'Text of the plan', 'steps') if False else None
def extras():
    # patches let into the plywood, tape over the board joints
    p = [(48*math.cos(t)*1.15, 19*math.sin(t)*abs(math.sin(t))**.35) for t in np.linspace(0, 2*math.pi, 25)[:-1]]; K_ = []
    for x, y in ((-1900, -620), (-1560, -130), (-1390, 190), (-1650, 640), (-1050, 930), (-2500, -400), (-2900, -1200), (1180, -700), (1650, -1300), (1330, -1950), (1700, 300), (1200, 800), (2350, -300), (2700, -1100), (2450, -1700), (600, -900), (-560, -1370), (-600, -820), (-2600, -2500), (-2450, 900), (-1000, -560), (-1100, 215)): K_.append(F(x+j(60), y+j(60), 12.75, 90+j(3)))
    add('ply_patch', plate(p, .5), 'wood', K_, 'Patch in the plywood', 'boat-shaped plug over a knot hole'); [S.fit('ply_patch', 'board_%d' % q) for q in range(1, 15)]; S.fit('ply_patch', 'board_screw')
    def tp(l, w, seed): r = random.Random(seed); return plate([(-l/2, -w/2)]+[(l/2+r.uniform(-3, 3), -w/2+w*q/6) for q in range(7)]+[(-l/2+r.uniform(-3, 3), w/2-w*q/6) for q in range(6)], .35)
    add('joint_tape', tp(780, 50, 1), 'paint_yellow', [F(2085, -900, 13.1, 90.2), F(1300, 71, 13.1, .4)], 'Marking tape over the board joint', 'keeps toes and wheels off the edge'); add('joint_tape_dark', tp(520, 50, 2), 'vinyl', [F(-2089, 0, 13.1, 89.8), F(2088, -100, 13.1, 90), F(1750, 72, 13.1, .2)], 'Black tape over the board joint', 'stops the boards creeping')
    # gas torch, solder, flux, brush: for the seams
    B = F(2130, -3440, 13.1, 20); add('gas_can', rev([(0, 0), (43, 0), (45, 3), (45, 118), (38, 134), (22, 142), (14, 144), (14, 152), (0, 152)], 48), 'paint_blue', B, 'Gas can of the torch', 'heats the seam'); add('torch', cyl(13, 150, 178, 0, 20)+pipe([(0, 0, 170), (0, 0, 214), (62, 0, 262)], 5.5, 0, 26, 14)+put(cyl(10, 0, 58, 7.5, 24), frame((58, 0, 259), (62, 0, 48)))+tube((0, 12, 166), (0, 30, 166), 9, 0, 14), 'brass', B, 'Burner', 'screwed on the can'); S.fit('torch', 'gas_can')
    add('solder_reel', rev([(16, 0), (45, 0), (45, 3), (20, 3), (20, 47), (45, 47), (45, 50), (16, 50)], 40), 'plastic_black', [F(-1460, -650, 13.1), F(-1450, -870, 13.1)], 'Solder reel', 'for the seams'); add('solder_wire', union([rev([(21, 3.6+3.6*q), (38, 3.6+3.6*q), (40, 5.2+3.6*q), (38, 6.9+3.6*q), (21, 6.9+3.6*q)], 36) for q in range(12)]), 'solder', [F(-1460, -650, 13.1), F(-1450, -870, 13.1)], 'Solder wire', 'melted into the lap seams'); S.fit('solder_wire', 'solder_reel')
    # cable reel with stand
    E = F(1330, -3420, 13.1, 62); add('reel_stand', pipe([(-120, -80, 7), (-120, 80, 7)], 7, 0, 0, 14)+pipe([(120, -80, 7), (120, 80, 7)], 7, 0, 0, 14)+pipe([(-120, -74, 7), (0, -74, 330), (120, -74, 7)], 7, 0, 40, 14)+pipe([(-120, 74, 7), (0, 74, 330), (120, 74, 7)], 7, 0, 40, 14)+pipe([(0, -74, 310), (0, 74, 310)], 9, 0, 0, 14)+zy(cyl(8, -74, 74, 0, 16)).translate((0, 0, 170))+union([tube((-60, y, 170), (60, y, 170), 5, 0, 10) for y in (-74, 74)]), 'zinc', E, 'Stand of the cable reel', 'tube frame'); fl = zy(rev([(9, 0), (138, 0), (140, 2), (140, 5), (138, 7), (9, 7)], 60)); add('reel_flange', fl, 'plastic_black', [E@at(0, 46, 170), E@at(0, -53, 170)], 'Side of the cable reel', 'turns on the stand'); S.fit('reel_flange', 'reel_stand'); a = np.linspace(0, 6*2*math.pi, 6*40); add('reel_cable', union([zy(cyl(68, -45, 45, 9, 40))]).translate((0, 0, 170))+sweep(np.c_[74*np.cos(a), -39+78*a/a[-1], 170+74*np.sin(a)], circ(6.4, 8)) , 'plastic_black', E, 'Core and inner cable', 'lower layer'); S.fit('reel_cable', 'reel_stand'); add('reel_cable_top', sweep(np.c_[87*np.cos(a), 38-76*a/a[-1], 170+87*np.sin(a)], circ(6.4, 8)), 'cable_grey', E, 'Extension cable, upper layer', 'power for the tools'); S.fit('reel_cable_top', 'reel_cable')
    add('reel_socket', rb(52, 6, 52, (0, 0, 0), 6)-zy(cyl(20, -10, 1, 0, 24)), 'pvc_blue', [E@at(86*math.cos(t), -56, 170+86*math.sin(t)) for t in (.8, 2.4, 3.95, 5.5)], 'Socket on the reel', 'with lid'); add('reel_lead', cable([(1330, -3510, 80), (1440, -3560, 21), (1640, -3590, 20), (1850, -3560, 20), (2060, -3600, 20), (2300, -3625, 21), (2600, -3440, 21)], 6.4, 90, 8), 'cable_grey', F(), 'Extension cable on the floor', 'runs to the site socket'); S.fit('reel_lead', 'reel_cable_top'); S.fit('reel_lead', 'reel_flange'); S.fit('reel_lead', 'reel_stand')
    # on the crate: helmet, gloves, spirit level, flask, box of sockets, clipboard
    C = F(2420, -1680, 13.1+954.2, 3); h = ball(1, 40).scale((112, 138, 118)).trim_by_plane((0, 0, 1), 12)-ball(1, 40).scale((106, 132, 112)); h = h+(cyl(1, 10, 15, 0, 48).scale((122, 160, 1)).translate((0, -10, 0))-cyl(1, 5, 20, 0, 48).scale((106, 132, 1)))+union([rb(5, 220, 14, (x, 0, 124-abs(x)*.16), 2)^ball(1, 40).scale((120, 146, 126)) for x in (-24, 0, 24)]); add('helmet', h, 'paint_dark', [C@at(-240, -330, -11, 0, 0, 60)], 'Safety helmet', 'put down on the crate'); 
    add('level', rb(1000, 24, 60, (0, 0, 30), 2)-box(60, 40, 26, (0, 0, 38))-box(26, 40, 40, (-420, 0, 30)), 'paint_dark', C@at(-30, 0, 0, 0, 0, 86), 'Spirit level', 'floor flatness check'); add('level_vial', zx(cyl(9, -29, 29, 0, 18)), 'glass', C@at(-30, 0, 0, 0, 0, 86)@at(0, 0, 38), 'Vial', 'bubble tube'); S.fit('level_vial', 'level'); add('flask', rev([(0, 0), (38, 0), (40, 3), (40, 205), (30, 222), (30, 226), (34, 228), (34, 282), (30, 286), (0, 286)], 40), 'steel_rolled', C@at(230, -300, 0), 'Flask', 'tea'); add('mug', rev([(0, 0), (38, 0), (41, 3), (41, 95), (38, 95), (37, 5), (0, 5)], 40)+pipe([(39, 0, 20), (66, 0, 24), (66, 0, 76), (39, 0, 80)], 5, 0, 16, 12), 'ceramic', [C@at(110, -400, 0, 0, 0, 200)], 'Mug', 'tea')
    add('clipboard', rb(235, 325, 4, (0, 0, 2), 1), 'plywood', C@at(205, 60, 0, 0, 0, -18), 'Clipboard', 'acceptance list'); add('clip_paper', plate(rect(210, 290), .8, z0=4.2), 'label', C@at(205, 60, 0, 0, 0, -18.8), 'List', 'acceptance list'); add('clip_print', lines(180, 250, 20, .3, 3, 12).translate((0, 0, 4.9)), 'plastic_black', C@at(205, 60, 0, 0, 0, -18.8), 'Print of the list', 'steps to tick off'); add('clip_clip', rb(90, 30, 12, (0, 146, 9), 3), 'zinc', C@at(205, 60, 0, 0, 0, -18), 'Clip', 'holds the paper'); S.fit('clip_clip', 'clip_paper')
    g = Manifold.batch_hull([ball(1, 16).scale((44, 50, 11)), ball(1, 16).scale((36, 20, 9)).translate((0, -90, 0))])+union([put(Manifold.batch_hull([ball(10.5, 12), ball(9, 12).translate((0, 72-abs(x)*.5, 3))]), at(x, 36, 1, 0, 0, -x*.35)) for x in (-32, -11, 11, 32)])+put(Manifold.batch_hull([ball(12, 12), ball(10, 12).translate((0, 56, 2))]), at(38, -16, 0, 0, 0, -48)); add('glove', g, 'pvc_yellow', [C@at(-250, 120, 10.8, 0, 0, 30), F(1450, -1010, 13.1+10.8, -20)], 'Work glove', 'against sharp copper edges')
def build():
    begin(); floor(); right_wall(); left_wall(); ceiling(); skates(); toolbox(); rigging(); ladder(); pump(); dewar(); small(); extras(); hardware(); return S
