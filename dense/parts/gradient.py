"""Gradient coil: six copper layers in resin, peeled open in the window the camera sees, water, busbars, mounts. Wire paths from analysis/gradient/patterns.json."""
from kit import *
import json, re
G = L.GRAD; H2 = G['half']; EZ = 686.                       # winding body ends at +-686, 14 mm end rings close it
J = json.load(open(os.path.join(HERE, '..', 'analysis', 'gradient', 'patterns.json')))
PEEL = (140, 200)                                           # everything inside these angles that is a loose panel is gone in the opened view
RS = 'resin_dark'
def resample(p, step):
    p = np.asarray(p, float)*1000; p = p[:-1] if np.linalg.norm(p[0]-p[-1]) < .01 else p; q = np.vstack([p, p[:1]]); r = np.hypot(p[:, 0], p[:, 1]).mean()
    from scipy.interpolate import CubicSpline
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; c = CubicSpline(d, q, bc_type='periodic'); n = max(24, int(d[-1]/step)); x = c(np.arange(n)*d[-1]/n); k = r/np.hypot(x[:, 0], x[:, 1]); x[:, 0] *= k; x[:, 1] *= k; return x
def strip(w, t, c=.45): a, b = w/2, t/2; return [(-a, -b), (a, -b), (a, b-c), (a-c, b), (c-a, b), (-a, b-c)]
def win(a0, a1, z0, z1, r0, r1, rad=9., edge=11.):
    """window block on a cylinder with rounded corners: angles, z, radii"""
    w = math.radians(a1-a0)*r0/2; return wrap(plate([(-w, z0), (w, z0), (w, z1), (-w, z1)], r1-r0, r=rad), r0, edge).rotate((0, 0, (a0+a1)/2))
SYM = [np.diag([1., 1, 1, 1]), np.diag([-1., -1, 1, 1]), np.diag([1., -1, -1, 1]), np.diag([-1., 1, -1, 1])]
RY = np.diag([1., -1, -1, 1])
# ---- where every layer is peeled: from z = zp to the front end, between angles a0 and a1. first number: floor, copper stands proud of it
ZT = 730.
GR = []                                                     # grooves for the copper and the tubes: (inner radius, outer radius, solid in its place)
STEP = dict(Zs=(150.4, 189.6, -560), Zsf=(151.8, 188.2, -520), Zs_=(151.6, 188.4, -262), Ys=(152.8, 187.2, -244), Ysf=(153.9, 186.1, -212), Ys_=(153.7, 186.3, -62), Xs=(154.8, 185.2, -44), Xsf=(155.8, 184.2, -12), Xs_=(155.6, 184.4, 426), co=(156.8, 183.2, 442), sl=(158, 182, 468), Zp=(158.4, 181.6, 484), Zpf=(159.2, 180.8, 496), Zp_=(159, 181, 541), Yp=(159.9, 180.1, 551), Ypf=(160.6, 179.4, 562), Yp_=(160.5, 179.5, 592), Xp=(161.3, 178.7, 602), Xpf=(161.9, 178.1, 616))
def W(k, r0, r1, g=0.): a, b, z = STEP[k]; d = math.degrees(g/r1); return win(a+d, b-d, z+g, ZT, r0, r1)
def turns(S):
    CUTR = {('X', 'shield'): ('Xs_', 414, 422), ('Y', 'shield'): ('Ys_', 421.5, 428.2), ('Y', 'primary'): ('Yp_', 348, 355)}
    for ax, ly in (('X', 'primary'), ('Y', 'primary'), ('X', 'shield'), ('Y', 'shield')):
        w = 5.5 if ly == 'primary' else 8.; P = [resample(p, 7.) for p in J[ax][ly]]; r_ = np.hypot(*P[0][0][:2]); gp = [(-w/2-.35, -2.2), (w/2+.35, -2.2), (w/2+.35, 2.3), (-w/2-.35, 2.3)]; GR.append((r_-2.2, r_+2.3, union([sweep(resample(p, 11.), gp, closed=True, up='axis') for p in J[ax][ly]]))); C = np.array([(p.max(0)+p.min(0))/2 for p in P]); base = 180 if ax == 'X' else 90; e = np.array(pol(1, base)); left = set(range(len(P))); n = 0; tag = ax.lower()+'_'+ly
        keep = W(CUTR[ax, ly][0], *CUTR[ax, ly][1:], g=4.) if (ax, ly) in CUTR else None
        for i in sorted(range(len(P)), key=lambda i: np.ptp(P[i][:, 2])):
            if i not in left or C[i][2] < 0 or C[i]@e < 0: continue
            n += 1; s = sweep(P[i], strip(w, 4.), closed=True, up='axis'); T, own = [], []; j = 1 if ax == 'X' else 0
            for M in SYM:
                c = M[:3, :3]@C[i]; m = [k for k in left if np.linalg.norm(C[k]-c) < 8 and abs(np.ptp(P[k][:, 2])-np.ptp(P[i][:, 2])) < 2 and abs(np.ptp(P[k][:, j])-np.ptp(P[i][:, j])) < 4]
                if m: left.discard(m[0]); T.append(M)
            whole = []
            for M in T:
                x = None
                if keep is not None: a = put(s, M); x = a ^ keep
                if x is None or x.is_empty() or x.volume() < 5: whole.append(M); continue
                own.append((a-keep, x))
            id_ = '%s_turn_%02d' % (tag, n); why = 'one closed turn of the computed %s gradient pattern, %.1f x 4 mm; four-fold symmetry of the design' % (ax, w)
            if whole: S.add(id_, s, 'copper_bar', whole, '%s %s turn %d' % (ax, ly, n), why, 'none')
            for k, (a, x) in enumerate(own): S.add(id_+'w%d' % k, a, 'copper_bar', None, '%s %s turn %d, opened' % (ax, ly, n), why, 'none'); S.add(id_+'p%d' % k, x, 'copper_bar', None, '%s %s turn %d, piece lifted out of the window' % (ax, ly, n), 'taken away to show the layer below', PEEL)
        if left: print(tag, 'not matched', len(left))
        for k in sorted(left): S.add('%s_turn_x%02d' % (tag, k), sweep(P[k], strip(w, 4.), closed=True, up='axis'), 'copper_bar', None, '%s %s turn' % (ax, ly), 'one closed turn', 'none')
    for ly, r, key, zc in (('primary', 359., 'Zp_', 540), ('shield', 432., 'Zs_', -262)):
        zz = sorted(float(np.mean([q[2] for q in p]))*1000 for p in J['Z'][ly]); a0, a1, _ = STEP[key]; d = math.degrees(5/r); c = .6; h = 3.5
        GR.append((r-3.6, r+3.8, union([ring(r-3.6, r+3.8, z-3.8, z+3.8, 180) for z in zz])))
        sq = [(r-h+c, -h), (r+h-c, -h), (r+h, c-h), (r+h, h-c), (r+h-c, h), (r-h+c, h), (r-h, h-c), (r-h, c-h)]; hoop = rev(sq, 180)-rev([(r+2*math.cos(t), 2*math.sin(t)) for t in np.arange(8)*math.pi/4], 180); cutr = arc(r-6, r+6, -6, 6, a0+d, a1-d)
        why = 'hollow 7 x 7 mm copper with a 4 mm water bore, one turn of the Z gradient'; at_ = lambda f: [at(z=z) for z in zz if f(z)]
        S.add('z_%s_hoop' % ly, hoop, 'copper_bar', at_(lambda z: z < zc), 'Z %s hoop' % ly, why, 'none'); S.add('z_%s_hoop_opened' % ly, hoop-cutr, 'copper_bar', at_(lambda z: z >= zc), 'Z %s hoop, opened' % ly, why, 'none'); S.add('z_%s_hoop_piece' % ly, hoop ^ cutr, 'copper_bar', at_(lambda z: z >= zc), 'Z %s hoop, piece lifted out' % ly, 'taken away to show the layer below', PEEL)
LA = (142.5, 172.5, 202.5)                                   # where the three axes come out
SA = [15.*i for i in range(24)]; GA = [7.5+15*i for i in range(24)]            # slots; the ribs between them
def body(S):
    n = 180; E_ = EZ; slot = union([box(23, 59, 1500, (388.5, 0, 0)).rotate((0, 0, a)) for a in SA])
    tubes = [(338, 347.4), (347.4, 349.6), (349.6, 354.4), (354.4, 355.3), (355.3, 413), (413, 415.4), (415.4, 420.7), (420.7, 422.3), (422.3, 427.3), (427.3, 428.3)]
    t = [ring(a, b, -E_, E_, n) for a, b in tubes]
    skin = rev([(428.3, -E_), (437.5, -E_), (439, -E_+1.5)]+[p for z in (-664, 652) for p in ((439, z), (437.4, z+1.2), (437.4, z+4.8), (439, z+6))]+[(439, E_-1.5), (437.5, E_), (428.3, E_)], 240)
    t[4] = t[4]-slot
    ids = [('resin_x_primary', 'Resin of the X primary layer', RS), ('cloth_1', 'Glass cloth, X to Y primary', 'sglass'), ('resin_y_primary', 'Resin of the Y primary layer', RS), ('cloth_2', 'Glass cloth, Y to Z primary', 'sglass'), ('resin_core', 'Core with 24 shim slots and both cooling layers', RS), ('cloth_3', 'Glass cloth, core to X shield', 'sglass'), ('resin_x_shield', 'Resin of the X shield layer', RS), ('cloth_4', 'Glass cloth, X to Y shield', 'sglass'), ('resin_y_shield', 'Resin of the Y shield layer', RS), ('cloth_5', 'Glass cloth, Y to Z shield', 'sglass')]
    cuts = [W('Xp', 345.4, 350)+W('Xpf', 343.4, 350), W('Yp_', 346, 351, 2.5), W('Yp', 352.6, 356)+W('Ypf', 349.65, 356)+W('Yp_', 348, 356), W('Zp_', 353, 357, 2.5),
            W('co', 407., 416)+W('sl', 369., 416)+W('Zp', 361.2, 416)+W('Zpf', 355.4, 416)+W('Zp_', 354, 416), W('Xs_', 411, 417, 2.5), W('Xs', 418.7, 422)+W('Xsf', 415.5, 422)+W('Xs_', 414, 422), W('Ys_', 419, 424, 2.5), W('Ys', 425.7, 429)+W('Ysf', 422.4, 429)+W('Ys_', 421, 429), W('Zs_', 426, 430, 2.5)]
    names = []
    for (id_, nm, mat), s, c in zip(ids, t, cuts):
        why = 'epoxy filled with alumina and silica, cast in vacuum round the copper' if 'resin' in id_ else 'keeps two layers of copper apart and carries the shear'
        S.add(id_, s-c, mat, None, nm, why, 'none'); p = s ^ c; names.append(id_)
        if not p.is_empty() and p.volume() > 5: S.add(id_+'_panel', p, mat, None, nm+', panel lifted out of the window', 'taken away to show the layer below', PEEL); names.append(id_+'_panel')
    c = W('Zs', 434.2, 445)+W('Zsf', 428.4, 445)+W('Zs_', 426, 445); S.add('skin', skin-c, RS, None, 'Outer resin skin over the Z shield hoops', 'closes the coil; machined true on the lathe', 'none'); S.add('skin_panel', skin ^ c, RS, None, 'Outer skin, panel lifted out of the window', 'taken away to show the copper', PEEL)
    return names+['skin', 'skin_panel']
def cooling(S):
    pitch = 318.; z0, z1 = -668., 650.; gone = win(158.6, 181.4, 487, 800, 362.9, 416); why = 'PA12 tube 8 x 6 mm wound as one helix of twelve, carries the heat of the copper away'
    for tag, r in (('outer', 407.), ('inner', 369.)):
        tt = np.linspace(0, (z1-z0)/pitch*360, 170); s = 1 if tag == 'outer' else -1
        P = np.array([np.array(pol(r, 0, z)) for z in (-712, -700, -690, -680)]+[np.array(pol(r, s*a, z0+pitch*a/360)) for a in tt]); leg = sweep(P, circ(4, 10))-sweep(P, circ(2.9, 8)); full = []
        ae = s*tt[-1]; u = [pol(r, ae+s*(1.0+b), z1+4+10*math.sin(math.pi*b/28)) for b in np.linspace(0, 28, 24)]; bend = sweep(np.array(u), circ(4.4, 10)); GR.append((r-4.8, r+4.8, union([put(sweep(P, circ(4.45, 8)), at(rz=a)) for a in GA[0::2]]))); GR.append((r-4.8, r+4.8, union([put(sweep(np.array(u), circ(4.75, 8)), at(rz=a)) for a in GA[0::4]])))
        for id_, nm, sol, angs, w in (('cooling_tube_', 'Cooling tube', leg, GA[0::2], why), ('cooling_return_', 'Return bend', bend, GA[0::4], 'joins two helices at the patient end so that both water ends come out at the service end')):
            full = []; mat = 'plastic_white' if 'tube' in id_ else 'copper_bar'
            for i, a in enumerate(angs):
                q = put(sol, at(rz=a)); x = q ^ gone
                if x.is_empty() or x.volume() < 5: full.append(at(rz=a)); continue
                if (q-gone).volume() > 5: S.add('%s%s_w%02d' % (id_, tag, i+1), q-gone, mat, None, '%s, %s layer, sawn open' % (nm, tag), w, 'none')
                S.add('%s%s_p%02d' % (id_, tag, i+1), x, mat, None, '%s, %s layer, piece lifted out' % (nm, tag), 'taken away with the window', PEEL)
            if full: S.add(id_+tag, sol, mat, full, '%s, %s layer' % (nm, tag), w, 'none')
def letters(ch, h=14, t=.7):
    b = h*.17; seg = dict(X=[(-.35, -.5, .35, .5), (-.35, .5, .35, -.5)], Y=[(0, -.5, 0, 0), (0, 0, -.35, .5), (0, 0, .35, .5)], Z=[(-.35, .5, .35, .5), (.35, .5, -.35, -.5), (-.35, -.5, .35, -.5)])[ch]
    return union([box(math.hypot(x1-x0, y1-y0)*h+b, b, t, (0, 0, t/2)).rotate((0, 0, math.degrees(math.atan2(y1-y0, x1-x0)))).translate(((x0+x1)/2*h, (y0+y1)/2*h, 0)) for x0, y0, x1, y1 in seg])
def triangle(h=46): r = h*.62; return plate([pol(r, a)[:2] for a in (90, 210, 330)], .8, r=4)
def flash(h=26): return plate([(-.10*h, .5*h), (.16*h, .5*h), (.02*h, .1*h), (.2*h, .1*h), (-.1*h, -.5*h), (-.02*h, -.06*h), (-.2*h, -.06*h)], .5, z0=.8)
def ends(S):
    """end rings, slot mouths, inserts, screws"""
    fr = plate([(-34, -15.5), (34, -15.5), (34, 15.5), (-34, 15.5)], 3, [(x*31.7, y*8, 1.7) for x in (-1, 1) for y in (-1, 1)], r=4)-box(59, 23, 20)
    e = ring(338, 439, EZ, H2, 180); cut = [box(23, 59, 60, (388.5, 0, 700)).rotate((0, 0, a)) for a in SA]+[box(31.4, 68.4, 3.2, (388.5, 0, 698.6), 4).rotate((0, 0, a)) for a in SA]
    cut += [cyl(4.6, 680, 701, n=16).translate(pol(r, a)) for a in GA for r in (346, 431)]+[cyl(7.2, 680, 701, n=20).translate(pol(388.5, a)) for a in GA[1::6]]+[ring(424.3, 424.9, 699.2, 701), ring(352.2, 352.8, 699.2, 701)]
    cut += [cyl(4.1, 680, 701, n=12).translate((416, y, 0)).rotate((0, 0, a)) for a in MA for y in (-28, 0, 28)]+[cyl(6, 680, 701, n=16).translate((441.5, y, 0)).rotate((0, 0, a)) for a in MA for y in (-10, 10)]+[cyl(1.6, 685, 701, n=8).translate((388.5+y*8, x*31.7, 0)).rotate((0, 0, a)) for a in SA for x in (-1, 1) for y in (-1, 1)]
    e = e-union(cut); wf = W('Zs', 436, 445)+W('Zs_', 428, 445)+W('Xs', 415, 445)+W('co', 407, 445)+W('sl', 366, 445)+W('Zp_', 353, 445)+W('Xp', 346, 445); front = e-wf
    bk = union([cyl(4.6, 680, 701, n=14).translate(pol(r, -a)) for r in (407, 369) for a in GA[0::2]]); m = RY
    S.add('end_ring_front', front, RS, None, 'End ring, patient end', 'machined ring of the same filled resin; carries the inserts and the slot mouths', 'none'); S.add('end_ring_front_piece', e ^ wf, RS, None, 'End ring, piece lifted out', 'taken away with the window', PEEL)
    S.add('end_ring_rear', put(e-bk, m), RS, None, 'End ring, service end', 'machined ring of the same filled resin; carries manifolds, terminals and mounts', 'none')
    both = lambda Ms: Ms+mul(m, Ms)
    F = (151.6, 188.4)
    S.add('slot_frame', fr, 'plastic_black', both(around(24, 388.5, 697, 0)), 'Slot mouth frame', 'glass-filled nylon, guides the shim tray into its slot', 'grad'); S.add('slot_frame_screw', bolt(3, 9, 'csk'), 'nickel', both([A@at(x*31.7, y*8, 3) for A in around(24, 388.5, 697, 0) for x in (-1, 1) for y in (-1, 1)]), 'M3 screw, slot frame', 'holds the frame', 'grad')
    S.add('ring_insert', cyl(4.6, -13, 0, 2.6, 16), 'brass', around(24, 431, 700, 7.5)+around(24, 346, 700, 7.5)+mul(m, around(24, 431, 700, 7.5)+[A for i, A in enumerate(around(24, 346, 700, 7.5)) if (360-GA[i]) not in LA]), 'M5 brass insert', 'thread cast into the end ring', F)
    S.add('ring_screw', bolt(5, 12, 'button'), 'bolt_black', around(24, 431, 701.2, 7.5)+around(24, 346, 701.2, 7.5)+mul(m, around(24, 431, 701.2, 7.5)+[A for i, A in enumerate(around(24, 346, 701.2, 7.5)) if (360-GA[i]) not in LA]), 'M5 screw, end ring', 'draws the end ring onto the core', F); S.add('ring_washer', washer(5, 1.2), 'zinc', both(around(24, 346, 700, 7.5)+around(24, 431, 700, 7.5)), 'M5 washer', 'spreads the load on the resin', F)
    li = both([around(1, 388.5, 700, a)[0] for a in GA[1::6]]); S.add('lifting_insert', cyl(7.2, -14, 0, 5, 20), 'brass', li, 'M10 lifting insert', 'an eye bolt goes in here when the coil is slid into the magnet', 'grad'); S.add('lifting_plug', rev([(0, -10), (4.6, -10), (5, -8), (5, 0), (8.5, 0), (8.5, 1.5), (7, 3), (0, 3)], 20)-box(1.6, 11, 3, (0, 0, 3)), 'pvc_red', li, 'Plug of a lifting insert', 'keeps dirt out of the thread', 'grad')
MA = (45, 135, 225, 315)
def mounts(S):
    both = lambda Ms: Ms+mul(RY, Ms); A = [at(rz=a) for a in MA]
    def wd(r0a, r0b, r1a, r1b, z0, z1, a): return rev([(r0a, z0), (r1a, z0), (r1b, z1), (r0b, z1)], 240, 2*a).rotate((0, 0, -a))
    S.add('mount_pad', arc(439.2, 443, 612, 690, -5.6, 5.6), 'rubber', both(A), 'Mount pad', 'natural rubber 60 Shore A, keeps the noise of the coil out of the magnet', 'none'); S.add('mount_wedge_low', wd(443, 443, 445, 447.5, 610, 689.6, 5), 'steel_ground', both(A), 'Lower taper wedge', 'steel 304, slope 1 in 30', 'none')
    S.add('mount_wedge_high', wd(445.05, 447.55, 449.8, 449.8, 610, 690, 5), 'bronze', both(A), 'Upper taper wedge', 'pushed in along the bore until the coil sits tight', 'none')
    b = box(30, 78, 8, (423, 0, 704))+box(9, 78, 34, (428.5, 0, 725))+box(14, 40, 14, (441, 0, 735)); rib = plate([(409, 707), (430, 707), (430, 724)], 6).rotate((90, 0, 0)); b = b+rib.translate((0, 20, 0))+rib.translate((0, -14, 0))
    b = (b ^ cyl(449.2, 600, 800, n=240))-union([cyl(4.5, 690, 720, n=14).translate((416, y, 0)) for y in (-28, 0, 28)]+[cyl(4.3, 690, 760, n=16).translate((441.5, y, 0)) for y in (-10, 10)])
    S.add('mount_bracket', b, 'brass', both(A), 'Jack bracket', 'bolted to the end ring, takes the push of the jack screws', 'none'); B3 = [M@at(416, y, 0) for M in A for y in (-28, 0, 28)]
    S.add('mount_bracket_bolt', bolt(8, 20, 'socket'), 'bolt_black', both(mul(np.eye(4), [M@at(z=709.4) for M in B3])), 'M8 screw, jack bracket', 'into the end ring', 'none'); S.add('mount_bracket_washer', washer(8), 'zinc', both([M@at(z=708) for M in B3]), 'M8 washer', 'under the bracket screw', 'none')
    JS = [M@at(441.5, y, 0) for M in A for y in (-10, 10)]
    S.add('jack_screw', stud(8, 692, 768)+cyl(5.4, 690.2, 694, n=18), 'steel_turned', both(JS), 'M8 jack screw', 'pushes the upper wedge', 'none'); S.add('jack_nut', nut(8), 'zinc', both([M@at(z=z) for M in JS for z in (742.2, 749.2, 721)]), 'M8 locking nut', 'two outside and one inside the bracket hold the setting', 'none')
def water(S):
    """service end, z < -700: two ring manifolds, 24 barbs, hoses, clips"""
    zc = -735.
    for tag, r, col in (('supply', 418., 'pvc_blue'), ('return', 350., 'pvc_red')):
        a0, a1 = -100, 236; t = np.radians(np.linspace(a0, a1, 130)); P = np.c_[r*np.cos(t), r*np.sin(t), np.full(130, zc)]; S.add('manifold_'+tag, sweep(P, circ(9, 16))-sweep(P, circ(7.5, 12)), 'copper_bar', None, 'Water manifold, '+tag, 'copper tube 18 mm bent to a ring, feeds twelve hoses', 'none')
        S.add('manifold_cap_'+tag, rev([(0, 0), (10.4, 0), (10.4, 10), (9.4, 12), (4, 14), (0, 14)], 20), 'brass', [frame(P[-1]-3*(P[-1]-P[-2])/np.linalg.norm(P[-1]-P[-2]), P[-1]-P[-2])], 'Soldered cap', 'closes the far end of the ring', 'none')
        k = 0 if tag == 'supply' else 1; barb, hs, cl, tail = [], [], [], []
        for a in GA[k*2::4]:
            for rr, da in ((407., 2.6 if tag == 'supply' else .9), (369., -2.6 if tag == 'supply' else -4.3)):
                b = np.array(pol(r, a+da, zc)); q = np.array(pol(rr, a, -712)); barb.append(frame(b+np.array([0, 0, -8.5]), (0, 0, -1))); tail.append(frame(q, (0, 0, -1))); d = np.random.RandomState(int(a*10+rr)).uniform(-5, 9)
                hs.append((b+np.array([0, 0, -17]), q+np.array([0, 0, -9]), d))
        S.add('barb_'+tag, rev([(0, -4), (6.5, -4), (6.5, 5), (5.2, 6), (4.6, 8), (5.4, 13), (4.4, 13.2), (5.3, 18), (4.3, 18.2), (5.1, 23), (3.4, 24.5), (0, 24.5)], 16), 'brass', barb, 'Hose barb, '+tag, 'brazed into the manifold', 'none')
        S.add('tail_union_'+tag, rev([(0, -2), (7, -2), (7.4, -1), (7.4, 5), (6, 6), (4.6, 7), (5.4, 11), (4.4, 11.2), (5.3, 15), (3.4, 16), (0, 16)], 16), 'brass', tail, 'Union on a cooling tube', 'grips the PA tube and takes the hose', 'none')
        for i, (p, q, d) in enumerate(hs):
            zb = -778-d; S.add('hose_%s_%02d' % (tag, i+1), sweep(spline([p, p+[0, 0, -14], (p*.8+q*.2)*[1, 1, 0]+[0, 0, zb], (p*.25+q*.75)*[1, 1, 0]+[0, 0, zb+4], q+[0, 0, -16], q], 34), circ(7, 12)), 'cable_grey', None, 'Hose %d, %s' % (i+1, tag), 'EPDM hose 14 x 10 mm', 'none')
            cl += [frame(p+[0, 0, -1.5], (0, 0, -1), p-q), frame(q+[0, 0, -2], (0, 0, -1), q-p)]
        S.add('hose_clip_'+tag, ring(6.8, 7.9, 0, 6, 24)+box(6, 5, 7, (9.5, 0, 3))+cyl(1.8, -5, 5, n=10).rotate((90, 0, 0)).translate((10, 0, 3)), 'zinc', cl, 'Worm clip', 'clamps the hose on its barb', 'none')
        c = clamp(9, 12, 2.4, 11)-cyl(2.7, -40, 40, n=12).rotate((90, 0, 0)).translate((15.5, 0, 0))-cyl(2.7, -40, 40, n=12).rotate((90, 0, 0)).translate((-15.5, 0, 0)); fa = GA[1::4]
        up = []
        for a in fa:
            if 236 < a < 262: continue
            o = np.array(pol(r, a, zc)); M = np.eye(4); y = np.array([0, 0, -1.]); x = np.array([-math.sin(math.radians(a)), math.cos(math.radians(a)), 0]) ; up.append((o, a))
        CM = []; PM = []
        for o, a in up:
            tn = np.array([-math.sin(math.radians(a)), math.cos(math.radians(a)), 0]); rd = np.array(pol(1, a)); M = np.eye(4); M[:3, 2] = tn; M[:3, 1] = (0, 0, -1); M[:3, 0] = np.cross(M[:3, 1], tn); M[:3, 3] = o; CM.append(M); PM += [o*[1, 1, 0]+M[:3, 0]*x for x in (-15.5, 15.5)]
        S.add('manifold_clamp_'+tag, c, 'brass', CM, 'Manifold clamp', 'carries the ring on two posts', 'none')
        S.add('manifold_post_'+tag, ngon(6, 8, 0, 20.4), 'brass', [frame(p+[0, 0, -700], (0, 0, -1)) for p in PM], 'Hexagon post', 'stands on the end ring', 'none'); S.add('manifold_screw_'+tag, bolt(5, 12, 'socket'), 'bolt', [frame(p+[0, 0, -726.2], (0, 0, -1)) for p in PM], 'M5 screw, manifold clamp', 'holds the clamp on its post', 'none')
        t0 = P[0]; dr = P[0]-P[1]; dr /= np.linalg.norm(dr); e = np.array(pol(1, a0)); Q = [t0-dr*2, t0+dr*18, t0+dr*18+[0, 0, -40]]; S.add('inlet_elbow_'+tag, pipe(Q, 9.8, 7.5, 16, 14), 'copper_bar', None, 'Inlet bend, '+tag, 'turns the ring towards the wall', 'none')
        o = Q[-1]; E_, zend = ((-92.1, -418.8), -849.6) if tag == 'supply' else ((-78.6, -342.), -870.5); qc = rev([(0, -6), (12, -6), (13, -4), (13, 10), (11, 11), (11, 18), (15, 19), (15.6, 21), (15.6, 24), (15, 26), (15.6, 28), (15.6, 31), (15, 33), (15.6, 35), (15.6, 39), (15, 41), (11.5, 42), (11.5, 50), (0, 50)], 28); S.add('quick_coupling_'+tag, qc, 'brass', [frame(o, (0, 0, -1))], 'Quick coupling, '+tag, 'both halves shut when pulled apart', 'none')
        S.add('main_hose_'+tag, sweep(spline([o+[0, 0, -46], o+[0, 0, -54], (o+[E_[0], E_[1], 0])*[.5, .5, 1]+[0, 0, -64], [*E_, o[2]-73], [*E_, zend]], 24), circ(12, 16)), 'cable_grey', None, 'Main hose, '+tag, 'to the chiller; carried on by the wall services', 'none'); S.add('colour_band_'+tag, ring(12, 13.2, 0, 10, 28), col, [frame(o+[0, 0, -51], (0, 0, -1))], 'Colour band, '+tag, 'blue in, red out', 'none')
AX = (('x', 142.5, 345, 418), ('y', 172.5, 352, 425), ('z', 202.5, 359, 432))
def power(S):
    """busbars, crossed leads, terminal board, cables"""
    capc = dict(x='pvc_red', y='pvc_green', z='pvc_blue')
    for ax, a, rp, rs in AX:
        R0 = at(rz=a); rb = min(rs, 420)
        S.add('riser_primary_'+ax, box(6, 10, 36, (rp, 0, -701)), 'copper_bar', R0, ax.upper()+' riser from the primary', 'brazed to the last turn', 'none')
        S.add('crossover_bar_'+ax, box(396-rp+9, 12, 8, ((rp-6+399)/2, 0, -714))-box(6.2, 10.2, 36, (rp, 0, -714)), 'copper_bar', R0, ax.upper()+' crossover bar', 'joins primary and shield in series', 'none')
        S.add('crossover_block_'+ax, box(24, 30, 14.5, (382, 0, -707.6), 3)-box(100, 12.2, 8.1, (382, 0, -714)), 'g10', R0, 'Cast block under the bar', 'holds the bar against the shaking of the coil', 'none'); S.add('crossover_strap_'+ax, box(12, 34, 3, (382, 0, -719.6), 2)-cyl(2.2, -730, -700, n=12).translate((382, 12, 0))-cyl(2.2, -730, -700, n=12).translate((382, -12, 0)), 'brass', R0, 'Strap over the bar', 'closes the block', 'none')
        S.add('crossover_screw_'+ax, bolt(4, 12, 'socket'), 'bolt', [R0@at(382, y, -721.1, rx=180) for y in (-12, 12)], 'M4 screw, strap', 'holds the strap', 'none')
        for y, k in ((-9, 'a'), (9, 'b')):
            S.add('lead_%s_%s' % (ax, k), sweep(smooth_path([(402, y, -686), (402, y, -722), (408 if y > 0 else 400, y, -740), (412 if y > 0 else 402, 0, -756), (414 if y > 0 else 410, -y, -772), (418, -y*1.4, -788), (418, -y*1.4, -798)], 8), [(-4, -1.6), (4, -1.6), (4, 1.6), (-4, 1.6)], up=(1, 0, 0)), 'copper_bar', R0, '%s lead %s' % (ax.upper(), k), 'copper strip 8 x 3; the two strips of an axis cross so that their fields cancel', 'none')
        S.add('lead_spacer_'+ax, box(20, 40, 9, (403, 0, -726), 2)-box(8, 28, 20, (402.4, 0, -726)), 'g10', R0, 'Lead spacer', 'keeps the two strips in place', 'none')
        T = [R0@at(420, y, -804, rx=180) for y in (-12.6, 12.6)]; S.add('terminal_stud_'+ax, stud(10, -20, 32), 'brass', T, 'M10 terminal stud', 'through the board', 'none'); S.add('terminal_nut_'+ax, nut(10), 'brass', [M@at(z=z) for M in T for z in (7.1, -18.3)], 'M10 nut', 'clamps strip and cable lug', 'none'); S.add('terminal_washer_'+ax, washer(10, 1.4, 9.2), 'nickel', [M@at(z=z) for M in T for z in (0, 5.6)], 'M10 washer', 'nickel plated', 'none')
        lug = (cyl(9.4, 0, 3.6, n=24)+box(15, 16, 3.6, (12, 0, 1.8))+cyl(7, 14, 40, n=18).transform(frame((0, 0, 6), (1, 0, 0))[:3]))-cyl(5.2, -1, 5, n=16)
        S.add('cable_lug_'+ax, lug, 'nickel', [M@at(z=1.8, rz=180) for M in T], 'Cable lug, 50 mm2', 'crimped, one hole M10', 'none')
        S.add('terminal_cap_'+ax, rev([(9.4, 15.6), (12, 15.6), (12, 34), (10.5, 36), (0, 36), (0, 33), (9.4, 33)], 24), capc[ax], T, 'Insulating cap', 'touch guard, colour of the axis', 'none')
        for i, M in enumerate(T):
            u = np.linspace(0, 1, 70); c0 = (M@np.array([-34., 0, 7.8, 1]))[:3]; c1 = (M@np.array([-58., 0, 9, 1]))[:3]; mid = np.array(pol(420-64, a, 0)); tg = np.array([-math.sin(math.radians(a)), math.cos(math.radians(a)), 0]); rd = np.array(pol(1, a)); s = 1 if i else -1
            tw = [mid+(tg*math.cos(f)+rd*math.sin(f))*s*8.6+[0, 0, z] for f, z in zip(np.linspace(0, 1.4*math.pi, 9), np.linspace(-832, -915, 9))]
            S.add('power_cable_%s_%d' % (ax, i+1), sweep(spline([c0, c1]+tw, 60), circ(8, 12)), 'pvc_black', None, '%s power cable %d' % (ax.upper(), i+1), 'fine-strand copper 50 mm2 in rubber, twisted pair, to the wall', 'none')
        S.add('warning_triangle_'+ax, triangle(40), 'paint_yellow', [R0@at(404, 27, -804, rx=180, rz=0)@at(rz=90)], 'Warning triangle, high voltage', 'up to 2000 V here (assumed)', 'none'); S.add('warning_flash_'+ax, flash(20), 'paint_dark', [R0@at(404, 27, -804, rx=180, rz=0)@at(rz=90)], 'Flash on the triangle', 'printed', 'none')
    b = arc(392, 442, -804, -794, 137, 213)-union([cyl(5.3, -810, -790, n=16).translate((420, y, 0)).rotate((0, 0, a)) for _, a, _, _ in AX for y in (-12.6, 12.6)]+[cyl(3.3, -810, -790, n=14).translate(pol(r, a)) for a in (148, 165, 180, 210) for r in (398, 436)]); S.add('terminal_board', b, 'plastic_black', None, 'Terminal board', 'phenolic board, 10 mm, carries the six studs', 'none')
    bp = [pol(r, a, -700) for a in (148, 165, 180, 210) for r in (436,)]; S.add('board_post', ngon(6, 10, 0, 94), 'brass', [frame(p, (0, 0, -1)) for p in bp], 'Board post', 'M6 hexagon post', 'none'); S.add('board_screw', bolt(6, 14), 'bolt', [frame((p[0], p[1], -804), (0, 0, -1)) for p in bp], 'M6 screw, terminal board', 'holds the board', 'none')
def marks(S):
    lines = union([box(.4, .8, 1330, (439.05, 0, 0)).rotate((0, 0, a)) for a in (0, 45, 90, 135, 195, 225, 270, 315)]+[ring(438.9, 439.2, -300.4, -299.6, 180)-W('Zs', 430, 445)]); S.add('centring_lines', lines, 'paint_white', None, 'Centring lines', 'scribed and inked; the coil is lined up with the magnet by them', 'none')
    S.add('data_plate', wrap(data_plate(90, 60, 1.), 439, 10), 'alu_sheet', [at(z=-612, rz=170)], 'Data plate', 'serial number, resistance and inductance of the three axes', 'none'); S.add('data_plate_rivet', rivet(3), 'alu_milled', [frame(pol(440, 170+x*math.degrees(41/439), -612+y*26), pol(1, 170)) for x in (-1, 1) for y in (-1, 1)], 'Rivet of the data plate', 'holds the plate', 'none')
    for i, ch in enumerate('XYZ'):
        q = [(pol(370, (22.5, 112.5, 202.5)[i], 700), (0, 0, 1)), (pol(410, (127.5, 157.5, 217.5)[i], -700), (0, 0, -1))]
        S.add('mark_'+ch.lower(), letters(ch, 16), 'paint_white', [frame(p, n, np.cross((-p[0], -p[1], 0), n)*-1) for p, n in q], 'Stamped '+ch, 'names the axis', 'none')
    S.add('front_label', plate([(-24, -9), (24, -9), (24, 9), (-24, 9)], .3, r=2), 'label', [frame(pol(414, a, 700), (0, 0, 1), pol(1, a-90+q)) for a, q in ((22.5, 1.5), (112.5, -2), (202.5, -1.4), (292.5, 2))], 'Label on the patient end', 'lot number, weight 680 kg to lift (assumed)', 'none'); S.add('front_triangle', triangle(30), 'paint_yellow', [frame(pol(366, a, 700), (0, 0, 1), pol(1, a-90)) for a in (82.5, 187.5, 142.5, 247.5)], 'Warning triangle, patient end', 'high voltage inside', 'none'); S.add('front_flash', flash(15), 'paint_dark', [frame(pol(366, a, 700), (0, 0, 1), pol(1, a-90)) for a in (82.5, 187.5, 142.5, 247.5)], 'Flash on the triangle', 'printed', 'none')
def front(S):
    """patient end: vent loops of the water circuits, sensor plug, brass brackets"""
    A = [52.5, 82.5, 97.5, 127.5, 232.5, 262.5, 277.5, 307.5, 337.5, 367.5]; B = [(A[i], A[i+1]) for i in range(0, 10, 2)]; un, cl = [], []
    S.add('front_union', rev([(0, 0), (8, 0), (8, 6), (6.4, 7), (4.6, 8), (5.4, 12), (4.4, 12.2), (5.3, 16), (3.4, 17), (0, 17)], 16)+ngon(6, 15, .5, 6), 'brass', [frame(pol(407, a, 700), (0, 0, 1)) for a in A], 'Vent union, patient end', 'top or low point of a cooling circuit, to bleed or drain it', 'none')
    for i, (a, b) in enumerate(B):
        t = np.linspace(a, b, 9); d = 5*math.sin(i*2.1); q = [pol(407, a, 708), pol(407, a, 722)]+[pol(411+2*math.sin(j*1.7+i), t[j], 742+d+4*math.sin(j)) for j in range(1, 8)]+[pol(407, b, 722), pol(407, b, 708)]
        S.add('front_hose_%d' % (i+1), sweep(spline(q, 60), circ(7, 12)), 'cable_grey', None, 'Bleed hose %d' % (i+1), 'EPDM hose 14 x 10 mm between two vents', 'none'); m = (a+b)/2+3.4; cl += [frame(pol(407, x, 711), (0, 0, 1), pol(1, x+90)) for x in (a, b)]
        S.add('front_bracket_%d' % (i+1), (plate([(-9, 0), (9, 0), (9, 30), (-9, 30)], 2.5, [(0, 21, 2.7)], r=2).rotate((90, 0, 0)).translate((0, 0, 0))+box(18, 16, 2.5, (0, 7, 1.25)))-cyl(2.7, -5, 5, n=12).translate((0, 9, 0)), 'brass', [frame(pol(424, m, 700), (0, 0, 1), pol(1, m-90))], 'Hose bracket', 'keeps the hose off the end ring', 'none')
    S.add('front_clip', ring(6.8, 7.9, 0, 6, 24)+box(6, 5, 7, (9.5, 0, 3))+cyl(1.8, -5, 5, n=10).rotate((90, 0, 0)).translate((10, 0, 3)), 'zinc', cl, 'Worm clip', 'clamps the hose on its union', 'none')
def sensors(S):
    A = [22.5, 52.5, 112.5, 232.5, 292.5, 322.5]; S.add('sensor_gland', rev([(0, 0), (6, 0), (6, 6), (4.5, 7), (4.5, 12), (3, 14), (0, 14)], 14), 'plastic_white', [frame(pol(388.5, a+1.6, -700), (0, 0, -1)) for a in A], 'Sensor gland', 'a platinum sensor sits 60 mm deep in the resin below it', 'none')
    for i, a in enumerate(A):
        p = np.array(pol(388.5, a+1.6, -712)); s = 1 if a < 173 else -1; e = 128 if s > 0 else 216; q = [p, p+[0, 0, -10]]+([np.array(pol(408+3*math.sin(b), b, -745-3*i)) for b in np.arange(a+s*8, e, s*7)] if abs(e-a) > 20 else [np.array(pol(408, (a+e)/2, -735))])
        q += [np.array(pol(410, e+s*2, -760-3*i)), np.array(pol(413, e+s*7+i%3*1.5, -780)), np.array(pol(414, e+s*8+i%3*1.5, -794))]; S.add('sensor_lead_%d' % (i+1), sweep(spline(q, 90), circ(1.6, 6)), 'pvc_yellow', None, 'Temperature sensor lead %d' % (i+1), 'switches the amplifiers off above 80 C (assumed)', 'none')
def jumpers(S):
    """links between neighbouring turns on the inner side of every eye"""
    for ax, ly, base, r in (('X', 'shield', 180, 418.), ('X', 'primary', 180, 345.), ('Y', 'shield', 90, 425.), ('Y', 'primary', 90, 352.)):
        w = 8. if ly == 'shield' else 5.5; e = np.array(pol(1, base)); tn = np.array([-e[1], e[0], 0]); zs = []
        for p in J[ax][ly]:
            p = np.array(p)*1000; c = (p.max(0)+p.min(0))/2
            if c[2] < 0 or c@e < 0 or c[2] > 560: continue
            q = p[(p@e > 0) & (p[:, 2] < c[2])]; zs.append(float(q[np.argmin(abs(q@tn)), 2]))
        zs.sort(); n = 0
        for a, b in zip(zs, zs[1:]):
            g = b-a-w
            if g < .8 or a < 30: continue
            n += 1; S.add('link_%s_%s_%02d' % (ax.lower(), ly, n), box(4.8, 11, g+.8, (r+.4, 0, (a+b)/2)), 'copper_bar', [at(rz=base+(1.3 if n % 2 else -1.3)) if k == 0 else M@at(rz=base+(1.3 if n % 2 else -1.3)) for k, M in enumerate(SYM)], 'Link between turns, %s %s' % (ax, ly), 'brazed step from one turn to the next', 'none')
def eye_plates(S):
    """glass-epoxy island in the middle of every eye, combs over the Z hoops, links between Z hoops"""
    for ax, ly, base, ri, rm, w, t in (('X', 'shield', 180, 415.7, 418., 8., 3.6), ('X', 'primary', 180, 342.8, 345., 5.5, 3.4), ('Y', 'shield', 90, 422.6, 425., 8., 3.6), ('Y', 'primary', 90, 349.7, 352., 5.5, 3.4)):
        best = None
        for p in J[ax][ly]:
            p = resample(p, 9.); c = (p.max(0)+p.min(0))/2
            if c[2] > 100 and c[2] < 500 and c@np.array(pol(1, base)) > 0 and (best is None or np.ptp(p[:, 2]) < np.ptp(best[:, 2])): best = p
        a = np.unwrap(np.arctan2(best[:, 1], best[:, 0]))-math.radians(base); a -= 2*math.pi*round(a.mean()/2/math.pi); q = np.c_[a*ri, best[:, 2]]; q = q if np.sum(q[:, 0]*np.roll(q[:, 1], -1)-np.roll(q[:, 0], -1)*q[:, 1]) > 0 else q[::-1]
        c = CrossSection([q]).offset(-w/2-2.2, m3.JoinType.Round, 2, 16).simplify(.15); b = c.bounds(); zc = (b[1]+b[3])/2; hx = min(70, b[2]*.6); dz = min(24, (b[3]-b[1])*.22); pins = [(-hx, zc), (hx, zc), (0, zc-dz), (0, zc+dz)]
        for x, z in pins: c = c-CrossSection.circle(3.1, 14).translate((x, z))
        tag = ax.lower()+'_'+ly; S.add('eye_plate_'+tag, wrap(c.extrude(t), ri, 10), RS, [M@at(rz=base) for M in SYM], 'Island in the eye, %s %s' % (ax, ly), 'cast filler round which the first turn is pressed', 'none')
        fr = lambda x, z: frame(pol(ri+t, base+math.degrees(x/ri), z), pol(1, base+math.degrees(x/ri)))
        S.add('eye_pin_'+tag, rev([(0, -3.4), (3, -3.4), (3, .4), (2.6, .8), (0, .8)], 14), 'sglass', [M@fr(x, z) for M in SYM for x, z in pins], 'Locating pin', 'keeps the pressed pattern in register with the layer below', 'none')
    zz = sorted(float(np.mean([q[2] for q in p]))*1000 for p in J['Z']['shield']); AC = [6+15*i for i in range(24)]; inw = [a for a in AC if 151 < a < 189]
    for id_, z0, z1, k in (('comb_a', -612, -270, 0), ('comb_b', -254, -112, 1), ('comb_c', 112, 612, 1)):
        c = box(2, 9, z1-z0, (436.7, 0, (z0+z1)/2))+box(7, 9, z1-z0, (433.2, 0, (z0+z1)/2))-union([box(8, 20, 7.5, (431.9, 0, z)) for z in zz if z0-5 < z < z1+5]); AA = AC if not k else [a for a in AC if a not in inw]
        S.add(id_, c, 'kapton', [at(rz=a) for a in AA], 'Comb over the Z hoops', 'keeps the hoops at their computed places while the resin sets', 'none')
        if k: S.add(id_+'_piece', c, 'kapton', [at(rz=a) for a in inw], 'Comb, lifted out', 'taken away with the window', (145, 195))
    n = 0
    for ly, r in (('shield', 432.), ('primary', 359.)):
        zz = sorted(float(np.mean([q[2] for q in p]))*1000 for p in J['Z'][ly])
        for a, b in zip(zz, zz[1:]):
            if b-a > 60 or a*b < 0: continue
            n += 1; f = 163 if ly == 'shield' and a < 0 else 90; S.add('link_z_%s_%02d' % (ly, n), box(6, 12, b-a-6.4, (r, 0, (a+b)/2)), 'copper_bar', [at(rz=f+(1.4 if n % 2 else -1.4))], 'Link between hoops, Z '+ly, 'brazed step from one hoop to the next', 'none')
def build():
    GR.clear(); S = Sub('gradient', 'grad_shield'); res = body(S); turns(S); cooling(S); ends(S); mounts(S); water(S); power(S); marks(S); front(S); sensors(S); jumpers(S); eye_plates(S)
    RB = dict(resin_x_primary=(338, 347.4), resin_y_primary=(349.6, 354.4), resin_core=(355.3, 413), resin_x_shield=(415.4, 420.7), resin_y_shield=(422.3, 427.3), skin=(428.3, 439), end_ring_rear=(338, 439))
    small = {}
    for p in S.parts:
        m = re.match(r'(link_z|link_x|link_y|eye_plate_|eye_pin_|comb_|riser_|lead_[xyz]_)', p['id'])
        if m:
            for T in p['T']:
                q = put(p['solid'], T); v = np.asarray(q.to_mesh().vert_properties)[:, :2]; h = np.hypot(v[:, 0], v[:, 1]); small.setdefault(m.group(1), []).append((h.min(), h.max(), q))
    for p in S.parts:
        k = p['id'].replace('_panel', '')
        if k not in RB: continue
        lo, hi = RB[k]; c = [g for a, b, g in GR+sum(small.values(), []) if a < hi and b > lo and (k != 'end_ring_rear' or b-a > 9)]; p['solid'] = Manifold.batch_boolean([p['solid']]+c, m3.OpType.Subtract)
    ids = [p['id'] for p in S.parts]; cast = [i for i in ids if any(k in i for k in ('_turn_', '_hoop', 'cooling_', 'link_', 'riser_', 'lead_', 'eye_', 'comb_'))]
    for a in res+['end_ring_rear', 'end_ring_front']:
        for b in cast: S.fit(a, b)
    for i in ids:
        if i.startswith('hose_') and 'clip' not in i:
            for q in ('barb_', 'tail_union_', 'hose_clip_'): S.fit(i, q+i.split('_')[1])
        if i.startswith('front_hose'): S.fit(i, 'front_union'); S.fit(i, 'front_clip')
        if i.startswith('comb_'): [S.fit(i, h) for h in cast if 'z_shield' in h]
        if i.startswith('eye_pin'): S.fit(i, i.replace('pin', 'plate'))
        if i.startswith('link_'):
            for t in cast:
                if t.startswith(i[5:-3]): S.fit(i, t)
    return S
