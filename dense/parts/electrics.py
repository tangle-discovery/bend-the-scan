"""Cold electrical parts inside the helium vessel: joints, persistent switch, quench diodes, dump resistors, bus, taps, leads."""
from kit import *
COLL = [10, 12, 16, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 80, 90, 100]
def cbox(sx, sy, sz, c=(0, 0, 0), k=1.2):
    """block with all edges bevelled by k, centre c"""
    a, b, d = sx/2, sy/2, sz/2; p = [(i*(a-k*(q != 0)), j*(b-k*(q != 1)), l*(d-k*(q != 2))) for i in (-1, 1) for j in (-1, 1) for l in (-1, 1) for q in (0, 1, 2)]
    return Manifold.hull_points(np.array(p, 'f8')).translate(c)
def cyx(r, y0, y1, x=0, z=0, n=None): return cyl(r, y0, y1, n=n).rotate((-90, 0, 0)).translate((x, 0, z))
def cxx(r, x0, x1, y=0, z=0, n=None): return cyl(r, x0, x1, n=n).rotate((0, 90, 0)).translate((0, y, z))
def rect(w, h, v=0): return [(-w/2, v-h/2), (w/2, v-h/2), (w/2, v+h/2), (-w/2, v+h/2)]
class Bag:
    """collects placements, one entry per kind"""
    def __init__(s): s.p, s.holes, s.fits = {}, [], set()
    def add(s, id_, make, mat, T, name='', why='', cut=None):
        T = [T] if isinstance(T, np.ndarray) and T.ndim == 2 else list(T)
        if id_ in s.p: s.p[id_]['T'] += T
        else: s.p[id_] = dict(solid=make() if callable(make) else make, mat=mat, T=T, name=name, why=why, cut=cut)
    def fast(s, T, d, grip, pts, z=0., head='socket', nutted=True, hole=True, cut=None):
        """screw, spring washer, washer, and washer + nut on the far side; seat at height z of frame T, grip down from there"""
        sf = '' if cut is None else '_x'; tw, ts = round(.16*d, 2), round(.2*d, 2); need = tw+ts+grip+((tw+.82*d+.25*d) if nutted else 0); L_ = next((q for q in COLL if q >= need), 120)
        M = [T@at(x, y, z, rz=(37*i+17*x+5*y) % 60) for i, (x, y) in enumerate(pts)]
        s.add('screw_m%g_%d_%s%s' % (d, L_, head, sf), lambda: bolt(d, L_, head), 'bolt_black' if head == 'socket' and d >= 8 else 'bolt', mul_(M, at(z=tw+ts)), 'M%g x %d screw' % (d, L_), 'holds the part to its plate', cut)
        s.add('washer_m%g%s' % (d, sf), lambda: washer(d, tw), 'bolt', M+([m@at(z=-grip-tw) for m in M] if nutted else []), 'M%g washer' % d, 'spreads the clamp load on G-10', cut)
        s.add('spring_m%g%s' % (d, sf), lambda: arc(d/2+.25, .92*d, 0, ts, 6, 352, 24), 'zinc', mul_(M, at(z=tw)), 'M%g spring washer' % d, 'keeps the clamp load when the joint shrinks cold', cut)
        if nutted: s.add('nut_m%g%s' % (d, sf), lambda: nut(d), 'bolt', mul_(M, at(z=-grip-tw-.82*d)), 'M%g nut' % d, 'closes the screw joint', cut)
        if hole: s.holes += [(m, d/2+.35) for m in M]
def mul_(A, B): return [a@B for a in A]
def tilt(i): return ((i*7919) % 7-3)*.6
# ---------------------------------------------------------------- modules. z = 0 is the mounting face, z up away from it
PL = 10.  # plate thickness
def tag(B, T, x, y, kind='tag', rz=0, z=0.):
    M = T@at(x, y, z, rz=rz)
    if kind == 'tag':
        B.add('warn_tag', lambda: data_plate(46, 26, .8), 'paint_yellow', M, 'Warning tag', 'HIGH ENERGY, DO NOT OPEN COLD (assumed wording)')
        B.add('warn_text', lambda: union([box(w, 2.4, .3, (-w/2+x0, y0, .95)) for x0, y0, w in ((14, 6, 26), (17, 1, 32), (8, -4, 18))]+[(ngon(3, 7, .8, 1.1)).translate((-16, -6, 0))]), 'plastic_black', M, 'Warning tag print')
        B.add('tag_rivet', lambda: rivet(2.6), 'zinc', [M@at(i*19, j*9, .8) for i in (-1, 1) for j in (-1, 1)], 'Tag rivet'); B.holes += [(M@at(i*19, j*9, 0), 1.4) for i in (-1, 1) for j in (-1, 1)]; B.fits.add(('tag_rivet', 'warn_tag'))
    else:
        B.add('id_label', lambda: box(18, 8, .4, (0, 0, .2), 1), 'label', M, 'Identity label', 'joint or terminal number')
        B.add('id_print', lambda: union([box(1.2, 4, .2, (q, 0, .5)) for q in (-6, -4, 0, 1.8, 5)]+[box(4, 1, .2, (-1, 1.5, .5))]), 'plastic_black', M, 'Label print')
def joint4(B, T, n0=0, ins=False):
    """copper block with four soldered joints"""
    P = [(-33, -24), (33, -24), (-33, 24), (33, 24)]; C = [(-60, -44), (60, -44), (-60, 44), (60, 44)]
    B.add('joint_block', lambda: cbox(134, 104, 30, (0, 0, 15), 2)-union([cyl(14.1, 5, 40).translate((x, y, 0)) for x, y in P]+[cyl(3.4, -1, 40).translate((x, y, 0)) for x, y in C+[(0, 0)]]+[cyx(3, -60, 60, x, 12, 16) for x in (-60+12, 0+11, -11, 48)]+[box(140, 3, 5, (0, y, 0)) for y in (-26, 26)]+[box(140, 14, 8, (0, 10, 0))]), 'copper_bar', T, 'Joint block', 'C10100 copper, cools four superconducting joints')
    B.add('joint_cup', lambda: rev([(0, 6), (12.6, 6), (14, 7.4), (14, 30), (17.5, 30), (17.5, 34), (14, 34), (14, 45), (13, 46), (11.6, 46), (11.6, 10), (0, 10)], 40), 'nickel', [T@at(x, y, 0) for x, y in P], 'Joint cup', 'holds the bare filaments in superconducting solder')
    B.add('joint_solder', lambda: rev([(0, 10), (11.6, 10), (11.6, 43), (10.4, 41.5), (6, 40.6), (0, 41.2)], 36), 'solder', [T@at(x, y, 0) for x, y in P], 'Solder fill', 'Pb-Bi, superconducting at 4.2 K; the joint itself')
    B.add('joint_lid', lambda: cbox(122, 96, 5, (0, 0, 36.5), .8)-union([cyl(14.6, 30, 45).translate((x, y, 0)) for x, y in P]+[cyl(3.4, 30, 45).translate((0, 0, 0))]+[cyl(2.3, 30, 45).translate((x, y, 0)) for x, y in [(-56, 0), (56, 0)]]+[cyl(6.5, 30, 45).translate((x, y, 0)) for x, y in C]), 'g10', T, 'Joint lid', 'G-10 keeps the cups down')
    B.add('joint_clamp', lambda: cbox(118, 13, 4.5, (0, 0, 41.25), .7)-cyl(3.4, 30, 60)-union([cyl(2.3, 30, 60).translate((x, 0, 0)) for x in (-56, 56)]), 'brass', T, 'Joint clamp bar', 'presses the lid on the cup rims')
    G = 6 if ins else PL; B.fast(T, 6, 30+G, C, 30, nutted=not ins); B.fast(T, 6, 43.5+G, [(0, 0)], 43.5, 'hex', nutted=not ins); B.fast(T, 4, 13, [(-56, 0), (56, 0)], 43.5, 'button', nutted=False, hole=False); B.fits.add(('screw_m4_16_button', 'joint_block'))
    def wires(k):
        W = []
        for i, (x, y) in enumerate(P):
            s = 1 if y > 0 else -1
            for j in range(5):
                f = j*72+k*36; dx, dy = 5.5*math.cos(math.radians(f)), 5.5*math.sin(math.radians(f)); e = (j-2)*2.5+(k*1.2)
                W.append(sweep(spline([(x+dx, y+dy, 22), (x+dx, y+dy, 44), (x+dx*.6+e*.3, y+dy*.6+s*4, 52+1.4*(j % 3)), (x+e, y+s*20, 52.5+1.4*(j % 2)), (x+e, y+s*33, 40), (x+e, y+s*36, 16), (x+e, y+s*42, 3.2), (x+e, y+s*52, 1.6)], 34), circ(1.15, 6)))
        return union(W)
    B.add('joint_wires_a', lambda: wires(0), 'copper_wind', T, 'Coil wire ends', 'NbTi in copper; the copper is etched off inside the cup'); B.add('joint_wires_b', lambda: wires(1), 'kapton', T, 'Coil wire ends, wrapped', 'polyimide wrapped until the cup'); B.fits.add(('joint_wires_a', 'joint_wires_b'))
    B.add('wire_comb', lambda: cbox(32, 8, 9, (0, 0, 4.5), .8)-union([box(1.6+1.4, 10, 4.6, (e, 0, 1.6)) for e in np.arange(-5, 7.6, 2.5)]+[cyl(1.7, -1, 12, n=14).translate((x, 0, 0)) for x in (-12.5, 12.5)]), 'g10', [T@at(x+.6, (1 if y > 0 else -1)*64, 0) for x, y in P], 'Wire comb', 'holds five wires apart and down'); B.fits.add(('wire_comb', 'joint_wires_a')); B.fits.add(('wire_comb', 'joint_wires_b'))
    B.fast(T, 3, 9+G, [(x+.6+q, (1 if y > 0 else -1)*64) for x, y in P for q in (-12.5, 12.5)], 9, 'button', nutted=not ins)
    tag(B, T, -30, 42.5, 'id', tilt(n0), 39)
def pswitch(B, T):
    """persistent switch on its cradle, axis along y, 134 mm long"""
    h = 42; M = T@at(0, 0, h, rx=-90)
    def bob():
        s = rev([(6.2, -67), (33, -67), (34, -66), (34, -61), (33, -60), (16, -60), (16, 60), (33, 60), (34, 61), (34, 66), (33, 67), (6.2, 67)], 64)
        return s-union([box(7, 14, 9, (0, 33, z)) for z in (-63.5, 63.5)]+[cyl(2.2, -70, 70, n=14).translate(pol(27, a)) for a in range(45, 360, 90)])
    B.add('sw_bobbin', bob, 'g10', M, 'Switch bobbin', 'carries the bifilar winding')
    B.add('sw_core', lambda: ring(16.05, 23.6, -59.9, 59.9, 48), 'resin', M, 'Potted inner layers', 'NbTi in Cu-30Ni, bifilar, epoxy filled')
    B.add('sw_wire', lambda: helix(24.6, 2.1, 25.5, .98, 36, 7, -58.6), 'copper_wind', M, 'Switch wire, outer layer', 'the superconducting shunt across the coil ends')
    B.add('sw_resin', lambda: rev([(23.7, -3), (25, -4), (27.4, -2), (27.6, 4), (27.5, 59.8), (23.7, 59.8)], 56), 'resin', M, 'Resin jacket', 'epoxy, wet wound'); B.fits.add(('sw_wire', 'sw_resin')); B.fits.add(('sw_wire', 'sw_core'))
    B.add('sw_heater', lambda: ring(27.6, 28.1, 3, 34, 56)-union([box(3, 80, 20, (x, 0, q)) for x, q in ((-22, 14), (-11, 24), (0, 14), (11, 24), (22, 14))]), 'copper_tape', M, 'Heater foil', 'a few watts turn the switch normal')
    B.add('sw_kapton', lambda: ring(28.12, 28.6, 26, 44, 56), 'kapton', M, 'Kapton wrap', 'holds the heater foil')
    B.add('sw_foam', lambda: arc(28.7, 33.4, 30, 59.8, 60, 380, 56), 'foam', M, 'Foam jacket', 'slows helium cooling so little heater power is needed')
    B.add('sw_foam_b', lambda: arc(27.7, 33.4, 45, 59.8, 22, 58, 56), 'foam', M, 'Foam jacket key', 'closing piece'); B.fits.add(('sw_foam_b', 'sw_foam'))
    B.add('sw_band', lambda: ring(33.45, 34.3, -4, 4, 56)+box(12, 7, 8, (0, 36.5, 0))-cxx(1.7, -10, 10, 37.5, 0, 12), 'steel_rolled', [M@at(z=39, rz=70), M@at(z=52, rz=80)], 'Band on the foam jacket')
    B.add('sw_rod', lambda: stud(12, -96, 96, 2.), 'steel_turned', M, 'Switch through rod', 'M12, clamps the bobbin between the brackets')
    B.add('nut_m12', lambda: nut(12), 'bolt', [M@at(z=79.6), M@at(z=-79.6, rx=180)], 'M12 nut'); B.add('washer_m12', lambda: washer(12), 'bolt', [M@at(z=77.5), M@at(z=-79.5)], 'M12 washer')
    B.add('sw_bracket', lambda: plate([(-30, 0), (30, 0), (30, 40), (18, 66), (-18, 66), (-30, 40)], 10, [(0, 42, 6.3), (-20, 14, 2.8), (20, 14, 2.8), (-11, 24, 4), (11, 24, 4)]), 'g10', [T@at(0, 77.3, 0, rx=90), T@at(0, -67.3, 0, rx=90)], 'Switch bracket', 'G-10, holds the switch off the plate')
    ang = lambda: (box(60, 24, 4, (0, 12, 2))+box(60, 4, 26, (0, 2, 13)))-union([cyl(2.8, -1, 9, n=14).translate((x, 15, 0)) for x in (-20, 20)]+[cyx(2.8, -2, 8, x, 14, 14) for x in (-20, 20)])
    B.add('sw_angle', ang, 'alu_milled', [T@at(0, 77.4, 0), T@at(0, -77.4, 0, rz=180)], 'Bracket angle', 'screws the bracket to the plate')
    B.fast(T, 5, 4+PL, [(x, s*92.4) for x in (-20, 20) for s in (-1, 1)], 4)
    for s in (1, -1): B.fast(T@at(0, s*81.4, 14, rx=-90*s), 5, 14, [(-20, 0), (20, 0)], 0, hole=False)
    B.add('sw_leads', lambda: union([cable([(q, -60, 72), (q-2, -70, 76), (q-14, -90, 60), (q-30, -96, 25), (q-40, -98, 4+abs(q)), (q-70, -98, 3+abs(q)*.7)], 1.2, 36, 7) for q in (-2.4, 0, 2.4)]+[cable([(q-1.2, -60, 70.5), (q-3.2, -70, 73.6), (q-15.2, -88, 58), (q-31, -94, 24), (q-41, -95, 3.4+abs(q)), (q-70, -95, 2.6)], 1.2, 36, 7) for q in (-1.2, 1.2)]), 'copper_wind', T, 'Switch leads', 'to the joint cups')
    for k, (m, dx) in enumerate((('kapton', -3), ('pvc_black', 1.))): B.add('sw_heater_lead_%d' % k, lambda dx=dx: cable([(dx, 18, h+29.1), (dx, 40, h+35.5), (dx, 62, h+35.2), (dx-2, 74, h+32), (dx-12, 90, h+4), (dx-32, 96, 12), (dx-48, 98, 1.6), (dx-66, 98, 1.6)], 1.3, 46, 8), m, T, 'Switch heater lead'); B.fits.add(('sw_heater_lead_%d' % k, 'sw_foam')); B.fits.add(('sw_heater_lead_%d' % k, 'sw_kapton'))
    tag(B, T, -8, 45, 'id', 0, h+34.4)
def braid(pts, w=16, h=3.2, n=12, r=1.15, lay=34., up=(0, 0, 1)):
    P = np.asarray(pts, float) if len(pts) > 20 else spline(pts, 64); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; T = np.gradient(P, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]; W = np.tile(np.asarray(up, float), (len(P), 1)); V = W-T*np.sum(W*T, 1)[:, None]; V /= np.linalg.norm(V, axis=1)[:, None]; U = np.cross(V, T); o = []
    for i in range(n):
        f = (d/lay+i/n) % 1; x = (abs(2*f-1)*2-1)*(w/2-r); y = np.where(f < .5, 1, -1)*h/4*np.minimum(1, 6*np.minimum(np.minimum(f, abs(f-.5)), 1-f)); o.append(sweep(P+U*x[:, None]+V*y[:, None], circ(r, 6)))
    return union(o)
def lug(w=20, l=34, t=4, d=8): return cbox(w, l, t, (0, 0, t/2), .6)-cyl(d/2+.4, -1, t+1, n=20)
def quench(B, T, bs=1):
    """copper heat sink with two clamped diode stacks and their tabs"""
    X = (-62, 62); C = [(-113, -73), (113, -73), (-113, 73), (113, 73)]
    def sink():
        g = [box(5, 180, 60, (x, 0, 54)) for x in (-18, -9, 0, 9, 18)]+[box(5, 180, 60, (s*x, 0, 58)) for x in (107, 116) for s in (-1, 1)]
        g += [cyl(4.5, -1, 60, n=20).translate((x, y, 0)) for x, y in C]+[cyl(12, 40, 60).translate((x, y, 0)) for x, y in C]+[cyx(4, -90, 90, x, 13, 16) for x in np.arange(-95, 96, 19)]+[cyl(4.4, 14, 60, n=18).translate((x, y, 0)) for x in X for y in (-44, 44)]+[cyl(4, 25, 60, n=16).translate((x, y, 0)) for x in (-92, -32, 32, 92) for y in (-66, 66)]
        return cbox(250, 170, 52, (0, 0, 26), 3)-union(g)
    B.add('q_sink', sink, 'copper_bar', T, 'Quench heat sink', 'C10100 copper; takes the diode heat while the current dies')
    B.fast(T, 8, 40+PL, C, 40, 'hex')
    S = [T@at(x, 0, 52) for x in X]
    B.add('dio_ins', lambda: rev([(0, 0), (30, 0), (30, 2), (27, 3), (30, 4), (30, 6), (0, 6)], 48), 'ceramic', S+[m@at(z=50) for m in S], 'Insulator disc', 'keeps the stack off the copper')
    B.add('dio_tab_a', lambda: chamfer_cyl(24, 0, 4, .5)+cbox(26, 66, 4, (0, 45, 2), .6)-cyl(4.4, -1, 5).translate((0, 68, 0))-cyl(6.7, -1, 5, n=20).translate((0, 44, 0)), 'copper_bar', [m@at(z=6) for m in S]+[m@at(z=46) for m in S], 'Diode tab, long', 'current into the stack')
    B.add('dio_tab_b', lambda: chamfer_cyl(24, 0, 4, .5)+cbox(26, 66, 4, (0, -45, 2), .6)-cyl(4.4, -1, 5).translate((0, -68, 0))-cyl(6.7, -1, 5, n=20).translate((0, -44, 0)), 'copper_bar', [m@at(z=26) for m in S], 'Diode tab, middle')
    B.add('dio_puck', lambda: rev([(0, 1), (17, 1), (17, 2), (22, 2.5), (22, 5), (19.5, 6), (22, 7), (19.5, 8), (22, 9), (19.5, 10), (22, 11), (22, 13.5), (17, 14), (17, 15), (0, 15)], 48), 'ceramic', [m@at(z=q) for m in S for q in (10, 30)], 'Diode body', 'cold silicon diode, ribbed ceramic case')
    B.add('dio_pole', lambda: chamfer_cyl(16.5, 0, 1., .3), 'nickel', [m@at(z=q) for m in S for q in (10, 25, 30, 45)], 'Diode pole face')
    B.add('dio_pad', lambda: rev([(0, 0), (22, 0), (22, 3), (12, 9), (5, 9), (5, 10), (0, 10)], 40), 'steel_turned', [m@at(z=56) for m in S], 'Pressure pad', 'spreads the clamp force')
    B.add('disc_spring', lambda: rev([(7, 0), (17, 2.2), (17, 3.4), (7, 1.2)], 36), 'steel_ground', [m@at(z=65+3.45*k) if k % 2 == 0 else m@at(z=65+3.45*k+3.4, rx=180) for m in S for k in range(4)], 'Disc spring', 'holds the clamp force through the cool-down'); B.fits.add(('disc_spring', 'dio_pad')); B.fits.add(('disc_spring', 'disc_spring'))
    B.add('dio_bar', lambda: cbox(30, 118, 14, (0, 0, 7), 2)-union([cyl(4.6, -1, 16, n=18).translate((0, y, 0)) for y in (-44, 44)])-cyl(8, -1, 4)-box(12, 70, 6, (0, 0, 13)), 'steel_turned', [m@at(z=78.8) for m in S], 'Clamp bar', 'pulls the diode stack together')
    B.add('dio_rod', lambda: stud(8, 15, 156, 1.6), 'zinc', [T@at(x, y, 0) for x in X for y in (-44, 44)], 'Tie rod M8'); B.fits.add(('dio_rod', 'q_sink'))
    R = [T@at(x, y, 144.8) for x in X for y in (-44, 44)]
    B.add('washer_m8', lambda: washer(8, 1.28), 'bolt', R); B.add('nut_m8', lambda: nut(8), 'bolt', [m@at(z=1.28, rz=i*23) for i, m in enumerate(R)])
    B.add('dio_sleeve', lambda: cyl(6.4, 52.1, 130.7, 4.3, 20), 'g10', [T@at(x, y, 0) for x in X for y in (-44, 44)], 'Rod sleeve', 'insulates the rod from the tabs'); B.fits.add(('dio_sleeve', 'dio_tab_a')); B.fits.add(('dio_sleeve', 'dio_tab_b'))
    # braid between the outer tabs, bus tab between the stacks
    def loop(): z = np.linspace(0, math.pi, 40); return braid(np.c_[np.zeros(40), 78+22*np.sin(z), 78-18*np.cos(z)], 16, 3.2, 10, 1.15, 30, (0, 1, 0))
    br = lambda: braid([(-62, 68, 66), (-50, 70, 70), (-25, 71, 84), (0, 70, 88), (25, 71, 84), (50, 70, 70), (62, 68, 66)], 16, 3.4, 12, 1.2, 34)
    B.add('braid_link', br, 'copper_braid', T, 'Flexible copper braid', 'lets the stacks move when cooling'); B.add('braid_lug', lambda: lug(20, 24, 6, 8), 'nickel', [T@at(x, 68, 62) for x in X], 'Braid end, pressed'); B.fits.add(('braid_link', 'braid_lug')); B.fits.add(('braid_link', 'screw_m8_16_hex')); B.fits.add(('braid_link', 'washer_m8')); B.fits.add(('braid_link', 'spring_m8'))
    B.fast(T, 8, 10, [(x, 68) for x in X], 68, 'hex', nutted=False, hole=False); B.add('nut_m8_thin', lambda: nut(8, 3.2), 'bolt', [T@at(x, 68, 54.7) for x in X], 'M8 thin nut')
    B.add('q_link', lambda: cbox(150, 24, 5, (0, 0, 2.5), .7)-union([cyl(4.4, -1, 8, n=18).translate((x, 0, 0)) for x in X])-box(60, 6, 9), 'copper_bar', T@at(0, -68, 82), 'Diode bus bar', 'joins the two stacks'); B.fast(T, 8, 9, [(x, -68) for x in X], 87, 'hex', hole=False)
def resistor(B, T, rows=9):
    """meander strip on ceramic spools"""
    p = 16.; half = 84; ys = [(i-(rows-1)/2)*p for i in range(rows)]
    def strip():
        P = [(-half-16, ys[0], 0)]
        for i, y in enumerate(ys):
            s = 1 if i % 2 == 0 else -1; P.append((s*half, y, 0))
            if i < rows-1: P += [(s*(half+p/2*math.sin(math.radians(a))), y+p/2*(1-math.cos(math.radians(a))), 0) for a in range(15, 180, 15)]
        P.append(((half+16)*(1 if rows % 2 else -1), ys[-1], 0)); return sweep(np.array(P), rect(1.2, 14, 0), up=(0, 0, 1))
    B.add('dump_strip', strip, 'steel_rolled', [T@at(z=19), T@at(z=39)], 'Dump resistor strip', 'stainless meander, turns stored energy into heat')
    Sp = [((1 if i % 2 == 0 else -1)*half, (ys[i]+ys[i+1])/2) for i in range(rows-1)]
    B.add('dump_spool', lambda: rev([(2.3, 0), (11, 0), (11, 2), (8.5, 3.5), (11, 5), (8.5, 7), (11, 9), (11, 11.6), (6.9, 11.9), (6.9, 26.4), (10, 26.8), (10, 31.6), (6.9, 31.9), (6.9, 46.4), (10, 46.8), (10, 51), (2.3, 51)], 28), 'ceramic', [T@at(x, y, 0) for x, y in Sp], 'Ceramic standoff', 'carries the strip, stands the heat'); B.fast(T, 4, 51+PL, Sp, 51, 'button')
    B.add('dump_guide', lambda: cbox(9, rows*p+6, 48, (0, 0, 24), 1)-union([box(20, 1.8, 40, (0, y, 32)) for y in ys])-union([cyl(2.2, -1, 60, n=12).translate((0, s*(rows*p/2+0), 0)) for s in (-1, 1)]), 'g10', [T@at(x, 0, 0) for x in (-28, 28)], 'Slotted guide', 'keeps the rows from touching')
    B.fast(T, 4, 48+PL, [(x, s*rows*p/2) for x in (-28, 28) for s in (-1, 1)], 48, 'button')
    e = 1 if rows % 2 else -1; tabs = [(-half-24, ys[0]), (e*(half+24), ys[-1])]
    B.add('dump_term', lambda: cbox(20, 20, 5, (0, 0, 49.5), .6)+cbox(5, 14, 42, (7, 0, 31), .5)-cyl(3.3, 40, 60, n=16).translate((-2, 0, 0)), 'copper_bar', [T@at(x, y, 0, rz=0 if x < 0 else 180) for x, y in tabs], 'Resistor terminal'); B.fits.add(('dump_term', 'dump_strip'))
    B.add('dump_post', lambda: rev([(3.3, 0), (9, 0), (9, 3)]+[q for k in range(5) for q in ((7, 5+8*k), (9, 8+8*k))]+[(9, 47), (3.3, 47)], 24)-box(8, 30, 60, (9.5, 0, 38)), 'ceramic', [T@at(x+(-2 if x < 0 else 2), y, 0, rz=0 if x < 0 else 180) for x, y in tabs], 'Terminal post'); B.fast(T, 6, 52+PL, [(x+(-2 if x < 0 else 2), y) for x, y in tabs], 52, 'hex')
def termblock(B, T, n=8, cols=('kapton', 'pvc_black'), ins=False):
    """barrier strip, n ways"""
    w = n*11+22; X = [(i-(n-1)/2)*11 for i in range(n)]
    B.add('term_base_%d' % n, lambda: cbox(w, 30, 8, (0, 0, 4), .8)+union([cbox(1.8, 26, 13, (x-5.5, 0, 9), .4) for x in X+[X[-1]+11]]+[cbox(w-22, 2.2, 15, (0, 0, 8), .4)])-union([cyl(2.3, -1, 20, n=14).translate((s*(w/2-5), 0, 0)) for s in (-1, 1)]+[cyl(1.6, 3, 9, n=10).translate((x, y, 0)) for x in X for y in (-7.5, 7.5)]), 'plastic_black', T, 'Terminal block, %d ways' % n, 'taps, heaters and sensors change over here')
    B.fast(T, 4, 8+(6 if ins else PL), [(s*(w/2-5), 0) for s in (-1, 1)], 8, 'button', nutted=not ins)
    B.add('term_clamp', lambda: box(8, 8, 1.2, (0, 0, .6), 1)-cyl(1.7, -1, 3, n=12), 'brass', [T@at(x, y, 8) for x in X for y in (-7.5, 7.5)], 'Terminal plate')
    B.add('term_lug', lambda: (cyl(3.8, 0, .8, n=18)+box(4, 9, .8, (0, 5, .4))+cyx(2, 7, 13, 0, 1.6, 12))-cyl(1.7, -1, 3, n=12), 'nickel', [T@at(x, y, 9.2, rz=0 if y > 0 else 180) for x in X for y in (-7.5, 7.5)], 'Ring lug')
    B.add('screw_m3_term', lambda: bolt(3, 6, 'button'), 'brass', [T@at(x, y, 10, rz=x*7) for x in X for y in (-7.5, 7.5)], 'M3 terminal screw')
    for k, m in enumerate(cols):
        for s in (1, -1):
            B.add('term_tail_%d_%d%s' % (n, k, 'a' if s > 0 else 'b'), lambda k=k, s=s: union([cable([(x, s*18, 10.8), (x, s*23, 10.4), (x*.8, s*32, 5+(i % 3)*2.2), (x*.4+tilt(i), s*39, 2+(i % 4)*2.3), (8-i*.5+tilt(i), s*(46+i % 5), 2+(i % 4)*2.3)], 1.15, 22, 7) for i, x in enumerate(X) if i % len(cols) == k]), m, T, 'Terminal tail wires')
    B.add('loom_tie', lambda: tie(7.2, 3.6)-box(40, 14, 9, (0, -7.2-3, 0)), 'pvc_black', [T@at(3, s*42, 5.4, rx=90, rz=0) for s in (-1, 1)], 'Loom tie', 'waxed lacing or tie every 50 mm')
def tapboard(B, T):
    """voltage tap board with pins, resistors and a connector"""
    C = [(-58, -36), (58, -36), (-58, 36), (58, 36)]; z = 16
    B.add('tap_board', lambda: cbox(128, 84, 2, (0, 0, z+1), .3)-union([cyl(1.7, 0, 30, n=12).translate((x, y, 0)) for x, y in C]), 'g10', T, 'Voltage tap board', 'one tap at each coil end, for the quench detector')
    B.add('hex_standoff', lambda: ngon(6, 7, 0, z)-cyl(1.55, -1, 6, n=12)-cyl(1.55, z-6, z+1, n=12), 'brass', [T@at(x, y, 0) for x, y in C], 'Hex standoff'); B.fast(T, 3, 2, C, z+2, 'button', nutted=False, hole=False); B.fits |= {('screw_m3_10_button', 'hex_standoff'), ('screw_m3_12_button', 'hex_standoff')}
    B.add('screw_m3_back', lambda: bolt(3, 14, 'button'), 'bolt', [T@at(x, y, -PL, rx=180) for x, y in C], 'M3 x 14 screw'); B.holes += [(T@at(x, y, 0), 1.8) for x, y in C]; B.fits.add(('screw_m3_back', 'hex_standoff'))
    B.add('tap_pin', lambda: rev([(0, -3), (.6, -3), (.6, 0), (1.4, 0), (1.4, 1.5), (.7, 2), (.7, 8), (1.1, 8.5), (1.1, 9.5), (0, 10)], 10), 'brass', [T@at(-49+7*i, y, z+2) for i in range(12) for y in (-24, -12, 22)], 'Tap pin'); B.fits.add(('tap_pin', 'tap_board'))
    B.add('tap_res', lambda: rev([(0, -5), (1.6, -5), (1.9, -4), (1.5, -2.5), (1.5, 2.5), (1.9, 4), (1.6, 5), (0, 5)], 12)+cyl(.4, -9, 9, n=6), 'ceramic', [T@at(-45+13*i, 4, z+4, rx=90) for i in range(6)], 'Tap series resistor', 'limits current in a tap wire')
    B.add('conn_shell', lambda: cbox(22, 56, 12, (0, 0, 6), 1.2)-box(14, 44, 9, (3, 0, 7.5))-box(20, 30, 6, (-12, 0, 6)), 'plastic_black', T@at(48, 0, z+2), 'Board connector shell')
    B.add('conn_pin', lambda: cxx(.6, -5, 9, 0, 0, 8), 'brass', [T@at(44, -18+4*i, z+q+2) for i in range(10) for q in (5, 9)], 'Connector pin'); B.fits.add(('conn_pin', 'conn_shell'))
    B.add('tap_wires', lambda: union([cable([(-49+7*i, -24, z+9), (-49+7*i, -28, z+15), (-46+6*i, -40, z+12), (-30+3*i, -51, 4+(i % 3)*2.4), (-12+i*.8, -62, 2+(i % 4)*2.3)], .9, 24, 6) for i in range(12)]), 'kapton', T, 'Tap wires'); B.fits.add(('tap_wires', 'tap_pin')); B.fits.add(('tap_wires', 'tap_board'))
    B.add('tap_wires_b', lambda: union([cable([(-49+7*i, 22, z+9), (-49+7*i, 26, z+14+(i % 2)), (-46+6*i, 42, z+11), (-26+3*i, 53, 4+(i % 3)*2.4), (-6+i*.8, 64, 2+(i % 4)*2.3)], .9, 24, 6) for i in range(12)]), 'pvc_black', T, 'Tap wires, return'); B.fits.add(('tap_wires_b', 'tap_pin')); B.fits.add(('tap_wires_b', 'tap_board'))
def sensorbox(B, T, ins=False):
    B.add('sens_box', lambda: cbox(66, 44, 22, (0, 0, 11), 1.5)-box(58, 36, 22, (0, 0, 14))+union([cyl(4, 0, 21.9, n=16).translate((x, y, 0)) for x in (-27, 27) for y in (-16, 16)])+cbox(90, 16, 4, (0, 0, 2), .6)-union([cyl(2.3, -1, 9, n=14).translate((x, 0, 0)) for x in (-39, 39)])-union([cyl(1.55, 10, 30, n=10).translate((x, y, 0)) for x in (-27, 27) for y in (-16, 16)])-cyx(5.1, -30, -15, -14, 11, 20)-cyx(5.1, -30, -15, 14, 11, 20), 'alu_milled', T, 'Sensor box', 'temperature and level sensor junctions')
    B.add('sens_lid', lambda: cbox(66, 44, 3, (0, 0, 23.6), .8)-union([cyl(1.7, 20, 30, n=12).translate((x, y, 0)) for x in (-27, 27) for y in (-16, 16)]), 'alu_milled', T, 'Sensor box lid')
    B.fast(T, 3, 3, [(x, y) for x in (-27, 27) for y in (-16, 16)], 25.1, 'button', nutted=False, hole=False); B.fits |= {('screw_m3_10_button', 'sens_box'), ('screw_m3_12_button', 'sens_box')}; B.fast(T, 4, 4+(6 if ins else PL), [(-39, 0), (39, 0)], 4, 'button', nutted=not ins)
    G = [T@at(x, -22, 11, rx=90) for x in (-14, 14)]
    B.add('gland', lambda: (cyl(5, -6, 1, n=20)+ngon(6, 14, 0, 5)+rev([(0, 5), (6, 5), (6, 10), (4, 13), (0, 13)], 24)+cyl(6.4, 5.8, 6.8, n=24))-cyl(2.6, -8, 20, n=16), 'brass', G, 'Cable gland'); B.add('sens_cable', lambda: cable([(0, 0, -10), (0, 0, 14), (0, 2, 26), (-6, 8.6, 40), (-18, 8.6, 52)], 2.5, 30, 10), 'pvc_black', G, 'Sensor cable')
    tag(B, T, 0, 0, 'id', 2, 25.1)
# ---------------------------------------------------------------- bus: profile (u across, v outwards); v = 0 is the back of the trough
def track(B, name, path, up='axis', cut=None, step=80., loom=0, S=None, ends=(14, 12, 30), rag=0):
    """G-10 trough + copper channel + soldered wire pair + clips every 80 mm"""
    P = np.asarray(path, float); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; sf = '' if cut is None else '_'+cut
    def ex(k, k2=None):   # rag = 1 or -1: the end (or start) of the run is a sawn, ragged end; k2 = how far it stands out there
        a, b = (k, k) if k2 is None or not rag else (k, k2) if rag > 0 else (k2, k); return np.vstack([P[0]+(P[0]-P[1])/np.linalg.norm(P[0]-P[1])*a, P[1:-1], P[-1]+(P[-1]-P[-2])/np.linalg.norm(P[-1]-P[-2])*b])
    def fray(X, i, side, w=1.):   # the last pieces of a sawn wire end bend away a little
        if not rag: return X
        X = X.copy(); e = X[-1]-X[-2] if rag > 0 else X[0]-X[1]; e = e/np.linalg.norm(e); q = X[-1] if rag > 0 else X[0]; o = np.array([side[0], side[1], 0.]); z = np.array([0, 0, 1.]); L1 = 9+(i*37) % 23; add = np.array([q+e*L1*f+(o*((i*13) % 9-4)+z*((i*29) % 11-5))*w*f*f for f in (.35, .7, 1.)]); return np.vstack([X, add]) if rag > 0 else np.vstack([add[::-1], X])
    B.add('trough_'+name, lambda: sweep(P, [(-10, 0), (10, 0), (10, -14), (7.6, -14), (7.6, -3), (-7.6, -3), (-7.6, -14), (-10, -14)], up=up), 'g10', np.eye(4), 'Bus trough '+name, 'G-10 trough insulates and holds the bus', cut)
    B.add('channel_'+name, lambda: sweep(ex(ends[0], 7), [(-7, -3), (7, -3), (7, -11.5), (4, -11.5), (4, -7), (-4, -7), (-4, -11.5), (-7, -11.5)], up=up), 'copper_bar', np.eye(4), 'Bus channel '+name, 'C10200 copper stabiliser', cut)
    B.add('solder_'+name, lambda: sweep(ex(ends[1], 4), [(-4, -7), (4, -7), (4, -9.2), (1.5, -8.4), (0, -9.4), (-1.5, -8.4), (-4, -9.2)], up=up), 'solder', np.eye(4), 'Bus solder '+name, '', cut)
    B.add('buswire_'+name, lambda: union([sweep(fray(ex(ends[2], 10), int(q*10)+31, (.7, -.7), .8), [(q-1.4, -8.6), (q+1.4, -8.6), (q+1.4, -10.9), (q-1.4, -10.9)], up=up) for q in (-1.9, 1.9)]), 'copper_wind', np.eye(4), 'Bus wires '+name, 'the coil wire itself, a go and return pair', cut)
    T = np.gradient(P, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]
    def fr(s):
        p = np.array([np.interp(s, d, P[:, i]) for i in range(3)]); t = np.array([np.interp(s, d, T[:, i]) for i in range(3)]); t /= np.linalg.norm(t); w = np.array([p[0], p[1], 0.]) if isinstance(up, str) else np.asarray(up, float); v = w-t*(w@t); v /= np.linalg.norm(v); return frame(p, -v, np.cross(v, t))   # local z points to the open side, y along the run
    n = max(1, int((d[-1]-30)//step)); S = [d[-1]/2+(i-(n-1)/2)*step for i in range(n)] if S is None else S; F = [fr(s) for s in S]
    B.add('bus_clip'+sf, lambda: (box(48, 14, 1.6, (0, 0, .8))+box(23.4, 14, 15.8, (0, 0, 7.9)))-box(20.1, 20, 14.05, (0, 0, 7.02))-union([cyl(2.2, -1, 3, n=12).translate((s*18, 0, 0)) for s in (-1, 1)])-union([box(4, 30, 3, (s*26.0, 0, 1.2)) for s in (-1, 1)]), 'steel_rolled', F, 'Bus P-clip', 'every 80 mm: the bus must not move in the field', cut)
    B.add('clip_pad'+sf, lambda: cbox(48, 18, 4, (0, 0, -2.), .6)-union([cyl(2.3, -5, 3, n=12).translate((s*18, 0, 0)) for s in (-1, 1)]), 'g10', F, 'Clip pad', '', cut)
    for f in F: B.fast(f, 4, 5.6, [(-18, 0), (18, 0)], 1.6, 'button', hole=False, cut=cut)
    Km = [(p+q)/2 for p, q in zip(S, S[1:]) if q-p < 160]; K = [fr(s) for s in Km]; B.add('kapton_wrap'+sf, lambda: box(14.2, 26, .3, (0, 0, 11.7), 0)+union([box(14.8, 9, .5, (0, y, 11.75)) for y in (-8, 5)]), 'kapton', K, 'Kapton wrap', 'polyimide tape over the soldered pair', cut)
    if loom:
        E = np.c_[P[:, :2], 0*P[:, 0]]/np.linalg.norm(P[:, :2], axis=1)[:, None] if isinstance(up, str) else np.tile(np.asarray(up, float), (len(P), 1)); b = np.cross(T, E); u = np.linspace(0, d[-1], max(24, int(d[-1]/14))); PP, RR, BB = [np.c_[[np.interp(u, d, A[:, i]) for i in range(3)]].T for A in (P, E, b)]
        X0 = PP+BB*loom+RR*-6; B.add('loom_'+name, lambda: sweep(X0, circ(4.5, 14)), 'pvc_black', np.eye(4), 'Loom '+name, 'quench heater, tap and sensor wires in one black sleeve', cut)
        if rag:
            for k in range(4):
                f = k*math.pi/2+.5; o = BB*2*math.cos(f)+RR*2*math.sin(f); w5 = (lambda X: X[-3:] if rag > 0 else X[:3])(X0+o)
                B.add('loomwire_%s_%d' % (name, k), lambda w5=w5, k=k: sweep(fray(w5, k*3+5, (-.6, .8), 1.6), circ(1.4, 8)), 'kapton' if k % 2 else 'copper_wind', np.eye(4), 'Loom '+name+' wire %d' % k, 'stands out of the sawn sleeve', cut); B.fits.add(('loomwire_%s_%d' % (name, k), 'loom_'+name))
        sg = []
        for q in np.arange(30, d[-1]-10, 80):
            p, t, e = [np.array([np.interp(q, d, A[:, i]) for i in range(3)]) for A in (P, T, E)]; e /= np.linalg.norm(e); t /= np.linalg.norm(t); sg.append(frame(p+np.cross(t, e)*loom-6*e, t, np.cross(t, e))@at(rz=(q*7) % 40-20))
        B.add('lacing'+sf, lambda: ring(4.6, 5.5, -2, 2, 18)+box(3.4, 3, 4.6, (0, -5.9, 0))+box(2, 7, .8, (1, -9.3, 0)), 'cable_grey', sg, 'Lacing', 'waxed cord knot every 80 mm', cut)
    return fr, d[-1]
def ubolt(B, a, z, reach, cut=None):
    """U bolt round a tie bar with a G-10 block down to radius 810-reach"""
    T = frame(np.array(pol(L.TIE['r'], a, z)), -np.array(pol(1, a)), (0, 0, 1)); c = 21.2; l = 18+reach; k = 'ubolt_%d' % reach
    def ub(): t = np.linspace(0, math.pi, 21); return sweep(np.vstack([[(c, 0, l)], np.c_[c*np.cos(t), 0*t, -c*np.sin(t)], [(-c, 0, l)]]), circ(3, 10))
    B.add(k, ub, 'steel_turned', T, 'U bolt M6 on the tie bar', 'the bus hangs on the tie bar'); B.add(k+'_block', lambda: cbox(62, 18, reach, (0, 0, 18+reach/2), .8)-union([cyl(3.25, 0, 90, n=14).translate((s*c, 0, 0))+cyl(7.2, 18+reach-8, 90).translate((s*c, 0, 0)) for s in (-1, 1)]), 'g10', T, 'Saddle block')
    N = [T@at(s*c, 0, 18+reach-8, rz=20*s) for s in (-1, 1)]; B.add('washer_m6', lambda: washer(6, .96), 'bolt', N, 'M6 washer'); B.add('nut_m6', lambda: nut(6), 'bolt', mul_(N, at(z=.96)), 'M6 nut')
def riser(B, a, z, r0, r1, i):
    """radial bus from a coil flange to the tie bar run, open side to the patient end"""
    e = np.array(pol(1, a)); s = 1 if z > 0 else 1; p = [np.array(pol(r, a, z-7)) for r in np.linspace(r0, r1, 8)]
    track(B, 'R%d' % i, p, up=(0, 0, -1), step=66, ends=(3, 2, 4))
    B.add('riser_foot', lambda: cbox(50, 24, 9, (0, 0, 4.5), .8)-box(20.4, 14.4, 12, (0, 0, 9)), 'g10', frame(np.array(pol(r0-4, a, z)), e, (-e[1], e[0], 0)), 'Riser foot', 'stands on the guide comb of the former'); B.fits |= {('riser_foot', 'trough_R%d' % i), ('riser_foot', 'channel_R%d' % i), ('riser_foot', 'buswire_R%d' % i)}
# ---------------------------------------------------------------- plates
def plates(B, S_):
    """after all modules: drill the plates"""
    for i, (a, z0, w, h, xc, r0) in enumerate(S_):
        T = frame(np.array(pol(r0, a, z0)), np.array(pol(1, a)), (-math.sin(math.radians(a)), math.cos(math.radians(a)), 0)); I = np.linalg.inv(T); H = []
        for M, r in B.holes:
            q = I@M
            if abs(q[2, 2]) > .99 and abs(q[0, 3]-xc) < w/2+4 and abs(q[1, 3]) < h/2+4 and -75 < q[2, 3] < 95: H.append((q[0, 3], q[1, 3], r))
        G = [(x+xc, y, 2.7) for x in np.arange(-w/2+14, w/2-13, 20) for y in (-h/2+8, h/2-8)]+[(x+xc, y, 2.7) for x in (-w/2+14, w/2-14) for y in np.arange(-h/2+28, h/2-27, 20)]; G = [g for g in G if all(math.hypot(g[0]-q[0], g[1]-q[1]) > g[2]+q[2]+8 for q in H)]
        s = cbox(w, h, PL, (xc, 0, PL/2), 1.6)-union([cyl(r, -1, PL+1, n=14).translate((x, y, 0)) for x, y, r in H+G])
        B.add('plate_%d_%s%d%s' % (a, 'p' if z0 > 0 else 'm', abs(z0), '' if r0 == 818 else '_deck'), s, 'g10', T, 'Mounting plate %d deg' % a, 'G-10CR, 10 mm, ' + ('bridges two tie bars' if r0 == 818 else 'inner deck (assumed place), hangs on rods'))
def hooks(B, a, z0, sides=(-1, 1)):
    U = frame(np.array(pol(818, a, z0)), -np.array(pol(1, a)), (-math.sin(math.radians(a)), math.cos(math.radians(a)), 0)); x0, zb = 828*math.sin(math.radians(15)), 818-828*math.cos(math.radians(15))
    def hook():
        s = cyx(28, -9, 9, 0, zb, 48)+cbox(56, 18, 9, (32, 0, 4.5), .8)+cbox(18, 18, 14, (22, 0, 9), .8); s = s-cyx(18.15, -20, 20, 0, zb, 48)-box(200, 60, 60, (0, 0, -30)); s = s-box(80, 60, 80, (0, 0, -40)).rotate((0, 30, 0)).translate((-8.95, 0, 3.0)); return s-cyl(4.3, -5, 60, n=18).translate((46, 0, 0))-cxx(2.6, 15, 40, 0, 18, 12)
    M = [U@at(s*x0, v, 0, rz=0 if s < 0 else 180) for s in sides for v in ((-94, 94) if s < 0 else (-74, 74))]
    B.add('tie_hook', hook, 'alu_milled', M, 'Tie bar clamp', 'hooks the G-10 plate to the tie bar')
    for m in M: B.fast(m, 8, 9+PL, [(46, 0)], 9, 'hex')
def under(a, z, r=818): return frame(np.array(pol(r, a, z)), -np.array(pol(1, a)), (-math.sin(math.radians(a)), math.cos(math.radians(a)), 0))
def over(a, z, r=828): return frame(np.array(pol(r, a, z)), np.array(pol(1, a)), (-math.sin(math.radians(a)), math.cos(math.radians(a)), 0))
def leadsocket(B):
    """two sockets under the necks of the current leads: axis outwards, z = 0 at r 818 (underside of the plate)"""
    T = frame(np.array(pol(818, 90, -337.7)), np.array(pol(1, 90)), (0, 0, 1)); X = (-20, 20); C = [(-46, -30), (46, -30), (-46, 30), (46, 30)]
    B.add('ls_block', lambda: cbox(110, 76, 50, (0, 0, -25), 2)-union([cyl(16.2, -60, 5).translate((x, 0, 0)) for x in X]+[cyl(3.4, -60, 5, n=16).translate((x, y, 0)) for x, y in C]+[box(4, 80, 30, (0, 0, -40))]), 'g10', T, 'Lead socket block', 'insulates the two poles')
    B.add('ls_socket', lambda: rev([(11.6, -2), (16, -2), (16, -50), (19, -50), (19, -58), (9, -58), (9, -46), (11.6, -46), (11.6, -40), (12.6, -39), (12.6, -31), (11.6, -30), (11.6, -22), (12.6, -21), (12.6, -13), (11.6, -12)], 48), 'copper_bar', [T@at(x, 0, 0) for x in X], 'Lead socket', 'C14500 copper, takes the plug-in current lead')
    B.add('ls_band', lambda: rev([(11.2, 0), (12.5, 0), (12.5, 7.8), (11.2, 7.8), (10.2, 5.5), (10.2, 2.3)], 48)-union([box(1., 6, 6, (0, 11, 3.9)).rotate((0, 0, 15*i)) for i in range(24)]), 'brass', [T@at(x, 0, z) for x in X for z in (-38.9, -20.9)], 'Multi-contact band', 'spring louvres carry the ramp current')
    B.add('ls_cone', lambda: rev([(11.4, 0), (18.5, 0), (18.5, 11), (22, 11), (22, 14), (19.6, 14), (18.6, 11), (12, 1.6)][::1], 48), 'brass', [T@at(x*1., 0, 0) if False else T@at(x*1.12, 0, 0) for x in X], 'Guide cone', 'steers the lead into its socket')
    B.fast(T@at(rx=180), 6, 60, C, 50, 'socket'); B.holes += [(T@at(x*1.12, 0, 0), 18.9) for x in X]
    B.add('ls_tab', lambda: cbox(26, 72, 5, (0, 22, 2.5), .7)-cyl(5.2, -1, 9, n=20)-union([cyl(3.3, -1, 9, n=16).translate((q, 48, 0)) for q in (-6, 6)]), 'copper_bar', [T@at(x*1.0+(-4 if x < 0 else 4), 0, -63, rz=0) for x in X], 'Socket tab')
    B.add('ls_screw', lambda: bolt(10, 12, 'hex'), 'bolt', [T@at(x+(-4 if x < 0 else 4), 0, -63, rx=180) for x in X], 'M10 socket screw')
    B.add('ls_braid', lambda: braid([(0, 48, -65), (0, 60, -65.5), (0, 74, -58), (0, 80, -42), (0, 79, -24), (0, 72, -10), (0, 62, -6.2), (0, 48, -6)], 20, 3.6, 14, 1.25, 38), 'copper_braid', [T@at(x+(-4 if x < 0 else 4), 0, 0) for x in X], 'Lead braid', 'soft link from socket to joint block')
    Y = [(x+(-4 if x < 0 else 4), 57) for x in X]; B.add('ls_lug', lambda: lug(22, 24, 4, 6), 'nickel', [T@at(x, y, -4) for x, y in Y], 'Lead braid lug'); B.fast(T@at(rx=180), 6, 8.4+PL, [(x, -y) for x, y in Y], 8.4, 'hex')
    for q in ('screw_m6_30_hex', 'screw_m6_35_hex', 'washer_m6', 'spring_m6'): B.fits.add((q, 'ls_braid'))
    return T
def bartrack(B, name, a, side, off, z0, z1, zs, zt, cut=None, loom=16):
    """bus run beside a tie bar; side: unit vector from the bar to the run; off: bar centre to the back of the trough; zs clips, zt straps"""
    c = np.array(pol(L.TIE['r'], a)); w = np.asarray(side, float); P = [c+w*off+np.array([0, 0, z]) for z in np.linspace(z0, z1, 8)]; track(B, name, P, up=-w, cut=cut, loom=loom, S=[z-z0 for z in zs]); sf = '' if cut is None else '_'+cut
    M = [frame(c+np.array([0, 0, z]), (0, 0, 1), w) for z in zt]
    B.add('strap_saddle_%d' % off+sf, lambda: box(off-8, 24, 18, ((off+8)/2, 0, 0))-cyl(18.1, -20, 20, n=48)-union([box(3, 3, 30, (off-4, s*12, 0)) for s in (-1, 1)]), 'g10', M, 'Bar saddle', 'sets the bus off the tie bar', cut)
    def band():
        q = lambda e: CrossSection.batch_hull([CrossSection.circle(18.05+e, 64), CrossSection.square((1, 24+2*e), True).translate((off-3.6-.5+.5*0, 0))]) if False else cyl(18.05+e, -5, 5, n=64)
        return (Manifold.batch_hull([q(.45), box(1, 25, 10, (off-4, 0, 0))])-Manifold.batch_hull([cyl(18.06, -9, 9, n=64), box(1, 24.1, 18, (off-4.45, 0, 0))]))+cbox(14, 4, 12, (4, 20.2, 0), .5).rotate((0, 0, -4))
    B.add('strap_band_%d' % off+sf, band, 'steel_rolled', M, 'Bar strap with buckle', 'thin enough to pass under the plates', cut); B.fits.add(('strap_band_%d' % off+sf, 'strap_saddle_%d' % off+sf))
def rods(B, a, rlo, rhi, pts):
    """hanger rods M10 between a deck (bottom rlo) and a plate (bottom rhi)"""
    M = [frame(np.array(pol(rlo, a, z)), np.array(pol(1, a)), (-math.sin(math.radians(a)), math.cos(math.radians(a)), 0))@at(u, 0, 0) for u, z in pts]; h = rhi-rlo
    B.add('hang_rod', lambda: stud(10, -13, h+PL+14, 2.), 'steel_turned', M, 'Hanger rod M10', 'carries the inner deck'); B.add('hang_sleeve', lambda: rev([(5.3, PL+1.7), (9, PL+1.7), (9, h-1.7), (5.3, h-1.7)], 24)-union([ring(8.2, 12, q, q+2, 24) for q in np.arange(PL+14, h-10, 22)]), 'g10', M, 'Rod sleeve, grooved', 'keeps deck and plate apart')
    B.add('washer_m10', lambda: washer(10, 1.6), 'bolt', [m@at(z=q) for m in M for q in (-1.6, PL, h-1.6, h+PL)], 'M10 washer'); B.add('nut_m10', lambda: nut(10), 'bolt', [m@at(z=-1.6-8.2) for m in M]+[m@at(z=h+PL+1.6) for m in M], 'M10 nut'); B.holes += [(m, 5.3) for m in M]+[(m@at(z=h), 5.3) for m in M]
def omega(B, T, w=92, h=30, cut=None):
    """laminated copper expansion bend, ends at x = +-w/2"""
    def leaf(k):
        t = np.linspace(0, math.pi, 25); r = 16; X = np.r_[[-w/2-14, -w/2+4, -r-8], -r*np.cos(t)*1.0, [r+8, w/2-4, w/2+14]]; Z = np.r_[[0, 0, 3], 14+h*np.sin(t)**.8, [3, 0, 0]]; P = np.c_[X, 0*X, Z]; P = smooth_path(P, 5., 12.); N = np.gradient(P, axis=0); N /= np.linalg.norm(N, axis=1)[:, None]; return P+np.c_[-N[:, 2], 0*N[:, 0], N[:, 0]]*k*1.15
    for k in range(5): B.add('omega_leaf_%d' % k, lambda k=k: sweep(leaf(k), rect(16, .9), up=(0, 1e-3, 1) if False else (0, 1, 0)) if False else sweep(leaf(k), [(-.45, -8), (.45, -8), (.45, 8), (-.45, 8)], up=(0, 1, 0)), 'copper_bar' if k % 2 else 'copper_tape', T, 'Expansion bend leaf %d' % k, 'takes up the shrinkage of the bus', cut)
    sf = '' if cut is None else '_'+cut
    B.add('omega_clamp'+sf, lambda: cbox(12, 24, 3, (0, 0, 6.7), .5), 'brass', [T@at(s*(w/2+6), 0, 0) for s in (-1, 1)], 'Expansion bend clamp', '', cut)
def build():
    S = Sub('electrics', 'he'); B = Bag(); ST = []
    def st(a, z, w=432, h=210, xc=0, sides=(-1, 1)): ST.append((a, z, w, h, xc, 818)); hooks(B, a, z, sides); return over(a, z), under(a, z)
    Zm, Zp = -170, 170; lead_in = []
    # 120 deg, service side: diodes under the plate, joints on top
    O, U = st(120, Zm); quench(B, U@at(-52, 0, 0)); joint4(B, O@at(92, 0, 0), ins=True); termblock(B, O@at(-60, -30, 0), ins=True); sensorbox(B, O@at(-60, 60, 0), ins=True)
    # 120 deg, patient side: terminals and sensors
    O, U = st(120, Zp); joint4(B, O@at(92, 0, 0), 5, ins=True); sensorbox(B, O@at(-30, 20, 0))
    # 90 deg: eight joints on top, the coil leads come up through the plate
    O, U = st(90, Zm); joint4(B, O@at(-74, 0, 0), 1); joint4(B, O@at(74, 0, 0), 2)
    B.holes += [(O@at(u, 10, 0), 4.6) for u in (-110, -90, -57, -28, 0, 28, 57, 90, 110)]; B.add('lead_bush', lambda: rev([(3, -14), (4.4, -14), (4.4, -10.1), (7, -10.1), (7, -12.5), (9, -12.5), (9, -10.1), (4.4, -10), (4.4, 2.5), (3, 2.5)][::1], 24) if False else cyl(4.4, -13, 2.5, 3.4, 24)+ring(4.3, 7.5, -12, -10.02, 24), 'g10', [O@at(u, 10, 0) for u in (-110, -90, -57, -28, 0, 28, 57, 90, 110)], 'Lead bushing', 'coil leads pass the plate here')
    O, U = st(90, Zp); termblock(B, O@at(-140, 0, 0)); termblock(B, O@at(140, 0, 0)); sensorbox(B, O@at(0, 60, 0)); tapboard(B, O@at(0, -30, 0))
    for a in (60, 30):
        O, U = st(a, Zm); quench(B, U); termblock(B, O@at(-70, 0, 0), ins=True); sensorbox(B, O@at(70, 0, 0), ins=True)
        O, U = st(a, Zp); resistor(B, U); termblock(B, O@at(-70, 0, 0)); sensorbox(B, O@at(70, 0, 0))
    # inner deck at 120 deg, just behind the cut face
    DR = 598; ST.append((120, 0, 226, 644, 7, DR)); D = over(120, 0, DR+PL); rods(B, 120, DR, 818, [(u, z) for u in (-96, 107) for z in (-268, -73.5, 73.5, 268)])
    pswitch(B, D@at(62, -171, 0)); joint4(B, D@at(45, 0, 0, rz=90), 3); resistor(B, D@at(22, 193, 0, rz=90))
    # 210 and 240 deg: the same on the lower face of the cut
    O, U = st(210, Zm); joint4(B, O@at(66, 0, 0), 4); termblock(B, U@at(142, 0, 0))
    O, U = st(210, Zp); termblock(B, O@at(40, -50, 0)); termblock(B, O@at(40, 50, 0)); sensorbox(B, O@at(120, 0, 0, rz=90))
    O, U = st(240, Zm); termblock(B, O@at(-70, 0, 0)); sensorbox(B, O@at(70, 0, 0)); resistor(B, U)
    O, U = st(240, Zp); termblock(B, O@at(-70, 0, 0)); sensorbox(B, O@at(70, 0, 0)); tapboard(B, U@at(0, 0, 0))
    ST.append((225, 0, 270, 760, -28, DR)); D = over(225, 0, DR+PL); quench(B, D@at(-76, -178, 0, rz=90)); tapboard(B, D@at(-94, 15, 0, rz=0)); resistor(B, D@at(-82, 206, 0, rz=90)); termblock(B, D@at(60, 180, 0, rz=90)); sensorbox(B, D@at(66, 40, 0, rz=90)); tag(B, D, 60, 270, rz=88)
    PZ = [(0, z) for z in (-348, 60, 348)]; M = [D@at(u, z, 0) for u, z in PZ]; H = 810-DR-PL
    B.add('deck_post', lambda: (rev([(0, 0), (26, 0), (26, 7), (15, 10), (11, 16), (11, H-14), (15, H-8), (15, H+6), (0, H+6)], 40)-cyx(18.1, -40, 40, 0, H+18, 48)-union([cyl(3.4, -1, 9, n=14).translate((s*20, 0, 0)) for s in (-1, 1)])-union([cyl(7.4, 7, 60).translate((s*20, 0, 0)) for s in (-1, 1)])), 'alu_milled', M, 'Deck post', 'stands the inner deck off the tie bar')
    for m in M: B.fast(m, 6, 7+PL, [(-20, 0), (20, 0)], 7, 'hex')
    # lead socket plate under neck 1
    ST.append((90, -337.7, 170, 106, 0, 818)); T = leadsocket(B); B.add('splice', lambda: cbox(26, 60, 8, (0, 0, 4), .8)-union([cyl(3.4, -1, 9, n=14).translate((0, y, 0)) for y in (-20, 20)]), 'g10', [over(90, -280)@at(x, 0, 0) for x in (-70, 70)], 'Splice bar', 'ties the socket plate to the joint plate'); B.fast(over(90, -280), 6, 8+PL, [(x, y) for x in (-70, 70) for y in (-20, 20)], 8)
    plates(B, ST)
    # bus runs on the tie bars; clips and straps miss the plate hooks and the saddles of the centre coil
    pm = lambda *q: sorted([-x for x in q]+list(q)); r = lambda a: np.array(pol(1, a)); t = lambda a: np.array([-math.sin(math.radians(a)), math.cos(math.radians(a)), 0.])
    bartrack(B, 'Z0', 105, -r(105), 28, -248, 248, pm(50, 123, 170, 217), pm(146, 194))
    for i, a in enumerate((75, 45)): bartrack(B, 'Z%d' % (i+1), a, -r(a), 28, -400, 400, pm(50, 123, 170, 217, 300, 350, 390), pm(146, 194, 325, 372))
    a, w, cut = 135, t(135), 'former'
    for j, s in enumerate((-1, 1)):
        q = [55, 123, 180, 217, 300, 340, 385]; v = [150, 200, 320, 362]; f = (lambda x: sorted(-y for y in x)) if s < 0 else sorted; bartrack(B, 'B0%d' % j, a, w, 32, *((-400, -58) if s < 0 else (58, 400)), f([x+8 for x in q]), f([x+4 for x in v]), cut, 16)
    omega(B, frame(np.array(pol(828, a))+w*43.6, w, (0, 0, 1)), 88, 26, cut)
    for j, (u, a) in enumerate(((195, 210), (-140, 120))):
        q = [-215, -170, -122, 122, 170, 215]; c = np.array(pol(828, a))+t(a)*u
        for k, z0 in enumerate((-278, 78)): track(B, 'C%d%d' % (j, k), [c+r(a)*9.5+np.array([0, 0, z]) for z in np.linspace(z0, z0+200, 8)], up=-r(a), S=[z-z0 for z in q if z*z0 > 0], loom=-16 if j == 0 else 16, ends=(8, 6, 16))
        B.add('track_foot', lambda: cbox(22, 18, 5.4, (0, 0, 2.7), .4), 'g10', [over(a, z)@at(u, 0, 0) for z in q], 'Track foot', 'lifts the clip nuts off the plate')
    for i, z in enumerate((-300, 300)):
        for j, (a0, a1, rag) in enumerate(((97, 133.4, 1), (207.2, 252, -1))): track(B, 'A%d%d' % (i, j), [pol(786, a, z) for a in np.linspace(a0, a1, 26)], cut='none', loom=16 if z < 0 else -16, rag=rag, S=None)
        for a in (105, 225): ubolt(B, a, z, 24)
    for i, (a, z) in enumerate(((105, -220), (105, 220), (75, -396), (75, 396))): riser(B, a, z, 574, 778, i)
    for id_, p in B.p.items(): S.add(id_, p['solid'], 'resin' if p['mat'] == 'g10' else p['mat'], p['T'], p['name'], p['why'], p['cut'])
    for a, b in B.fits: S.fit(a, b)
    return S
