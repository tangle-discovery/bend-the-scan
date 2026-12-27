"""Covers, lights and controls: moulded skins on an aluminium frame, front with funnel, light ring, control panels, fans, ducts, foam, harness, plinth.
Skins follow the earlier model (cover_front, cover_rear, cover_barrel). Frame, fasteners, fans, ducts and controls are assumed sizes in normal metric steps."""
from kit import *
from scipy.interpolate import PchipInterpolator
AS = ' (assumed size)'
_h = PchipInterpolator([-60, 18, 23, 27, 31, 36, 41, 46, 51, 56, 60, 64, 76, 90, 97, 102, 107, 112, 117, 122, 129, 137, 143, 300], [0, 0, 1, 14, 46, 94, 141, 181, 217, 238, 250, 253, 259, 259, 251, 239, 227, 201, 165, 120, 43, 6, 0, 0])
def R(a, z):
    """outer face of the barrel cover: radius at angle a and z; the hood bulges over the turret feet and runs out to 1070 at both ends"""
    t = np.clip((888-np.abs(z))/300., 0, 1); return 1070+_h(np.asarray(a, float))*t*t*(3-2*t)
def off(d): return lambda a, z: R(a, z)-d
def patch(a0, a1, z0, z1, fo, fi, da=2.5, dz=16.):
    """solid between two surfaces r = fi(a, z) and r = fo(a, z)"""
    k = lambda p, q, d: np.r_[p, [x for x in np.arange(math.ceil(p/d)*d, q, d) if p+.04*d < x < q-.04*d], q]; ga, gz = k(a0, a1, da), k(z0, z1, dz); n, m = len(ga)-1, len(gz)-1; A, Z = np.meshgrid(ga, gz, indexing='ij'); X = []     # common grid, so that skins on top of each other share their facets
    for f in (fo, fi): r = f(A, Z)*np.ones_like(A); X.append(np.stack([r*np.cos(np.radians(A)), r*np.sin(np.radians(A)), Z], -1).reshape(-1, 3))
    N = (n+1)*(m+1); I = np.arange(N).reshape(n+1, m+1); a, b, c, d = I[:-1, :-1].ravel(), I[1:, :-1].ravel(), I[1:, 1:].ravel(), I[:-1, 1:].ravel(); F = [np.c_[a, b, c], np.c_[a, c, d], np.c_[a, c, b]+N, np.c_[a, d, c]+N]
    e = np.r_[I[:, 0], I[-1, 1:], I[-2::-1, -1], I[0, -2:0:-1]]; q = np.roll(e, -1); F += [np.c_[e, e+N, q+N], np.c_[e, q+N, q]]
    return Manifold(Mesh(np.concatenate(X).astype('f4'), np.concatenate(F).astype('u4')))
def P(a, z, d=0.):
    """place on the barrel surface, d below it; own z outwards, own x round the machine"""
    o = lambda a, z: np.array(pol(float(R(a, z))-d, a, z)); u, w = o(a+.3, z)-o(a-.3, z), o(a, z+4)-o(a, z-4); n = np.cross(u, w); n /= np.linalg.norm(n); o0 = np.array(pol(float(R(a, z)), a, z))-n*d; return frame(o0, n, u)
# ---- the end covers: profile (r, z) of the outer face, from the earlier model
_pf = [(300, 745), (301.5, 771.4), (306.1, 797.6), (313.6, 823.2), (324.1, 847.9), (337.3, 871.5), (353.1, 893.7), (371.5, 914.3), (392.1, 933), (414.7, 949.7), (439.1, 964.1), (465.1, 976.1), (492.3, 985.6), (520.4, 992.5), (549.2, 996.6), (578.2, 998), (658.6, 1001.7), (739, 1005.1), (819.3, 1007.7), (899.7, 1009.4), (980, 1010), (995.6, 1008.6), (1010.8, 1004.6), (1025, 997.9), (1037.9, 988.9), (1048.9, 977.9), (1057.9, 965), (1064.6, 950.8), (1068.6, 935.6), (1070, 920), (1070, 895)]
_pf = np.array(_pf, float); _s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(_pf, axis=0), axis=1))]
def cut_pf(r0, r1):
    """points of the profile between two radii (outer end: r1 = 1070 keeps the rim)"""
    i = np.arange(len(_pf)); f = PchipInterpolator(_pf[:-1, 0], _pf[:-1, 1]); m = (_pf[:, 0] > r0+.5) & (_pf[:, 0] < r1-.5) if r1 < 1069 else _pf[:, 0] > r0+.5; q = _pf[m]
    return np.vstack([[(r0, float(f(r0)))], q] + ([[(r1, float(f(r1)))]] if r1 < 1069 else []))
def nrm(q): t = np.gradient(q, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; return np.c_[t[:, 1], -t[:, 0]]          # inwards: towards the vessel
def band(r0, r1, d0, d1):
    q = cut_pf(r0, r1); n = nrm(q); n[0] = n[0] if r0 > 301 else (1, 0); return np.vstack([q+n*d0, (q+n*d1)[::-1]])
def zf(r, d=0.): q = cut_pf(300, 1070); f = PchipInterpolator(_pf[:-1, 0], _pf[:-1, 1]); return float(f(r))-d
def F(r, a, d=0.):
    """place on the front face at radius r, angle a, d below it; own z towards the room, own x to the right for the reader, y up"""
    q = cut_pf(300, 1070); e = 2.; t = np.array([2*e, zf(r+e)-zf(r-e)]); t /= np.linalg.norm(t); n2 = np.array([-t[1], t[0]]); c, s = math.cos(math.radians(a)), math.sin(math.radians(a)); n = np.array([n2[0]*c, n2[0]*s, n2[1]]); return frame(np.array([r*c, r*s, zf(r)])-n*d, n, (1, 0, 0))
def sector(poly, a0, a1): return rev(poly, 240, a1-a0).rotate((0, 0, a0))
def rib(poly, a, t):
    """flat rib from an (r, z) outline, standing in the plane of angle a, t thick"""
    s = plate(poly, t, z0=-t/2); return s.transform(np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float)).rotate((0, 0, a))
MZ = np.diag([1., 1., -1., 1.])
def mz(T): """same thing at the other end: turned half round the y axis"""; return [at(ry=180)@t for t in (T if isinstance(T, list) else [T])]
def flat(o, y=1): return at(*o)
def mirror_z(s): return s.mirror((0, 0, 1))
HALF_Y = box(3000, 1200, 3000, (0, -985-600, 0))          # what the plinth takes from the round end covers

def front(S):
    seams = [45, 135, 225, 270, 315]; ends = [(-45, 45), (45, 135), (135, 225), (225, 270), (270, 315)]; nm = ['right', 'top', 'left', 'low_left', 'low_right']
    # what passes through the front skin
    H = {'panel': [(700, 0), (700, 180)], 'laser': [(545, 90), (545, 0), (545, 180)], 'speaker': [(790, 58), (790, 122)], 'fan': [(800, 238), (800, 302)], 'disp': [(790, 90)]}
    holes = [put(box(150, 250, 90, r=12), F(700, a, 0)) for _, a in H['panel']]+[put(box(30, 52, 90, r=14), F(r, a)) for r, a in H['laser']]+[put(cyl(66, -60, 60), F(r, a)) for r, a in H['speaker']]+[put(box(210, 150, 90, r=10), F(r, a)) for r, a in H['fan']]+[put(box(280, 120, 90, r=10), F(r, a)) for r, a in H['disp']]
    sc = []
    for a in seams:
        for r in (560, 680, 820, 960):
            for s in (-1, 1): sc.append((r, a+s*math.degrees(17/r)))
    sch = [put(cyl(4.6, -60, 60, n=12), F(r, a)) for r, a in sc]
    cutters = union(holes+sch)
    gel, gl, fl = band(504, 1070, 0, 1.2), band(504, 1070, 1.2, 5), band(506, 1068, 1, 28)
    for (a0, a1), n in zip(ends, nm):
        g = .0835  # half of a 3 mm seam at r 1030, in degrees
        def trim(s): s = s-cutters-HALF_Y; return s
        k0, k1 = a0+g, a1-g
        S.add('front_gelcoat_'+n, trim(sector(gel, k0, k1)), 'paint_white', name='Front cover panel, gelcoat face, '+n.replace('_', ' '), why='smooth washable skin of the front, RAL 9003 as before')
        body = [sector(gl, k0, k1), rib(fl, k0+.16, 4), rib(fl, k1-.16, 4), arc(504, 508, zf(504)-32, zf(504)-3, k0, k1, 240), arc(1012, 1066, 895, 899.5, k0, k1, 240)]
        q = trim(union(body))
        if n.startswith('low'): q = q+(box(900, 4.5, 85, (0, -982.7, 950)) ^ sector([(0, 880), (1062, 880), (1062, 1003), (0, 1003)], k0, k1))
        S.add('front_laminate_'+n, q, 'sglass', name='Front cover panel, glass-fibre body, '+n.replace('_', ' '), why='carries the gelcoat; edges are returned 32 mm for stiffness and the joint'); S.fit('front_gelcoat_'+n, 'front_laminate_'+n)
    # stiffening ribs: foam core under a glass cap, foam mats between them
    A = [a for a in range(-150, 210, 10)]; free = lambda a, w=6: min(abs((a-s+180) % 360-180) for s in seams) > w
    busy = lambda a, lo, hi: any(abs((a-b+180) % 360-180) < w and not (hi < r0 or lo > r1) for b, w, r0, r1 in [(0, 14, 560, 830), (180, 14, 560, 830), (90, 13, 700, 860), (90, 5, 510, 580), (0, 5, 510, 580), (180, 5, 510, 580), (58, 7, 715, 865), (122, 7, 715, 865), (238, 10, 690, 890), (302, 10, 690, 890)])
    low = lambda a, r: r*math.sin(math.radians(a)) > -960
    core = sector(band(530, 668, 5, 22), -1.3, 1.3); cap = sector(band(525, 673, 5, 23.6), -1.65, 1.65)-core; core2 = sector(band(700, 970, 5, 22), -.9, .9); cap2 = sector(band(695, 975, 5, 23.6), -1.15, 1.15)-core2
    for i, (c, k, lo, hi) in enumerate([(core, cap, 525, 673), (core2, cap2, 695, 975)]):
        T = [at(rz=a) for a in A if free(a, 3) and not busy(a, lo, hi) and low(a, hi)]
        S.add('front_rib_core_%d' % i, c, 'foam', T, 'Foam core of a cover rib', 'keeps the cap away from the skin'); S.add('front_rib_cap_%d' % i, k, 'sglass', T, 'Glass cap of a cover rib', 'stops the big panel from drumming')
    for i, (lo, hi, w) in enumerate([(530, 668, 5.6), (700, 830, 7.0), (838, 970, 7.4)]):
        t = sector(band(lo, hi, 5.1, 19), -w/2, w/2); g = [rib(np.array([(lo-9, 900), (hi+9, 900), (hi+9, zf(hi)-14), (lo-9, zf(lo)-14)]), a, 2.2) for a in np.arange(-w/2, w/2+.1, w/4)]+[ring(r, r+3, 900, zf(r)-14, 240) for r in np.arange(lo+22, hi-8, 24)]; t = t-union(g)
        T = [at(rz=a+5) for a in A if free(a+5, 4.2) and not busy(a+5, lo, hi) and low(a+5, hi)]
        S.add('front_foam_tile_%d' % i, t, 'foam', T, 'Acoustic foam tile, glued in', 'takes the knocking of the gradients; grooves widen the band'+AS)
    # panel screws into the frame lugs along the seams
    ok = [(r, a) for r, a in sc if r*math.sin(math.radians(a)) > -960]
    S.add('front_screw', bolt(8, 34, 'button'), 'bolt', [F(r, a, -1.6) for r, a in ok], 'M8 button screw, front cover', 'holds a front panel to its joint bar'); S.add('front_screw_washer', washer(8), 'nickel', [F(r, a, -.1) for r, a in ok], 'Washer under a cover screw', 'spreads the load on the moulding')
    S.add('front_screw_sleeve', cyl(8, 0, 23, 4.4, 16), 'plastic_black', [F(r, a, 28.2) for r, a in ok], 'Distance sleeve', 'the screw pulls on the sleeve, not on the moulding'); S.fit('front_screw', 'front_screw_sleeve'); 
    for a in seams:
        q = rib([(545, zf(545)-32.4), (985, zf(985)-32.4), (985, zf(985)-28.4), (545, zf(545)-28.4)], a, 60)
        S.add('front_joint_bar_%d' % a, q-union([put(cyl(4.6, -80, 60, n=12), F(r, b)) for r, b in sc if abs((b-a+180) % 360-180) < 4])-HALF_Y, 'alu_sheet', name='Joint bar behind a seam', why='both panels are screwed to it, so the 3 mm gap stays even'); S.fit('front_joint_bar_%d' % a, 'front_screw')
    # funnel, trim ring, lip seal
    fu = [(r, z) for r, z in band(300, 464, 0, 1.2)]; fb = [(r, z) for r, z in band(300, 464, 1.2, 5)]
    out = [(385, 40), (385, 65), (385, 115), (385, 140), (385, 325), (385, 350)]
    slot = [put(box(70, 16, 60, r=7), F(385, a)@at(rz=a-90)) for _, a in out]; mic = put(cyl(9, -40, 40), F(425, 90)); br = [box(50, 92, 40, (s*110, -326, 862)) for s in (-1, 1)]
    hol = union(slot+[mic]+br)
    S.add('funnel_gelcoat', rev(fu, 180)-hol, 'paint_white', name='Funnel ring, gelcoat face', why='leads the eye and the air into the bore'); S.add('funnel_laminate', union([rev(fb, 180), ring(464, 469, zf(464)-30, zf(464)-1.5, 180), ring(302, 318, 743, 747.5, 180)])-hol, 'sglass', name='Funnel ring, glass-fibre body', why='one moulding with a turned-in flange at both ends'); S.fit('funnel_gelcoat', 'funnel_laminate')
    S.add('funnel_foam', rev(band(326, 444, 5.3, 21), 180)-union([put(box(96, 34, 90), F(385, a)@at(rz=a-90)) for _, a in out]+[put(cyl(24, -60, 40), F(425, 90)), *[box(60, 104, 60, (s*110, -326, 862)) for s in (-1, 1)]]), 'foam', name='Foam behind the funnel', why='quietens the loudest place of the cover'+AS)
    S.add('lip_seal', rev([(300.5, 740.8), (303, 740.4), (306, 742.6), (320, 742.6), (320, 750), (318.6, 750), (318.6, 743.8), (305, 743.8), (303.6, 744.8), (300.5, 744.8)], 180), 'rubber', name='Soft lip seal', why='closes the joint to the bore liner without touching it hard'); S.fit('lip_seal', 'funnel_laminate')
    S.add('bore_trim_ring', rev([(465, zf(465)-12), (470, zf(465)-12), (472.5, zf(472)-2), (472.5, zf(472)+2.2), (470.5, zf(472)+3.4), (467, zf(465)+2.6), (465, zf(465)+.6)], 180), 'alu_milled', name='Bore trim ring', why='covers the joint between funnel and light ring'+AS); S.fit('bore_trim_ring', 'funnel_laminate')
    # light ring
    z0 = 984.; S.add('light_channel', rev([(474, z0-24), (502, z0-24), (502, z0+4), (498.5, z0+4), (498.5, z0-20.5), (477.5, z0-20.5), (477.5, z0-1), (474, z0-1)], 180)-union([cyl(6, z0-40, z0+1, n=16).translate(pol(488, a)) for a in (100, 280)]), 'alu_milled', name='Light ring channel', why='holds the strip and takes away its heat'+AS)
    S.add('light_board', ring(480, 496, z0-20.4, z0-18.8, 180), 'plastic_white', name='Light strip board', why='flexible circuit with the light diodes'); S.add('light_diode', box(5, 2.8, 1.6, (0, 0, .8)), 'led_white', around(120, 488, z0-18.8), 'Light diode', 'neutral white, 4000 K, assumed'); S.add('light_resistor', box(3.2, 1.6, .8, (0, 0, .4)), 'plastic_black', around(40, 492.5, z0-18.8, 1.5), 'Series resistor on the strip', 'sets the current of three diodes')
    S.add('light_diffuser', rev([(478, z0-4), (498, z0-4), (498, z0+4), (494, z0+8), (482, z0+4.5), (478, z0+1)], 180), 'led_white', name='Light diffuser', why='opal profile: one even line of light'); S.fit('light_diffuser', 'light_channel')
    S.add('light_clip', box(16, 22, 10, (0, 0, -29))+box(8, 40, 3, (0, 0, -25.6)), 'plastic_black', around(15, 488, z0+.2, 8), 'Clip of the light channel', 'snaps the channel to the inner frame ring')
    S.add('light_cable', cable([pol(488, 100, z0-20), pol(488, 100, z0-45), pol(520, 101, 957), pol(610, 103, 962), pol(700, 105, 940), pol(905, 107, 905)], 3.2, 40), 'pvc_black', name='Cable of the light ring', why='24 volts from the driver', cut=(120, 214)); S.add('light_plug', box(16, 10, 26), 'plastic_white', [at(*pol(700, 105, 940), rz=105, ry=112)], 'Plug in the light cable', 'lets the funnel come off without tools'); S.fit('light_cable', 'light_plug'); S.fit('light_cable', 'light_channel')
    # laser lights
    T = [F(r, a) for r, a in H['laser']]
    S.add('laser_bezel', box(38, 60, 3, (0, 0, 1.5), r=18)-box(24, 46, 20, r=11.5), 'plastic_black', T, 'Bezel of a laser window', 'dark oval window as on real scanners'); S.add('laser_window', box(23.4, 45.4, 2, (0, 0, 1), r=11), 'glass', T, 'Laser window', 'anti-reflection glass'); 
    S.add('laser_body', cyl(9, -52, -12)+cyl(6.5, -12, -3)+union([ring(9, 11, z, z+1.6, 24) for z in (-48, -44, -40, -36)]), 'alu_milled', T, 'Laser module with line lens', 'red line for positioning the patient, class 2 (assumed)'); S.add('laser_holder', (box(34, 60, 8, (0, 0, -26), r=4)-cyl(9.1, -40, 0))+box(6, 60, 26, (-17, 0, -17)), 'alu_sheet', T, 'Laser holder', 'two screws set the line')
    S.add('laser_screw', bolt(4, 12, 'socket'), 'bolt_black', [t@at(0, y, -22) for t in T for y in (-23, 23)], 'M4 setting screw', 'trims the angle of the line'); S.fit('laser_screw', 'laser_holder')
    # microphone, loudspeakers
    S.add('microphone_grille', plate(circ(13, 24), 2, [(x*4.2, y*4.2, 1.2) for x in range(-2, 3) for y in range(-2, 3) if x*x+y*y < 6]), 'steel_turned', [F(425, 90)], 'Microphone grille', 'the patient can talk to the operator'); S.add('microphone', cyl(8, -22, -.3)+cyl(4, -32, -22), 'plastic_black', [F(425, 90)], 'Microphone', 'optical type, no metal in the field (assumed)')
    T = [F(r, a) for r, a in H['speaker']]; pts = [(0, 0)]+[(r*math.cos(2*math.pi*(i+.5*(k % 2))/n), r*math.sin(2*math.pi*(i+.5*(k % 2))/n)) for k, (r, n) in enumerate([(9, 6), (18, 12), (27, 18), (36, 24), (45, 30), (54, 36)]) for i in range(n)]
    S.add('speaker_grille', (plate(circ(72, 60), 2.4, [(x, y, 2.4) for x, y in pts])), 'plastic_white', T, 'Loudspeaker grille', '127 holes; instructions and music'); S.add('speaker_frame', rev([(50, -6), (64, -6), (64, -.2), (58, -.2), (58, -3), (50, -3)], 60)+rev([(20, -44), (24, -44), (56, -6), (52, -6)], 48), 'plastic_black', T, 'Loudspeaker frame', 'piezo drive, because a coil magnet cannot work here (assumed)')
    S.add('speaker_cone', rev([(0, -30), (12, -34), (50, -8), (52, -6), (50, -6), (12, -31), (0, -27)], 48), 'paint_grey', T, 'Loudspeaker cone', 'coated paper'); S.add('speaker_drive', cyl(19.6, -52, -38), 'ceramic', T, 'Piezo drive of the loudspeaker', 'moves the cone'); S.fit('speaker_cone', 'speaker_frame'); S.fit('speaker_drive', 'speaker_frame'); S.fit('speaker_cone', 'speaker_drive')
    return H, seams, cutters

def controls(S, H):
    T = [F(r, a) for r, a in H['panel']]
    def add(i, s, m, n, w, pl=None): S.add('panel_'+i, s, m, [t@q for t in T for q in (pl or [np.eye(4)])], n, w)
    add('housing', box(176, 276, 16, (0, 0, 8), r=20)-box(150, 250, 30, (0, 0, 17.5), r=14)+box(148, 248, 5, (0, 0, -2.5), r=12)-box(110, 150, 40, (0, 20, 0), r=6)-cyl(13, -30, 40).translate((40, -98, 0)), 'paint_grey', 'Control panel housing', 'raised frame, so a glove finds it')
    add('gasket', box(182, 282, 1.2, (0, 0, .6), r=22)-box(177, 277, 9, r=20.5), 'rubber', 'Panel gasket', 'keeps cleaning fluid out'); add('glass', box(149, 249, 3, (0, 0, 7), r=13)-cyl(16, -30, 40).translate((40, -98, 0)), 'plastic_black', 'Front glass of the panel', 'dark, wipes clean')
    add('screen', box(118, 74, 1.2, (0, 72, 9.1)), 'screen', 'Screen', 'table height, position, time'); add('bezel', box(128, 84, 2, (0, 72, 9.6), r=5)-box(118.4, 74.4, 9, (0, 72, 9)), 'steel_turned', 'Screen bezel', 'holds the screen down')
    add('screen_line', box(42, 3.2, .5, (0, 0, 9.95)), 'led_blue', 'Line of text on the screen', 'reading', [at(-28, y, 0) for y in (98, 88, 58, 48)]); add('screen_figure', box(20, 24, .5, (0, 0, 9.95))-box(12, 7, 2, (0, 5.5, 10))-box(12, 7, 2, (0, -5.5, 10)), 'led_green', 'Figure on the screen', 'table position in mm', [at(x, 72, 0) for x in (8, 32)])
    keys = [(x, y) for y in (12, -18, -48) for x in (-48, -16, 16, 48)]
    add('key', rev([(0, 8.6), (12.5, 8.6), (12.5, 11.4), (11.6, 12.4), (8, 11.9), (0, 11.7)], 28), 'plastic_white', 'Push button', 'table and light functions', [at(x, y) for x, y in keys]); add('key_ring', ring(12.9, 14.6, 8.5, 10.6, 28), 'alu_milled', 'Ring round a push button', 'finger guide', [at(x, y) for x, y in keys])
    arrow = plate([(-5.5, -3), (5.5, -3), (0, 5.5)], 1, z0=11.6); bar = lambda w, h, x=0, y=0: box(w, h, 1, (x, y, 12.1))
    add('symbol_arrow', arrow+bar(3, 4, 0, -4.6), 'paint_blue', 'Raised arrow', 'table up, down, in, out', [at(x, 12, 0, rz=r) for x, r in zip((-48, -16, 16, 48), (0, 180, 90, -90))]); add('symbol_lamp', ring(3, 4.4, 11.6, 12.6, 16)+union([put(bar(1.2, 2.6, 0, 6.8), at(rz=r)) for r in range(0, 360, 45)]), 'paint_dark', 'Raised lamp sign', 'bore light and laser light', [at(-48, -18), at(-16, -18)])
    add('symbol_fan', union([put(rev([(0, 11.6), (2.4, 11.6), (2.4, 12.6), (0, 12.6)], 12), at(*(4*math.cos(q), 4*math.sin(q)))) for q in (0, 2.09, 4.19)])+cyl(1.4, 11.6, 12.9, n=10), 'paint_blue', 'Raised fan sign', 'air through the bore', [at(16, -18), at(48, -18)]); add('symbol_stop', box(8, 8, 1, (0, 0, 12.1)), 'paint_red', 'Raised stop sign', 'stops the table', [at(16, -48)]); add('symbol_home', bar(9, 2.4)+bar(2.4, 9), 'paint_dark', 'Raised centre sign', 'sets the landmark', [at(-48, -48), at(-16, -48)])
    add('dial', union([cyl(12, 8.6, 20, n=36)]+[box(1.2, 2, 11, (0, 0, 14.4)).translate((0, 12, 0)).rotate((0, 0, q)) for q in range(0, 360, 15)]), 'alu_milled', 'Turning knob', 'light level in the bore', [at(-40, -98)])
    e = at(40, -98)
    add('estop_plate', cyl(27, 8.5, 10.5, 11.2, 40), 'paint_yellow', 'Yellow ground of the emergency stop', 'ISO 13850: red on yellow', [e]); add('estop_collar', cyl(15.5, 10.5, 16, 8.2, 32), 'plastic_black', 'Collar of the emergency stop', 'seals the shaft', [e]); add('estop_head', rev([(0, 17), (19, 17), (20.5, 19), (20, 24), (16, 28.5), (9, 30.5), (0, 31)], 40), 'paint_red', 'Emergency stop button', 'locks when pushed, turn to free', [e]); add('estop_shaft', cyl(8, -14, 17, n=20), 'steel_turned', 'Shaft of the emergency stop', 'moves both contacts', [e])
    add('estop_nut', nut(20, 6), 'nickel', 'Nut of the emergency stop', 'clamps it to the panel', [e@at(z=-11.5)]); add('estop_block', box(28, 22, 22, (0, 0, -25.5))+box(24, 5, 6, (0, 8, -39)), 'plastic_black', 'Contact block', 'two opening contacts in series', [e])
    add('board', box(120, 170, 1.6, (0, 15, -14), r=3)-union([cyl(1.7, -20, 0, n=10).translate((x, y, 0)) for x in (-54, 54) for y in (-62, 92)]), 'paint_blue', 'Circuit board of the panel', 'reads keys, drives the screen'); add('board_post', cyl(3.6, -13.2, -5, 1.6, 12), 'brass', 'Board post', 'holds the board', [at(x, y) for x in (-54, 54) for y in (-62, 92)]); add('board_screw', bolt(3, 7, 'button'), 'zinc', 'M3 board screw', 'holds the board', [at(x, y, -14.8, rx=180) for x in (-54, 54) for y in (-62, 92)]); add('board_chip', box(16, 16, 2.4, (0, 0, -16)), 'plastic_black', 'Circuit on the board', 'logic', [at(x, y) for x, y in ((-20, 0), (20, 0), (-20, 50), (24, 60))]); add('board_plug', box(34, 9, 11, (0, -50, -20.3)), 'plastic_white', 'Plug on the board', '12 poles')
    for q in ('board_screw', 'board_post'): S.fit('panel_board', 'panel_'+q)
    S.fit('panel_board_screw', 'panel_board_post'); S.fit('panel_estop_shaft', 'panel_estop_nut'); S.fit('panel_estop_shaft', 'panel_estop_plate')
    add('housing_screw', bolt(5, 22, 'csk'), 'bolt', 'M5 panel screw', 'holds the housing to the cover', [at(x, y, 16) for x in (-81, 81) for y in (-131, 131)]); S.fit('panel_housing_screw', 'panel_housing'); S.fit('panel_housing_screw', 'front_gelcoat_right'); S.fit('panel_housing_screw', 'front_laminate_right'); S.fit('panel_housing_screw', 'front_gelcoat_left'); S.fit('panel_housing_screw', 'front_laminate_left')
    S.add('panel_cable', cable([(0, -35, -20), (0, -80, -34), (10, -150, -48), (60, -230, -70), (120, -300, -82)], 5, 30), 'cable_grey', [T[0]], 'Cable of the control panel', 'joins the harness'); S.fit('panel_cable', 'panel_board_plug')
    # wide display over the bore
    D = F(790, 90); add2 = lambda i, s, m, n, w, pl=None: S.add('display_'+i, s, m, [D@q for q in (pl or [np.eye(4)])], n, w)
    add2('frame', box(306, 146, 9, (0, 0, 4.5), r=14)-box(272, 112, 30, (0, 0, 17), r=6)-box(262, 102, 40, r=5), 'paint_dark', 'Frame of the wide display', 'heart and breathing traces for the staff'); add2('screen', box(271, 111, 2, (0, 0, 3), r=5), 'screen', 'Wide display', 'gating and patient data'); 
    t = np.linspace(-120, 120, 121); 
    def trace(f): y = f(t); return plate(np.r_[np.c_[t, y+1.1], np.c_[t, y-1.1][::-1]], .5, z0=4)
    ecg = lambda x: 24+26*np.exp(-(((x+120) % 60-30)/2.2)**2)-8*np.exp(-(((x+120) % 60-36)/2.5)**2)+5*np.exp(-(((x+120) % 60-46)/5)**2); add2('trace_heart', trace(ecg), 'led_green', 'Heart trace', 'example picture on the screen'); add2('trace_breath', trace(lambda x: -30+12*np.sin(x/14)), 'led_blue', 'Breathing trace', 'example picture on the screen')
    add2('back', box(258, 98, 22, (0, 0, -9), r=5), 'alu_sheet', 'Back of the wide display', 'shielded box'); add2('bracket', box(300, 26, 3, (0, 0, -21.6))+box(3, 26, 24, (-148, 0, -11))+box(3, 26, 24, (148, 0, -11)), 'steel_rolled', 'Clamp bar of the wide display', 'pulls the frame to the skin', [at(0, y) for y in (-28, 28)])

def air(S, H, cutters):
    T = [F(r, a) for r, a in H['fan']]; X = (112, 226)
    fr = box(236, 176, 5, (0, 0, 2.5), r=14)-box(196, 136, 20, r=6)+(box(208, 148, 16, (0, 0, -8), r=8)-box(196, 136, 40, r=6))
    sl = put(box(204, 1.8, 17), at(rx=40)); ys = np.arange(-60, 61, 12.); far = [at(ry=180)@F(r, a) for r, a in ((800, 58), (800, 122), (800, 238), (800, 302))]; al = T+far
    S.add('grille_frame', fr, 'plastic_white', al, 'Frame of a ventilation grille', 'fans blow through here'); S.add('grille_slat', sl, 'plastic_white', [t@at(0, y, -5) for t in al for y in ys], 'Slat', 'hides the fan, turns the air down'); S.fit('grille_slat', 'grille_frame'); S.add('grille_net', union([box(200, .9, .9, (0, y, -14.5)) for y in np.arange(-64, 65, 8.)]+[box(.9, 140, .9, (x, 0, -14.5)) for x in np.arange(-96, 97, 8.)]), 'steel_rolled', al, 'Insect and finger net', '8 mm mesh'); S.fit('grille_net', 'grille_frame')
    # fan 120 x 120 x 38
    corner = [(x, y) for x in (-52.5, 52.5) for y in (-52.5, 52.5)]
    hou = (box(120, 120, 38, r=8)-cyl(57, -30, 30, n=48))-union([cyl(2.3, -30, 30, n=10).translate((x, y, 0)) for x, y in corner])-union([box(5, 5, 24, (x, y, 0)) for x in (-59, 59) for y in range(-30, 31, 12)])+union([put(box(5, 60, 4, (0, 30, 0)), at(0, 0, -17, rz=q)) for q in (40, 130, 220, 310)])
    imp = cyl(21, -12, 14, n=36)+union([put(sweep(np.array([(18, 0, 0), (28, 0, 0), (40, 0, 0), (54, 0, 0)]), [(-15, -1.1), (15, -.7), (15, .7), (-15, 1.1)], twist=-14, up=(0, .72, .7)), at(rz=q)) for q in np.arange(0, 360, 360/7)])
    fz = -40; S.add('fan_housing', hou, 'plastic_black', [t@at(z=fz) for t in al], 'Fan housing 120 x 120 x 38', 'cools coils and electronics; low-magnetic drive (assumed)'); S.add('fan_wheel', imp, 'paint_dark', [t@at(z=fz, rz=17*i) for i, t in enumerate(al)], 'Fan wheel, seven blades', 'moves about 100 m3/h (assumed)'); S.add('fan_label', cyl(17, 14, 14.4, n=30), 'label', [t@at(z=fz) for t in al], 'Fan label', 'voltage and arrow'); S.fit('fan_wheel', 'fan_housing')
    g = union([ring(r-1, r+1, -.9, .9, 36) for r in (14, 25, 36, 47, 57)]+[put(box(64, 2, 1.8, (32+8, 0, 0)), at(rz=q)) for q in (45, 135, 225, 315)])+union([ring(3, 5.4, -.9, .9, 14).translate((x, y, 0)) for x, y in corner])-union([cyl(2.4, -5, 5, n=10).translate((x, y, 0)) for x, y in corner])
    S.add('fan_guard', g, 'steel_turned', [t@at(z=fz+s*20) for t in al for s in (-1, 1)], 'Wire guard', 'no finger and no cable in the blades'); S.fit('fan_guard', 'fan_housing'); S.add('fan_screw', bolt(4, 44, 'button'), 'bolt', [t@at(x, y, fz+21) for t in al for x, y in corner], 'M4 fan screw', 'holds fan and guards'); S.add('fan_nut', nut(4), 'zinc', [t@at(x, y, fz-23.6) for t in al for x, y in corner], 'M4 nut', 'behind the guard'); S.fit('fan_screw', 'fan_nut'); S.fit('fan_screw', 'fan_housing')
    S.add('fan_bracket', box(150, 16, 2.5, (0, 68.5, fz-5))+box(150, 2.5, 30, (0, 61.4, fz+8)), 'alu_sheet', [t@at(rz=q) for t in al for q in (0, 180)], 'Fan bracket', 'ties the fan to the cover rib'); S.fit('fan_bracket', 'fan_housing')
    for i, t in enumerate(al): S.add('fan_cable_%d' % i, cable(list(map(tuple, (np.array([(56, 30, fz-15, 1), (72, 36, fz-32, 1), (90, 10, fz-42, 1), (84, -40, fz-40, 1), (100, -90, fz-36, 1)])@t.T)[:, :3])), 2.6, 26, 8), 'pvc_red' if i % 2 else 'pvc_black', name='Fan cable', why='24 volts and speed signal', cut=(118, 222)); S.fit('fan_cable_%d' % i, 'fan_housing')
    # duct to the funnel nozzles, with bends and clamps
    path = lambda a0, a1, r, z, n=60: [pol(r, a, z) for a in np.linspace(a0, a1, n)]
    z = 918; D = np.array([pol(840, -60, 905), pol(760, -52, z)]+path(-42, 124, 610, z, 70)); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(D, axis=0), axis=1))]; m = int(d[-1]/3.2); u = np.linspace(0, d[-1], m); D = np.c_[[np.interp(u, d, D[:, i]) for i in range(3)]].T
    S.add('air_duct', sweep(D, circ(30, 20), scale=1-.05*(1-np.cos(2*math.pi*u/12.8)))-sweep(D[::3], circ(26, 14)), 'pvc_black', name='Air duct, ribbed hose 60 mm', why='brings air from the lower fan to the nozzles in the funnel'+AS, cut=(120.5, 216)); S.add('duct_plenum', cone(52, 30, 0, 60, 40)-cone(49, 27, -.1, 60.1, 40)+ring(49, 60, 0, 3, 40), 'plastic_black', [frame((840*math.cos(math.radians(-60))+8, 840*math.sin(math.radians(-60))-14, 895), pol(1, 128))], 'Duct mouth at the fan', 'gathers the air'); S.fit('duct_plenum', 'air_duct')
    ang = [-30, -14, 4, 22, 34, 52, 60, 78, 94, 108]; TT = [frame(pol(610, a, z), (-math.sin(math.radians(a)), math.cos(math.radians(a)), 0), (-math.cos(math.radians(a)), -math.sin(math.radians(a)), 0)) for a in ang]
    S.add('duct_clamp', clamp(30.6, 16, 2.2, 14)-union([cyl(3.2, -60, 60, n=12).transform(at(x, 0, 0, rx=90)[:3]) for x in (-40, 40)]), 'alu_sheet', TT, 'Duct clamp', 'holds the hose to the inner frame ring', cut=(120, 216)); S.fit('duct_clamp', 'air_duct'); S.add('duct_clamp_screw', bolt(6, 16), 'bolt', [t@at(x, 3, 0, rx=-90) for t in TT for x in (-40, 40)], 'M6 clamp screw', 'closes the clamp', cut=(120, 216)); S.fit('duct_clamp_screw', 'duct_clamp')
    nz = [40, 65, 115, 140, 325, 350]; N = [F(385, a)@at(rz=a-90) for a in nz]
    S.add('nozzle_body', box(86, 26, 4, (0, 0, 1.4), r=11)-box(66, 12, 20, r=5)+(box(69, 15, 26, (0, 0, -13), r=6.5)-box(65, 11, 40, r=5)), 'plastic_black', N, 'Air nozzle in the funnel', 'fresh air for the patient'); S.add('nozzle_vane', box(1.4, 11.6, 18, (0, 0, -7)), 'plastic_white', [n@at(x) for n in N for x in range(-28, 29, 8)], 'Vane of the air nozzle', 'aims the air'); S.fit('nozzle_vane', 'nozzle_body')
    S.add('nozzle_box', box(80, 30, 34, (0, 0, -43), r=8)-box(66, 12, 30, (0, 0, -26), r=5), 'plastic_black', N, 'Nozzle box', 'spreads the air over the slot'); S.fit('nozzle_box', 'nozzle_body')
    for a in (40, 65, 115, 350): S.add('nozzle_hose_%d' % a, hose([pol(434, a, 868), pol(486, a, 852 if 0 else 868), pol(552, a+2, 906), pol(584, a+2.4, 914)], 13, 30, 7, n=12), 'plastic_black', name='Branch hose to a nozzle', why='takes a share of the air'+AS); S.fit('nozzle_hose_%d' % a, 'air_duct'); S.fit('nozzle_hose_%d' % a, 'nozzle_box')

def bundle(pts, cables, n=80, wander=1.5, seed=1):
    """a harness: cables (radius, u, v) round a common soft path; each wanders a little"""
    q = spline(pts, n); T = np.gradient(q, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]; up = np.c_[q[:, :2], np.zeros(n)]; V = up-T*np.sum(up*T, 1)[:, None]; V /= np.linalg.norm(V, axis=1)[:, None]; U = np.cross(V, T); rg = np.random.default_rng(seed); s = np.linspace(0, 1, n); o = []
    for r, u, v in cables: f = rg.uniform(3, 9, 2)*2*np.pi; p = rg.uniform(0, 6, 2); o.append(sweep(q+U*(u+wander*np.sin(f[0]*s+p[0]))[:, None]+V*(v+wander*np.sin(f[1]*s+p[1]))[:, None], circ(r, 10)))
    return o, q, T, V

HOOP = [-866, -580, -130, 345, 640, 866]; RAIL = [-36, -8, 24, 59, 99, 119, 142, 180, 216]; SEAM = [-36, 24, 59, 99, 142, 216]; FC = (121.5, 211.)
OPEN = [(70, 100, 182, 162.5), (90, -337.7, 150, 111.5), (110, -337.7, 150, 111.5)]; HATCH = (66, 92, 388, 604)
def dr(a, z, r, lo=-150, hi=150):
    e = np.array(pol(1, a)); M = frame(np.array(pol(float(R(a, z)), a, z)), e, (-e[1], e[0], 0)); return put(cyl(r, lo, hi, n=nseg(r)), M)
def near_open(a, z, m=26): return any(math.hypot(math.radians(a-A)*R(a, z), z-Z) < r+m for A, Z, r, _ in OPEN) or (HATCH[0]-1.6 < a < HATCH[1]+1.6 and HATCH[2]-20 < z < HATCH[3]+20)

POSTS = [(-131.6, 1178, -741, 10), (-278, 1144, -741, 10), (214, 1190, -717, 0)]          # two vent posts and the hose post of the cold head
def posts(k): return union([put(box(48+2*k, 48+2*k, 900, r=5+k), at(x, y, z, rx=90, rz=t)) for x, y, z, t in POSTS])
def barrel(S):
    nm = ['low_right', 'hood_right', 'hood_top', 'hood_left', 'low_left']; Zs = [(-892, -131.5), (-128.5, 892)]; g = .08; opn = [dr(a, z, r) for a, z, r, _ in OPEN]; fast = []
    for i, (a0, a1) in enumerate(zip(SEAM, SEAM[1:])):
        for j, (z0, z1) in enumerate(Zs):
            A0, A1 = a0+g, a1-g; pts = []; w = 1.05
            for z in ([-846, -700, -580, -400, -280, -152] if j == 0 else [-108, 90, 210, 345, 490, 640, 750, 846]): pts += [(a0+w, z), (a1-w, z)]
            for z in ((-866, -148) if j == 0 else (-112, 866)): k = max(1, round((a1-a0)/14)); pts += [(a0+(a1-a0)*q/k, z) for q in range(1, k)]
            pts = [p for p in pts if not near_open(*p)]; fast += [(p, i) for p in pts]; hol = [put(cyl(4.6, -60, 60, n=12), P(a, z)) for a, z in pts]+[o for o, q in zip(opn, OPEN) if A0 < q[0] < A1 and z0 < q[1] < z1]
            if i == 2 and j == 1: hol.append(patch(HATCH[0], HATCH[1], HATCH[2], HATCH[3], off(-20), off(20)))
            if j == 0 and i in (2, 3): hol.append(posts(4))
            hol = union(hol); n = nm[i]+('_rear' if j == 0 else '_front'); cut = (98.5, 240) if i > 2 else 'cover'; e = math.degrees(4.5/1070); C = [patch(A0, A0+e, z0, z1, off(1.2), off(26)), patch(A1-e, A1, z0, z1, off(1.2), off(26)), patch(A0, A1, z0, z0+4.5, off(1.2), off(26)), patch(A0, A1, z1-4.5, z1, off(1.2), off(26))]
            if i == 2 and j == 1: h = HATCH; q = .28; C += [patch(h[0]-q, h[1]+q, h[2]-5, h[3]+5, off(1.2), off(24))-patch(h[0], h[1], h[2], h[3], off(-20), off(40))]
            S.add('barrel_gelcoat_'+n, patch(A0, A1, z0, z1, off(0), off(1.2))-hol, 'paint_white', name='Barrel cover, gelcoat face, '+n.replace('_', ' '), why='outer skin of the flank and hood', cut=cut); S.add('barrel_laminate_'+n, union([patch(A0, A1, z0, z1, off(1.2), off(5))]+C)-hol, 'sglass', name='Barrel cover, glass-fibre body, '+n.replace('_', ' '), why='moulded skin with returned edges', cut=cut); S.fit('barrel_gelcoat_'+n, 'barrel_laminate_'+n)
            for k, z in enumerate([-640 if i in (2, 3) else -690] if j == 0 else [95, 460, 752]):                # stiffeners
                if i == 2 and j == 1 and k < 2: continue
                S.add('barrel_rib_core_%s_%d' % (n, k), patch(A0+1.7, A1-1.7, z-15, z+15, off(5.8), off(20)), 'foam', name='Foam core of a barrel rib', why='stops drumming', cut=cut); S.add('barrel_rib_cap_%s_%d' % (n, k), patch(A0+1.6, A1-1.6, z-24, z+24, off(5.8), off(21.8))-patch(A0+1.7, A1-1.7, z-15, z+15, off(4), off(20))-(patch(A0+1.5, A1-1.5, z-26, z-17.5, off(7.4), off(30))+patch(A0+1.5, A1-1.5, z+17.5, z+26, off(7.4), off(30))), 'sglass', name='Glass cap of a barrel rib', why='top-hat rib laid over the foam', cut=cut)
    T = [(P(a, z), i) for (a, z), i in fast]
    for tag, ok, cut in (('', lambda i: i <= 2, 'cover'), ('_flank', lambda i: i > 2, (98.5, 240))):
        Q = [t for t, i in T if ok(i)]
        S.add('quarter_turn'+tag, rev([(0, -1), (0, 2.6), (6, 2.6), (8.4, 1.8), (9.5, .2), (9.5, 0), (3.9, 0), (3.9, -36), (0, -36)][1:], 20)-box(12, 2, 3, (0, 0, 2.4))+box(12, 3, 3, (0, 0, -36)), 'steel_turned', [t@at(z=1.3, rz=37*k) for k, t in enumerate(Q)], 'Quarter-turn fastener', 'a panel comes off in a minute without loose screws', cut=cut)
        S.add('quarter_washer'+tag, washer(9, 1.2, 10.5), 'plastic_white', Q, 'Nylon washer', 'protects the gelcoat', cut=cut); S.add('quarter_sleeve'+tag, rev([(4.4, -25), (13, -25), (13, -22), (8, -20), (8, -5.2), (4.4, -5.2)], 18), 'rubber', Q, 'Rubber buffer under the skin', 'keeps the panel off the frame, no rattle', cut=cut)
        S.fit('quarter_turn'+tag, 'quarter_sleeve'+tag)
    S.add('quarter_clip', box(30, 16, 1.6, (0, 0, -32.9))+box(16, 14, 7, (0, 0, -37)), 'zinc', [t for t, _ in T], 'Receptacle of a quarter-turn fastener', 'spring cam behind the frame web', cut=FC); [S.fit('quarter_clip', 'quarter_turn'+t) for t in ('', '_flank')]
    # the frame: C-profiles, web outside
    H = [put(cyl(4.8, -45, 0, n=10), t) for t, _ in T]; e = lambda w, r=1070.: math.degrees(w/r)
    def hoop(z): return union([patch(-37.2, 217.2, z-20, z+20, off(28), off(31)), patch(-37.2, 217.2, z-20, z-17, off(28), off(49)), patch(-37.2, 217.2, z+17, z+20, off(28), off(49))])
    for k, z in enumerate(HOOP): S.add('frame_hoop_%d' % k, hoop(z)-union([h for h, ((A, Z), _) in zip(H, fast) if abs(Z-z) < 30]), 'alu_milled', name='Frame hoop %d, bent C-profile 40 x 21' % (k+1), why='carries the barrel panels'+AS, cut=FC); [S.fit('frame_hoop_%d' % k, x) for x in ('quarter_turn', 'quarter_turn_flank', 'quarter_clip')]
    for k, (z0, z1) in enumerate(zip(HOOP, HOOP[1:])):
        for a in RAIL:
            q0, q1 = z0+21, z1-21; w = e(20, float(R(a, 0))); t = e(3, float(R(a, 0))); s = union([patch(a-w, a+w, q0, q1, off(28), off(31)), patch(a-w, a-w+t, q0, q1, off(28), off(49)), patch(a+w-t, a+w, q0, q1, off(28), off(49))]); h = [h for h, ((A, Z), _) in zip(H, fast) if abs(A-a) < 3 and q0-20 < Z < q1+20]; n = 'frame_rail_%d_%d' % (a % 360, k)
            h += [put(box(9, 34, 40, r=4.4), P(a, z, 28)) for z in np.arange(q0+60, q1-50, 90) if not any(abs(z-Z) < 30 for (A, Z), _ in fast if abs(A-a) < 3)]; s = s-union(h) if h else s
            S.add(n, s, 'alu_milled', name='Frame rail between two hoops', why='bent C-profile with slots for clips'+AS, cut=FC); [S.fit(n, x) for x in ('quarter_turn', 'quarter_turn_flank', 'quarter_clip')]
    # corner brackets with screws at every crossing
    br = box(30, 3, 16, (15, 1.5, 0))+box(3, 30, 16, (1.5, 15, 0))-put(cyl(3.3, -9, 9, n=12), at(18, 0, 0, rx=90))-put(cyl(3.3, -9, 9, n=12), at(0, 18, 0, ry=90)); B, bs = [], []
    for z in HOOP:
        for a in RAIL:
            for s in (-1, 1):
                if abs(z) == 866 and s*z > 0: continue
                w = e(20, float(R(a, z)))
                for u in (-1, 1):
                    M = P(a+u*w, z+s*20, 40); X = M[:3, 0]*u; Y = np.array([0, 0, 1.])*s; Y = Y-M[:3, 2]*(Y@M[:3, 2]); Y /= np.linalg.norm(Y); M2 = np.eye(4); M2[:3, 0], M2[:3, 1], M2[:3, 2], M2[:3, 3] = X, Y, np.cross(X, Y), M[:3, 3]; B.append(M2); bs += [M2@at(18, 3, 0, rx=-90), M2@at(3, 18, 0, ry=90)]
    S.add('frame_bracket', br, 'alu_sheet', B, 'Corner bracket of the frame', 'joins hoop and rail with two screws', cut=FC); S.add('frame_bracket_screw', bolt(6, 14, 'socket'), 'bolt', bs, 'M6 x 14 socket screw', 'holds the bracket', cut=FC)
    for k in range(6): S.fit('frame_bracket_screw', 'frame_hoop_%d' % k)
    for k in range(5): [S.fit('frame_bracket_screw', 'frame_rail_%d_%d' % (a % 360, k)) for a in RAIL]
    # feet of the frame on the vacuum vessel: weld pad, post, rubber buffer
    post, G = {}, []
    for z in (-580, 345, 640):
        for a in (-22, 8, 42, 78 if z == 640 else 50, 128, 160, 200):
            if z == -580 and a in (50,): a = 74
            G.append((a, z)); post.setdefault(round(float(R(a, z))-49-985), []).append((a, z))
    pad = lambda a, z: frame(pol(985, a, z), pol(1, a), (0, 0, 1)); PD = [pad(a, z) for a, z in G]
    S.add('foot_pad', box(60, 40, 20, (0, 0, 0), r=8)^put(cyl(985+7, -100, 100, 985.05, 240), np.linalg.inv(pad(0, 0))), 'steel_rolled', PD, 'Weld pad on the vacuum vessel', 'carries the cover frame, 60 x 40', cut=FC)
    S.add('foot_weld', weld([(-30, -20, .6), (30, -20, .6), (30, 20, .6), (-30, 20, .6)], 5, True), 'weld', PD, 'Weld round the pad', 'fillet weld', cut=FC)
    for h, Ls in sorted(post.items()):
        Q = [pad(a, z) for a, z in Ls]
        if h < 45: S.add('foot_buffer_%d' % h, box(50, 32, h-7.4, (0, 0, 7.1+(h-7.4)/2), r=6), 'rubber', Q, 'Rubber buffer between vessel and frame', 'stops the knocking of the magnet from reaching the panels', cut=FC)
        else:
            S.add('foot_post_%d' % h, cyl(11, 7, h-24, 0, 24)+ngon(6, 24, 7, 17)+cyl(16, h-27, h-24, n=24), 'alu_milled', Q, 'Post from vessel to frame, %d mm' % h, 'bridges the space under the hood', cut=FC); S.add('foot_buffer_%d' % h, rev([(0, h-24), (17, h-24), (15, h-13), (17, h-2.6), (0, h-2.6)], 28), 'rubber', Q, 'Rubber-metal buffer on the post', 'stops the knocking of the magnet from reaching the panels', cut=FC); S.add('foot_plate_%d' % h, box(56, 38, 2.6, (0, 0, h-1.3), r=4), 'zinc', Q, 'Top plate of the post', 'clipped into the hoop', cut=FC)
    # foam mats in the frame bays
    k = 0
    for (z0, z1) in zip(HOOP, HOOP[1:]):
        for a0, a1 in zip(RAIL, RAIL[1:]):
            w0, w1 = e(20.5, float(R(a0, 0))), e(20.5, float(R(a1, 0))); na, nz = max(1, round((a1-a0)/13)), max(1, round((z1-z0)/230)); Rm = float(R((a0+a1)/2, 0)); ec = e(56, min(float(R(a0, 0)), float(R(a1, 0)))); K = [patch(p, q, y, y+36, off(28), off(75)) for p, q in ((a0, a0+ec), (a1-ec, a1)) for y in (z0+20, z1-56)]; K = union(K)
            for i in range(na):
                for j in range(nz):
                    b0, b1 = a0+w0+(a1-a0-w0-w1)*i/na+.025, a0+w0+(a1-a0-w0-w1)*(i+1)/na-.025; y0, y1 = z0+20.5+(z1-z0-41)*j/nz+.5, z0+20.5+(z1-z0-41)*(j+1)/nz-.5; am, zm = (b0+b1)/2, (y0+y1)/2
                    if any(math.hypot(math.radians(am-A)*R(am, zm), zm-Z) < r+130 for A, Z, r, _ in OPEN) or (HATCH[0]-4 < am < HATCH[1]+4 and HATCH[2]-60 < zm < HATCH[3]+60): continue
                    deep = lambda a, z: R(a, z)-35-6*np.abs(np.sin(np.radians(a-b0)*1070*math.pi/46))*np.abs(np.sin((z-y0)*math.pi/46)); m = patch(b0, b1, y0, y1, deep, off(50), .62, 11.5)-K; m = m-posts(5) if 72 < am < 112 and zm < -600 else m
                    S.add('foam_mat_%d' % k, m, 'foam', name='Acoustic mat in a frame bay, waffle face', why='takes the knocking of the gradient coil'+AS, cut=(119.9, 212)); k += 1
    # foam tiles glued to the inside of the flank panels, and stickers
    for k, (y0, y1) in enumerate([(-838, -720), (-656, -422), (-414, -180), (-84, 64), (126, 278), (286, 430), (492, 698), (762, 836)]):
        wf = lambda a, z: 1070-11-9*np.abs(np.sin(np.radians(a)*1070*math.pi/48))*np.abs(np.sin((z-y0)*math.pi/((y1-y0)/round((y1-y0)/48)))); S.add('panel_foam_%d' % k, patch(-6.3, 6.3, y0, y1, lambda a, z: 1064.4+0*a, wf, .643, 12.), 'foam', [at(rz=a) for a in (-26.8, -14, -1.2, 11.6)], 'Foam tile glued inside a flank panel', 'waffle face, takes the knocking of the gradients'+AS); S.add('panel_foam_flank_%d' % k, S.parts[-1]['solid'], 'foam', [at(rz=a) for a in (151.4, 165.2, 179, 192.8, 206.6)], 'Foam tile glued inside a flank panel', 'waffle face, takes the knocking of the gradients'+AS, cut=(98.5, 240))
    # grommets where the posts of the vent pipes and of the cold head hoses pass the hood
    for k, (x, y, z, t) in enumerate(POSTS):
        a = math.degrees(math.atan2(y, x)); q = lambda g: put(box(48+2*g, 48+2*g, 900, r=max(5+g, 1)), at(x, y, z, rx=90, rz=t)); sl = lambda fo, fi, g: patch(a-5, a+5, z-60, z+60, fo, fi)^q(g)
        S.add('post_grommet_%d' % k, sl(off(-3.4), off(8.6), 11)-(sl(off(-.2), off(5.2), 20)-q(3.8))-q(.4), 'rubber', name='Rubber grommet round a post', why='seals the hood, lets the post move')
    # rubber lips round the turrets, hatch
    for k, (a, z, r, rt) in enumerate(OPEN):
        d = math.degrees((r+30)/1070); lo, hi = a-d, a+d; sl = lambda fo, fi, r0, r1: patch(lo, hi, z-r-30, z+r+30, fo, fi)^(dr(a, z, r1)-dr(a, z, r0))
        S.add('turret_lip_%d' % k, union([sl(off(-4), off(0), r-3, r+12), sl(off(-4), off(9), r-6, r-.3), sl(off(5), off(9), r-3, r+12), sl(off(1), off(4.5), rt+1.5, r-4)]), 'rubber', name='Rubber lip round a turret', why='closes the hood to the pipe but lets it move', cut='cover')
        S.add('turret_collar_%d' % k, sl(off(9), off(12), r+1, r+16), 'alu_sheet', name='Clamp ring under the lip', why='holds the rubber on the moulding', cut='cover')
    h = HATCH; g = .13; lh = [dr(68.5, z, 17) for z in (434, 558)]+[dr(68.5, 496, 34)]; S.add('hatch_door', patch(h[0]+g, h[1]-g, h[2]+3, h[3]-3, off(0), off(4))-union(lh), 'paint_white', name='Service hatch in the hood', why='reaches the hoses of the cold head'); S.add('hatch_liner', patch(h[0]+.3, h[1]-.3, h[2]+7, h[3]-7, off(4), off(14))-patch(h[0]+1, h[1]-1, h[2]+22, h[3]-22, off(6), off(30))-union(lh), 'sglass', name='Inner rim of the hatch', why='stiffens the door'); S.fit('hatch_door', 'hatch_liner')
    S.add('hatch_seal', patch(h[0]-.2, h[1]+.2, h[2]-4, h[3]+4, off(24.1), off(28))-patch(h[0]+.8, h[1]-.8, h[2]+15, h[3]-15, off(10), off(40)), 'rubber', name='Seal of the hatch', why='no rattle'); hz = (444, 548)
    S.add('hatch_hinge', box(26, 54, 3, (-17, 0, 1.6), r=4)+box(26, 54, 3, (17, 0, 1.6), r=4)+union([put(cyl(5, -8.6, 8.6, 2.6, 18), at(0, y, 5, rx=90)) for y in (-18, 0, 18)]), 'nickel', [P(h[1], z) for z in hz], 'Hatch hinge', 'opens towards the service side'); S.add('hatch_pin', cyl(2.5, -29, 29, n=14)+cyl(4, 27, 29, n=14), 'steel_ground', [P(h[1], z)@at(0, 0, 5, rx=90) for z in hz], 'Hinge pin', 'axis of the hatch'); S.fit('hatch_hinge', 'hatch_pin'); S.add('hatch_hinge_screw', bolt(5, 8, 'button'), 'bolt', [P(h[1], z)@at(x, y, 3.1) for z in hz for x in (-20, 20) for y in (-17, 17)], 'M5 hinge screw', 'holds the hinge'); [S.fit('hatch_hinge_screw', x) for x in ('hatch_hinge', 'hatch_door', 'hatch_liner', 'barrel_gelcoat_hood_top_front', 'barrel_laminate_hood_top_front')]
    S.add('hatch_latch', cyl(20, 0, 2, n=36)+cyl(16.4, -26, .5, n=32)+box(26, 5, 5, (0, 0, 4), r=2)+box(34, 8, 3, (-14, 0, -27)), 'plastic_black', [P(68.5, z) for z in (434, 558)], 'Quarter-turn latch', 'closes the hatch by hand'); S.add('hatch_grip', cyl(38, 0, 2, 30, 48)+cyl(33.5, -14, 1, 30, 48)+cyl(33.5, -16, -13, n=48), 'plastic_black', [P(68.5, 496)], 'Grip cup of the hatch', 'finger hold'); [S.fit('hatch_latch', q) for q in ('hatch_seal', 'hatch_liner', 'hatch_door')]; S.fit('hatch_grip', 'hatch_liner')

def cabling(S):
    C7 = [(5.5, 0, 0), (4.5, 10.6, 1), (3.6, 4.6, 9), (4.2, -5.6, 9), (4, -10.4, .6), (3.4, -5, -9), (4.8, 5.4, -9.4)]; M7 = ['pvc_black', 'cable_grey', 'pvc_red', 'pvc_blue', 'pvc_black', 'pvc_green', 'cable_grey']; tie_r = 15.4
    zs = np.linspace(-660, 690, 10); at_a = lambda a, z0=-760, d=82: [pol(float(R(a, z))-d, a, z) for z in zs if z >= z0]      # deep under the hood, clear of the vessel ribs (r 1030) and of the foam
    runs = {'left': (at_a(117), FC), 'right': (at_a(47), FC), 'front': ([pol(988, a, 916) for a in np.linspace(120.5, -46, 26)], (121, 215)), 'top': (at_a(62, 290), FC)}
    for n, (pts, cut) in runs.items():
        k = 7 if n != 'top' else 4; o, q, T, V = bundle(pts, C7[:k], 100, 1.0, len(n))
        for i, c in enumerate(o):
            S.add('harness_%s_%d' % (n, i), c, M7[i], name='Harness %s, cable %d' % (n, i+1), why=['power 24 V', 'control bus', 'emergency stop', 'fans', 'light ring', 'earth', 'sensors'][i], cut=cut); [S.fit('harness_%s_%d' % (n, i), 'harness_%s_%d' % (n, j)) for j in range(i)]
        d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; I = [int(np.argmin(abs(d-x))) for x in np.arange(40, d[-1]-20, 105)]; rg = np.random.default_rng(5); r = tie_r if k == 7 else 13.6
        tt = [frame(q[i], T[i], V[i])@at(rz=rg.uniform(-60, 60)) for i in I]; S.add('harness_tie_'+n, ring(r, r+1.4, -2.4, 2.4, 24)+box(5.4, 6.4, 5.6, (0, r+3.4, 0))+box(1.2, 14, 3.6, (0, r+12, 0)), 'plastic_white' if n != 'left' else 'plastic_black', tt, 'Cable tie with tail', 'one every 105 mm', cut=cut); [S.fit('harness_tie_'+n, 'harness_%s_%d' % (n, i)) for i in range(k)]
        S.add('harness_plug_'+n, box(46, 40, 34, (0, 0, 12), r=6)+box(38, 32, 12, (0, 0, -9), r=5)+box(54, 8, 14, (0, 0, 14)), 'plastic_white', [frame(q[0], -T[0], V[0]), frame(q[-1], T[-1], V[-1])], 'Multi-pole plug with latch', 'end covers come off without cutting a cable', cut=cut); [S.fit('harness_plug_'+n, 'harness_%s_%d' % (n, i)) for i in range(k)]
        if n in ('left', 'right'):
            S.add('harness_flag_'+n, ring(r, r+.9, -6, 6, 24)+box(26, 1, 12, (0, r+1.4, 0))+box(20, .5, 2, (0, r+2.2, 2.5))+box(14, .5, 2, (0, r+2.2, -2.5)), 'label', [frame(q[i]+T[i]*14, T[i], V[i]) for i in I[1::3]], 'Cable flag', 'number of the bundle', cut=cut)
    # earthing straps from the frame to welded bosses on the vessel
    for k, (a, z) in enumerate([(104, 420), (104, -40), (30, 400), (50, 700), (128, 460)]):
        h = float(R(a, z))-63; e = np.array(pol(1, a+2)); A = np.array(pol(h, a, z)); Bz = np.array(pol(990, a+2, z+60)); pts = [A, A-e*12+[0, 0, 4], (A+Bz)/2+[0, 0, 16], Bz+e*12-[0, 0, 6], Bz+e*1.2+[0, 0, 14]]
        S.add('earth_strap_%d' % k, sweep(spline(pts, 40), [(-9, -1.6), (9, -1.6), (9, 1.6), (-9, 1.6)], up=tuple(np.cross(e, (0, 0, 1)))) if False else sweep(spline(pts, 40), [(-1.6, -9), (1.6, -9), (1.6, 9), (-1.6, 9)], up=tuple(np.cross(e, (0, 0, 1)))), 'copper_braid', name='Earthing strap', why='keeps frame and vessel at one potential', cut=FC)
        S.add('earth_boss_%d' % k, cyl(13, -.6, 4.6, n=28), 'steel_turned', [frame(pol(985.2, a+2, z+74), e)], 'Earthing boss', 'welded to the vessel', cut=FC); S.add('earth_bolt_%d' % k, bolt(8, 1)+cyl(8.5, 0, 1.4, n=20), 'brass', [frame(pol(993, a+2, z+74), e)], 'Earthing screw', 'M8 on the boss', cut=FC); S.fit('earth_strap_%d' % k, 'earth_bolt_%d' % k); S.fit('earth_strap_%d' % k, 'earth_boss_%d' % k); S.fit('earth_bolt_%d' % k, 'earth_boss_%d' % k)

def frame_ends(S):
    """end frames on both vessel ends: outer C-ring, inner ring, spokes, buffers on welded pads"""
    AN, SOCK = [16, 30, 73, 106.8, 150, 163, 195, 210, 222, 244, 281.3, 318, 330, 345], (30, 150, 210, 330); two = lambda T: T+mz(T); C = (120, 216)
    S.add('end_frame_ring', union([ring(925, 965, 884, 887, 200), ring(925, 928, 860, 887, 200), ring(962, 965, 860, 887, 200)])-union([box(9, 26, 40, (0, 0, 886), r=4.4).transform(at(*pol(945, a, 0), rz=a)[:3]) for a in range(5, 365, 10)]), 'alu_milled', two([np.eye(4)]), 'Outer ring of the end frame', 'bent C-profile, carries the end cover'+AS, cut=C)
    inn = union([ring(576, 690, 881.9, 884.9, 180), ring(576, 579, 879.6, 884.9, 180)])-union([cyl(7, 860, 890, n=14).translate(pol(631, a)) for a in range(5, 365, 10)])
    S.add('end_frame_inner', inn, 'alu_milled', None, 'Inner ring of the end frame', 'carries duct, light ring and funnel', cut=C); S.add('end_frame_inner_rear', put(inn, at(ry=180))-cyl(126, -900, -840, n=60).translate((-403, -597, 0)), 'alu_milled', None, 'Inner ring of the rear end frame', 'notched round the relief plate of the vessel', cut=C); S.fit('end_spoke_screw', 'end_frame_inner_rear')
    sp = box(267, 34, 11, (801.5, 0, 868.6))-box(222, 26, 9, (801.5, 0, 865.6)); hole = cyl(5.4, 840, 890, n=14).translate((760, 0, 0)); T = two([at(rz=a) for a in AN]); TP = two([at(rz=a) for a in AN if a not in SOCK]); S.add('end_spoke', sp-hole-union([box(30, 12, 30, (x, 0, 870), r=5.8) for x in (712, 800, 840, 880)]), 'alu_milled', T, 'Spoke of the end frame', 'joins the two rings', cut=C)
    S.add('end_ring_spacer', box(18, 32, 7.6, (679, 0, 878)), 'plastic_black', T, 'Spacer under the inner ring', 'lifts the ring over the blank flanges of the vessel', cut=C); S.fit('end_spoke_screw', 'end_ring_spacer'); S.add('end_spoke_screw', bolt(6, 22, 'button'), 'bolt', [t@at(x, y, z_) for t in T for x, z_ in ((679, 884.9),) for y in (-10, 10)], 'M6 spoke screw', 'inner ring to spoke', cut=C); S.fit('end_spoke_screw', 'end_spoke'); S.fit('end_spoke_screw', 'end_frame_inner')
    S.add('end_pad', cyl(22, 850.05, 854, n=36), 'steel_turned', [t@at(760) for t in TP], 'Welded stud pad on the vessel end', 'as the cover studs before', cut=C); S.add('end_stud', stud(10, 854, 890), 'bolt', [t@at(760) for t in TP], 'M10 stud', 'welded on the pad', cut=C); S.add('end_stud_long', stud(10, 851, 892), 'bolt', two([at(rz=a)@at(760) for a in SOCK]), 'M10 stud in the vessel socket', 'screwed into the socket on the end plate', cut=C); S.fit('end_stud_long', 'stud_socket'); S.fit('end_stud_long', 'end_nut'); S.add('end_buffer', rev([(5.6, 854), (17, 854), (15.4, 859), (17, 864.6), (5.6, 864.6)], 28), 'rubber', [t@at(760) for t in TP], 'Rubber buffer of the end frame', 'no knocking through', cut=C); S.add('end_washer', washer(10, 2, 11), 'nickel', [t@at(760, 0, 874.1) for t in T], 'Washer', 'under the nut', cut=C); S.add('end_nut', nut(10), 'zinc', [t@at(760, 0, 876.1) for t in T], 'M10 self-locking nut', 'holds the end frame', cut=C); S.fit('end_stud', 'end_nut'); S.fit('end_buffer', 'end_spoke')
    # legs from the outer ring to the joint bars, light ring brackets, rim buffers
    leg = rib([(930, 887.2), (966, 887.2), (966, 890.2), (946, 890.2), (946, zf(940)-32.6), (920, zf(920)-32.6), (920, zf(920)-35.6), (943, zf(940)-35.6), (943, 890.2), (930, 890.2)], 0, 44); LT = [at(rz=a) for a in (45, 135, 225, 270, 315)]
    S.add('joint_leg', leg, 'alu_sheet', LT+mz([at(rz=a) for a in (45, 135, 225, 270, 315)]), 'Leg between frame and joint bar', 'bent sheet, 44 wide', cut=C); leg2 = rib([(600, 875.2), (640, 875.2), (640, 878.2), (623, 878.2), (623, zf(620)-32.9), (596, zf(600)-32.9), (596, zf(600)-35.9), (620, zf(620)-35.9), (620, 878.2), (600, 878.2)], 0, 44)
    S.add('light_bracket', rib([(484, 952.6), (494, 952.6), (494, 912), (585, 888.4), (612, 888.4), (612, 885.1), (584, 885.1), (491, 909.6), (491, 949.4), (484, 949.4)], 0, 22), 'alu_sheet', [at(rz=a) for a in range(-148, 212, 24)], 'Bracket of the light ring', 'from the inner frame ring', cut=C)
    S.add('light_bracket_screw', bolt(5, 10, 'button'), 'bolt', [at(rz=a)@at(603, y, 888.4) for a in range(-148, 212, 24) for y in (-6, 6)], 'M5 screw', 'holds the bracket', cut=C); S.fit('light_bracket_screw', 'end_frame_inner'); S.fit('light_bracket_screw', 'light_bracket')
    RB = [a for a in range(-30, 211, 12)]; S.add('rim_buffer', box(26, 24, 8.4, (0, 0, 890.6)), 'rubber', two([at(rz=a)@at(1025) for a in RB]), 'Rubber buffer at the cover rim', 'between hoop and end cover', cut=C); S.add('rim_screw', bolt(6, 26, 'button'), 'bolt', [at(rz=a)@at(1025, 0, 899.6) for a in RB]+mz([at(rz=a)@at(1025, 0, 899.6) for a in RB]), 'M6 rim screw', 'end cover to the hoop'); [S.fit('rim_screw', x) for x in ('rim_buffer', 'frame_hoop_0', 'frame_hoop_5')]; [S.fit('rim_screw', 'front_laminate_'+x) for x in ('right', 'top', 'left', 'low_left', 'low_right')]; [S.fit('rim_screw', 'rear_laminate_'+x) for x in ('right', 'top', 'left', 'bottom')]

def rear_cut(k=0.):
    """openings of the rear cover for hoses and cables, grown by k (seen from the service side: x is mirrored)"""
    a = math.degrees(k/367); return union([arc(308-k, 412+k, 770, 1030, -31-a, 43+a, 180), put(box(116+2*k, 690+2*k, 400, r=20+k), at(95, -648, 950)), cyl(54+k, 880, 1040, n=48).translate((728, 729, 0)), cyl(17+k, 720, 960, n=28).translate((27, -318, 0)), cyl(20+k, 720, 960, n=28).translate((246, -181, 0)), box(50+2*k, 92+2*k, 40+2*k, (-110, -326, 862))])
def rear(S):
    seams = [45, 135, 225, 315]; ends = [(-45, 45, 'right'), (45, 135, 'top'), (135, 225, 'left'), (225, 315, 'bottom')]; g = .0835; M = at(ry=180)
    sc = [(r, a+s*math.degrees(17/r)) for a in seams for r in (560, 680, 820, 960) for s in (-1, 1)]; fan = [(800, a) for a in (58, 122, 238, 302)]
    cut = union([put(box(210, 150, 90, r=10), F(r, a)) for r, a in fan]+[put(box(230, 190, 90, r=20), F(814, 259.4)), put(box(330, 130, 90, r=20), F(790, 90)), rear_cut()]+[put(cyl(4.6, -60, 60, n=12), F(r, a)) for r, a in sc]+[put(box(190, 130, 90, r=10), F(780, 0))])
    for a0, a1, n in ends:
        k0, k1 = a0+g, a1-g; S.add('rear_gelcoat_'+n, sector(band(504, 1070, 0, 1.2), k0, k1)-cut-HALF_Y, 'paint_white', M, 'Rear cover panel, gelcoat face, '+n, 'smooth skin of the service side'); q = union([sector(band(504, 1070, 1.2, 5), k0, k1), rib(band(506, 1068, 1, 28), k0+.16, 4), rib(band(506, 1068, 1, 28), k1-.16, 4), arc(504, 508, zf(504)-32, zf(504)-3, k0, k1, 240), arc(1012, 1066, 895, 899.5, k0, k1, 240)])-cut-HALF_Y
        S.add('rear_laminate_'+n, q, 'sglass', M, 'Rear cover panel, glass-fibre body, '+n, 'carries the gelcoat'); S.fit('rear_gelcoat_'+n, 'rear_laminate_'+n)
    S.add('rear_funnel_gelcoat', rev(band(300, 502, 0, 1.2), 180)-rear_cut(), 'paint_white', M, 'Rear funnel, gelcoat face', 'opens the bore to the back'); S.add('rear_funnel_laminate', rev(band(300, 502, 1.2, 5), 180)+ring(302, 318, 743, 747.5, 180)+ring(497, 501.5, zf(500)-30, zf(500)-3, 180)-rear_cut(), 'sglass', M, 'Rear funnel, glass-fibre body', 'one moulding'); S.fit('rear_funnel_gelcoat', 'rear_funnel_laminate')
    U = (rev(band(302, 1068, -3.2, 8.2), 200)^(rear_cut(8)-rear_cut(-5)))-(rev(band(300.5, 1069, -.15, 5.15), 200)-rear_cut(.2))
    S.add('rear_edge_trim', U, 'rubber', M, 'Edge trim of the hose and cable openings', 'U-profile pushed on the cut edge, so no hose chafes'); [S.fit('rear_edge_trim', 'rear_%s_%s' % (x, y)) for x in ('gelcoat', 'laminate') for y in ('right', 'top', 'left', 'bottom')]; S.fit('rear_edge_trim', 'rear_funnel_gelcoat'); S.fit('rear_edge_trim', 'rear_funnel_laminate')
    S.add('rear_joint_bar', union([rib([(545, zf(545)-32.4), (972, zf(972)-32.4), (972, zf(972)-28.4), (545, zf(545)-28.4)], a, 60) for a in (45,)])-union([put(cyl(4.6, -80, 60, n=12), F(r, b)) for r, b in sc]), 'alu_sheet', [M@at(rz=a) for a in (0, 90, 180, 270)], 'Joint bar of the rear cover', 'both panels are screwed to it')
    T = [M@F(r, a, 0) for r, a in sc if r*math.sin(math.radians(a)) > -960]; S.add('rear_screw', bolt(8, 34, 'button'), 'bolt', [t@at(z=1.6) for t in T], 'M8 button screw, rear cover', 'holds a rear panel'); S.add('rear_screw_washer', washer(8), 'nickel', [t@at(z=.1) for t in T], 'Washer', 'spreads the load'); S.fit('rear_screw', 'rear_joint_bar')
    free = [a for a in range(-150, 210, 10) if min(abs((a-s+180) % 360-180) for s in seams+[-45, 180+45]) > 6 and min(abs((a-b+180) % 360-180) for b in (0, 58, 90, 122, 238, 270, 302)) > 16]
    core, core0 = sector(band(700, 970, 5, 22), -.9, .9), sector(band(530, 668, 5, 22), -1.3, 1.3); S.add('rear_rib_core', core, 'foam', [M@at(rz=a) for a in free], 'Foam core of a rear rib', 'keeps the cap off the skin'); S.add('rear_rib_cap', sector(band(695, 975, 5, 23.6), -1.15, 1.15)-core, 'sglass', [M@at(rz=a) for a in free], 'Glass cap of a rear rib', 'stiffens the panel')
    a_in = [a for a in range(-150, 210, 10) if min(abs((a-s+180) % 360-180) for s in seams) > 3 and a != -80]; S.add('rear_rib_core_inner', core0, 'foam', [M@at(rz=a) for a in a_in], 'Foam core of a short rear rib', 'stiffens near the funnel'); S.add('rear_rib_cap_inner', sector(band(525, 673, 5, 23.6), -1.65, 1.65)-core0, 'sglass', [M@at(rz=a) for a in a_in], 'Glass cap of a short rear rib', 'stiffens near the funnel')
    S.add('rear_foam_tile', sector(band(530, 668, 5.1, 19), -2.8, 2.8), 'foam', [M@at(rz=a+5) for a in range(-150, 210, 10) if min(abs((a+5-s+180) % 360-180) for s in seams) > 4.2 and a not in (-90, -80)], 'Foam tile of the rear cover', 'glued in')
    # cable openings with brush strips
    for n, (r, a, w, h) in {'low': (814, 259.4, 230, 190), 'high': (790, 90, 330, 130)}.items():
        t = M@F(r, a); S.add('brush_frame_'+n, box(w+44, h+44, 3, (0, 0, 1.6), r=30)-box(w-14, h-14, 20, r=12)+(box(w-1, h-1, 10, (0, 0, -4), r=19)-box(w-14, h-14, 40, r=12)), 'alu_milled', t, 'Frame of the cable opening', 'smooth edge for the cables'); 
        rg = np.random.default_rng(3); xs = np.arange(-w/2+14, w/2-13, 5.); S.add('brush_strip_'+n, union([box(w-15, 9, 6, (0, s*(h/2-11), -4.5)) for s in (-1, 1)]+[put(box(2.6, h/2-14, 1.6, (0, (h/2-14)/2, 0)), at(x, s*(h/2-10), -4.5+rg.uniform(-1.6, 1.6), rz=(180 if s > 0 else 0)+rg.uniform(-3, 3))) for x in xs for s in (-1, 1)]), 'plastic_black', t, 'Brush strip', 'keeps dust and light out round the cables'); S.fit('brush_strip_'+n, 'brush_frame_'+n); S.add('brush_screw_'+n, bolt(5, 12, 'button'), 'bolt', [t@at(x, y, 3.2) for x in (-w/2-12, 0, w/2+12) for y in (-h/2-12, h/2+12) if x or 1], 'M5 frame screw', 'holds the opening frame'); [S.fit('brush_screw_'+n, 'rear_%s_%s' % (x, y)) for x in ('gelcoat', 'laminate') for y in ('top', 'bottom')]; S.fit('brush_screw_'+n, 'brush_frame_'+n)
    # connector plate
    t = M@F(780, 0); X = [(x, y) for y in (-30, 30) for x in (-60, 0, 60)]; S.add('socket_plate', box(214, 154, 3, (0, 0, 1.6), r=10)-union([cyl(15, -9, 9, n=30).translate((x, y, 0)) for x, y in X]), 'alu_milled', t, 'Connector plate', 'sockets for coils, monitor and service'); S.add('socket_shell', cyl(20, 3.2, 5.4, 12, 30)+cyl(14.8, -24, 16, 12, 30), 'nickel', [t@at(x, y) for x, y in X], 'Round socket', 'bayonet shell'); S.add('socket_insert', cyl(11.8, -20, 8, n=24)-union([cyl(1.3, 4, 12, n=8).translate(pol(7, a)) for a in range(0, 360, 45)]), 'plastic_black', [t@at(x, y) for x, y in X], 'Insert of the socket', 'eight poles'); S.add('socket_cap', cyl(17, 10, 26, n=30)-cyl(15, 9, 22, n=30)+union([box(2, 3, 16, (17, 0, 18)).rotate((0, 0, q)) for q in range(0, 360, 20)]), 'pvc_blue', [t@at(*X[i]) for i in (1, 3, 5)], 'Dust cap', 'on sockets not in use')
    S.fit('socket_insert', 'socket_shell'); S.fit('socket_cap', 'socket_shell')

def plinth(S):
    for n, x in (('right', 1), ('left', -1)):
        M = np.diag([x, 1., 1., 1.]); f = (lambda s: s) if x > 0 else (lambda s: s.mirror((1, 0, 0))); c = 'none' if n == 'right' else (98.5, 240)
        for j, (z0, z1) in enumerate([(-892, -131.5), (-128.5, 892)]):
            zc, L_ = (z0+z1)/2, z1-z0; Y0, Y1 = -948, -634
            S.add('skirt_gelcoat_%s_%d' % (n, j), f(box(1.2, Y1-Y0, L_, (865, (Y0+Y1)/2, zc))), 'paint_white', name='Skirt panel, gelcoat face, '+n, why='closes the flank down to the plinth', cut=c); S.add('skirt_laminate_%s_%d' % (n, j), f(union([box(3.8, Y1-Y0, L_, (862.5, (Y0+Y1)/2, zc)), box(26, 4.5, L_, (851, Y0+2.25, zc)), box(26, 4.5, L_, (851, Y1-2.25, zc)), box(26, Y1-Y0, 4.5, (851, (Y0+Y1)/2, z0+2.25)), box(26, Y1-Y0, 4.5, (851, (Y0+Y1)/2, z1-2.25))])), 'sglass', name='Skirt panel, glass-fibre body, '+n, why='returned edges', cut=c); S.fit('skirt_gelcoat_%s_%d' % (n, j), 'skirt_laminate_%s_%d' % (n, j))
            S.add('kick_plate_%s_%d' % (n, j), f(box(4, 92, L_, (838, -1004, zc))+box(14, 4, L_, (832, -960, zc))), 'paint_dark', name='Kick plate, '+n, why='set back 27 mm, takes shoes and mops', cut='none')
        zs = np.arange(-820, 821, 164); S.add('skirt_rib_'+n, f(box(14, 296, 26, (853.5, -791, 0))), 'foam', [at(z=z) for z in zs if abs(z+130) > 40], 'Foam rib of the skirt', 'glued in', cut=c)
        pz = [z for z in HOOP if abs(z) > 60]; T = [at(z=z) for z in pz]; p = box(40, 40, 374, (0, 0, 0))-union([box(9, 12, 400, (0, s*18, 0)) for s in (-1, 1)]+[box(12, 9, 400, (s*18, 0, 0)) for s in (-1, 1)]); p = put(p, at(806, -855, 0, rx=90))
        S.add('plinth_post_'+n, f(p), 'alu_milled', T, 'Plinth post, slotted profile 40 x 40', 'carries the frame down to the floor', cut='none'); S.add('plinth_foot_'+n, f(put(rev([(0, 0), (26, 0), (26, 5), (10, 10), (10, 12), (0, 12)], 30)+stud(12, 11, 34, 2)+nut(12).translate((0, 0, 15)), at(806, -1060, 0, rx=-90)) if 1 else None), 'zinc', T, 'Levelling foot', 'M12, evens out the floor', cut='none')
        S.add('plinth_rail_'+n, f(box(3, 40, 1740, (836-1.6, -1000, 0))+box(8, 3, 1740, (830.6, -981, 0))), 'alu_sheet', name='Plinth rail', why='carries the kick plate on clips', cut='none'); S.add('kick_seal_'+n, f(box(8, 9.6, 1780, (838, -1055, 0))), 'rubber', name='Rubber strip at the floor', why='closes the gap to the vinyl', cut='none')
        kz = [z for z in range(-840, 841, 210)]; S.add('kick_screw_'+n, put(bolt(5, 8, 'button'), at(ry=90*x)), 'bolt', [at(840.1*x, -975, z) for z in kz], 'M5 kick plate screw', 'holds the kick plate', cut='none'); [S.fit('kick_screw_'+n, 'kick_plate_%s_%d' % (n, j)) for j in (0, 1)]; S.fit('kick_screw_'+n, 'plinth_rail_'+n)
        S.fit('plinth_post_'+n, 'plinth_foot_'+n); S.fit('plinth_post_'+n, 'frame_rail_%d_0' % (216 if x < 0 else 324))
    for n, M in (('front', np.eye(4)), ('rear', at(ry=180))):
        q = plate([(-838, 0), (-838, 26), (-640, 72), (640, 72), (838, 26), (838, 0), (832, 0), (832, 21), (640, 66), (-640, 66), (-832, 21), (-832, 0)], 92); q = put(q, at(0, -1050, 892, rx=0))
        s = plate([(-838, 0), (-838, 26), (-640, 72), (640, 72), (838, 26), (838, 0), (834, 0), (834, 22.6), (640, 68), (-640, 68), (-834, 22.6), (-834, 0)], 66).transform(np.array([[1, 0, 0, 0], [0, 0, 1, -1054], [0, 1, 0, 890.]])) if 0 else plate([(x, y) for x, y in [(-838, 0), (-838, 26), (-640, 72), (640, 72), (838, 26), (838, 0), (834, 0), (834, 22.6), (640, 68), (-640, 68), (-834, 22.6), (-834, 0)]][::-1], 51)
        s = s.mirror((0, 1, 0)).transform(at(0, -1039, 893, rx=-90)[:3]); S.add('kick_%s' % n, s, 'paint_dark', M, 'Kick plate, '+n, 'dark plinth with bent corners', cut='none')

def fairings(S):
    # corner pieces that carry the round end covers down to the square plinth
    C = CrossSection.square((1734, 940), True).translate((0, -478)); c2 = CrossSection.circle(1073, 240); lo = C-c2; Y = lambda k: lo.offset(-k, m3.JoinType.Miter, 2); half = lambda s, x: s^box(900, 3000, 3000, (x*450, 0, 0))
    full = Y(0).extrude(38).translate((0, 0, 896)); 
    for n, x in (('right', 1), ('left', -1)):
        gel = half(Y(0).extrude(1.2).translate((0, 0, 933)), x); lam = half(Y(0).extrude(37).translate((0, 0, 896))-Y(4.5).extrude(33.2).translate((0, 0, 896-.001)), x); k = 'none'; rb = union([Y(4.6).extrude(12).translate((0, 0, 917))^box(20, 900, 60, (x*q, -700, 920)) for q in (640, 720, 800)]); T = [np.eye(4)]
        S.add('fairing_gelcoat_'+n, gel, 'paint_white', T, 'Corner fairing, gelcoat face, '+n, 'closes the corner between round front and floor', cut=k); S.add('fairing_laminate_'+n, lam, 'sglass', T, 'Corner fairing, glass-fibre body, '+n, 'returned edges all round', cut=k); S.add('fairing_rib_'+n, half(rb, x), 'foam', T, 'Foam ribs of the corner fairing', 'glued in', cut=k); S.fit('fairing_gelcoat_'+n, 'fairing_laminate_'+n)
        P4 = [(790, -770), (790, -925), (560, -925)]; S.add('fairing_screw_'+n, bolt(6, 40, 'button'), 'bolt', [at(x*px, py, 934.3) for px, py in P4], 'M6 fairing screw', 'into the plinth frame', cut=k); [S.fit('fairing_screw_'+n, 'fairing_%s_%s' % (q, n)) for q in ('gelcoat', 'laminate', 'rib')]; S.add('fairing_bracket_'+n, box(40, 40, 3, (0, 0, -39.8)), 'zinc', [at(x*px, py, 934.3) for px, py in P4], 'Nut plate of the fairing', 'bent sheet', cut=k); S.fit('fairing_screw_'+n, 'fairing_bracket_'+n)

def sign(w=120.):
    """yellow triangle with raised black border and horseshoe magnet"""
    h = w*.866; tri = [(-w/2, -h/3), (w/2, -h/3), (0, h*2/3)]; base = plate(tri, 1, r=w*.06); k = lambda f, t: plate([(x*f, y*f) for x, y in tri], t, r=w*.05*f)
    mag = (arc(w*.085, w*.165, 1, 1.8, 180, 360, 40)+box(w*.08, w*.13, .8, (-w*.125, w*.065, 1.4))+box(w*.08, w*.13, .8, (w*.125, w*.065, 1.4)))-union([box(w*.09, w*.012, 5, (s*w*.125, w*.085, 0)) for s in (-1, 1)])
    ray = union([put(box(w*.018, w*.085, .8, (0, 0, 1.4)), at(s*w*.125+d*w*.05, w*.185, 0, rz=-d*24)) for s in (-1, 1) for d in (-1, 0, 1)]); return base, (k(.93, 1.7)-k(.8, 4)-cyl(0.01, 0, 1) if 0 else (k(.93, 1.7)-k(.8, 4)).split_by_plane((0, 0, 1), 1.)[0])+(mag+ray).translate((0, -w*.07, 0))
def labels(S):
    b, m = sign(120); T = [F(905, 62)@at(rz=1.5), F(862, 324)@at(rz=-1), P(3, 560)@at(rz=90), P(3, -560)@at(rz=91), P(177, 560)@at(rz=-90), at(ry=180)@F(905, 40)@at(rz=1), at(ry=180)@F(905, 150)]; cu = 'cover'
    S.add('sign_magnet', b, 'paint_yellow', [t@at(z=.4) for t in T], 'Warning sign: strong magnetic field', 'ISO 7010 W006, always on'); S.add('sign_magnet_symbol', m, 'plastic_black', [t@at(z=.4) for t in T], 'Raised symbol of the magnet sign', 'readable by touch'); S.fit('sign_magnet', 'sign_magnet_symbol')
    S.add('sign_pacemaker', cyl(42, 0, 1, n=48), 'label', [t@at(108, 10, .4) for t in T[1:4]], 'No-entry sign ground', 'no pacemakers'); S.add('sign_pacemaker_ring', cyl(42, 1, 1.8, 35, 48)+put(box(76, 6, .8, (0, 0, 1.4)), at(rz=-45)), 'paint_red', [t@at(108, 10, .4) for t in T[1:4]], 'Red ring with bar', 'ISO 7010 P007'); S.add('sign_pacemaker_heart', plate([(0, -20), (18, 0), (18, 10), (10, 17), (0, 10), (-10, 17), (-18, 10), (-18, 0)], .6, z0=1, r=3), 'plastic_black', [t@at(108, 10, .4) for t in T[1:4]], 'Heart of the sign', 'raised'); S.fit('sign_pacemaker_ring', 'sign_pacemaker_heart')
    rg = np.random.default_rng(4); rows = union([box(w, 2.6, .5, (-52+w/2+dx, 24-7.5*i, 1.2)) for i in range(7) for dx, w in ((0, rg.uniform(18, 34)), (44, rg.uniform(24, 58)))]+[box(3+rg.uniform(0, 3), 10, .5, (-50+7.4*i, -30, 1.2)) for i in range(8)]); T = [P(12, 760, -.3)@at(rz=90), at(ry=180)@F(700, 350)@at(z=.3)@at(-30, -140, 0)]
    S.add('serial_plate', data_plate(120, 78), 'alu_sheet', T, 'Serial plate', 'type, field, weight, year'); S.add('serial_plate_text', rows, 'plastic_black', T, 'Raised rows of the serial plate', 'stamped figures'); S.add('serial_plate_rivet', rivet(3), 'steel_turned', [t@at(x, y, 1) for t in T for x in (-56, 56) for y in (-35, 35)], 'Rivet of the plate', 'four each'); [S.fit('serial_plate_rivet', x) for x in ('serial_plate', 'barrel_gelcoat_low_right_front', 'barrel_laminate_low_right_front', 'rear_gelcoat_right', 'rear_laminate_right')]

def build():
    S = Sub('covers', 'cover'); H, seams, cutters = front(S); controls(S, H); air(S, H, cutters); barrel(S); frame_ends(S); cabling(S); rear(S); plinth(S); fairings(S); labels(S); return S
