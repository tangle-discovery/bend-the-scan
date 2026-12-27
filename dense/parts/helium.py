"""Helium vessel, 4.2 K, 316L: shell, end plates, ports, inside stiffeners, precooling, fill, level, sensors, looms, baffles, displacers. Magnet itself: others."""
from kit import *
R, RO, ZE = L.HE['shell_ri'], L.HE['shell_ro'], L.HE['end_zi']           # 912, 918, 775
STEP = (130.8, 209.8)                                                    # inside hardware stops a little before the shell, so that the turned edge of shell and end plate reads clean
RINGS = [-470, -292, -80, 80, 235, 350, 470]                             # stiffening rings
LOOMS = [128.6, 127.2, 210.2, 45.0, 345.0]                               # instrument looms along the shell
LEGS = [212.3, 240.0, 300.0, 332.3]                                      # precooling pipe legs
RT = 902.                                                                # radius of everything that runs along the shell through the rings
PORTS = [(90, -337.7, 120, 68.3), (110, -337.7, 120, 68.3), (70, 100, 150, 80.8)]
FLIP = at(ry=180)                                                        # patient end -> service end (angle a -> 180-a)
rad = math.radians
def e_(a): return np.array(pol(1, a))
def t_(a): return np.array([-math.sin(rad(a)), math.cos(rad(a)), 0])
def inw(r, a, z): return frame(pol(r, a, z), -e_(a), t_(a))              # z towards the axis, x round
def alongz(r, a, z): return frame(pol(r, a, z), (0, 0, 1), t_(a))        # part's z along the bore, foot (-y) outwards
def roundabout(r, a, z): return frame(pol(r, a, z), t_(a), (0, 0, -1))   # part's z round the circle, foot (-y) outwards
def arcpts(r, a0, a1, z, st=1.5): n = max(2, int(abs(a1-a0)/st)+1); return [pol(r, a, z) for a in np.linspace(a0, a1, n)]
def saddle(q, RR, a, z, n=96):
    """circle of radius q about a port axis, laid on the cylinder RR"""
    t = np.arange(n)*2*math.pi/n; u, w = q*np.cos(t), q*np.sin(t); return (np.sqrt(RR*RR-u*u)[:, None]*e_(a)+u[:, None]*t_(a))+np.c_[0*w, 0*w, z+w]
def portcyl(q): return union([put(cyl(q, 700, 1000, n=64), frame(pol(0, 0, z), e_(a), (0, 0, 1))) for a, z, _, _ in PORTS])
def twisted(P, r, pitch, wr, phase=0, k=6):
    """one wire of a twisted lay along path P that runs on a cylinder about the bore"""
    P = np.asarray(P, float); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; n = int(d[-1]/pitch*10)+2; u = np.linspace(0, d[-1], n); X = np.c_[[np.interp(u, d, P[:, i]) for i in range(3)]].T
    T = np.gradient(X, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]; V = np.c_[X[:, :2], 0*u]; V /= np.linalg.norm(V, axis=1)[:, None]; U = np.cross(V, T); f = phase+u*2*math.pi/pitch
    return sweep(X+r*(np.cos(f)[:, None]*U+np.sin(f)[:, None]*V), circ(wr, k))

def shell(S):
    sh = old('he_shell'); big = 2000
    gap = 1.6; g = box(8, 20, 720, (915, 0, 0)); seamA, seamB = 226.0, 48.5
    A = (sh ^ cyl(big, .8, 700, n=16))-box(30, gap, 1500, (915, 0, 0)).rotate((0, 0, seamA)); B = (sh ^ cyl(big, -700, -.8, n=16))-box(30, gap, 1500, (915, 0, 0)).rotate((0, 0, seamB))
    S.add('shell_course_p', A, 'steel_rolled', None, 'shell course, patient side', 'rolled 6 mm plate, closed round the finished magnet by its long seam')
    S.add('shell_course_m', B, 'steel_rolled', None, 'shell course, service side', 'rolled 6 mm plate, closed round the finished magnet by its long seam')
    r = 915.3
    S.add('seam_weld_p', weld([pol(r, seamA, 1), pol(r, seamA, 691)], 6.5), 'weld', None, 'long seam weld, patient course', 'closes the course, ground flush outside')
    S.add('seam_weld_m', weld([pol(r, seamB, -691), pol(r, seamB, -1)], 6.5), 'weld', None, 'long seam weld, service course', 'closes the course, ground flush outside')
    S.add('girth_weld', weld_ring(r, 0, 6.5), 'weld', None, 'girth weld', 'joins the two courses')
    S.add('girth_backing', ring(909.2, 911.88, -20, 20)-portcyl(153), 'steel_rolled', None, 'backing strip of the girth weld', 'root support and gas cover while welding', cut=STEP)
    S.add('closing_weld_outer', weld_ring(r, 692, 6.5), 'weld', [at(), FLIP], 'closing weld, shell to end plate', 'last weld of the vessel')
    S.add('closing_weld_bore', weld_ring(477, 731, 6), 'weld', [at(), FLIP], 'closing weld, bore tube to end plate', 'full penetration, ground flush', cut='he_bore')
    S.add('bore_tube', ring(474, 480, -731, 731), 'steel_rolled', None, 'helium vessel bore tube', 'inner wall, 6 mm', cut='he_bore')
    S.add('bore_seam', weld([pol(477, 212, -729), pol(477, 212, 729)], 6), 'weld', None, 'long seam of the bore tube', 'rolled and welded tube', cut='he_bore')
    S.add('bore_band', ring(480, 481.6, -15, 15), 'kapton', [at(z=z) for z in (-690, -560, -400, -200, 0, 200, 400, 560, 690)], 'centring band', 'keeps the coil former off the bore tube (assumed)', cut='former')
    for n, v in (('p', old('he_end_p')), ('m', old('he_end_m'))):
        s = 1 if n == 'p' else -1; ho = [cyl(11, 770, 800).translate(pol(700, a)) for a in (128, 214)]
        h = union(ho) if s > 0 else union(ho).transform(FLIP[:3])
        S.add('end_plate_'+n, v-h, 'steel_turned', None, 'end plate, %s end' % ('patient' if s > 0 else 'service'), 'forged 18 mm plate, turned lip and corner radius for the shell weld')
    P = [m@at(*pol(700, a, 0)) for m in (at(), FLIP) for a in (128, 214)]
    S.add('test_port_plug', rev([(0, 779), (11, 779), (11, 792.6), (10, 793.4), (0, 793.4)], 32)-ngon(6, 10, 786, 795), 'steel_turned', P, 'plug of the weld test port', 'helium leak test from inside, then seal welded')
    S.add('test_port_seal', ring(8.0, 11, 775, 779, 32), 'indium', P, 'indium ring of the test port', 'seals the plug')
    S.add('test_port_weld', weld(np.array([pol(11, a, 792.3) for a in range(0, 360, 12)]), 2.6, True, 1.5), 'weld', P, 'seal weld of the test port', 'made after the leak test')
    # strap anchor doublers, inside the lip where the lugs pull
    S.add('strap_doubler', arc(888, 900, 742, 766, -3.4, 3.4)-union([put(cyl(5.3, -20, 20, n=14), inw(888, a, 754)) for a in (-2, 2)]), 'steel_turned', [m@at(rz=a) for m in (at(), FLIP) for a in L.STRAP_A], 'strap anchor doubler', 'spreads the strap load in the lip under the lug')
    S.add('doubler_weld', weld([pol(888.8, a, 741.2) for a in np.linspace(-3.3, 3.3, 12)], 6), 'weld', [m@at(rz=a) for m in (at(), FLIP) for a in L.STRAP_A], 'fillet weld of the doubler', 'joins doubler and lip')
    S.add('doubler_plug_weld', cyl(5.2, -11.8, .6, n=14), 'weld', [m@inw(888, q+d, 754) for m in (at(), FLIP) for q in L.STRAP_A for d in (-2, 2)], 'plug weld', 'second row of weld through the doubler')

def ports(S):
    for i, (q, c, nm) in enumerate(zip(old('port_rings').decompose(), old('port_collars').decompose(), 'abc')):
        S.add('port_ring_'+nm, q, 'steel_turned', None, 'reinforcing ring', '10 mm plate let into the shell at the port'); S.add('port_collar_'+nm, c, 'steel_turned', None, 'port collar', 'thin lip for the bellows weld')
    # find which piece is which is not needed: welds go on all three
    for (a, z, q, k), nm in zip(PORTS, ('neck1', 'neck2', 'coldhead')):
        S.add('ring_weld_'+nm, weld(saddle(q, 915.2, a, z), 6.5, True, 4), 'weld', None, 'weld of the reinforcing ring, '+nm, 'insert plate to shell, ground flush')
        S.add('ring_root_'+nm, weld(saddle(q-1.5, 909.6, a, z), 6, True, 4), 'weld', None, 'root fillet of the reinforcing ring, '+nm, 'inside fillet')
        S.add('collar_weld_'+nm, weld(saddle(k-3.0, 908.6, a, z, 72), 5, True, 4), 'weld', None, 'collar root weld, '+nm, 'collar to ring from inside')

def rings(S):
    ports_ = portcyl(156)^cyl(2000, -60, 260, n=16); neck = union([put(cyl(123, 700, 1000, n=64), frame(pol(0, 0, z), e_(a), (0, 0, 1))) for a, z, _, _ in PORTS[:2]]); hole = ports_+neck
    lim = [put(cyl(6, -30, 30, n=12), at(*pol(912, a, 0))) for a in range(0, 360, 15) if min(abs(a-x) for x in LOOMS+LEGS) > 2]
    H = [put(cyl(7.6, -30, 30, n=20), at(*pol(RT, a, 0))) for a in LOOMS]+[put(cyl(8.4, -30, 30, n=20), at(*pol(RT, a, 0))) for a in LEGS]
    cuts = union(lim+H+[box(60, 1.5, 60, (900, 0, 0)).rotate((0, 0, a)) for a in (33, 221.5)]); bh = [put(cyl(3.3, -30, 30, n=12), at(*pol(903, a+d, 0))) for a in (33, 221.5) for d in (-2.2, -.8, .8, 2.2)]
    web = ring(894.06, 911.95, -3, 3)-cuts-union(bh); fl = ring(888, 894, -11, 11)-box(60, 1.5, 60, (890, 0, 0)).rotate((0, 0, 33))-box(60, 1.5, 60, (890, 0, 0)).rotate((0, 0, 221.5))
    st, gr, gp, sp, bo, wa, nu, fw = [], [], [], [], [], [], [], []
    for z in RINGS:
        near = z in (-292, -470, 80, 235); h = hole.translate((0, 0, -z)); w_, f_ = (web-h, fl-h) if near else (web, fl); w_ = w_-put(cyl(8.4, -30, 30, n=20), at(*pol(RT, 112.6, 0))) if z == -470 else w_; T = at(z=z); n = str(RINGS.index(z)+1)
        S.add('stiffener_web_'+n, w_, 'steel_rolled', T, 'stiffening ring %s, web' % n, 'holds the 6 mm shell against outside pressure; holes let liquid, pipes and wires through', cut=STEP)
        S.add('stiffener_flange_'+n, f_, 'steel_rolled', T, 'stiffening ring %s, inner flange' % n, 'makes a T with the web', cut=STEP)
        def free(a, m=0): return all(abs(z-pz) > pr or abs((a-pa+180) % 360-180)*15.7 > math.sqrt(max(0, pr**2-(z-pz)**2))+40+m for pa, pz, pr in ((90, -337.7, 123), (110, -337.7, 123), (70, 100, 156)))
        for a in np.arange(3.5, 360, 10):
            if free(a): st += [at(z=z)@at(rz=a), at(z=z, rz=a)@at(z=0, rx=180)]
        gr += [alongz(RT, a, z) for a in LOOMS if free(a)]; gp += [alongz(RT, a, z) for a in LEGS]
        for a in (33, 221.5):
            sp += [at(z=z, rz=a), at(z=z, rz=a)@at(rx=180)]
            for d in (-2.2, -.8, .8, 2.2): o = pol(903, a+d, z+7); bo.append(at(*o)); wa.append(at(*pol(903, a+d, z-7), rx=180)); nu.append(at(*pol(903, a+d, z-8), rx=180))
    gp.append(alongz(RT, 112.6, -470)); flat = box(60, 27.4, 60, (0, -6, 0))                       # flat side towards the ring flange
    S.add('stiffener_stitch', weld([pol(909.4, a, 4.4) for a in np.linspace(-1.5, 1.5, 7)], 6, ripple=2.5), 'weld', st, 'stitch weld of the stiffening rings', '50 mm in every 160 mm, both sides', cut=STEP)
    S.add('loom_grommet', rev([(5.9, -4.5), (9.4, -4.5), (9.4, -3), (7.5, -3), (7.5, 3), (9.4, 3), (9.4, 4.5), (5.9, 4.5)], 20) ^ flat, 'plastic_black', gr, 'grommet', 'keeps the loom off the steel edge', cut=STEP)
    S.add('pipe_bush', rev([(7.05, -4.5), (10.2, -4.5), (10.2, -3), (8.3, -3), (8.3, 3), (10.2, 3), (10.2, 4.5), (7.05, 4.5)], 20) ^ flat, 'bronze', gp, 'pipe bush', 'lets the precooling pipe shrink through the ring', cut=STEP)
    S.add('splice_plate', arc(896, 910, 3, 7, -3, 3)-union([put(cyl(3.3, -30, 30, n=12), at(*pol(903, d, 0))) for d in (-2.2, -.8, .8, 2.2)]), 'steel_rolled', sp, 'splice plate', 'joins the two halves of a stiffening ring')
    S.add('splice_bolt', bolt(6, 19), 'bolt', bo, 'M6 screw of the splice', 'through both plates and the web'); S.add('splice_washer', washer(6), 'bolt', wa, 'washer', 'under the nut'); S.add('splice_nut', nut(6), 'bolt', nu, 'M6 nut', 'closes the splice')

def rails(S):
    P = [(10+30*i) for i in range(12)]; M = [m@at(rz=a) for m in (at(), FLIP) for a in P]
    S.add('guide_rail', arc(907.1, 912, 504, 690, -1.3, 1.3), 'bronze', M, 'guide rail', 'the shield coil bobbin slides on it while the shell is closed, then rests there')
    S.add('rail_weld', union([weld([pol(910, s*1.42, z), pol(910, s*1.42, z+28)], 5, ripple=2.5) for s in (-1, 1) for z in (512, 580, 652)]), 'weld', M, 'stitch welds of a guide rail', 'three each side')
    a0 = [m@at(rz=7.5+15*i) for m in (at(), FLIP) for i in range(24)]
    S.add('former_stop', arc(494.6, 520, 766.9, 775, -1.6, 1.6)-union([put(cyl(3.2, 700, 800, n=12), at(*pol(513, a, 0))) for a in (-.9, .9)])+arc(498, 508, 774, 775, -1.6, 1.6), 'g10', a0, 'stop pad', 'takes the end play of the coil former', cut='he')
    S.add('former_stop_screw', bolt(6, 7.5, 'csk'), 'brass', [m@at(*pol(513, 7.5+15*i+d, 767.4), ry=180) for m in (at(), FLIP) for i in range(24) for d in (-.9, .9)], 'M6 countersunk screw', 'holds a stop pad')

def ends(S):
    A = [7.5+15*i for i in range(24)]; BA = [217.5, 232.5, 247.5, 262.5, 277.5, 292.5, 307.5, 322.5]; both = lambda q: [m@at(rz=a) for m in (at(), FLIP) for a in q]
    prof = [(575, 775), (575, 757), (600, 743), (815, 743), (838, 757), (838, 775)]
    rib = plate(prof, 12, [(660, 762, 9), (750, 762, 9)], -6).transform(np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float))
    ribb = plate(prof, 12, [(620, 756, 4.5), (707, 756, 4.5), (794, 756, 4.5)], -6).transform(np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float))
    S.add('end_rib', rib, 'steel_rolled', both([a for a in A if a not in BA]), 'radial rib', 'stiffens the flat end plate; holes let the liquid pass'); S.add('end_rib_drilled', ribb, 'steel_rolled', both(BA), 'radial rib with bolt holes', 'stiffens the end plate and carries a baffle')
    S.add('rib_weld', union([weld([(580, s*7, 773.2), (833, s*7, 773.2)], 6, ripple=4) for s in (-1, 1)]), 'weld', both(A), 'fillet welds of a rib', 'both sides')
    h = [(x, z, 9) for i, z in enumerate((655, 682, 709)) for x in np.arange(612+13*(i % 2), 825, 27)]+[(q, 756, 4.5) for q in (620, 707, 794)]
    b = plate([(592, 638), (838, 638), (838, 771), (592, 771)], 3, h, 6, 10).transform(np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float))+box(236, 16, 3, (715, -14, 639.5))
    S.add('baffle', b, 'steel_rolled', both(BA), 'anti-splash baffle', 'holes break the wave when the magnet is moved or filled')
    X = [(m@at(rz=a), q) for m in (at(), FLIP) for a in BA for q in (620, 707, 794)]
    S.add('baffle_bolt', bolt(8, 28), 'bolt', [m@frame((q, -9-1.4, 756), (0, -1, 0)) for m, q in X], 'M8 x 28 screw', 'holds the baffle on the rib'); S.add('baffle_washer', washer(8, 1.4), 'bolt', [m@frame((q, -9, 756), (0, -1, 0)) for m, q in X]+[m@frame((q, 6, 756), (0, 1, 0)) for m, q in X], 'M8 washer', 'spreads the load'); S.add('baffle_nut', nut(8), 'bolt', [m@frame((q, 7.4, 756), (0, 1, 0)) for m, q in X], 'M8 nut', 'holds the baffle')
    # displacers: closed boxes in the top corners
    def crn(r0, r1, z0, z1, c): return [(r0+c, z0), (r1-c, z0), (r1, z0+c), (r1, z1-c), (r1-c, z1), (r0+c, z1), (r0, z1-c), (r0, z0+c)]
    w = 17.5; bx = rev(crn(642, 832, 588, 722, 9), 240, w).rotate((0, 0, -w/2)); D = [m@at(rz=a) for m in (at(), FLIP) for a in (121.5, 58.5, 34)]; cu = (131.9, 208.6)
    S.add('displacer', bx, 'steel_rolled', D, 'displacer box', 'closed box, fills the top corner so that less helium is needed (assumed)', cut=cu)
    S.add('displacer_seam', union([weld([pol(r, a, z) for a in np.linspace(-w/2+.4, w/2-.4, 20)], 4.5, ripple=3) for r, z in ((640.8+4.5, 722-4.5), (832-4.5, 722-4.5))]+[weld([pol(660, s*(w/2), 722), pol(815, s*(w/2), 722)], 4.5) for s in (-1, 1)]), 'weld', D, 'edge welds of the displacer', 'gas tight', cut=cu)
    band = rev(crn(640.4, 833.6, 586.4, 723.6, 9.6), 240, 1.9).rotate((0, 0, -.95))-rev(crn(641.8, 832.2, 587.8, 722.2, 9), 240, 6).rotate((0, 0, -3)); DB = [m@at(rz=a) for m in (at(), FLIP) for a in (115, 124, 56, 65, 29, 35)]
    S.add('displacer_strap', band, 'steel_ground', DB, 'strap', 'ties the box to its brackets', cut=cu)
    S.add('displacer_buckle', box(30, 16, 3.1, (0, 0, 1.55), 2)-box(20, 3, 20, (0, 4, 0))-box(20, 3, 20, (0, -4, 0)), 'steel_turned', [m@frame((770, 0, 723.6), (0, 0, 1), (0, 1, 0)) for m in DB], 'buckle', 'tightens the strap', cut=cu)
    br = box(50, 26, 5, (0, 0, 2.5), 3)+box(50, 5, 51.4, (0, 0, 25.7))+box(50, 26, 5, (0, 0, 48.9), 3)-union([cyl(3.4, -9, 90, n=12).translate((x, y, 0)) for x in (-16, 16) for y in (8.5, -8.5)])
    BR = [m@frame((q, 0, 723.6), (0, 0, 1), (1, 0, 0)) for m in DB for q in (690,)]
    S.add('displacer_bracket', br, 'steel_rolled', BR, 'bracket', 'carries the displacer from the end plate', cut=cu)
    S.add('displacer_bracket_weld', union([weld([(-24, y, 50), (24, y, 50)], 4.5) for y in (-13.6, 13.6)]), 'weld', BR, 'weld of the bracket', 'bracket to end plate', cut=cu)
    LD = [m@at(rz=q*w/2)@frame((737, 0, 655), (0, q, 0), (1, 0, 0)) for m in D for q in (-1, 1)]; o = lambda x, y: [(-x, -y), (x, -y), (x, y), (-x, y)]
    S.add('displacer_lid', (plate(o(85, 57), 2.5, (), 0, 14)+plate(o(74, 46), 5, (), 0, 14))-plate(o(66, 38), 9, (), 2.5, 12)+union([box(120, 7, 2.4, (0, y, 3.4), 3) for y in (-24, 24)]), 'steel_rolled', LD, 'pressed end lid', 'swages stop the flat lid from bulging at 4 bar', cut=cu)
    S.add('displacer_lid_weld', weld(np.vstack([[(-86.5, 0, 1.0)]]+[[(x, y, 1.0) for x, y in ((-86.5, 44), (-82, 54), (-72, 58.5), (72, 58.5), (82, 54), (86.5, 44), (86.5, -44), (82, -54), (72, -58.5), (-72, -58.5), (-82, -54), (-86.5, -44))]]), 5, True, 3), 'weld', LD, 'edge weld of the lid', 'gas tight', cut=cu)
    S.add('displacer_tag', data_plate(56, 30, 1.), 'alu_sheet', [m@at(z=2.52) for m in LD], 'data plate', 'volume, test pressure and date', cut=cu); S.add('displacer_tag_rivet', rivet(2.8), 'alu_sheet', [m@at(x, y, 3.52) for m in LD for x in (-24, 24) for y in (-11, 11)], 'rivet', 'holds the data plate', cut=cu)
    S.add('displacer_tag_print', union([box(40-7*(i % 3), 1.5, .3, (-(7*(i % 3))/2, 8-4*i, .1)) for i in range(5)]), 'paint_dark', [m@at(z=3.55) for m in LD], 'print on the data plate', 'readable after 20 years', cut=cu)
    S.add('displacer_valve', chamfer_cyl(7, 0, 5)+cyl(4, 0, 9, n=16)-ngon(6, 4, 5, 12), 'steel_turned', [m@at(*pol(805, 4, 722)) for m in D], 'evacuation plug', 'the box is pumped out and closed (assumed)', cut=cu)

def level(S):
    x, z, y0, y1 = -330., 738., 474., 811.; B = [at(x, 0, z), FLIP@at(x, 0, z)]; Y = lambda s: s.transform(frame((0, 0, 0), (0, 1, 0), (1, 0, 0))[:3])
    hs = union([cyl(3, -15, 15, n=10).transform(frame((0, 0, q), d, (0, 0, 1))[:3]) for i, q in enumerate(np.arange(y0+14, y1-12, 17)) for d in (((1, 0, 0),), ((0, 1, 0),))[i % 2]])
    S.add('level_tube', Y(cyl(11, y0, y1, 9.5)-hs), 'steel_rolled', B, 'perforated tube of the level probe', 'lets the liquid in and keeps it calm')
    S.add('level_wire', Y(union([cyl(.9, y0+4, y1+2, n=8).translate((q, 0, 0)) for q in (-3, 3)]+[box(7.8, 1.6, 2, (0, 0, y0+4))])), 'copper_wind', B, 'level sensor wire', 'superconducting wire: only the part above the liquid has resistance')
    S.add('level_spacer', Y(cyl(9.5, -2, 2, n=24)-cyl(1.1, -5, 5, n=8).translate((3, 0, 0))-cyl(1.1, -5, 5, n=8).translate((-3, 0, 0))-union([cyl(2.4, -5, 5, n=10).translate((0, q, 0)) for q in (-6, 6)])), 'g10', [b@at(y=q) for b in B for q in np.arange(y0+30, y1-10, 52)], 'spacer disc', 'centres the sensor wire')
    S.add('level_cap', Y(rev([(0, y1), (13, y1), (13, y1+3), (9, y1+8), (9, y1+16), (0, y1+16)], 24)-union([cyl(1.0, y1-1, y1+2.6, n=8).translate((q, 0, 0)) for q in (-3, 3)])), 'plastic_white', B, 'connector head of the level probe', 'four wires leave here')
    S.add('level_foot', Y(rev([(0, y0-4), (9, y0-4), (12.6, y0-1), (12.6, y0+8), (11.05, y0+8), (11.05, y0), (0, y0)], 24)), 'steel_turned', B, 'end cap', 'closes the tube below')
    cl = clamp(11.1, 12, 2.5, 12)-union([cyl(2.2, -30, 30, n=10).transform(frame((q, 0, 0), (0, 1, 0))[:3]) for q in (-19.5, 19.5)])+box(16, 24, 12, (0, -13.6-11.6, 0)); C = [b@frame((0, q, 0), (0, 1, 0), (1, 0, 0)) for b in B for q in (505, 590, 680, 790)]
    S.add('level_clip', cl, 'alu_milled', C, 'clip of the level probe', 'holds the tube off the end plate')
    S.add('level_clip_screw', bolt(4, 9, 'socket'), 'bolt', [c@frame((q, 2.5, 0), (0, 1, 0)) for c in C for q in (-19.5, 19.5)], 'M4 socket screw', 'closes the clip'); S.add('level_clip_nut', nut(4), 'bolt', [c@frame((q, -2.5, 0), (0, -1, 0)) for c in C for q in (-19.5, 19.5)], 'M4 nut', 'closes the clip')
    S.add('level_lead', cable([(x-2, y1+15, z), (x-6, 852, z+6), (x-30, 850, z+16), pol(868, 116.5, 762), pol(868, 119, 763)], 1.6, 24, 6), 'pvc_black', [at(), FLIP], 'lead of the level probe', 'joins the ring loom')

def pipes(S):
    # precooling serpentine: liquid nitrogen first, helium later
    lo, hi = -490.5, 490.5; c = lambda a, z: np.array(pol(RT, a, z))
    def run(a, z0, z1): return [c(a, z0), c(a, z1)]
    def corner(a, z, da, dz):
        """bend in the cylinder surface from circumferential to axial or back, radius 26"""
        q = 26/RT*57.3; return [c(a+da*q*(1-math.sin(f)), z+dz*26*(1-math.cos(f))) for f in np.linspace(0, math.pi/2, 7)]
    q = 26/RT*57.3
    P = [np.array(pol(897.5, 112.6, -418)), c(112.6, -440)]+corner(112.6, lo, 1, 1)[::-1]+arcpts(RT, 112.6+q+1, LEGS[0]-q-1, lo)+corner(LEGS[0], lo, -1, 1)
    P += corner(LEGS[0], hi, 1, -1)[::-1]+arcpts(RT, LEGS[0]+q+1, LEGS[1]-q-1, hi)+corner(LEGS[1], hi, -1, -1)
    P += corner(LEGS[1], lo, 1, 1)[::-1]+arcpts(RT, LEGS[1]+q+1, LEGS[2]-q-1, lo)+corner(LEGS[2], lo, -1, 1)
    P += corner(LEGS[2], hi, 1, -1)[::-1]+arcpts(RT, LEGS[2]+q+1, LEGS[3]-q-1, hi)+corner(LEGS[3], hi, -1, -1)+[c(LEGS[3], -455)]
    P = np.array(P); s = sweep(P, circ(7, 14), up='axis')-union([put(cyl(2.2, 0, 12, n=8), inw(RT, a+d, z)) for a in LEGS for i, z in enumerate(np.arange(-440, 450, 40)) for d in ((-.0,),)[0]])
    a, b = P[0]-P[1], P[-1]-P[-2]; inner = sweep(np.vstack([P[0]+a/np.linalg.norm(a)*2, P, P[-1]-b/np.linalg.norm(b)*3]), circ(5.5, 12), up='axis')
    S.add('precool_pipe', s-inner, 'copper_bar', None, 'precooling pipe 14 x 1.5', 'nitrogen, later cold helium, cools the magnet from below through 2.2 mm radius outlets', cut=STEP)
    cz = [-425, -335, -262, -145, -45, 55, 155, 268, 452]; C = [alongz(RT, a, z) for a in LEGS for z in cz]; CH = [roundabout(RT, a, lo) for a in (118, 123.5, 129.9, 248, 258, 268, 278, 288)]+[roundabout(RT, a, hi) for a in (217.9, 225.1, 232, 306, 316, 326)]
    S.add('precool_clamp', clamp(7.05, 14, 2.95, 12)-union([cyl(2.7, -30, 30, n=10).transform(frame((q, 0, 0), (0, 1, 0))[:3]) for q in (-16.5, 16.5)]), 'steel_rolled', C, 'pipe clamp', 'two shells and two screws, on a pad on the shell', cut=STEP)
    S.add('precool_clamp_screw', bolt(5, 12, 'socket'), 'bolt', [m@frame((q, 2.95, 0), (0, 1, 0)) for m in C for q in (-16.5, 16.5)], 'M5 socket screw', 'closes the clamp', cut=STEP); S.add('precool_clamp_nut', nut(5, 4), 'bolt', [m@frame((q, -2.95, 0), (0, -1, 0)) for m in C for q in (-16.5, 16.5)], 'M5 nut', 'closes the clamp', cut=STEP)
    S.add('header_clamp', clamp(7.05, 12, 2.95, 6.5)-union([cyl(2.2, -30, 30, n=10).transform(frame((q, 0, 0), (0, 1, 0))[:3]) for q in (-13.2, 13.2)]), 'steel_rolled', CH, 'header clamp', 'short clamp between ring and web', cut=STEP)
    S.add('header_clamp_screw', bolt(4, 9, 'socket'), 'bolt', [m@frame((q, 2.95, 0), (0, 1, 0)) for m in CH for q in (-13.2, 13.2)], 'M4 socket screw', 'closes the clamp', cut=STEP); S.add('header_clamp_nut', nut(4), 'bolt', [m@frame((q, -2.95, 0), (0, -1, 0)) for m in CH for q in (-13.4, 13.4)], 'M4 nut', 'closes the clamp', cut=STEP)
    def fitting(nm, r, X, w):
        S.add(nm+'_body', (ngon(6, 2*r+w*.55, -6, 6)+cyl(r+w*.22, -17, 17, n=24))-cyl(r+.03+(r > 8)*.3, -40, 40, n=24), 'steel_turned', X, 'tube union body', 'twin ferrule union', cut=STEP)
        nt = ((ngon(6, 2*r+w*.7, 9, 24) ^ cone(r*1.2+w*.62, r+w*.30, 9, 27, 24))+cyl(r+w*.2, 23, 28, n=24))-cyl(r+w*.24, 0, 22.5, n=24)-cyl(r+.03+(r > 8)*.3, -9, 40, n=24)
        S.add(nm+'_nut', nt, 'steel_ground', [x@m for x in X for m in (at(), at(rx=180))], 'tube union nut', 'drives the ferrules', cut=STEP); S.add(nm+'_ferrule', rev([(r+.03, 17), (r+w*.2, 17), (r+w*.2, 18.5), (r+.03, 22)], 24), 'brass', [x@m for x in X for m in (at(), at(rx=180))], 'ferrule', 'seals on the tube', cut=STEP)
    fitting('union14', 7, [alongz(RT, a, z) for a in LEGS for z in (-185, 414)], 9)
    S.add('precool_plug', (cyl(9, -9, 2, n=24)-cyl(7.06, -10, 0, n=24))+ngon(6, 15, 2, 8), 'brass', alongz(RT, LEGS[3], -455)@at(rx=180), 'end plug', 'closes the last leg')
    # fill tube from neck 2 down the wall into the sump
    rp, zf = 882., -365.; F = list(smooth_path([pol(935, 108.0, zf), pol(rp, 109.6, zf), pol(rp, 114, zf)], 30))+arcpts(rp, 115, 270, zf); F = np.array(F)
    f = sweep(F, circ(9, 18), up='axis')-sweep(np.vstack([F[0]+(F[0]-F[1])/np.linalg.norm(F[0]-F[1]), F, ]), circ(7.8, 16), up='axis')
    S.add('fill_tube', f, 'steel_rolled', None, 'fill tube 18 x 1.2', 'leads liquid from the second neck to the bottom', cut=STEP)
    A = [116.5, 125.2, 130.2, 214.8, 224, 230.5, 237, 246, 255, 262]; X = [roundabout(rp, a, zf) for a in A]
    S.add('fill_clamp', clamp(9.05, 14, 2.95, 13)+box(20, 19, 14, (0, -12-8.5, 0))-union([cyl(2.7, -30, 30, n=10).transform(frame((q, 0, 0), (0, 1, 0))[:3]) for q in (-18.5, 18.5)]), 'steel_rolled', X, 'stand-off clamp', 'holds the fill tube 21 mm off the shell', cut=STEP)
    S.add('fill_clamp_screw', bolt(5, 12, 'socket'), 'bolt', [m@frame((q, 2.95, 0), (0, 1, 0)) for m in X for q in (-18.5, 18.5)], 'M5 socket screw', 'closes the clamp', cut=STEP); S.add('fill_clamp_nut', nut(5, 4), 'bolt', [m@frame((q, -2.95, 0), (0, -1, 0)) for m in X for q in (-18.5, 18.5)], 'M5 nut', 'closes the clamp', cut=STEP)
    fitting('union18', 9, [roundabout(rp, a, zf) for a in (121.2, 219.2, 241.5)], 11)
    dh = union([cyl(2.2, -12, 12, n=8).transform(frame((0, 0, z), (math.cos(q), math.sin(q), 0), (0, 0, 1))[:3]) for z in list(range(-72, -24, 12))+list(range(26, 50, 7)) for q in (.5, math.pi-.5)])
    S.add('diffuser', cyl(9, -80, 54, 7.8)-dh-cyl(9.05, -14, 14, n=24), 'steel_rolled', at(*pol(rp, 270.3, zf)), 'diffuser', 'fine holes calm the incoming liquid')
    S.add('diffuser_tee', (cyl(12, -20, 20, n=28)+cyl(12, -17, 0, n=28).transform(frame((0, 0, 0), (1, 0, 0))[:3]))-cyl(9.03, -20.5, -13.9, n=24)-cyl(9.03, 13.9, 20.5, n=24)-cyl(7.8, -15, 15, n=20)-cyl(9.03, -18, -4, n=24).transform(frame((0, 0, 0), (1, 0, 0))[:3])-cyl(7.8, -18, 0, n=20).transform(frame((0, 0, 0), (1, 0, 0))[:3]), 'steel_turned', at(*pol(rp, 270.3, zf)), 'tee', 'feeds both arms of the diffuser')
    S.add('diffuser_cap', cyl(10.4, -5, 2, n=24)-cyl(9.03, -6, 0, n=24), 'steel_turned', [at(*pol(rp, 270.3, zf+54)), at(*pol(rp, 270.3, zf-80), rx=180)], 'end cap', 'closes the diffuser')

def sump(S):
    M = at(0, 0, -365)@inw(912, 270, 0); fr = box(190, 134, 22, (0, 0, 9), 12)-box(182, 126, 60, (0, 0, 0), 9)-cyl(911.9, -300, 300, ri=0, n=240).transform(frame((0, 0, 912), (0, 1, 0))[:3]) if False else None
    c = (box(192, 124, 40, (0, 0, 0), 12)-box(184, 116, 60, (0, 0, 0), 8)).transform(M[:3]) ^ ring(896.9, 911.95, -600, 0); c = c-union([put(cyl(5, -120, 120, n=12), frame(pol(908, a, -365), (0, 0, 1))) for a in (267, 270, 273)])
    S.add('sump_curb', c, 'steel_rolled', None, 'drain sump', 'dam round the lowest point: the last liquid collects here and is drawn off')
    S.add('sump_weld', union([weld([pol(910, a, -365+s*63.4) for a in np.linspace(264.6, 275.4, 24)], 5) for s in (-1, 1)]), 'weld', None, 'sump weld', 'curb to shell')
    h = [(x, y, 3) for x in range(-84, 85, 12) for y in range(-48, 49, 12)]
    S.add('sump_screen', wrap(plate([(-92, -58), (92, -58), (92, 58), (-92, 58)], 1.2, h+[(sx*89, sy*20, .5) for sx in (-1, 1) for sy in (-1, 1)], 0, 4), 895.6, 12).rotate((0, 0, 270)).translate((0, 0, -365)), 'steel_ground', None, 'sump screen', 'keeps chips and ice out of the drain')
    H = [(a, z) for z in (45, -45) for a in (258, 263, 268, 273, 278, 283)]; X = [inw(912, a, z) for a, z in H]
    S.add('heater', box(48, 16, 3, (0, 0, 2), 2)+(box(44, 14, 13, (0, 0, 9.5), 2)-union([box(50, 1.6, 6, (0, y, 14.5)) for y in (-4, 0, 4)]))+box(44, 28, 3, (0, 0, 2), 2)-union([cyl(1.7, -9, 40, n=10).translate((x, y, 0)) for x in (-17, 17) for y in (-11, 11)]), 'alu_milled', X, 'heater resistor', 'boils off a little helium to hold the pressure, and empties the vessel (assumed rating)')
    S.add('heater_screw', bolt(3, 3.2, 'button'), 'bolt', [m@at(x, y, 3.5) for m in X for x in (-17, 17) for y in (-11, 11)], 'M3 screw', 'holds the heater on its pad')
    S.add('heater_pin', cyl(1.8, 24, 32, n=10).transform(at(ry=90)[:3])+cyl(1.8, 24, 32, n=10).transform(at(ry=-90)[:3])+cyl(.9, 21.9, 25, n=8).transform(at(ry=90)[:3])+cyl(.9, 21.9, 25, n=8).transform(at(ry=-90)[:3]) if False else union([cyl(1.4, 21.9, 31, n=10).transform(at(ry=s*90)[:3]) for s in (-1, 1)]), 'solder', [m@at(z=9) for m in X], 'heater terminal', 'soldered joint')
    lk = cable([(29, 0, 9), (36, 0, 12), (42, 0, 12.6), (49, 0, 9)], 1.1, 14, 6); S.add('heater_link', lk, 'kapton', [inw(912, a, z) for a, z in H if a != 283], 'heater link', 'heaters in series')

def looms(S):
    LL = [(45., -480, 40), (128.6, -478, 490), (127.2, -478, 490), (210.2, -478, 490), (345., -478, 490)]; cu = STEP; cols = ['pvc_black']*6
    LL[0] = (45., -478, 490); n = 97; z = np.linspace(-478, 490, n); f = np.radians((z+478)/110*360); w1 = sweep(np.c_[3.5*np.cos(f), 3.5*np.sin(f), z], circ(1.72, 6)); ce = cyl(1.72, -478, 490, n=8)
    S.add('loom_core', ce, 'pvc_black', [at(*pol(RT, a)) for a, _, _ in LL], 'loom, middle wire', 'lies in the middle of the six others', cut=cu)
    S.add('loom_wire', w1, 'pvc_black', [at(*pol(RT, a))@at(rz=60*i) for a, _, _ in LL for i in range(6)], 'sleeved loom strand', 'sensor and heater wiring in black sleeves, laid round the middle strand', cut=cu)
    S.add('loom_tie', tie(5.25, 3.2), 'plastic_black', [alongz(RT, a, q) for a, _, _ in LL for q in np.arange(-450, 480, 60) if min(abs(q-r) for r in RINGS) > 12], 'cable tie', 'every 60 mm', cut=cu)
    # clip saddles on the shell between the rings
    sd = box(26, 5, 12, (0, -7.2, 0))+box(26, 4.4, 6, (0, -7.9, 0)); 
    S.add('loom_saddle', sd-cyl(1.5, -9, 9, n=8).transform(frame((9, 0, 0), (0, 1, 0))[:3]), 'g10', [alongz(RT, a, q) for a in (45, 127.9, 210.2, 345) for q in (-420, -180, 60, 180, 300, 420)], 'loom saddle', 'glued rest between loom and shell', cut=cu)
    # tails: from the shell inwards through a web window to the ring loom on the end plate
    for nm, a, aw in (('a', 128.6, 120.), ('b', 210.2, 210.), ('c', 45., 60.), ('d', 345., 330.)):
        p = [pol(RT, a, 489), pol(RT-4, a+(aw-a)*.04, 498), pol(870, a+(aw-a)*.25, 494), pol(790, a+(aw-a)*.6, 488), pol(725, aw-(aw-a)*.08, 500), pol(712, aw, 530), pol(722, aw, 565)]
        if nm in 'ac': d = -1 if nm == 'a' else 1; p = p[:5]+[pol(712, aw+d*.5, 535), pol(728, aw+d*5, 562), pol(765, aw+d*8.6, 610), pol(815, aw+d*8.9, 670), pol(836, aw+d*8.9, 712), pol(866, aw+d*9.4, 756)]
        else: p += [pol(800, aw, 640), pol(838, aw, 712), pol(866, aw, 755)]
        S.add('loom_tail_'+nm, cable(p, 4.6, 80, 10), 'pvc_black', None, 'loom tail '+nm, 'through a web window to the ring loom', cut=(139.5, 200.5))
        X = spline(p, 80); I = [26, 34, 42, 58, 66]; S.add('loom_tail_tie_'+nm, tie(4.7, 3.2), 'plastic_black', [frame(X[i], X[i+1]-X[i-1]) for i in I], 'cable tie', 'on the loom tail', cut=(139.5, 200.5))
    # ring loom on the end plate
    a0, a1, rl, zl = 20., 250., 868., 763.; m = 340; a = np.linspace(a0, a1, m); f = np.radians((a-a0)*rl*math.pi/180/110*360)
    for i, c in enumerate(cols+['pvc_black']):
        o = 0 if i == 6 else 3.5; g = f+i*math.pi/3; r = rl+o*np.cos(g); X = np.c_[r*np.cos(np.radians(a)), r*np.sin(np.radians(a)), zl+o*np.sin(g)]
        S.add('ring_loom_wire_%d' % (i+1), sweep(X, circ(1.72, 6), up='axis'), c, [at(), FLIP], 'ring loom wire %d' % (i+1), 'collects the sensors of one end', cut=STEP)
    q = [x for x in np.arange(a0+4, a1, 7.5)]; C = [m_@frame(pol(rl, x, zl), t_(x), e_(x)) for m_ in (at(), FLIP) for x in q]
    cl = (clamp(5.4, 9, 2, 0)+box(24, 2, 9, (8, 7.4-1.4+.0, 0)) if False else (cyl(7.2, -4.5, 4.5, n=20)+box(26, 2.2, 9, (13, -10.9, 0))+box(7, 10, 9, (0, -7, 0)))-cyl(5.4, -9, 9, n=20)-cyl(2.2, -9, 9, n=10).transform(frame((20, -10, 0), (0, 1, 0))[:3]))
    S.add('ring_loom_clip', cl, 'plastic_black', C, 'P-clip', 'holds the ring loom on the end plate', cut=STEP); S.add('ring_loom_screw', bolt(4, 2.0, 'button'), 'bolt', [c_@frame((20, -9.8, 0), (0, 1, 0)) for c_ in C], 'M4 screw', 'holds the clip', cut=STEP)
    S.add('ring_loom_tie', tie(5.25, 3.2), 'plastic_black', [m_@frame(pol(rl, x+3.75, zl), t_(x+3.75), -e_(x)) for m_ in (at(), FLIP) for x in q[:-1]], 'cable tie', 'between two clips', cut=STEP)

def sensors(S):
    # terminal strips on the end plates
    T = [m@frame(pol(700, a, 775), (0, 0, -1), t_(a)) for m in (at(), FLIP) for a in (105., 75., 45., 225.)]; n = 9
    S.add('terminal_board', plate([(-66, -24), (66, -24), (66, 24), (-66, 24)], 6, [(sx*59, sy*17, 2.7) for sx in (-1, 1) for sy in (-1, 1)], 10, 4), 'g10', T, 'terminal strip', 'joins thin sensor wires to the loom')
    P = [t@at(sx*59, sy*17, 0) for t in T for sx in (-1, 1) for sy in (-1, 1)]; S.add('terminal_spacer', cyl(5, 0, 10, 2.6, n=16), 'steel_turned', P, 'spacer', 'keeps the strip off the plate'); S.add('terminal_board_screw', bolt(5, 16, 'button'), 'bolt', [p@at(z=16) for p in P], 'M5 screw', 'holds the strip')
    Q = [t@at(-48+12*i, 0, 16) for t in T for i in range(n)]; S.add('terminal_block', box(8, 34, 7, (0, 0, 3.5), 1.5)-union([cyl(1.7, 1, 9, n=10).translate((0, y, 0)) for y in (-11, 11)]), 'brass', Q, 'terminal', 'one per wire'); S.add('terminal_screw', bolt(3, 3.5, 'button'), 'bolt', [q@at(0, y, 7) for q in Q for y in (-11, 11)], 'M3 screw', 'clamps the wire')
    S.add('terminal_wire', cable([(0, 15, 5), (0, 26, 6), (3, 40, 3), (2, 62, 4)], 1.1, 16, 6), 'pvc_black', [q for i, q in enumerate(Q) if i % 2 == 0], 'wire tail', 'goes to a sensor'); S.add('terminal_wire2', cable([(0, 15, 5), (0, 27, 7), (-3, 40, 3), (-4, 58, 4)], 1.1, 16, 6), 'kapton', [q for i, q in enumerate(Q) if i % 2], 'wire tail', 'goes to a sensor')
    # temperature sensors on the shell, twisted pairs laced to carrier strips
    N = [(127.2, 116.5, 290), (127.2, 119, 378), (127.2, 114, 190), (127.2, 118, 35), (127.2, 120, -130), (127.2, 121, -240), (210.2, 223.6, 290), (210.2, 217.5, 378), (210.2, 226.6, 190), (210.2, 217.6, 35), (210.2, 227.6, -130), (210.2, 217.1, -240), (45., 38, 415), (45., 32, 290), (345, 354, 290), (345, 351, 190), (345, 354, -130)]
    K = [inw(912, b, z) for a, b, z in N]
    S.add('sensor_boss', cyl(9, -.4, 5, 1.7, n=24)+cyl(12, -.4, 1.6, 1.7, n=24), 'steel_turned', K, 'sensor boss', 'welded on the shell'); S.add('sensor_block', box(26, 15, 9, (0, 0, 9.5), 1.5)-cyl(2.2, 0, 30, n=12)-cyl(2.6, -30, 30, n=12).transform(frame((-8.5, 0, 9.5), (0, 1, 0))[:3]), 'copper_bar', K, 'copper block', 'takes the shell temperature to the sensor')
    S.add('sensor_screw', bolt(4, 9.5, 'socket'), 'bolt', [k@at(z=14) for k in K], 'M4 screw', 'presses the block on the boss'); S.add('sensor_can', cyl(2.55, -10, 9, n=14).transform(frame((-8.5, 0, 9.5), (0, 1, 0))[:3]), 'brass', K, 'temperature sensor', 'resistor can, greased into the block')
    for i, (a, b, z) in enumerate(N):
        s = 1 if b > a else -1; pa = np.linspace(a+s*.2, b-s*.9, 40); path = [pol(910.2, q, z) for q in pa]; h = [pol(908.5, b-s*.5, z+(6 if s > 0 else 6)), pol(904, b+0*s, z+12)]
        S.add('sensor_strip_%d' % (i+1), arc(911.4, 912, z-7, z+7, min(a, b)+.7, max(a, b)-.9), 'kapton', None, 'carrier strip', 'glued to the shell, the leads are laced to it')
        for j in (0, 1): S.add('sensor_lead_%d%s' % (i+1, 'ab'[j]), twisted(path, .6, 9, .5, j*math.pi, 5), 'kapton', None, 'twisted pair of sensor %d' % (i+1), 'phosphor bronze pair, twisted against pick-up', cut=cu_(a))
    S.add('lead_lacing', box(1.6, 12, 2.4, (0, 0, .8))-box(3, 4.6, 2.8, (0, 0, .4)), 'sglass', [inw(911.4, x, z) for a, b, z in N for x in np.linspace(a+(b-a)*.18, a+(b-a)*.85, max(2, int(abs(b-a)/1.9)))], 'lacing', 'ties the pair to the strip')
def cu_(a): return STEP
def neckbaffle(S):
    h = [(x, y, 7) for i, y in enumerate(range(-52, 53, 21)) for x in np.arange(-96+(i % 2)*11, 100, 22)]; c = [(sx*105, sy*58) for sx in (-1, 1) for sy in (-1, 1)]
    S.add('neck_baffle', wrap(plate([(-118, -70), (118, -70), (118, 70), (-118, 70)], 2.5, h+[(x, y, 4.4) for x, y in c], 0, 10), 858, 14).rotate((0, 0, 110)).translate((0, 0, -384)), 'steel_rolled', None, 'splash baffle under the second neck', 'keeps drops out of the neck, lets gas through')
    off = lambda y: 4. if y > 0 else 0.; M = [inw(912-off(y), 110-x/858*57.3, -384+y) for x, y in c]; MN = [m@at(z=-off(y)) for m, (x, y) in zip(M, c)]
    S.add('neck_baffle_rod', stud(8, 0, 66, 1.6), 'bolt', M, 'M8 hanger rod', 'welded to the shell'); S.add('neck_baffle_nut', nut(8), 'bolt', [m@at(z=54+.05) for m in MN]+[m@at(z=51.4, rx=180) for m in MN], 'M8 nut', 'above and below the baffle')
    S.add('neck_baffle_weld', rev([(3.6, 0), (9, 0), (7, 2.6), (3.6, 5)], 16), 'weld', M, 'weld of a hanger rod', 'rod to shell')

def build():
    S = Sub('helium', 'he')
    for f in (shell, ports, rings, rails, ends, level, pipes, sump, looms, sensors, neckbaffle): f(S)
    for a, b in (('former_stop_screw', 'former_stop'), ('loom_tail_a', 'loom_wire'), ('level_tube', 'level_spacer'), ('sensor_can', 'sensor_block'), ('displacer_tag_rivet', 'displacer_lid'), ('displacer_tag_rivet', 'displacer')): S.fit(a, b)
    return S
