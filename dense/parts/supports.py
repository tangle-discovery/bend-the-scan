"""Suspension: eight glass straps from the helium vessel to ports in the vacuum shell, and the eight ties of the 50 K shield.
Local frame of a strap: origin = cold pin, z along the strap towards the port, x away from the bore axis, y across the strap (in the 45 degree strap at +z, -y looks to the patient end)."""
from kit import *
C0 = np.array([660.4, 660.4, 748.]); D0 = np.array([486-665.8, 834.9-655., 658.2-750.8]); E0 = np.array([1., 1., 0])/2**.5
F = frame(C0, D0, E0); FI = np.linalg.inv(F); R0 = 660.4*2**.5; SB = float(F[:3, 1]@[-.5**.5, .5**.5, 0]); CB = float(F[:3, 2]@[-.5**.5, .5**.5, 0])
MX, MY, MZ = np.diag([-1., 1, 1, 1]), np.diag([1., -1, 1, 1]), np.diag([1., 1, -1, 1])
P8 = [MX@F, F, MX@MY@F, MY@F, MZ@MX@F, MZ@F, MZ@MX@MY@F, MZ@MY@F]                    # P8[0] = upper left strap at the patient end, the one shown in section
def xs(r, y, z): return math.sqrt(r*r-(CB*z+SB*y)**2)-R0                                # local x of a point on the cylinder of radius r about the bore
def bore_cyl(r): return put(Manifold.cylinder(1500, r, r, 720).translate((0, 0, 0)), FI)
W1 = 250.                                                                               # warm pin, distance from the cold pin
SEAT = 350.                                                                             # shoulder in the port tube that takes the pull
NS = np.array([.7071, -.7071]); OFF = 4.5                                               # section plane of the port that is shown open
def flat(cs, w, y0=None):                                                               # outline in (z, x) plane of the strap, made w thick across the strap
    s = cs.extrude(w); y0 = -w/2 if y0 is None else y0
    return s.transform(np.array([[0, 1, 0, 0], [0, 0, 1, y0], [1, 0, 0, 0]], float))
def loop(half=11.25, waist=1.0, end=W1):
    z = np.linspace(0, end, 90); t = np.clip(np.minimum(z-3, end-3-z)/60, 0, 1); h = waist+(half-waist)*(1-t*t*(3-2*t)); a = np.linspace(-math.pi/2, math.pi/2, 26)[1:-1]
    p = list(zip(z, -h))+[(end+half*math.cos(b), half*math.sin(b)) for b in a]+list(zip(z[::-1], h[::-1]))+[(-half*math.cos(b), half*math.sin(b)) for b in a[::-1]]
    return CrossSection([np.array(p)])
def rrect(hx, hy, r): return CrossSection.square((2*(hx-r), 2*(hy-r)), True).offset(r, m3.JoinType.Round, 2, 24)
def alongx(s): return s.rotate((0, 90, 0))                                              # part's z -> local x
def alongy(s): return s.rotate((-90, 0, 0))                                             # part's z -> local y
def halfspace(sign=1):                                                                  # what is taken away of the port in section
    return put(box(400, 400, 900, (0, 0, 0)), np.array([[NS[0], -NS[1], 0, 0], [NS[1], NS[0], 0, 0], [0, 0, 1, 350], [0, 0, 0, 1.]])@at(OFF+200, 0, 0))
def build():
    S = Sub('supports', 'mli_h'); A = lambda id_, s, m, T=np.eye(4), n='', w='', P=P8, **k: S.add(id_, s, m, [p@t for p in P for t in (T if isinstance(T, list) else [T])], n, w, **k)
    # ---------------- the strap: five wound glass bands with resin between, on teardrop thimbles
    L0 = loop(); t = .65; g = .15; q = .02; prev = L0
    for i in range(5):
        a = L0.offset(i*(t+g)+q, m3.JoinType.Round, 2, 48); b = L0.offset(i*(t+g)+t, m3.JoinType.Round, 2, 48); A('strap_band_%d' % (i+1), flat(b-a, 30-.5*(i % 2)), 'sglass', n='Suspension strap, wound band %d of 5' % (i+1), w='S-glass, all fibres along the pull; 5 bands together 230 mm2 in two legs')
        if i < 4: c = L0.offset(i*(t+g)+t+g, m3.JoinType.Round, 2, 48); A('strap_resin_%d' % (i+1), flat(c-b, 30.8), 'resin', n='Resin line %d' % (i+1), w='epoxy pressed out between two bands')
    ins = L0.offset(-.05, m3.JoinType.Round, 2, 32); th = flat(ins ^ CrossSection.square((60, 60), True).translate((12, 0)), 30)-alongy(cyl(10.12, -20, 20))-alongy(cyl(3, -20, 20)).translate((0, 0, 21))-alongy(cyl(2, -20, 20)).translate((0, 0, 32))
    # warm end: same thimble turned round
    A('thimble', th, 'steel_turned', [np.eye(4), at(0, 0, W1, 180)], 'Strap thimble', 'teardrop shoe: the glass turns round it and not round the bare pin')
    A('side_shim', alongy(cyl(14.6, 0, .28, 10.2, n=40)), 'plastic_white', [at(0, y, z) for y in (15.41, -15.69) for z in (0, W1)], 'Side disc', 'PTFE, keeps the glass off the cheeks')
    A('leg_spacer', box(1.7, 29, 104, (0, 0, W1/2)), 'g10', n='Leg spacer', w='holds the two legs apart in the waist')
    def lash(n=9, hx=6.1, hy=16.4, r=1.6, w=.8, p=1.75):
        c = rrect(hx, hy, r).to_polygons()[0]; m = len(c); pts = [(c[i % m][0], c[i % m][1], p*i/m-p*n/2) for i in range(n*m+1)]; return sweep(np.array(pts), circ(w, 6))
    A('waist_lashing', lash(), 'sglass', [at(0, 0, z) for z in (76, 118, 184)], 'Waist lashing', 'nine turns of glass cord pull the two legs together, so they pass the slot in the shield')
    # ---------------- 50 K heat intercept on the strap, braids to the shield
    zc = 150.; half = box(4.7, 47, 24, (7.5, 0, zc), 0)-union([alongx(cyl(2.3, 0, 20, n=14)).translate((0, y, zc+z)) for y in (-20.3, 20.3) for z in (-7, 7)])-box(1.6, 26, 18, (9.8, 0, zc))
    low = put(half, np.diag([-1., 1, 1, 1]))+box(4.6, 60, 14, (-7.4, 0, zc)); low = low-union([alongx(cyl(2., -20, 0, n=14)).translate((0, y, zc+z)) for y in (-20.3, 20.3) for z in (-7, 7)])
    A('intercept_top', half, 'copper_bar', n='Heat intercept clamp, upper half', w='takes the heat of the warm half of the strap to the 50 K shield'); A('intercept_low', low, 'copper_bar', n='Heat intercept clamp, lower half', w='has the ears for the braids')
    A('intercept_indium', box(.24, 29, 23, (4.99, 0, zc)), 'indium', [np.eye(4), at(-9.98)], 'Indium leaf', 'fills the gap between glass and copper')
    A('intercept_screw', bolt(4, 18.5, 'socket'), 'bolt', [at(9.7+.6, y, zc+z)@at(ry=90) for y in (-20.3, 20.3) for z in (-7, 7)], 'M4 screw, intercept clamp', 'squeezes the clamp on the strap'); A('intercept_washer', washer(4, .6, 3.9), 'nickel', [at(9.7, y, zc+z)@at(ry=90) for y in (-20.3, 20.3) for z in (-7, 7)], 'Washer M4')
    for sg, nm in ((1, 'a'), (-1, 'b')):
        ye = sg*66.; xe = xs(933, ye, zc)+3.2; P = spline([(-3.0, sg*31, zc), (0, sg*36, zc), (6, sg*44, zc+2), (3, sg*54, zc+1), (xe+.4, sg*61, zc), (xe+.2, ye-sg*.5, zc)], 40)
        A('braid_'+nm, union([sweep(P+np.array([1.1*k*0, 0, 2.6*k]), circ(1.45, 7), scale=1+.12*(np.arange(40) % 2)) for k in (-2, -1, 0, 1, 2)]), 'copper_braid', n='Copper braid to the 50 K shield', w='soft, so the shield may move against the strap')
        A('braid_ferrule_'+nm, box(5.2, 8, 17, (-2.4, sg*28.6, zc)), 'copper_bar', n='Braid ferrule', w='pressed and tinned')
        x1 = xs(933, ye+sg*3, zc)+.1; nrm = np.array([R0+x1, 0, 0])*0+np.array([R0+x1, SB*(CB*zc+SB*(ye+sg*3)), CB*(CB*zc+SB*(ye+sg*3))]); M = frame((x1, ye+sg*4, zc), nrm, (0, 1, 0))
        A('shield_lug_'+nm, (box(18, 22, 1.8, (0, 0, .9), 2)+box(9, 17, 5.4, (-4*sg, 0, 2.7), 1)-union([cyl(2.1, -1, 9, n=12).translate((5.*sg, y, 0)) for y in (-7, 7)])), 'copper_bar', M, 'Braid lug on the shield', 'joins the braid to the 50 K shield'); A('shield_lug_rivet_'+nm, rivet(4).scale((1, 1, 1)), 'alu_milled', [M@at(5.*sg, y, 1.8) for y in (-7, 7)], 'Blind rivet 4 mm')
    # ---------------- strain gauge on the outer leg
    A('gauge_foil', box(.16, 11, 17, (4.82+.1, 0, 99)), 'kapton', n='Strain gauge carrier', w='shows the pull in the strap while it is tensioned'); A('gauge_grid', union([box(.12, .7, 9, (5.05, y, 99)) for y in np.arange(-3, 3.1, 1.2)]+[box(.12, 6.7, .8, (5.05, 0, 99+z)) for z in (-4.5, 4.5)]), 'copper_tape', n='Strain gauge grid')
    A('gauge_strip', box(1.6, 14, 7, (5.65, 0, 135.4-3)), 'g10', n='Solder strip'); A('gauge_dot', ball(1.1, 8).scale((.8, 1, 1)), 'solder', [at(5.3, y, 105.2) for y in (-2, 2)]+[at(6.7, y, 132.4) for y in (-4, 0, 4)], 'Solder dot')
    A('gauge_lead', cable([(5.6, 2, 105), (7.4, 4, 111), (8.4, 6, 118), (8.2, 5.5, 126), (6.9, 4, 132)], .55, 30, 6), 'pvc_red', n='Gauge lead, red'); A('gauge_lead_b', cable([(5.6, -2, 105), (7.4, -4, 111), (8.4, -5, 118), (8.2, -4.6, 126), (6.9, -4, 132)], .55, 30, 6), 'pvc_black', n='Gauge lead, black')
    # ---------------- foil collar where the strap leaves the superinsulation
    col = (rrect(8.3, 18.6, 3)-rrect(8.0, 18.3, 2.7)).extrude(42)
    def crumple(v):
        u = np.clip(v[:, 2]/42, 0, 1); a = np.arctan2(v[:, 1], v[:, 0]*2); f = 1+.30*np.clip(u-.45, 0, 1)**1.3*2+.05*np.sin(9*a+u*7)*u+.035*np.sin(17*a-11*u); return np.c_[v[:, 0]*f, v[:, 1]*(1+(f-1)*.45), v[:, 2]+1.8*u*np.sin(7*a)]
    A('foil_collar', warp(col, crumple, 3.).translate((0, 0, 172)), 'foil', n='Foil collar', w='closes the slot in the superinsulation round the strap'); A('collar_tape', (rrect(9.2, 19.6, 3.4)-rrect(8.65, 18.95, 3)).extrude(9), 'copper_tape', at(0, 0, 171.5), 'Tape round the collar'); A('collar_tape_k', (rrect(7.8, 18.0, 3)-rrect(5.0, 15.6, 1.2)).extrude(5), 'kapton', at(0, 0, 171), 'Polyimide tape packing')
    # ---------------- cold clevis on the lip of the helium vessel end plate
    ck = plate([(-27, -17.6), (27, -17.6), (23, 4), (13, 17.5), (-13, 17.5), (-23, 4)], 12, [(0, 0, 12), (17.5, -6, 3.6), (-17.5, -6, 3.6)], 0, 3); ck = ck-cyl(15.2, 9.2, 13)-(plate([(-23.5, -14.5), (23.5, -14.5), (20.5, 2), (11.5, 14.5), (-11.5, 14.5), (-20.5, 2)], 5, z0=9.6, r=2)-cyl(15.8+1.6, 5, 20))
    ck1 = ck.transform(np.array([[0, 1, 0, 0], [0, 0, 1, 15.9], [1, 0, 0, 0]], float)); he = bore_cyl(918.25); ck1 = ck1-he; ck2 = put(ck, np.array([[0, 1, 0, 0], [0, 0, -1, -15.9], [1, 0, 0, 0], [0, 0, 0, 1.]]))-he
    A('clevis_cheek_a', ck1, 'steel_turned', n='Cold clevis cheek', w='pocketed and drilled: less metal to cool, same strength'); A('clevis_cheek_b', ck2, 'steel_turned', n='Cold clevis cheek', w='pocketed and drilled: less metal to cool, same strength')
    A('clevis_bridge', box(20, 31.4, 5, (-3, 0, -23.2))-union([put(cyl(3.2, -9, 9, n=16), at(-3, y, -23.2)) for y in (-8, 0, 8)]), 'steel_turned', n='Clevis bridge', w='ties the two cheeks behind the strap')
    def foot(sg):
        y0, y1 = sg*17., sg*28.6; p = [(y0, -28), (y1, -28)]+[(y1, z) for z in np.linspace(-24, 24, 9)]+[(y1, 28), (y0, 28)]; return weld([(xs(918, y, z)+1.6, y, z) for y, z in p], 7)
    A('clevis_weld_a', foot(1), 'weld', n='Clevis weld'); A('clevis_weld_b', foot(-1), 'weld', n='Clevis weld', w='fillet to the thick lip of the end plate')
    A('pin_bush', cyl(11.95, 0, 11.6, 10.08, n=32), 'bronze', [at(0, 16, 0)@at(rx=-90), at(0, -27.6, 0)@at(rx=-90)], 'Pin bush')
    pin = rev([(0, -32.5), (9, -32.5), (10, -31.5), (10, 27.95), (12.6, 27.95), (12.6, 31), (11.8, 31.8), (4, 31.8), (3, 30.5), (0, 30.5)], 36)-put(cyl(1.7, -15, 15, n=10), at(0, 0, -30, 0, 90)); A('cold_pin', pin, 'steel_ground', at(rx=-90), 'Cold pin', 'Inconel 718, 20 mm, carries one strap')
    A('cold_pin_washer', cyl(13, 0, .9, 10.3, n=30), 'nickel', at(0, -28.6, 0)@at(rx=-90), 'Pin washer'); A('split_pin', union([cyl(1.5, -11.5, 13, n=8), helix(2.6, 0.01, .8, 1.2, 14, 6).rotate((90, 0, 0)).translate((0, 0, 14.5)), pipe([(0, 0, -11), (0, 1.2, -13), (0, 6, -14)], 1.1, n=6)]), 'steel_rolled', at(0, -30, 0)@at(ry=90), 'Split pin', 'locks the cold pin')
    # ---------------- warm fork, rod
    fk = (box(28, 46, 44.5, (0, 0, 258.7), 0) ^ cyl(27.2, 200, 300))-box(60, 31.4, 40, (0, 0, 246.2))-alongy(cyl(10.1, -40, 40)).translate((0, 0, W1))-cyl(10.05, 262, 290)-union([alongx(cyl(3, -30, 30, n=16)).translate((0, y, z)) for y in (-19.4, 19.4) for z in (267,)])-union([box(5, 60, 8, (x, 0, 274), 0) for x in (-14, 14)])
    A('warm_fork', fk, 'steel_turned', n='Warm fork', w='Inconel 718; carries the strap to the rod, room temperature'); A('warm_pin', rev([(0, -25.8), (9.2, -25.8), (10, -25), (10, -24.6), (9.2, -24.6), (9.2, -23.4), (10, -23.4), (10, 23.4), (9.2, 23.4), (9.2, 24.6), (10, 24.6), (10, 25), (9.2, 25.8), (0, 25.8)], 32), 'steel_ground', at(0, 0, W1)@at(rx=-90), 'Warm pin')
    A('circlip', (cyl(12.0, 0, 1.05, 9.25, n=32)-box(6, 8, 4, (0, 11, 0))+union([cyl(1.7, 0, 1.05, .7, n=10).translate((x, 11.0, 0)) for x in (-4.3, 4.3)])), 'steel_rolled', [at(0, 23.45, W1)@at(rx=-90), at(0, -24.5, W1)@at(rx=-90)], 'Circlip', 'keeps the warm pin in')
    rod = union([cyl(9.95, 266.6, 299, n=32), stud(19.9, 299, 443, 1.75), cone(8.6, 7, 442.9, 444.5, 24), cyl(13, 287.2, 299.5, n=36)])-box(10, 40, 8.6, (15.1, 0, 292.5))-box(10, 40, 8.6, (-15.1, 0, 292.5))
    A('tension_rod', rod, 'steel_turned', n='Tension rod M20', w='Inconel 718; sets the pull of the strap'); A('fork_jam_nut', nut(20, 6), 'bolt', at(0, 0, 281.1), 'Jam nut on the fork')
    A('anti_turn_plate', cyl(27.6, 290.2, 294.4)-box(20.4, 26.6, 9, (0, 0, 292))-union([cyl(5.2, 280, 300, n=20).translate(pol(22.6, b)) for b in (90, -90)]+[cyl(1.75, 280, 300, n=12).translate(pol(23.4, b)) for b in (35, 145, 215, 325)]), 'steel_rolled', n='Anti-turn plate', w='sits on the spanner flats, so the strap is not twisted when the nut is turned')
    A('anti_turn_post', cyl(2.9, 294.4, SEAT, n=14)+cyl(4.2, 294.4, 298, n=6)+cyl(1.6, 287.6, 294.5, n=10), 'steel_turned', [np.diag([1., 1, 1, 1])@at(*pol(23.4, b)) for b in (35, 145, 215, 325)], 'Post of the anti-turn plate'); A('anti_turn_nut', nut(3.4, 2.4), 'bolt', [at(*pol(23.4, b, 287.7)) for b in (35, 145, 215, 325)], 'Nut of the post')
    A('bellows', bellows(11.6, 18, 303, SEAT-3, 9, .45), 'steel_rolled', n='Bellows round the rod', w='lets the rod be tightened while the vessel stays under vacuum'); A('bellows_cuff', cyl(18.2, 299.6, 303.4, 10.05, n=40), 'steel_turned', n='Lower bellows cuff'); A('bellows_cuff_top', cyl(18.6, SEAT-3.4, SEAT, 11.4, n=40), 'steel_turned', n='Upper bellows cuff')
    # ---------------- what sits on the shoulder of the port, in the order it is put on
    z = SEAT; A('seat_plate', cyl(32.1, z, z+9, 11, n=64), 'steel_turned', n='Seat plate', w='carries the pull to the shoulder of the port'); z += 9
    A('load_cell', rev([(11, z), (25, z), (26, z+1), (26, z+3), (24.6, z+3.4), (24.6, z+7.6), (26, z+8), (26, z+10), (25, z+11), (11, z+11)], 48), 'steel_ground', n='Load cell washer', w='reads the pull of this strap'); A('load_cell_gland', cyl(2.6, 24.4, 29.5, n=12), 'brass', at(0, 0, z+5.5, 0, 90, 88), 'Load cell gland')
    A('load_cell_band', cyl(25.5, z+3.7, z+7.3, 24.62, n=48), 'paint_blue', n='Band of the load cell', w='number and range of the cell')
    ca = math.radians(88); c, s_ = math.cos(ca), math.sin(ca); A('load_cell_cable', cable([(28.6*c, 28.6*s_, z+5.5), (29.6*c, 29.6*s_, z+9), (28.4*c, 28.4*s_, z+22), (28.0*c, 28.0*s_, z+44), (24.5*c, 24.5*s_, 420), (21.6*c, 21.6*s_, 433), (19.5*c, 19.5*s_, 448.8)], 1.35, 50, 8), 'pvc_blue', n='Load cell cable'); z += 11
    A('hard_washer', cyl(23.6, z, z+3, 10.4, n=40), 'steel_ground', n='Hard washer'); z += 3
    ds = rev([(10.5, 1.15), (22.2, 0), (22.2, 2.0), (10.5, 3.15)], 44); A('disc_spring', ds, 'nickel', [at(0, 0, z+k*3.3) if k % 2 == 0 else at(0, 0, z+k*3.3+3.15, 180) for k in range(8)], 'Disc spring', 'eight in series: hold the pull when the magnet shrinks on cooling'); z += 8*3.3
    A('shim_washer', cyl(19.6, 0, .75, 10.3, n=36), 'brass', [at(0, 0, z+.8*k) for k in range(3)], 'Shim washer'); z += 2.4
    A('spherical_seat', rev([(10.6, z), (19, z), (19, z+6.6), (17.2, z+6.6), (14.5, z+4.7), (10.6, z+3.2)], 40), 'steel_ground', n='Spherical washer, cup'); A('spherical_ball', rev([(10.4, z+3.4), (14.3, z+4.9), (17, z+6.8), (18.2, z+8), (18.2, z+10.6), (10.4, z+10.6)], 40), 'steel_ground', n='Spherical washer, ball', w='lets the rod find its own line'); z += 10.6
    tn = -15; A('tension_nut', nut(20, 13.6), 'bolt', at(0, 0, z, rz=tn), 'Tension nut M20'); z += 13.6
    A('tab_washer', cyl(17, z, z+1.2, 10.3, n=36)+box(9, 1.2, 8, (0, 17.0, z-2.8)).rotate((0, 0, 165)), 'steel_rolled', n='Tab washer'); z += 1.2; A('lock_nut', nut(20, 9), 'bolt_black', at(0, 0, z, rz=tn), 'Lock nut M20', 'stops the tension nut from working loose')
    A('witness_mark', box(.5, 3, 12, (16.28, 0, z-8.4))+box(.5, 3, 8.4, (16.28, 0, z+4.4))+box(.5, 3, 4, (17.4, 0, z-.9))+box(1.6, 3, .4, (16.8, 0, z-2.4))+box(1.6, 3, .4, (16.8, 0, z+.5)), 'paint_yellow', at(rz=-45), 'Paint mark on the nuts', 'shows at a glance if a nut has turned'); zr = z
    # ---------------- port: tube, flange, weld, cap
    big = bore_cyl(993.4); inner = bore_cyl(966.)
    tube = (cyl(37.8, 216.6, 411.2)-cyl(28.3, 200, SEAT)-cyl(32.35, SEAT, 500))-inner
    fl = (cyl(48, 411.2, 422.5)-big)+cyl(37.8, 411.2, 422.5); fl = fl-cyl(32.35, 300, 500)-(cyl(36.6, 420.7, 430)-cyl(33.6, 420, 431)); BR = 42.6
    ba = [b for b in range(-120, 121, 24) if math.hypot(R0+BR*math.cos(math.radians(b)), CB*422+SB*BR*math.sin(math.radians(b))) > 993+7]; bp = [pol(BR, b, 0) for b in ba]
    fl = fl-union([cyl(2.6, 409, 430, n=14).translate(p) for p in bp])
    cap = rev([(0, 455), (0, 449), (24.4, 449), (24.4, 422.6), (48, 422.6), (48, 429.5), (47, 430.5), (31, 430.5), (29, 432.5), (29, 453), (27, 455)], 72); cap = (cap-(big-cyl(37.7, 300, 500)))-cyl(4.05, 400, 500, n=20)-union([cyl(2.8, 420, 440, n=14).translate(p) for p in bp])-cyl(4.2, 440, 460, n=16).translate((19.2*c, 19.2*s_, 0))
    ph = np.radians(np.arange(0, 360, 3.)); px, py = 38.6*np.cos(ph), 38.6*np.sin(ph); pz = (np.sqrt(np.maximum(993.6**2-(R0+px)**2, 0))-SB*py)/CB; wd = weld(np.c_[px, py, np.clip(pz, 217.5, 408.)], 7.5, True)
    oring = rev([(35.1+1.4*math.cos(b), 421.65+.9*math.sin(b)) for b in np.linspace(0, 2*math.pi, 13)[:-1]], 72); H = halfspace(); P7 = P8[1:]
    pl = lambda s: s ^ put(box(.25, 200, 900), np.array([[NS[0], -NS[1], 0, 0], [NS[1], NS[0], 0, 0], [0, 0, 1, 350], [0, 0, 0, 1.]])@at(OFF+.13, 0, 0))
    for id_, s, m, n, w in (('port_tube', tube, 'steel_turned', 'Strap port tube', '304L, welded into the vacuum shell; the shoulder inside takes the pull'), ('port_flange', fl, 'steel_turned', 'Port flange', 'cut to the shell on the lower side'), ('port_weld', wd, 'weld', 'Port weld', 'vacuum tight, all round'), ('port_cap', cap, 'alu_milled', 'Port cap', 'air pressure holds it on, the screws only press the O-ring'), ('port_oring', oring, 'rubber', 'O-ring of the cap', 'keeps the air out')):
        A(id_, s, m, n=n, w=w, P=P7); A(id_+'_open', s-H, m, n=n+' (shown in section)', w=w, P=P8[:1])
        if m not in ('weld', 'rubber'): A(id_+'_cutface', pl(s), 'steel_ground', n=n+', cut face', P=P8[:1])
    keep = [p for p in bp if p[0]*NS[0]+p[1]*NS[1] < OFF-2]
    for id_, s, m, zz, n, w in (('cap_bolt', bolt(5, 17), 'bolt', 431.5, 'M5 screw of the cap', 'presses the O-ring'), ('cap_washer', washer(5, .9, 5.1), 'nickel', 430.55, 'Washer M5', '')): S.add(id_, s, m, [P@at(p[0], p[1], zz) for P in P7 for p in bp]+[P8[0]@at(p[0], p[1], zz) for p in keep], n, w)
    A('port_tag', box(17, 6.6, .7, (0, 0, .35), 1), 'alu_sheet', [frame(pol(33.6, b_, 430.5), (0, 0, 1), pol(1, b_+90)) for b_ in (60,)], 'Number tag of the strap', 'which rod belongs to which reading'); A('port_tag_pin', rivet(1.6), 'brass', [frame(pol(33.6, 60, 431.2), (0, 0, 1), pol(1, 150))@at(x) for x in (-6.8, 6.8)], 'Drive pin of the tag')
    # handle, transport screw with red tag, plug of the load cell, seal wire
    A('cap_handle', pipe([(15.6, 15.6, 455.1), (15.6, 15.6, 486), (-15.6, -15.6, 486), (-15.6, -15.6, 455.1)], 3.1, bend=8, n=14)+union([cyl(5.2, 455.1, 458.4, n=20).translate((x, x, 0)) for x in (15.6, -15.6)]), 'bolt_black', n='Cap handle', w='to pull the cap off its O-ring')
    A('transport_screw', bolt(8, 26.5)+cyl(5.4, 0, 1, n=20), 'zinc', at(0, 0, 472), 'Transport screw M8', 'run in against the rod end on the road so that no strap goes slack; backed off before cooling'); A('transport_nut', nut(8, 6), 'zinc', at(0, 0, 457.4), 'Nut of the transport screw'); A('transport_oring', rev([(5.4+1.2*math.cos(b), 456.2+1.15*math.sin(b)) for b in np.linspace(0, 2*math.pi, 11)[:-1]], 24), 'rubber', n='O-ring of the transport screw')
    u = np.array([-.906, .423, 0]); Mt = frame(u*17+np.array([0, 0, 469.5]), (.12*u[0], .12*u[1], .99), u); tag = plate([(-3, -10), (0, -13), (34, -13), (34, 13), (0, 13), (-3, 10)], .8, [(2, 0, 2.2)], r=2); A('red_tag', tag, 'pvc_red', Mt, 'Red tag', 'remove before cooling', P=P8[:2]); A('white_tag', tag, 'plastic_white', Mt, 'Transport tag', 'remove before cooling', P=P8[2:]); A('red_tag_print', union([box(3.2, 19, .16, (x, 0, .88)) for x in (10, 16)]+[box(1.6, 15, .16, (x, 0, .88)) for x in (22, 26, 30)]), 'plastic_black', Mt, 'Print on the tag')
    A('red_tag_wire', pipe([tuple(u*5.0+np.array([0, 0, 467.5])), tuple(u*9+np.array([0, 0, 470.5])), tuple(u*17+np.array([0, 0, 471.5])), tuple(u*20.6+np.array([0, 0, 469.5])), tuple(u*17+np.array([0, 0, 466.5])), tuple(u*9+np.array([0, 0, 466.]))], .6, n=6)+helix(4.7, 0.01, .97, .7, 24, 6, 467), 'steel_rolled', n='Wire of the tag')
    cx = (19.2*c, 19.2*s_, 0); A('cell_plug', union([cyl(6.6, 455.1, 458, n=6), cyl(4.1, 446.5, 456, n=16), cyl(5.2, 457.9, 464, n=20)]+[cyl(5.5, z_, z_+1.1, n=20) for z_ in (459, 461, 463)]), 'nickel', at(*cx), 'Vacuum plug of the load cell'); A('cell_plug_cap', cyl(6.1, 464.1, 470, n=16)+cyl(5.4, 470, 471.2, n=16), 'plastic_black', at(*cx), 'Cap on the plug', 'the reader is plugged in only for tensioning')
    i0 = [k for k, b in enumerate(ba) if b in (48, 72)]; b1, b2 = [np.array([*bp[k][:2], 434.2]) for k in i0]; mid = np.array(pol(51, 60, 436.)); 
    A('seal_wire', cable([b2*[.93, .93, 1], b2*[1.13, 1.13, 1], (b2+mid)/2+[0, 0, 2], mid, (b1+mid)/2+[0, 0, 1], b1*[1.13, 1.13, 1], b1*[.93, .93, 1]], .5, 50, 6), 'steel_rolled', n='Seal wire', w='runs through two drilled screw heads'); A('lead_seal', chamfer_cyl(4.6, -1.6, 1.6, .5), 'solder', frame(mid+np.array(pol(3.0, 60)), pol(1, 60, .5)), 'Lead seal', 'broken seal = somebody touched the strap')
    for i in range(1, 6): S.fit('thimble', 'strap_band_%d' % i)
    for a_, b_ in (('braid_a', 'braid_ferrule_a'), ('braid_b', 'braid_ferrule_b'), ('braid_a', 'shield_lug_a'), ('braid_b', 'shield_lug_b'), ('tension_rod', 'warm_fork'), ('tension_rod', 'fork_jam_nut'), ('bellows', 'bellows_cuff'), ('bellows', 'bellows_cuff_top'), ('load_cell_cable', 'cell_plug'), ('load_cell_cable', 'load_cell_gland'), ('tie_socket', 'tie_eye'), ('tie_pin', 'tie_socket'), ('tie_pin', 'tie_rod'), ('tie_rod', 'tie_socket')): S.fit(a_, b_)
    ties(S); return S
def ties(S):
    a = np.array([895.4, 290.9, 782.]); b = np.array([866.6, 432.4, 749.]); d = b-a; Lt = np.linalg.norm(d); er = np.array([a[0], a[1], 0])/math.hypot(a[0], a[1]); T8 = [MX, np.eye(4), MX@MY, MY, MZ@MX, MZ, MZ@MX@MY, MZ@MY]
    A = lambda id_, s, m, T=np.eye(4), n='', w='': S.add(id_, s, m, [p@t for p in T8 for t in (T if isinstance(T, list) else [T])], n, w)
    M = frame(a, d, er); M2 = frame(b, -d, np.array([b[0], b[1], 0])/math.hypot(b[0], b[1])); E = [M, M2]
    A('tie_rod', cyl(4.4, 24, Lt-24, n=20), 'sglass', M, 'Shield tie', 'S-glass, 50 K shield to the vacuum shell'); A('tie_socket', rev([(4.5, 24.5), (7.2, 24.5), (7.2, 42), (6.2, 43.5), (4.5, 43.5)], 24)+cyl(7.2, 17.5, 24.4, n=6)+cyl(3, 7, 18, n=12), 'steel_turned', E, 'Tie end socket', 'glued on the glass, screwed into the eye'); A('tie_pin', cyl(1.2, -8, 8, n=8), 'steel_ground', [e@at(0, 0, 34)@at(ry=90) for e in E], 'Cross pin'); A('tie_jam_nut', nut(6, 3), 'bolt', [e@at(0, 0, 13.6) for e in E], 'Jam nut M6')
    # eyes: pin along the bore axis direction, square to the tie as far as the ball lets it
    def eye(p, dd, r): z = np.array([0, 0, 1.]); y = dd-z*(dd@z); return frame(p, z, y)
    e1, e2 = eye(a, d, 0), eye(b, -d, 0); eb = [e1, e2]; sph = ball(5.9, 28); hole = cyl(3.1, -9, 9, n=16)
    A('tie_ball', (sph ^ box(20, 20, 8.4))-hole, 'steel_ground', eb, 'Ball of the rod end', 'lets the shield shrink without bending the tie')
    ez = (ring(4.6, 7.6, -3.1, 3.1, 28)-ball(6.0, 28)); st = [np.linalg.inv(e)@m_ for e, m_ in zip(eb, E)]; ey = ez+put(cyl(4.3, 6.6, 13.5, 3.05, n=14), st[0]); A('tie_eye', ey, 'brass', eb, 'Rod end eye')
    # lugs: on the shield (r 933) and in the vacuum shell (r 977)
    for nm, p, r0, r1, mat, sg in (('shield', a, 933.15, 950.2, 'alu_milled', 1), ('vessel', b, 976.9, 961., 'steel_turned', -1)):
        ang = math.degrees(math.atan2(p[1], p[0])); rp = math.hypot(p[0], p[1]); N = frame(pol(rp, ang, p[2]), (0, 0, 1), pol(1, ang)); lo, hi = sorted((r0-rp, r1-rp)); ch = union([box(hi-lo, 20, 5, ((hi+lo)/2, 0, z), 0) for z in (-7.4, 7.4)])
        fo = r0-rp; ch = ch+box(3, 50, 27, (fo+sg*1.5, 0, 0))-box(14, 26, 9.7, (fo, 0, 0))-cyl(3.15, -30, 30, n=16)
        w_ = Manifold.cylinder(2000, 933.1, 933.1, 720).translate((0, 0, -1)) if sg > 0 else None; q = put(ch, N); q = q-w_ if w_ is not None else q ^ Manifold.cylinder(2000, 976.95, 976.95, 720)
        if sg > 0:
            RV = [N@at(fo+3, y, z)@at(ry=90) for y in (-19, 19) for z in (-9.2, 9.2)]; q = q-union([put(cyl(2.1, -9, 9, n=12), t) for t in RV]); A('tie_lug_rivet', rivet(4), 'alu_milled', RV, 'Blind rivet 4 mm', 'holds the lug on the 50 K shield')
        A('tie_lug_'+nm, q, mat, n='Shield tie lug, '+nm+' end', w='fork for the pin of the tie')
        if sg < 0: A('tie_lug_weld', weld([tuple((N@np.array([fo-1.0-.0, y, z, 1]))[:3]) for y, z in ((-25, -14), (25, -14))], 5)+weld([tuple((N@np.array([fo-1.0, y, z, 1]))[:3]) for y, z in ((-25, 14), (25, 14))], 5), 'weld', n='Lug weld')
        A('tie_bolt_'+nm, bolt(6, 27), 'bolt', N@at(0, 0, 11.3), 'M6 pin bolt, tie'); A('tie_washer_'+nm, washer(6, 1.2), 'nickel', [N@at(0, 0, 10.0), N@at(0, 0, -11.3)], 'Washer M6'); A('tie_nut_'+nm, nut(6, 4.6), 'bolt', N@at(0, 0, -15.9), 'Nut M6')
