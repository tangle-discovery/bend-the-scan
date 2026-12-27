"""24 passive shim trays in the gradient coil's slots, r 388.5. Tray frame: x tangential, y along the bore, z outwards (lid side), origin in the tray centre."""
from kit import *
R0, HALF, N = L.GRAD['shim_r'], L.SHIM['half'], L.SHIM['pockets']; W, H = 57.2, 21.2; PITCH = 75.; PW, PL = 51., 61.; FL = -H/2+2.4; LID0 = H/2-2.2      # pocket 51 x 61 for the 50 x 60 leaf of the computed model
OPEN, PULL = 165, 200.                                                                                      # the tray that is drawn pulled out
def F(r, a, z=0.): e = np.array(pol(1, a)); return frame(np.array(pol(r, a, z)), e, (-e[1], e[0], 0))
def seg7(d):
    """number, flat strokes 0.35 high, 5 x 9"""
    w, h, t = 5., 9., 1.1; S = {'a': (0, h/2, w, t), 'g': (0, 0, w, t), 'd': (0, -h/2, w, t), 'f': (-w/2, h/4, t, h/2+t), 'b': (w/2, h/4, t, h/2+t), 'e': (-w/2, -h/4, t, h/2+t), 'c': (w/2, -h/4, t, h/2+t)}
    return union([box(S[k][2], S[k][3], .5, (S[k][0], S[k][1], .1)) for k in ['abcdef', 'bc', 'abged', 'abgcd', 'fgbc', 'afgcd', 'afgedc', 'abc', 'abcdefg', 'abcdfg'][d]])
def build():
    S = Sub('shims', 'grad'); rng = np.random.default_rng(7)
    A = [L.SHIM['a0']+L.SHIM['step']*i for i in range(L.SHIM['n'])]; dz = {a: (PULL if a == OPEN else 0.) for a in A}; NC = {165, 180}          # NC: drawn whole inside the cut
    ys = [(i-(N-1)/2)*PITCH for i in range(N)]
    # ---- tray: pockets, dovetail for the lid, ribs outside, weight-saving pockets at both ends
    b = box(W, 2*HALF, H, r=0)
    b = b-union([box(PW, PL, H, (0, y, FL+H/2)) for y in ys])-box(PW+2.2, 2*HALF-24, 3, (0, 12.1, H/2-1))-union([box(PW+4.2, 2*HALF-24, 1.1, (0, 12.1, H/2-1.75))])
    b = b-union([box(1.4, PL-14, H-7, (s*(W/2), y, -1)) for y in ys for s in (-1, 1)])                       # shallow panels: ribs stand between them
    b = b-union([box(PW-6, PL-4, 2.2, (0, y, -H/2)) for y in ys])                                              # underside: ribs between shallow panels
    b = b-union([box(23, 24, H, (x, s*(HALF-y0), FL+H/2), r=2.5) for s in (-1, 1) for y0 in (45, 74, 103) for x in (-13.2, 13.2)])
    b = b-put(cyl(4.1, -1, 40, n=20), at(0, HALF-30, 0, rx=-90))-put(cyl(8.6, 0, 8, n=24), at(0, HALF-5, 0, rx=-90))-union([put(cyl(1.6, -14, 1, n=12), at(x, HALF, -3, rx=-90)) for x in (-23, -14.4, 14.4, 23)])
    b = b-box(12, 5, 9, (0, -HALF+2, 0))
    S.add('shim_tray', b, 'sglass', [F(R0, a, dz[a]) for a in A if a not in NC], 'Shim tray', 'carries iron leaves in 15 pockets; glass-filled PA66, no eddy currents')
    S.add('shim_tray_shown', b, 'sglass', [F(R0, a, dz[a]) for a in sorted(NC)], 'Shim tray drawn whole in the cut', 'one of the 24; the one pulled out is for the picture only: a tray may be pulled only with the magnet ramped down', cut='none')
    # ---- lid in two halves, each slides in the dovetail
    LL = HALF-19; lid = box(PW+1.6, LL, 1.9, (0, 0, H/2-.95))-box(PW+2, LL+2, 1.0, (0, 0, H/2-.3)) + box(PW+1.4, LL, 1.0, (0, 0, H/2-.75)); lid = lid+box(PW+3.6, LL, .8, (0, 0, H/2-1.75))
    lid = lid-union([box(9, 1.6, 6, (x, s*(LL/2-9), H/2)) for x in (-10, 0, 10) for s in (-1, 1)])-union([box(4, 26, 6, (0, y, H/2)) for y in np.arange(-262, 270, PITCH)])
    lid_at = lambda a, s, slide=0.: F(R0, a, dz[a])@at(0, 12.1+s*(LL/2+.4)+slide, 0)
    S.add('shim_lid', lid, 'plastic_white', [lid_at(a, s) for a in A if a not in NC for s in (-1, 1)], 'Shim tray lid, half length', 'slides in the dovetail and holds the packs down against the pull of the field')
    S.add('shim_lid_open', lid, 'plastic_white', [lid_at(165, -1), lid_at(180, -1)], 'Lid, outer half slid off', 'half open to show the iron, for the picture only', cut='none')
    # ---- iron: packs. Real leaves are 0.102 mm; one drawn plate stands for a glued pack of 8
    t, gap = .82, .30; th = 15.0; pl = box(50, 60, t, r=1.5)-cyl(1.6, -2, 2, n=12).translate((21, 26, 0)); cnt = {}
    for a in A:
        for i in range(N): x = ys[i]/ys[-1]; cnt[a, i] = int(np.clip(round((8.5 if a in NC else 6)+4.5*math.cos(2*math.radians(a)+3*x)+3*x*x*math.sin(math.radians(a))+rng.normal(0, 1.6)), 2, 13))
    SZ = [(50, 60), (46.5, 55), (43, 50)]; PT = {0: [], 1: [], 2: []}; OUT = lambda a, i: a == 165 and i in (7, 8, 9, 11, 12, 14)      # OUT: pocket shown without frame and spring
    for a in sorted(NC):
        for i in range(N):
            n = cnt[a, i]; big = int(math.ceil(n*.5)); mid = int(math.ceil(n*.78))
            for k in range(n): q = 0 if k < big else 1 if k < mid else 2; PT[q].append(F(R0, a, dz[a])@at(rng.uniform(-.4, .4), ys[i]+rng.uniform(-.4, .4), FL+t/2+.02+k*(t+.22), rz=rng.uniform(-.3, .3)*(1 if q == 0 else 5)))
    for q, (u, v) in enumerate(SZ): S.add('shim_plate_%d' % v, box(u, v, t, r=1.5)-cyl(1.6, -2, 2, n=12).translate((u/2-4, v/2-4, 0)), 'iron_shim', PT[q], 'Shim pack of 8 leaves, %g x %g' % (u, v), 'non-oriented 3 % silicon steel, leaf 0.102 mm; one drawn plate = 8 leaves (assumed) so that the steps can be seen', cut='none')
    def stack(n): return union([box(50 if k % 2 == 0 else 49, 60 if k % 2 == 0 else 59, .84, (0, 0, FL+.44+k*.82)) for k in range(n)])
    for n in (3, 5, 7, 9, 11):
        T = [F(R0, a, dz[a])@at(rng.uniform(-.3, .3), ys[i]+rng.uniform(-.3, .3), 0) for a in A if a not in NC for i in range(N) if min((3, 5, 7, 9, 11), key=lambda q: abs(q-cnt[a, i])) == n]
        if T: S.add('shim_stack_%d' % n, stack(n), 'iron_shim', T, 'Iron stack, %d packs' % n, 'iron magnetised by the main field evens it out; other stack height in every pocket')
        h0 = FL+.44+n*.82+.1
        if T: S.add('shim_filler_%d' % n, box(49.6, 59.6, LID0-h0-.15, (0, 0, (LID0+h0)/2))-union([cyl(6, h0-1, LID0+1, n=16).translate((x, y, 0)) for x in (-14, 14) for y in (-18, 0, 18)]), 'foam', T, 'Filler over %d packs' % n, 'takes up the rest of the pocket so that nothing rattles')
    # frame-shaped fillers in the open trays: the iron stays in view
    frm = box(50, 60, 1.6, r=1.5)-box(36, 46, 4, r=4)
    S.add('shim_hold_frame', frm, 'plastic_white', [F(R0, a, dz[a])@at(0, ys[i], LID0-.95) for a in sorted(NC) for i in range(N) if not OUT(a, i) and cnt[a, i] <= 13], 'Hold-down frame', 'presses the pack from above', cut='none')
    S.add('shim_spring', union([box(4, 30, .5, (x, 0, 0)) + box(4, 6, 1.2, (x, 0, .4)) for x in (-9, 9)]+[box(22, 5, .5, (0, s*13, 0)) for s in (-1, 1)]), 'bronze', [F(R0, a, dz[a])@at(0, ys[i], FL+cnt[a, i]*(t+.22)+.6) for a in sorted(NC) for i in range(N) if not OUT(a, i) and cnt[a, i] < 11], 'Leaf spring', 'keeps the pack tight when the tray warms up', cut='none')
    # ---- end hardware at the patient end
    ax = lambda a, x=0., z=0., out=0.: F(R0, a, dz[a]+HALF+out)@at(x, 0, z, rx=-90)
    G = [('', [a for a in A if a not in NC], 'grad'), ('_shown', sorted(NC), 'none')]
    hd = lambda id_, s, m, x, z, out, nm, why: S.add(id_, s, m, [ax(a, q, z, out) for a in A for q in x], nm, why, cut='none')
    hd('shim_screw', bolt(8, 24, 'socket'), 'brass', (0,), 0, -3.6, 'M8 end screw', 'locks the tray in the slot; brass, not magnetic')
    hd('shim_washer', washer(8, 1.4, 8.3), 'brass', (0,), 0, -5, 'Washer 8', 'spreads the load on the plastic')
    grip = pipe([(-18.7, 0, 0), (-18.7, 0, 15), (18.7, 0, 15), (18.7, 0, 0)], 2.4, bend=6, n=10)+union([box(14, 8, 2.6, (s*18.7, 0, 1.3), r=2)-union([cyl(1.7, -1, 5, n=12).translate((s*18.7+q, 0, 0)) for q in (-4.3, 4.3)]) for s in (-1, 1)])
    hd('shim_handle', grip, 'plastic_black', (0,), -3, 0, 'Pull handle', 'the tray is drawn out by hand at zero field')
    hd('shim_handle_screw', bolt(3, 10, 'button'), 'brass', (-23, -14.4, 14.4, 23), -3, 2.6, 'M3 handle screw', '')
    # number label on the end face, above the handle, one plate and digits
    hd('shim_label', plate([(-17, -2.7), (17, -2.7), (17, 2.7), (-17, 2.7)], .5, [(-15, 0, .8), (15, 0, .8)], r=1), 'label', (0,), 5.3, .02, 'Tray number label', 'every tray goes back into its own slot')
    D = {}
    for i, a in enumerate(A):
        for x, c in zip((-2.1, 2.1), '%02d' % (i+1)): D.setdefault(int(c), []).append(ax(a, x, 5.3, .55)@np.diag([.46, .46, 1, 1]))
    for d in sorted(D): S.add('shim_digit_%d' % d, seg7(d), 'plastic_black', D[d], 'Digit %d' % d, 'tray number', cut='none')
    # service end: rubber stop and dowel; along the tray: slide pads
    S.add('shim_end_stop', box(11.6, 6, 8.6, (0, -HALF+1.6, 0))-put(cyl(1.6, -5, 9, n=12), at(0, -HALF, 0, rx=90)), 'rubber', [F(R0, a, dz[a]) for a in A], 'End stop', 'the tray stops soft at the service end', cut='none')
    S.fit('shim_tray', 'shim_end_stop'); S.fit('shim_tray_shown', 'shim_end_stop')
    return S
