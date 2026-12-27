"""A closed superconducting loop against slow outside fields (a passing lift): what one maker's magnet does, what ours does without a loop, what a loop would do. -> lift_loop.json. Seconds.
A PROPOSAL. Nothing here is in the machine or in the drawings. Teaching design, not a medical device.
Circuits: 1 = our magnet, closed on itself, flux kept. 2 = the loop, rings in mirror pairs all in series, flux kept. Unknown currents from [[L1, M], [M, L2]] [I1, I2] = -[F1, F2]."""
import json, os, sys, itertools; import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/..'); from em import *; from params import *
f4 = lambda v: float(f'{float(v):.4g}'); B410 = 410e-9; HZ = GAMMA*1e-9; LT = json.load(open(H+'/lift_tram.json'))
CL = [c for _, c in coil_list()]; N_ = [pack_nodes(c) for c in CL]; a, zz, w = (np.concatenate([n[i] for n in N_]) for i in range(3)); w = w/I_OP
L1 = json.load(open(H+'/../magnet/magnet.json'))['L_H']; b1 = field(CL, np.array([1e-6]), np.array([0.]))[1][0]/I_OP; F1 = (w*np.pi*a*a).sum()
GMR = .2235*(WIRE_Z+WIRE_R)                                      # our own magnet wire, bare metal
class Loop:
    """pairs: (r centre, z centre, layers, dr, turns per layer, dz) for the ring at +z; its mirror twin is added. Every turn is a filament with the wire's own GMR."""
    def __init__(s, pairs, dz_all=0., spread=0., grow=0.):
        r, z = [], []
        for rc, zc, nl, dr, nt, dz in pairs:
            for i in range(nl):
                for j in range(nt):
                    for q in (1, -1): r.append(rc+grow+(i-(nl-1)/2)*dr); z.append(q*(zc+spread+(j-(nt-1)/2)*dz)+dz_all)
        s.r, s.z = np.array(r), np.array(z); s.n = len(r); d = np.eye(s.n)*GMR
        s.L = float(sum((2*np.pi*s.r[i]*aphi(s.r, s.z+d[i], s.r[i], s.z[i])).sum() for i in range(s.n)))            # own turn: a ring one GMR away
        s.M = float(sum(2*np.pi*s.r[i]*(w*aphi(a, zz, s.r[i], s.z[i])).sum() for i in range(s.n))); s.F = float((np.pi*s.r**2).sum()); s.b = float(ring(s.r, s.z, 1e-9, 0.)[1].sum())
    def field(s, r, z): br, bz = ring(s.r[None], s.z[None], np.asarray(r)[:, None], np.asarray(z)[:, None]); return br.sum(1), bz.sum(1)
    def answer(s, F1_, F2_): return np.linalg.solve([[L1, s.M], [s.M, s.L]], [-F1_, -F2_])
    def left(s): I = s.answer(F1, s.F); return 1+I[0]*b1+I[1]*s.b, I
none_left = 1-F1/L1*b1
th = np.linspace(0, np.pi, 61); R = DSV/2; sr, sz = R*np.sin(th)+1e-9, R*np.cos(th); m1r, m1z = field(CL, sr, sz)
def even(I, lp):
    dB = 1+I[0]*m1z/I_OP+(I[1]*lp.field(sr, sz)[1] if lp else 0); return f4((dB.max()-dB.min())*B410/B0*1e6)
ALPHA = LT['alpha_Am2_per_T']; EARTH = 50e-6
def lift_nT(r, z, lp=None):
    """the same lift as lift.py: a dipole made by the Earth's field and by our own stray field; r, z arrays"""
    br, bz = field(CL, r, z); mr, mz = ALPHA*br, ALPHA*(bz+EARTH); d = np.hypot(r, z); B = MU0/(4*np.pi)*(3*(mr*r+mz*z)*z/d**5-mz/d**3); f1 = (mr*br+mz*bz)/I_OP
    if not lp: return (B-f1/L1*b1)*1e9
    lr, lz = lp.field(r, z); I = lp.answer(f1, mr*lr+mz*lz); return (B+I[0]*b1+I[1]*lp.b)*1e9
def reach(lp=None):
    D = np.arange(3., 30., .1); o = {}
    for k, g in (('beside', (D, 0*D)), ('end_on', (0*D+1e-6, D))): v = abs(lift_nT(*g, lp))*HZ; o[k] = f4(D[np.nonzero(v > 1)[0].max()]+.1) if (v > 1).any() else 'under 3'
    return o
def tuned(make, lo, hi):
    """move one size until the magnet no longer reaches the loop (M = 0)"""
    f = lambda x: Loop(make(x)).M; flo = f(lo); assert flo*f(hi) < 0, (flo, f(hi))
    for _ in range(18):
        m = (lo+hi)/2; fm = f(m)
        if fm*flo > 0: lo = m
        else: hi = m
    return make(round((lo+hi)/2, 4))                                 # to a tenth of a millimetre
def report(name, pairs, why):
    lp = Loop(pairs); x, I = lp.left(); q = {}
    for k, kw in (('all_rings_5_mm_along_the_bore', dict(dz_all=.005)), ('each_pair_5_mm_wider_apart', dict(spread=.005)), ('all_rings_5_mm_larger', dict(grow=.005))): l5 = Loop(pairs, **kw); y, _ = l5.left(); q[k] = dict(left=f4(y), ramp_current_without_switch_A=f4(-l5.M*I_OP/l5.L))
    Ir = -lp.M*I_OP/lp.L; br, bz = field_split(CL, lp.r, lp.z, m=2); out = dict(why=why, cls='computed', pairs=[dict(r_m=p[0], z_m=p[1], turns_in_each_ring=p[2]*p[4], section_mm=[f4(((p[2]-1)*p[3]+WIRE_R)*1e3), f4(((p[4]-1)*p[5]+WIRE_Z)*1e3)]) for p in pairs], turns_in_all=lp.n, wire_m=f4(2*np.pi*lp.r.sum()), left_at_centre=f4(x), left_nT_of_410=f4(x*410), left_Hz_of_410=f4(x*410*HZ),
        unevenness_over_45_cm_ppm=even(I, lp), current_in_loop_A=f4(I[1]*B410), current_change_in_magnet_A=f4(I[0]*B410), ramp=dict(current_picked_up_without_switch_A=f4(Ir), field_it_would_leave_at_centre_ppm=f4(Ir*lp.b/B0*1e6), field_at_the_wire_T=f4(np.hypot(br, bz).max())), five_mm_off=q, distance_m_for_1Hz=reach(lp))
    print(name, json.dumps(out)); return lp, out
o = dict(what=__doc__.split('\n')[0], status='a proposal; not in the machine, not in the drawings')
# ---- 1. the maker's curve
px = [(133, 138), (140, 214.5), (148, 244.5), (156, 259.5), (164, 268), (180, 278.5), (198, 285), (236, 291), (284, 285), (320, 278.5), (350, 272.5), (380, 266), (410, 260), (440, 253.5), (468, 247), (498, 240.5), (525, 235), (553, 228), (585, 221.5), (614, 215), (650, 209), (695, 202.5), (752, 196), (790, 190.5), (1008, 190.5)]
o['curve'] = dict(points=[[f4((x-124.5)/8.835), f4((366-y)/18.8*100)] for x, y in px], cls='read off a graph', read_from='GE Direction 5133303 revision 6 (5 April 2007), page 185, picture titled "LCC300 milliGauss to produce 1Hz shift". Pixels of the line against the grid lines: 8.835 pixels a second, 18.8 a milligauss. Reading: +-5 nT and +-0.3 s. The line itself goes in steps of about 33 nT, so take +-17 nT. From 4 s on each point is the middle of a step. Before 1 s the line runs off the top, above 1600 nT.',
    lowest_nT=400, lowest_from_to_s=[10, 16], published=[dict(nT=410, held_off=.943, when='a lift that can stop for longer than 13 seconds', page=184), dict(nT=500, held_off=.953, when='a subway, disturbance shorter than 5 seconds', page=184)], published_cls='published in the text; not read off', left_inside=dict(cls='our sum', nT=[f4(410*.057), f4(500*.047)], Hz=[f4(410*.057*HZ), f4(500*.047*HZ)]), shape='why it is worst at 10 to 16 seconds is not said. Our guess stays a guess: cold metal shells hold off the quick, superconducting circuits the lasting')
# ---- 2. ours
o['ours'] = dict(cls='computed', left_at_centre=f4(none_left), Hz_for_410_nT=f4(none_left*410*HZ), current_change_in_magnet_A=f4(-F1/L1*B410), unevenness_over_45_cm_ppm=even([-F1/L1, 0], None), check=dict(lift_tram_json=f4(LT['uniform_field_that_survives']['shielded'])))
# ---- 3. the loop. Free belts, read from the exported solids of 24 December: r 0.850 to 0.905 with |z| 0.045 to 0.090 or 0.405 to 0.490; and r 0.60 to 0.885 with |z| 0.700 to 0.770
one, O1 = report('one pair, small', tuned(lambda z: [(.890, z, 2, .003, 4, .0025)], .41, .48), 'one pair of thin rings, put where the magnet does not reach it when it ramps')
fat, O2 = report('one pair, wide', [(.878, .4475, 3, .022, 4, .024)], 'one pair, its turns spread over all the room that is free there; the ramp reaches it')
three, O3 = report('three pairs', tuned(lambda r: [(.878, .066, 3, .022, 3, .018), (.878, .4475, 4, .044/3, 5, .018), (r, .735, 4, .020, 5, .012)], .80, .854), 'three pairs in series, one circuit; the radius of the outer pair is set so that the pull of the ramp cancels')
o['loop'] = dict(one_pair=O1, one_pair_spread_wide=O2, three_pairs=O3, verdict=f"One pair cannot do it: it leaves {O1['left_at_centre']*100:.0f} % as thin rings, {O2['left_at_centre']*100:.0f} % when its turns are spread over the free room. Three pairs in one circuit leave {O3['left_at_centre']*100:.0f} %. General Electric's magnet leaves 5.7 % at its worst moment.",
    free_room='cls: read from cad/export/mri.glb. Between the webs the switch, joints, heat sinks and the necks take the rest of the length on the service side', ramp_note='M times 1 / L2: the magnet pushes this current into a loop that stays closed while it ramps or quenches. A real loop gets a switch that opens for the ramp. In a quench it stays closed unless someone opens it, and picks up the same current the other way. On paper the pull cancels; 5 mm brings it back', our_magnet_runs_at_A=f4(I_OP), assumed=['wire: our own magnet wire', 'thin round rings, no steel', 'turn positions exact', 'a uniform outside field along the bore'])
# ---- hand check
def disc(r, z): x, g = np.polynomial.legendre.leggauss(60); s = r*(x+1)/2; return float((g*r/2*2*np.pi*s*field_split(CL, s, np.full(60, z), m=2)[1]).sum()/I_OP)
M2 = sum(disc(r, z) for r, z in zip(three.r, three.z)); I2 = -(three.F-three.M*F1/L1)/(three.L-three.M**2/L1); I1 = -(F1+three.M*I2)/L1
Sh = [Loop([q]).M for q in [(x['r_m'], x['z_m'], *g) for x, g in zip(O3['pairs'], ((3, .022, 3, .018), (4, .044/3, 5, .018), (4, .020, 5, .012)))]]
o['hand_check'] = dict(M_shares_of_the_three_pairs_H=[f4(v) for v in Sh], M_note='the shares nearly cancel, so the small sum rests on the third digit of each; the two ways of counting differ by about 4 A in the ramp', for_='three pairs, 1 tesla outside', matrix_H=[[f4(L1), f4(three.M)], [f4(three.M), f4(three.L)]], flux_Wb=[f4(F1), f4(three.F)], field_per_ampere_T=[f4(b1), f4(three.b)], by_hand=dict(I2='-(F2 - M F1/L1)/(L2 - M^2/L1)', I1_I2_A=[f4(I1), f4(I2)], left=f4(1+I1*b1+I2*three.b)), M_again_by_adding_up_the_field_through_each_ring=f4(M2))
# ---- 4. distances
o['distance_m_for_1Hz'] = dict(cls='computed; strength of the lift set from one published measurement (ISMRM 2020, 4231), could be off by two, which moves these by about a quarter', without_loop=reach(), one_pair=O1['distance_m_for_1Hz'], three_pairs=O3['distance_m_for_1Hz'])
o['not_worked_out'] = ['How the answer changes with time: that needs the currents in our metal shells. So we cannot draw our own curve.', 'Why General Electric\'s curve climbs back over a minute.', 'Fields across the bore: these rings answer only a field along it.', 'Forces on the rings, their former, the switch, two more joints, and what they do in a quench.', 'Whether a better set of rings exists. We tried some forty sets of whole turns in three free belts, no more. The best without regard to the ramp left 11 % and picked up 617 A.', 'What the gradient coils push into the loop.']
print(json.dumps({k: o[k] for k in ('curve', 'ours', 'hand_check', 'distance_m_for_1Hz')})); print(o['loop']['verdict']); json.dump(o, open(H+'/lift_loop.json', 'w'), indent=1)
