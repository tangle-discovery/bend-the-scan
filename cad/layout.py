"""Geometry of the whole scanner as data: every part is a list of simple primitives placed from analysis/params.py
and analysis/cryo/stack.json. machine.py turns the same list into CAD solids, page_model.py into the page's light model,
parts.py into parts.csv. Metres. z along the bore, +z is the patient end, y up, isocentre at the origin."""
import json, math, os, sys, types
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'analysis'))
import params as _P

# Pairs the drawing joins without letting them touch: (part, part, how, largest gap in mm it may bridge). grounded.py measures the gap.
JOINS = [('mli_he', 'he_*', 'wrapped on, 0.5 mm drawn between the blanket and the steel', .55), ('mli_he', 'mli_he', 'blankets taped to each other at the corners', .55), ('mli_shield', 'shield_*', 'wrapped on, 0.5 mm drawn between the blanket and the shield', .55), ('mli_shield', 'mli_shield', 'blankets taped to each other at the corners', .55),
         ('grad_mounts', 'grad_body', 'wedge drawn loose, tightened once the coil is in', .55), ('grad_mounts', 'vac_bore', 'wedge drawn loose, tightened once the coil is in', .35),
         ('coil_*', 'q_heaters', 'foil bonded to the coil, 0.05 mm of resin', .06), ('s0_bobbin', 's0_saddles', 'shim ground to the measured gap, M8 clamp not drawn', .07),
         ('joints', 'bus_plates', 'six M8 screws, not drawn', .35), ('pswitch', 'bus_plates', 'clamped with four M8 screws, not drawn', .75), ('qprot', 'q_sinks', 'pressed on by its clamp bar, screws not drawn', .25), ('bus', 'bus_plates', 'G-10 clips, not drawn', .25),
         ('q_sinks', 'sink_straps', 'two M6 screws per end, not drawn', .15), ('joints', 'sink_straps', 'soldered', .15), ('sink_straps', 'sink_straps', 'strips stacked in G-10 clips, clips not drawn', .15),
         ('cover_barrel', 'cover_front', 'the hood lies in the rebate of the front cover, 0.5 mm of play', .55), ('cover_barrel', 'cover_rear', 'the hood lies in the rebate of the rear cover, 0.5 mm of play', .55), ('former_main', 'he_end_*', 'the former rests in the lip of the end plate, 0.2 mm of play', .25), ('shim_trays', 'grad_body', 'drawer in its slot, held by an end screw', 1.05)]

def params_copy(**over):
    p = types.SimpleNamespace(**{k: getattr(_P, k) for k in dir(_P) if not k.startswith('_')})
    for k, v in over.items(): setattr(p, k, v)
    p._over = over
    def coil_list(I=None, z_shift=None, r_shift=None):           # params.coil_list, but reading this copy's coils
        old = _P.COILS, _P.CENTRE, _P.PITCH_Z, _P.PITCH_R
        _P.COILS, _P.CENTRE, _P.PITCH_Z, _P.PITCH_R = p.COILS, p.CENTRE, p.PITCH_Z, p.PITCH_R
        try: return _P.coil_list(I, z_shift, r_shift)
        finally: _P.COILS, _P.CENTRE, _P.PITCH_Z, _P.PITCH_R = old
    p.coil_list = coil_list
    return p

# ------------------------------------------------------------------ primitives
def Rev(poly): return ('rev', [tuple(q) for q in poly])
def Ring(r1, r2, z1, z2): return Rev([(r1, z1), (r2, z1), (r2, z2), (r1, z2)])
def Tube(p0, p1, r, ri=0.0): return ('tube', tuple(p0), tuple(p1), r, ri)
def Box(c, size, ang=0.0): return ('box', tuple(c), tuple(size), ang)           # ang: rotation about z, degrees
def Bar(p0, p1, w, t, up=(0, 0, 1)): return ('bar', tuple(p0), tuple(p1), w, t, tuple(up))   # w along up, t across
def Bolt(p, d, dia, L, head=None, csk=None): return ('bolt', tuple(p), tuple(d), dia, L, head or 1.5*dia) + ((csk,) if csk else ())  # p under head, d into the work; csk: height of a countersunk head
def Arc(r1, r2, z1, z2, a1, a2): return ('arc', r1, r2, z1, z2, a1, a2)          # angles from +x, degrees

def Lathe(p0, d, prof): return ('lathe', tuple(p0), tuple(d), [tuple(q) for q in prof])       # turned part about its own axis: closed (radius, height) polygon
def Elbow(p0, d0, d1, R, r, ri=0.0): return ('elbow', tuple(p0), tuple(d0), tuple(d1), R, r, ri)       # swept 90 degree bend from direction d0 to d1, bend radius R on the centre line
def Skin(grid, t): return ('skin', grid, t)              # moulded shell: grid[i][j] points of the outer face, t thick inwards
def fillet(cx, cy, r, a0, a1, n=5): return [(cx+r*math.cos(math.radians(a0+(a1-a0)*i/n)), cy+r*math.sin(math.radians(a0+(a1-a0)*i/n))) for i in range(n+1)]

def bellows(ri, t, h0, h1, waves, fine=8, A=.007, p=.008):
    """Closed (radius, height) polygon of a thin tube with rippled stretches: waves = [(start, number of ripples)], pitch p, height A, wall t everywhere. fine=2: the light one for the page, sharp ripples outside, smooth inside."""
    H = [h0]
    for z, n in waves: H += [z+p*k/fine for k in range(fine*n+1)]
    f = lambda h: next((A*.5*(1-math.cos(2*math.pi*(h-z)/p)) for z, n in waves if z-1e-9 <= h <= z+n*p+1e-9), 0.); g = lambda h: next((A*math.pi/p*math.sin(2*math.pi*(h-z)/p) for z, n in waves if z-1e-9 <= h <= z+n*p+1e-9), 0.)
    if fine == 1:                                     # a smooth sleeve that holds every ripple: clearance.py measures against this one, so its gaps are on the safe side
        o_ = [(ri+t, h0)]
        for z, n in waves: o_ += [(ri+t, z-.0005), (ri+t+A, z-.0005), (ri+t+A, z+n*p+.0005), (ri+t, z+n*p+.0005)]
        return [(ri, h0)] + o_ + [(ri+t, h1), (ri, h1)]
    H.append(h1); inn = [(ri+f(h), h) for h in H] if fine > 2 else [(ri, h0), (ri, h1)]; out = [(ri+f(h)+t/math.hypot(1, g(h)), h-t*g(h)/math.hypot(1, g(h))) for h in H]; return inn + out[::-1]

def rotz(a, dz=0.0, flip=False):
    """4x4 column-major. flip = half turn about y first (carries a +z end detail to the -z end)."""
    c, s = math.cos(math.radians(a)), math.sin(math.radians(a)); f = -1.0 if flip else 1.0
    return [c*f, s*f, 0, 0, -s, c, 0, 0, 0, 0, f, 0, 0, 0, dz, 1]
def pol(r, a, z): return (r*math.cos(math.radians(a)), r*math.sin(math.radians(a)), z)

class Part:
    def __init__(s, id, name, group, color, step, explode, prims, inst=None, count=None, cuts=(), holes=(), embed=(), **info):
        s.id, s.name, s.group, s.color, s.step = id, name, group, color, step
        s.explode, s.prims, s.inst, s.cuts = explode, prims, inst, list(cuts)
        s.holes, s.embed, s.info = list(holes), list(embed), info
        s.count = count if count is not None else (len(inst) if inst else 1)

# ------------------------------------------------------------------ dimensions
def dims(P, stack=None):
    D = types.SimpleNamespace(); D.P = P; D.over = getattr(P, '_over', {})
    cl = P.coil_list(); D.coils = cl
    main = [c for c in cl if c[0][0] == 'M']; sh = [c for c in cl if c[0][0] == 'S']
    D.main, D.sh = main, sh
    D.rm_i = min(c[1][0] for c in main); D.rm_o = max(c[1][1] for c in main)
    D.rs_i = min(c[1][0] for c in sh);   D.rs_o = max(c[1][1] for c in sh)
    D.zm = max(c[1][3] for c in cl)
    # Wall thicknesses and gaps come from the cryostat stack (analysis/cryo/stack.json) as differences, so that moving
    # a coil or the bore in params.py moves everything outside it. Radii and lengths are cold (operating) sizes.
    S = {p['id']: p for p in (stack or {}).get('parts', [])}; D.stack = stack or {}
    def g(i, k, dflt): return S[i][k] if i in S else dflt
    sane = lambda v, d_: v if d_*.5 <= v <= d_*2.2 else d_       # a stack written for other coils gives nonsense differences: fall back on the reference gap
    w = lambda i, t: g(i, 'r_out', t) - g(i, 'r_in', 0); r_ = lambda i, k, d_: g(i, k, d_)
    D.t_vb, D.t_vo, D.t_ve = w('VV_BORE', .003), w('VV_SHELL', .008), g('VV_END', 'z2', .015)-g('VV_END', 'z1', 0)
    D.t_s, D.t_so, D.t_se = w('RS_BORE', .003), w('RS_SHELL', .006), g('RS_END', 'z2', .005)-g('RS_END', 'z1', 0); D.t_hb, D.t_ho = w('HV_BORE', .005), w('HV_SHELL', .006); D.t_he = g('HV_END', 'z2', .015)-g('HV_END', 'z1', 0)
    D.gap_vs = sane(r_('RS_BORE', 'r_in', .466)-r_('VV_BORE', 'r_out', .453), .013)# bore: vacuum tube to shield
    D.gap_sh = sane(r_('HV_BORE', 'r_in', .474)-r_('RS_BORE', 'r_out', .469), .005)# bore: shield to helium vessel
    D.gap_hf = sane(r_('F_M3TUBE', 'r_in', .482)-r_('HV_BORE', 'r_out', .479), .002)# helium bore tube to former
    D.fl_s = sane(r_('WEB', 'r_out', .905)-r_('S1', 'r_out', .899), .006)# web and S1 flange above the winding
    D.gap_wh = sane(r_('HV_SHELL', 'r_in', .912)-r_('WEB', 'r_out', .905), .007)
    D.gap_hs = sane(r_('RS_SHELL', 'r_in', .927)-r_('HV_SHELL', 'r_out', .918), .009)
    D.gap_sv = sane(r_('VV_SHELL', 'r_in', .977)-r_('RS_SHELL', 'r_out', .933), .044)
    zm0 = g('M3', 'z2', .73173); D.dz_f = sane(g('F_M3KEEP', 'z2', .7667)-zm0, .035); D.dz_hi = sane(g('HV_END', 'z1', .775)-g('F_M3KEEP', 'z2', .7667), .0083)
    D.dz_s = sane(g('RS_END', 'z1', .800)-g('HV_END', 'z2', .790), .006); D.dz_v = sane(g('VV_END', 'z1', .835)-g('RS_END', 'z2', .803), .031)
    D.t_mli_vb, D.t_mli_vo, D.t_mli_ve = w('MLI_BORE', .010), w('MLI_OUTER', .020), g('MLI_END', 'z2', .020)-g('MLI_END', 'z1', 0)
    D.t_mli_cb, D.t_mli_co, D.t_mli_ce = w('MLI_COLD_B', .004), w('MLI_COLD_O', .006), g('MLI_COLD_E', 'z2', .006)-g('MLI_COLD_E', 'z1', 0)
    nk, tu = D.stack.get('neck') or {}, D.stack.get('turret') or {}
    D.th_ch, D.z_ch, D.z_nk = 90-tu.get('azimuth_deg', 70), tu.get('z', .10), nk.get('z', -.35)   # cold head tilt from vertical, its z, neck z
    D.sl_ri, D.sl_L = tu.get('sleeve_id', .150)/2, tu.get('sleeve_length', .42)
    nks = D.stack.get('necks') or [nk]; nk = {**nk, **nks[0]}; D.necks = [(q.get('azimuth_deg', 90), q.get('opens_bar_abs', 1.31)) for q in nks]        # one or two equal necks
    D.nk_ri, D.nk_t, D.nk_L = nk.get('vent_tube_id', .100)/2, nk.get('wall', .0004), nk.get('length', .45)
    D.st = {p['id']: p for p in D.stack.get('discrete', [])}.get('STRAP', {}); D.st_r0, D.st_z0 = S.get('HV_SHELL', {}).get('r_out', .918), S.get('HV_END', {}).get('z1', .775)      # the vessel those strap positions were written for
    D.r_vb = P.R_BORE_WARM; D.r_vbo = D.r_vb + D.t_vb
    D.t_dbl = .008; D.r_sb = D.r_vbo + D.gap_vs; D.r_sbo = D.r_sb + D.t_s
    D.r_hb = D.r_sbo + D.gap_sh; D.r_hbo = D.r_hb + D.t_hb
    D.r_f = D.r_hbo + D.gap_hf                      # bore of the M3 end tubes
    if D.rm_i - .001 - D.r_f < .008: raise ValueError('coil inner radius %.3f leaves only %.1f mm of former over the helium vessel bore tube' % (D.rm_i, 1e3*(D.rm_i-.001-D.r_f)))
    D.r_w = D.rs_o + D.fl_s; D.r_hoi = D.r_w + D.gap_wh; D.r_hoo = D.r_hoi + D.t_ho
    D.r_soi = D.r_hoo + D.gap_hs; D.r_soo = D.r_soi + D.t_so
    D.r_voi = D.r_soo + D.gap_sv; D.r_voo = D.r_voi + D.t_vo
    D.z_f = D.zm + D.dz_f; D.z_hi = D.z_f + D.dz_hi; D.z_ho = D.z_hi + D.t_he
    D.z_si = D.z_ho + D.dz_s; D.z_so = D.z_si + D.t_se; D.z_vi = D.z_so + D.dz_v; D.z_vo = D.z_vi + D.t_ve
    D.floor = -(D.r_voo + .075)
    # gradient
    D.L_g = min(P.L_GRAD, 2*D.z_vo - .20)
    D.g_ri = P.R_GX - .007; D.g_ro = P.R_SZ + .007
    # rf
    rf = {}
    try: rf = json.load(open(os.path.join(ROOT, 'analysis/rf/rf.json')))
    except Exception: pass
    D.n_rung = int(rf.get('n_rungs', 16)) if isinstance(rf, dict) else 16
    D.L_bc = .50
    for k in ('rung_length_m', 'L_leg', 'leg_length_m'):
        if isinstance(rf, dict) and isinstance(rf.get(k), (int, float)): D.L_bc = rf[k]
    D.L_ln = 2*min(.74, D.z_vo-.11); D.L_rs = min(D.L_bc+.62, D.L_ln-.10)
    try: b_ = json.load(open(os.path.join(ROOT, 'analysis/cryo/heat.json')))['balance']; D.Q1, D.Q2, D.T1 = b_['Q1_W'], b_['Q2_W'], b_['T_stage1_K']
    except Exception: D.Q1, D.Q2, D.T1 = 32., 1.1, 43.
    try: D.gas_m3 = json.load(open(os.path.join(ROOT, 'analysis/quench/event.json')))['peak']['gas_m3_at_300K_whole_event']
    except Exception: D.gas_m3 = None
    D.cm_kg = (D.stack.get('totals') or {}).get('cold_mass_kg', 4500.)
    return D

def load_stack():
    out = {}
    for f in ('stack.json', 'stack_extra.json'):
        try: J = json.load(open(os.path.join(ROOT, 'analysis/cryo', f)))
        except Exception: continue
        have = {d['id'] for d in out.get('discrete', [])}
        J['discrete'] = out.get('discrete', []) + [d for d in J.get('discrete', []) if d['id'] not in have]
        out.update({k: v for k, v in J.items() if v is not None})
    return out

# ------------------------------------------------------------------ the machine
def build(P=None, stack=None):
    P = P or params_copy(); D = dims(P, load_stack() if stack is None else stack)
    A = []; add = lambda *a, **k: A.append(Part(*a, **k))
    AL, SS, CU, GR, PL = '#b9c0c8', '#8f979f', '#b8703a', '#6f8f6a', '#e9ebee'
    # ---------------- cold mass
    try: mg = json.load(open(os.path.join(ROOT, 'analysis/magnet/magnet.json')))['coils']
    except Exception: mg = {}
    bp = lambda k: mg.get(k, {}).get('Bpk', 0); fz = lambda k: abs(mg.get(k, {}).get('Fz_kN', 0))
    c = {n: v for n, v in D.coils}; G = .001                      # 1 mm ground insulation all round each coil
    mp = sorted((n for n in c if n[0] == 'M' and n.endswith('+')), key=lambda n: c[n][2]); sp_ = sorted((n for n in c if n[0] == 'S' and n.endswith('+')), key=lambda n: -c[n][2])
    if len(mp) < 2 or not sp_: raise ValueError('this cold mass needs at least two pairs of main coils and one pair of shield coils')
    inner = mp[:-1]; e_n, s_n = mp[-1], sp_[0]; m3, s1 = c[e_n], c[s_n]; E_ = e_n[:-1]     # m3: the end pair, s1: the outermost shield pair
    midc = [n for n in c if n[0] == 'S' and n[:-1] != s_n[:-1]] if any(n[0] == 'S' and n[:-1] != s_n[:-1] for n in c) else []
    midc = [n for n in midc if not n.endswith('-')]                                       # shield coils between the webs: centre coil and any inner pair
    r_c = min(c[n][0] for n in inner) - G                          # outside of the centre tube, under the liners
    r_ci = max(r_c - .017, D.r_f + .0001); D.r_ci = r_ci
    if r_c - r_ci < .006: raise ValueError('centre tube would be %.1f mm thick' % (1e3*(r_c-r_ci)))
    zl_in = max(c[n][3] for n in inner) + G; room = m3[2] - zl_in; tw = min(.015, room*.2)
    zw1 = min(m3[2] - min(.0463, room*.45), s1[2] - .01498); zw0 = zw1 - tw; D.zw0, D.zw1 = zw0, zw1       # web plate faces
    if zw0 < zl_in + .012: raise ValueError('no room for the web plate: %.0f mm between %s and the web' % (1e3*(zw0-zl_in), inner[-1]))
    FL = {n: c[n][1] + .008 for n in inner}; fl3 = m3[1] + .010
    up = [(r_c, 0.0)]; last = 0.
    for i_, n in enumerate(inner):
        a_, b_, c_, d_ = c[n][:4]; lim = c[inner[i_+1]][2] if i_+1 < len(inner) else zw0
        ti = min(.012 if i_ == 0 else .020, (c_-G-last)*(1. if i_ == 0 else .5)); to = min(.012, (lim-d_-G)*.4)
        if ti < .004: raise ValueError('coils too close: %.1f mm of steel inside %s' % (ti*1e3, n))
        up += [(r_c, c_-G-ti), (FL[n], c_-G-ti), (FL[n], c_-G), (a_-G, c_-G), (a_-G, d_+G), (FL[n], d_+G), (FL[n], d_+G+to), (r_c, d_+G+to)]; last = d_+G+to
    up += [(r_c, zw1), (fl3, zw1), (fl3, m3[2]-G), (m3[0]-G, m3[2]-G), (m3[0]-G, D.z_f)]
    # lips machined on the helium vessel end plates (analysis/structure/proof.json, "change"), kept as offsets from the vessel they were computed for
    try: ch_ = json.load(open(os.path.join(ROOT, 'analysis/structure/proof.json')))['change']; b_, h_ = ch_['bore_tube_lip'], ch_['shell_lip']; D.lip_fil = ch_['corner_radius_mm']/1e3
    except Exception: b_, h_ = dict(outer_radius_mm=486, full_from_z_mm=755, taper_starts_z_mm=731), dict(inner_radius_mm=900, full_from_z_mm=740, taper_starts_z_mm=692); D.lip_fil = .010
    Ss = {p['id']: p for p in D.stack.get('parts', [])}; rb0 = Ss.get('HV_BORE', {}).get('r_out', .480); rs0 = Ss.get('HV_SHELL', {}).get('r_in', .912); zi0 = Ss.get('HV_END', {}).get('z1', .775); ok_ = lambda v, d_: v if d_*.4 <= v <= d_*2.5 else d_
    D.lip_b = ok_(b_['outer_radius_mm']/1e3-rb0, .006); D.zb_full = D.z_hi-ok_(zi0-b_['full_from_z_mm']/1e3, .020); D.zb_tap = D.z_hi-ok_(zi0-b_['taper_starts_z_mm']/1e3, .044)
    D.lip_s = ok_(rs0-h_['inner_radius_mm']/1e3, .012); D.zs_full = D.z_hi-ok_(zi0-h_['full_from_z_mm']/1e3, .035); D.zs_tap = D.z_hi-ok_(zi0-h_['taper_starts_z_mm']/1e3, .083)
    be_ = s1[3] + .025; D.lip_note = ''                               # end of the shield coil bobbin: the thick part of the lip must start beyond it
    if D.zs_full < be_+.034:
        D.zs_full = min(be_+.034, D.z_hi-D.lip_fil-.001); D.zs_tap = max(D.zs_tap, be_-.014); D.lip_note = '. The shell lip is shorter here than the one that was computed, so this size needs its own pressure test calculation'
        if D.zs_full < be_+.002: raise ValueError('no room for the end plate lip: the shield coil bobbin ends %.0f mm from the plate' % (1e3*(D.z_hi-be_)))
    D.r_f2 = D.r_hbo + D.lip_b + D.gap_hf; zf2 = D.zb_tap - .002
    if m3[0]-G-D.r_f2 < .007: raise ValueError('only %.1f mm of former left over the end plate lip' % (1e3*(m3[0]-G-D.r_f2)))
    D.seat = .0002                                                      # air between the former and the end plate lip it rests in (analysis/structure/fits.json)
    dn = [(D.r_f2+.001, D.z_f), (D.r_f2, D.z_f-.001), (D.r_f2, zf2), (D.r_f, zf2), (D.r_f, zw1), (r_ci, zw1-.010), (r_ci, 0.0)]
    def clean(q):
        o_ = [q[0]]
        for v in q[1:]:
            if abs(v[0]-o_[-1][0]) + abs(v[1]-o_[-1][1]) > 1e-7: o_.append(v)
        return o_
    full = clean([(r, -z) for r, z in reversed(up)] + up[1:] + dn[:-1] + [(r, -z) for r, z in reversed(dn[:-1])])
    add('former_main', 'Main coil former', 'magnet', AL, 'former_main', [0, 0, 0], [Rev(full)], holes=['bolts_keeper'],
        mat='316L stainless (EN 1.4404), centre tube 17 mm, thrust flanges 45 mm', proc='rolled plate tube and forged rings, welded, solution annealed, then all five faces and four pockets of each half finish turned in one chucking', dens=7980,
        locate='pockets, web faces and end tubes are turned in one chucking: that operation places the six main coils', fix='webs welded on before finish turning', access='pockets are open outward; the bore stays open until the helium vessel bore tube goes in', insert='on the winding mandrel', clear_mm=None,
        why='Holds the main coils against up to %.0f kN of pull. The end coil pushes on the thrust flange, the centre tube takes it as compression' % fz(e_n))
    rh_ = (fl3 + s1[0]-.015)/2; hole = max(.020, min(.080, (s1[0]-.015-fl3)/2 - .045)); D.r_tie = s1[0] - .032
    win = [Tube(pol(rh_, a_, zw0-.02), pol(rh_, a_, zw1+.02), hole) for a_ in range(0, 360, 30)]
    for sgn, nm in ((1, 'p'), (-1, 'm')):
        f = sgn < 0; en = 'service' if f else 'patient'
        add('web_'+nm, 'Web plate, %s end' % en, 'magnet', '#a7b0b9', 'former_main', [0, 0, 0], [Ring(r_c+.0001, D.r_w, zw0, zw1)], inst=[rotz(0, 0, f)], cuts=win, holes=['bolts_tie', 'bolts_s1'], count=1,
            mat='316L stainless, 15 mm plate', proc='waterjet with 12 windows, welded to the former, outer face finish turned with the pockets. The seat of the shield coil is turned 0.17 mm nearer the middle than its nominal place: at full field the coil is pushed out by that much (analysis/structure/coil_shift.json)', dens=7980, locate='shrunk on the centre tube against the thrust flange', fix='full-circumference fillet both sides, stress relieved before turning',
            access='both faces open', insert='axially over the centre tube, before the flanges of M1 and M2 are welded on', clear_mm=0.1, why='One turned face that carries the shield coils square to the main coils. The windows let helium, wires and hands through')
    names = {'M1': 'Main coil 1', 'M2': 'Main coil 2', 'M3': 'Main coil 3', 'S1': 'Shield coil 1', 'S0': 'Centre shield coil'}
    BAND = dict(S1=(.006, 600), M1=(.003, 200), M2=(.003, 200), M3=(.005, 400), S0=(.005, 400))      # build m, winding tension MPa: analysis/structure/model.py, report.py
    BAND.update({q['id'][5:]: (q['r_out']-q['r_in'], None) for q in D.stack.get('parts', []) if q['id'][:5] == 'BAND_'})      # analysis/cryo/stack.py sizes them for this magnet's own hoop force
    lay = {q[0]: q for q in P.COILS+[P.CENTRE]}; ins, bands = [], []
    push_ = 'The main coils push each shield coil outward; %.0f kN is left over' % fz(s_n)
    try:
        pq = json.load(open(os.path.join(ROOT, 'analysis/magnet/pairs.json')))['on'][s_n]
        if abs(pq['total_kN']/fz(s_n)-1) < .01: push_ = 'The main coils push each shield coil outward with %.0f kN; the other shield coils pull it back with %.0f kN; %.0f kN outward is left' % (pq['from_main_coils_kN'], -pq['from_all_shields_kN'], pq['total_kN'])
    except Exception: pass
    for n, (r1, r2, z1, z2, NI) in D.coils:
        id_ = 'coil_' + n.replace('+', 'p').replace('-', 'm'); m = n[0] == 'M'
        b_ = n.rstrip('+-'); q = lay[b_]; step = 'wind_main' if m else 'wind_s1' if b_ == s_n[:-1] else 'wind_s0'
        add(id_, names.get(n[:2], ('Main coil ' if m else 'Shield coil ')+n[1]) + (' (patient end)' if n.endswith('+') else ' (service end)' if n.endswith('-') else ''), 'magnet',
            '#c8783c' if m else '#4f7fb5', step, [0, 0, 0], [Ring(r1, r2, z1, z2)], external='params',
            mat='NbTi in copper channel, Cu:SC %g:1, %.2f x %.2f mm bare, epoxy filled' % (P.CU_SC, P.WIRE_Z*1e3, P.WIRE_R*1e3), proc='%d layers of %d turns, wound dry under tension, %s' % (q[2], q[1], 'then vacuum pressure impregnated' if step != 'wind_s0' else 'epoxy brushed on each layer (wet wound)'), dens=8940*.7778+6550*.1111+1200*.1111,
            locate='pocket floor and inner cheek', fix='epoxy bond, cheeks, glass band outside', access='pocket is open outward until banded', insert='wound in place, wire fed radially between the webs' if n in inner or step == 'wind_s0' or n[:-1]+'+' in inner else 'wound in place', clear_mm=1e3*G,
            why='The big end pair: replaces the length a longer magnet would have. Highest field on any wire, %.1f T, and %.0f kN of pull' % (bp(e_n), fz(e_n)) if b_ == E_ else 'Runs backwards to cancel the field outside the room. '+push_ if b_ == s_n[:-1] else
            'A small reversed coil in the middle of the shield. It nearly halves the high-order field error' if not m else 'Inner pair: fills in the field at the middle' if n[:-1]+'+' == inner[0] else 'Flattens the field between the middle and the ends')
        ins.append(Rev([(r1-G, z1-G), (r2, z1-G), (r2, z1), (r1, z1), (r1, z2), (r2, z2), (r2, z2+G), (r1-G, z2+G)]))
        bands.append(Ring(r2+.00075, r2+.00075+BAND.get(n[:2], (.003, 200))[0], z1, z2))
    add('coil_insul', 'Ground insulation liners', 'magnet', '#c9b56a', 'wind_main', [0, 0, 0], ins, count=9,
        mat='G-10CR glass / epoxy, 1.0 mm', proc='pre-cut sheet, bonded in the pockets', dens=1850, locate='pocket walls', fix='bonded by the impregnation resin', access='pocket open', insert='radially, in 120 degree segments', clear_mm=0.1, why='Stands off the quench voltage between a coil and the steel it sits in')
    add('coil_bands', 'Coil tension bands', 'magnet', '#8f9aa6', 'impreg', [0, 0, 0], bands, count=9,
        mat='high-nitrogen austenitic steel wire (21-6-9 type, cold drawn, must stay below permeability 1.02), 2 x 1 mm, in epoxy', proc='wound over the cured coil at 200 MPa (M1, M2), 400 MPa (M3, S0) and 600 MPa (S1)', dens=7400, locate='coil outside diameter, over 0.5 mm of glass-epoxy', fix='hoop tension, ends clamped in the cheek', access='outside', insert='wound in place', clear_mm=4.2, why='Under full current shield coil 1 would swell half a millimetre and stand clear of its bobbin. The bands squeeze each coil so hard that it stays seated, cold and energised')
    zk0 = m3[3] + .005; rw2 = D.r_w + .0015
    for sgn, nm in ((1, 'p'), (-1, 'm')):
        f = sgn < 0; en = 'service' if f else 'patient'
        add('keeper_'+nm, E_+' keeper ring, %s end' % en, 'magnet', '#98a4b0', 'wind_main', [0, 0, .3*sgn], [Ring(m3[0]-G+.0001, fl3, zk0, D.z_f)], inst=[rotz(0, 0, f)], count=1, holes=['bolts_keeper'],
            mat='316L stainless', proc='turned ring', dens=7980, locate='slides on the end tube, pushed against taper wedges on the coil cheek', fix='16 radial M10 countersunk screws from the bore', access='bore open', insert='axially', clear_mm=0.1, why='Outer cheek for the end coil; its wedges keep the coil pressed on the thrust flange')
        add('s1_bobbin_'+nm, 'Shield coil bobbin, %s end' % en, 'magnet', '#b3bcc5', 'wind_s1', [0, 0, .55*sgn], [Rev([(s1[0]-.015, zw1), (rw2, zw1), (rw2, s1[2]-G), (s1[0]-G, s1[2]-G), (s1[0]-G, s1[3]+G), (rw2, s1[3]+G), (rw2, s1[3]+.025), (s1[0]-.015, s1[3]+.025)])], inst=[rotz(0, 0, f)], count=1, holes=['bolts_s1'],
            mat='316L stainless', proc='forged ring, finish turned in one chucking', dens=7980, locate='0.05 mm radial spigot fit on 4 dowels in the web', fix='36 x M12 through the web', access='bolt heads are between the webs, reached through the 160 mm windows', insert='axially from %sz, already wound and impregnated' % ('-' if f else '+'), clear_mm=0.05, why='Shield coil 1 is wound on this at a second winding machine while the main coils are being wound')
    add('bolts_keeper', 'M10 x 25 countersunk screws, keeper', 'magnet', '#5b6570', 'wind_main', [0, 0, 0], [Bolt((D.r_f2+.0064, 0, (zk0+D.z_f)/2), (1, 0, 0), .010, .0188, .020, .0062)], inst=[rotz(22.5*i, 0, f) for f in (False, True) for i in range(16)], mat='A4-80 stainless (316)', proc='bought', dens=7980, locate='countersunk holes', fix='35 N m, bonded', access='bore', insert='radially outward', clear_mm=2.2, joins=[('former', 'keeper')], supplier='ISO 10642 M10x25 A4-80', why='Hold the keeper; heads sit flush so the helium vessel bore tube can pass')
    add('tie_bars', 'Tie bars', 'magnet', '#8b98a6', 'tie', [0, 0, 0], [Tube((D.r_tie, 0, -zw0), (D.r_tie, 0, zw0), .018)], inst=[rotz(15+30*i) for i in range(12)], holes=['bolts_tie'],
        mat='316L stainless bar, 36 mm', proc='turned, both ends faced to one length +/-0.02 mm', dens=7980, locate='end faces against the webs, bolt in a reamed hole', fix='M20 each end', access='from outside, between the webs', insert='radially inwards between the webs, then the end screws', clear_mm=0.05, why=push_+'. Twelve bars take that as %.0f MPa of plain tension' % (fz(s_n)*1e3/12/1017.9))
    add('bolts_tie', 'M20 x 60 screws, tie bars', 'magnet', '#5b6570', 'tie', [0, 0, .5], [Bolt((D.r_tie, 0, zw1), (0, 0, -1), .020, .060)], inst=[rotz(15+30*i, 0, f) for f in (False, True) for i in range(12)], mat='A4-80 stainless (316)', proc='bought', dens=7980, locate='reamed holes in the web', fix='290 N m, wire locked; no springs, all parts are the same steel', access='from the ends, before the shield bobbins go on', insert='axially', clear_mm=1.0, joins=[('web', 'tie_bars')], supplier='ISO 4762 M20x60 A4-80', why='Clamp the tie bars; %.0f kN each against 147 kN proof load' % (fz(s_n)/12))
    hot_ = ''
    try: hot_ = ', and up to %.0f kN beside a tie bar, tightening included' % [x['per_screw_kN']['M12 beside bar'] for x in json.load(open(os.path.join(ROOT, 'analysis/structure/load_path.json')))['shield_coil']['steps'] if 'per_screw_kN' in x][0]
    except Exception: pass
    add('bolts_s1', 'M12 x 30 screws, shield bobbins', 'magnet', '#5b6570', 's1_fit', [0, 0, 0], [Bolt(pol(s1[0]+.002, 0, zw0), (0, 0, 1), .012, .0275)], inst=[rotz(5+10*i, 0, f) for f in (False, True) for i in range(36)], mat='A4-80 stainless (316)', proc='bought', dens=7980, locate='clearance holes in the web, tapped bobbin', fix='70 N m, disc springs, wire locked', access='hand and wrench through the web windows, or from outside between the webs', insert='axially, from between the webs', clear_mm=300, joins=[('web', 's1_bobbin')], supplier='ISO 4762 M12x30 A4-80', why='Pull each shield bobbin to the turned web face; %.0f kN each on average%s, against 50 kN proof load' % (fz(s_n)/36, hot_))
    bob, sad, D.z_mid = [], [], 0.
    for n in midc:
        for f in ((1,) if not n.endswith('+') else (1, -1)):
            r1, r2, z1, z2 = c[n][:4]; z1, z2 = (z1, z2) if f > 0 else (-z2, -z1); D.z_mid = max(D.z_mid, z2+.012)
            bob.append(Rev([(r1-.012+.0001, z1-.012), (r2+.008, z1-.012), (r2+.008, z1-G), (r1-G, z1-G), (r1-G, z2+G), (r2+.008, z2+G), (r2+.008, z2+.012), (r1-.012+.0001, z2+.012)]))
            if D.z_mid > zw0-.002: raise ValueError('shield coil %s runs into the web plate' % n)
            sad.append(Box(((D.r_tie+.018+r1-.012)/2, 0, (z1+z2)/2), (r1-.012-D.r_tie-.018-.0004, .040, z2-z1+.013)))
    if bob:
        add('s0_bobbin', 'Centre shield bobbin, two halves', 'magnet', '#b3bcc5', 'wind_s0', [0, 0, 0], bob, count=len(bob),
            mat='316L stainless', proc='turned as a ring, split, turned again as a pair on the tie bars', dens=7980, locate='12 saddle clamps on the tie bars', fix='24 x M8 in saddle clamps; halves joined with 4 x M10', access='from outside', insert='radially, as two halves: a closed ring cannot pass over the webs', clear_mm=2.0, why='Carries the centre shield coil, which can only be wound after the tie bars are in')
        add('s0_saddles', 'Saddle shims', 'magnet', '#76828e', 'wind_s0', [0, 0, 0], sad, inst=[rotz(15+30*i) for i in range(12)], embed=['tie_bars'], mat='316L stainless', proc='milled and ground to measured thickness', dens=7980, locate='on the tie bars', fix='M8 clamp', access='from outside', insert='radially', clear_mm=0, why='Ground to size so the last coil sits centred on the first six')
    # joints, switch, protection: outside the tie bars near the top, where the field is lowest and a hand can reach until the vessel shell goes on
    import numpy as np
    xb = D.r_tie*math.cos(math.radians(15)) + .0181; free = zw0 - D.z_mid - .065; k_ = min(1., free/.42); zj0 = -(D.z_mid+.0546*k_); zj1 = zj0 - max(.08, .14*k_); D.z_nk = zj1 - .115*max(.75, k_); D.free_joint = free; zjm = (zj0+zj1)/2; r_top = D.r_hoi - .005; xin = xb + .0102
    loc_ = lambda a, x, y, z: (x*math.cos(math.radians(a))-y*math.sin(math.radians(a)), x*math.sin(math.radians(a))+y*math.cos(math.radians(a)), z)
    hy = lambda y: math.sqrt(r_top**2-y**2)                     # how far out a box with half width y may reach
    def frange(a_, b_, c_, d_):
        import em
        R_, Z_ = np.meshgrid(np.linspace(a_, b_, 9), np.linspace(c_, d_, 9)); br, bz = em.field([v for _, v in D.coils], R_.ravel(), Z_.ravel()); q_ = np.hypot(br, bz); return float(q_.min()), float(q_.max())
    # copper heat sinks of the three quench shunts: masses from analysis/quench/quench.json; as many blocks per shunt as the room between the webs asks for
    try: sh_ = json.load(open(os.path.join(ROOT, 'analysis/quench/quench.json')))['shunts']; D.sinks = list(zip(sh_['sections'], sh_['copper_kg_each'], sh_['temp_K']))
    except Exception: D.sinks = [('M3 pair (reference size)', 18., 221.), ('M1, M2, S0 (reference size)', 26., 222.), ('S1 pair (reference size)', 25., 223.)]
    jd = min(.17, D.r_tie*.205); hs = min(.050, hy(jd)-xin-.0128); room_ = zw0 + zj0 - .055; sec_ = [60, 30, 150, 0, 180, 330, 210, 300, 240, 270]; blk = []
    for nm_, kg_, T_ in D.sinks:
        L1 = kg_/8940/(2*jd*hs); n_ = max(1, math.ceil(L1/room_))
        for _ in range(n_):
            if not sec_: raise ValueError('the copper of the quench shunts (%s kg) does not fit between the tie bars' % ' + '.join('%.0f' % q[1] for q in D.sinks))
            blk.append((sec_.pop(0), L1/n_, nm_))
    D.sink_blocks = blk; pw = min(.475, 2*D.r_tie*math.sin(math.radians(15))+.046)
    pls = [Box(loc_(a_, xb+.005, 0, zjm), (.010, pw, zj0-zj1), a_) for a_ in (90, 120)] + [Box(loc_(a_, xb+.005, 0, zj0-max(l_+.020, zj0-zj1)/2), (.010, pw, max(l_+.020, zj0-zj1)), a_) for a_, l_, _ in blk] + [Box(loc_(90, xb+.005, 0, D.z_nk+.035), (.010, .13, .155), 90)]
    add('bus_plates', 'Joint and switch mounting plates', 'magnet', '#a08f6a', 'joints', [0, .15, 0], pls, count=len(pls)-1, holes=['bolts_sinks'], cuts=[Tube((x, xb-.02, D.z_nk), (x, xb+.03, D.z_nk), .0115) for x in (-.020, .020)], mat='G-10CR glass / epoxy, 10 mm', proc='waterjet', dens=1850, locate='saddles on the tie bars, slots at one side with 0.3 mm of play', fix='saddle clamps, 4 x M8 per plate, a disc spring under each head', access='outside of the cold mass, before the vessel shell', insert='radially', clear_mm=5.0, why='Hold joints, switch and diodes in the quietest field in the magnet, bridging from bar to bar')
    f_ = frange(xin, r_top, zj1, zj0); D.B_joint = f_
    jw = min(.150, D.r_tie*.18); add('joints', 'Superconducting joint block', 'magnet', '#9d7bc4', 'joints', [0, .3, 0], [Box(loc_(90, (xin+hy(jw))/2, 0, zjm), (hy(jw)-xin-.0002, 2*jw, zj0-zj1-.010), 90)],
        mat='NbTi filaments cast in Pb-Bi solder cups, C10100 copper block, G-10 lid', proc='matrix etched away, filaments twisted together, dipped and cast', dens=6000, locate='dowels in the mounting plate', fix='6 x M8, a disc spring under each head', access='outside of the cold mass, before the vessel shell', insert='radially', clear_mm=5.0, field_T=f_,
        why='All wire joints sit here, in %.2f to %.2f T (computed), because the solder in them stops superconducting not far above 1.5 T. Between the end coil and the shield coil it would be %.1f to %.1f T' % (*f_, *frange(fl3+.03, s1[0]-.045, -zw1-.095, -zw1-.005)))
    rsw = min(.037, (r_top-xin-.002)/2)
    add('pswitch', 'Persistent current switch', 'magnet', '#7c5aa6', 'joints', [-.2, .3, 0], [Tube(loc_(120, xin+.0005+rsw, 0, zj0), loc_(120, xin+.0005+rsw, 0, zj1), rsw)],
        mat='NbTi in Cu-30Ni matrix, non-inductive winding in epoxy, heater foil', proc='bifilar winding, potted', dens=5500, locate='dowels in the mounting plate', fix='4 x M8, a disc spring under each head', access='outside of the cold mass, before the vessel shell', insert='radially', clear_mm=1e3*(D.r_hoi-xin-.0005-2*rsw), field_T=f_,
        why='A superconducting gate: warm it to let current in, let it cool and the current circulates for years. Sits in %.2f to %.2f T' % f_)
    zb_ = {a_: zj0-.010-l_/2 for a_, l_, _ in blk}; kgs = ', '.join('%.0f kg for %s' % (q[1], q[0]) for q in D.sinks)
    add('q_sinks', 'Quench shunt heat sinks', 'magnet', '#c98250', 'joints', [.2, .3, 0], [Box(loc_(a_, xin+hs/2, 0, zb_[a_]), (hs, 2*jd, l_), a_) for a_, l_, _ in blk], count=len(blk), holes=['bolts_sinks'],
        mat='C10100 oxygen-free copper: '+kgs, proc='sawn and milled from plate, tin plated under the diodes', dens=8940, locate='dowels in the mounting plate', fix='4 x M8 per block through the mounting plate, insulated bushes; one round hole, three slots with 0.3 mm of play', access='outside of the cold mass, before the vessel shell', insert='radially', clear_mm=5.0, field_T=f_,
        why='If the quench heaters fail, the current takes this way round the coils and the copper soaks up its heat: at most %.0f K, computed, instead of melting solder' % max(q[2] for q in D.sinks))
    add('bolts_sinks', 'Heat sink bolts', 'magnet', '#4d565f', 'joints', [.2, .3, 0], [Bolt(loc_(a_, xin+hs, y_, zb_[a_]+k_*(l_/2-.018)), loc_(a_, -1, 0, 0), .008, hs+.0095) for a_, l_, _ in blk for y_ in (-jd*.82, jd*.82) for k_ in (-1, 1)], count=4*len(blk), mat='A4-80 stainless (316)', proc='bought', dens=7980, locate='', fix='nut plate under the G-10, two disc springs in series, 0.4 mm of travel', access='outside of the cold mass', insert='radially', clear_mm=5.0, joins=[('q_sinks', 'bus_plates')], why='Hold the copper blocks; %.0f kg on four bolts' % max(q[1] for q in D.sinks))
    zst = min([zj1+.005]+[zb_[a_]-l_/2 for a_, l_, _ in blk]) - .024; lev, stp = {1: 0, -1: 0}, []; rl0 = math.hypot(xin, pw/2)+.001; ja = math.degrees(math.asin(jw*.75/(rl0+.006)))
    for a_, l_, _ in blk:                 # two flat straps per block, stacked with insulation between; each runs past the ends of the blocks to the joint block
        sd = 1 if (90-a_) % 360 < 180 else -1; aa = 90-sd*((sd*(90-a_)) % 360); e0, e1 = aa+sd*math.degrees(math.asin(jd*.75/(rl0+.006))), 90-sd*ja
        for _ in range(2):
            q0 = rl0+.004*lev[sd]; lev[sd] += 1; lo, hi = sorted((e0, e1)); stp.append(Arc(q0, q0+.003, zst-.010, zst+.010, lo-.65, hi+.65))
            for e_, zt_ in ((e0, zb_[a_]-l_/2), (e1, zj1+.005)): stp.append(Arc(q0, q0+.003, zst+.0101, zt_-.0001, e_-.65, e_+.65))
    add('sink_straps', 'Heat sink connecting straps', 'magnet', '#d9925a', 'joints', [.2, .3, 0], stp, count=2*len(blk), mat='C10100 oxygen-free copper strip, 20 x 3 mm, polyimide wrapped', proc='cut, bent on a jig, tinned at the ends', dens=8940, locate='stacked in G-10 clips on the mounting plates', fix='2 x M6 at the sink, soldered to the wire at the joint block', access='outside of the cold mass, before the vessel shell', insert='radially', clear_mm=5.0,
        why='Lead the current from the two ends of each coil group into its heat sink and back. They carry nothing until a coil goes normal')
    pk = min(.080, jd*.47); add('qprot', 'Quench shunt diodes and resistors', 'magnet', '#5f4a86', 'joints', [.2, .42, 0], [Box(loc_(a_, (xin+hs+min(hy(pk), xin+hs+.024))/2+.0001, 0, zb_[a_]), (min(hy(pk), xin+hs+.024)-xin-hs-.0002, 2*pk, min(l_-.010, .090)), a_) for a_, l_, _ in blk], count=len(blk),
        mat='cold silicon diodes and 1 ohm stainless strip resistor, clamped to the heat sink', proc='bought diodes, built up', dens=5000, locate='recess in the heat sink', fix='clamp bar, 4 x M6, disc springs', access='outside of the cold mass, before the vessel shell', insert='radially', clear_mm=5.0, field_T=f_, why='Gives the current a way round a coil that has gone normal: the diodes open at about 5 V each, and the resistor on the copper turns the current into heat')
    add('lead_socket', 'Current lead socket', 'magnet', '#b06a3a', 'joints', [0, .2, 0], [Box((0, xb-.0275, D.z_nk), (.08, .055, .07))], mat='C14500 copper multi-contact sockets in G-10', proc='machined', dens=5000, locate='dowels in the mounting plate, centred under the neck by a gauge plug', fix='4 x M6, a disc spring under each head', access='down the neck', insert='radially', clear_mm=5.0, embed=['leads'], why='The pull-out leads plug in here from the top of the neck')
    # series bus: from each coil's inner cheek up through a web window to the joint block
    rb = D.r_tie-.043; zt = zjm; yp = xb - .0002
    rail = []
    def run(pts, R=.005): rail.extend(Tube(p, q, R) for p, q in zip(pts, pts[1:]))
    for i_, n in enumerate(inner):
        for sg in (1, -1): x = sg*(.09+.02*i_); zc = c[n][2]-.007; rr = FL[n]+.0003; run([(x, math.sqrt(rr*rr-x*x)+.004, sg*zc), (x, rb, sg*zc), (x, rb, zt), (x, yp, zt)])
    for x, sg, y0, z0 in ((.35*hole, 1, fl3+.005, D.zw1+.012), (-.7*hole, -1, fl3+.005, D.zw1+.012), (-.35*hole, 1, s1[0]-.0205, D.zw1+.012), (.7*hole, -1, s1[0]-.0205, D.zw1+.012)):
        run([(x, y0, sg*z0), (x, rh_, sg*z0), (x, rh_, sg*(D.zw0-.04)), (x, rb, sg*(D.zw0-.04)), (x, rb, zt), (x, yp, zt)])
    for n in midc: run([(0, c[n][0]-.018, c[n][2]+.008), (0, rb, c[n][2]+.008), (0, rb, zt), (0, yp, zt)])
    add('bus', 'Series bus and lead runs', 'magnet', '#d08a4a', 'joints', [0, .1, 0], rail, count=9, mat='the coil wire itself, pairs twisted and soldered into a C10200 copper channel, in G-10 trough', proc='bent on a jig, soldered, tied down every 50 mm', dens=6500, locate='clips on the tie bars and web windows', fix='G-10 clips, glass lacing', access='outside of the cold mass and through the 160 mm web windows', insert='laid in from outside', clear_mm=8, field_T=(0.3, 1.8), embed=['joints'],
        why='Brings both ends of every piece of wire from nine coils to one block. Pairs run together so their field cancels and nothing can twitch')
    # quench heaters: two foils on the outer face of each coil, under the band (analysis/quench/heaters.json)
    H = {}
    try: H = json.load(open(os.path.join(ROOT, 'analysis/quench/heaters.json')))
    except Exception: pass
    D.heaters = H; hw = (H.get('strip') or {}).get('width_mm', 20)/1e3; tf = (H.get('strip') or {}).get('thickness_um', 25); ht = []; su = H.get('supply') or {}
    for n, (r1, r2, z1, z2, NI) in D.coils:
        for k in (.25, .75): zc_ = z1+k*(z2-z1); ht.append(Ring(r2+.00005, r2+.00075, zc_-hw/2, zc_+hw/2))
    add('q_heaters', 'Quench heater foils', 'magnet', '#c0392b', 'impreg', [0, 0, 0], ht, count=2*len(D.coils), embed=['coil_bands'], mat='316L foil, %g um x %g mm, between polyimide films' % (tf, hw*1e3), proc='slit foil, laminated, one turn round the coil', dens=1700, locate='on the outer face of each coil, a quarter of its width either side of the middle', fix='bonded, then held by the glass band', access='before banding', insert='wrapped on', clear_mm=0.05,
        why='When a coil starts to quench, these warm all nine within a quarter of a second, 0.2 s to be sure and 0.05 s to heat through, so the stored energy is shared. Two circuits, A and B, each with its own %s capacitor bank, detector and wires, so one can fail' % ('%.0f V, %.1f kJ' % (su['V'], su['energy_kJ']) if su.get('V') else 'own'))
    ha_ = D.z_hi - D.z_f - .0002
    add('axial_stop', 'Axial stop pads', 'magnet', '#6f7c88', 'he_close', [0, 0, -.6], [Box(pol(D.r_f2+.0167, a, -D.z_hi+ha_/2), (.030, .030, ha_), a) for a in range(0, 360, 45)], count=8, embed=['he_end_m'], mat='316L stainless', proc='milled to length after the vessel is measured', dens=7980, locate='on the service end plate, facing the end of the former', fix='fillet welded to the end plate', access='bench, before the end plate goes on', insert='with the end plate', clear_mm=0.2, why='The former may slide in its seat at the patient end; at the service end these eight pads stop it')
    # ---------------- helium vessel
    add('he_bore', 'Helium vessel bore tube', 'cryostat', '#7d9db5', 'he_close', [0, 0, 0], [Ring(D.r_hb, D.r_hbo, -D.zb_tap, D.zb_tap)],
        mat='316L stainless, %.0f mm' % (D.t_hb*1e3), proc='rolled, plasma/TIG longitudinal weld, planished', dens=8000, locate='butted to the lips of the end plates on a chill ring', fix='full-circumference TIG butt weld in the 6 mm wall, away from the corner', access='welded from inside the bore, argon behind', insert='along z through the main former', clear_mm=1e3*(D.r_f-D.r_hbo),
        why='Inner wall of the helium bath')
    at = lambda az, h, t=0., dz=0.: tuple(a+b for a, b in zip(pol(h, az, D.z_nk+dz), pol(t, az-90, 0)))        # a place in a neck: height along its axis, sideways, along the magnet
    nk_tube = lambda h0, h1, rr: [Tube(at(az, h0), at(az, h1), rr) for az, _ in D.necks]
    d = (math.sin(math.radians(D.th_ch)), math.cos(math.radians(D.th_ch)), 0.0)
    along = lambda r: (d[0]*r, d[1]*r, D.z_ch)
    # reinforcing rings round the three holes, thin enough that the shell with the rings in it still passes the shield coil (stack.json port_rings, from analysis/structure)
    pr_ = D.stack.get('port_rings') or {}; tr_ = pr_.get('thickness_m', .010); od_ = pr_.get('outside_diameter_m') or dict(neck=.240, sleeve=.300); cw_, ch_ = pr_.get('collar_m') or (.005, .012); rn_, rs_ = max(od_['neck']/2, D.nk_ri+.02), max(od_['sleeve']/2, D.sl_ri+.02)
    ring_ = lambda f, ri_, ro_: (f(D.r_hoo-tr_-.012), f(D.r_hoo+.012), ro_, ri_)
    rings_ = [ring_(lambda h, az=az: at(az, h), D.nk_ri+.0008, rn_) for az, _ in D.necks] + [ring_(along, D.sl_ri+.0008, rs_)]
    fl_ = lambda q, h: tuple(x*h/(D.r_hoo-tr_-.012) if i < 2 else x for i, x in enumerate(q))
    add('port_rings', 'Reinforcing rings', 'cryostat', '#6b8aa2', 'he_close', [0, .5, -1.7], [Tube(*q) for q in rings_], count=len(rings_), embed=['he_shell', 'ch_sleeve', 'neck_he', 'neck_he2'], cuts=[Ring(D.r_hoo, D.r_hoo+.1, -1, 1), Tube((0, 0, -1), (0, 0, 1), D.r_hoo-tr_)], page_prims=[Tube(fl_(a_, D.r_hoo-tr_-.007), fl_(a_, D.r_hoo-.0075), ro_, ri_) for a_, b_, ro_, ri_ in rings_],
        rz=[(D.r_hoo-tr_, D.r_hoo, a_[2]-ro_, a_[2]+ro_) for a_, b_, ro_, ri_ in rings_], mat='316L stainless, %.0f mm' % (tr_*1e3), proc='forged ring, turned to the shell radius, rim thinned to 6 mm for the weld (not drawn), bored for the tube', dens=7980, locate='hole in the shell, flush outside', fix='one butt weld all round, on the bench', access='bench, before the shell goes on', insert='with the shell', clear_mm=1e3*(D.r_hoo-tr_-.9065) if abs(D.r_hoo-.918) < 1e-6 else None, why='The holes for the necks and the cold head weaken the thin helium vessel. In the pressure proof test the edge of a plain hole would yield. With the rings only a thin skin at the edge of the cold head hole still does, once, at the first test (computed 197 MPa against 170)')
    cl_ = [Lathe(p0_, d_, [(x, D.r_hoo-.006) for x in (ri_, ri_+cw_)] + [(ri_+cw_, D.r_hoo+ch_-.004), (ri_+.0006, D.r_hoo+ch_-.004), (ri_+.0006, D.r_hoo+ch_), (ri_, D.r_hoo+ch_)]) for p0_, d_, ri_ in [(at(az, 0), pol(1, az, 0), D.nk_ri+.0008) for az, _ in D.necks] + [(along(0), tuple(a-b for a, b in zip(along(1), along(0))), D.sl_ri+.0008)]]
    add('port_collars', 'Collars on the rings', 'cryostat', '#6b8aa2', 'he_close', [0, .5, -1.7], cl_, count=len(cl_), embed=['port_rings', 'ch_sleeve', 'neck_he', 'neck_he2'], cuts=[Tube((0, 0, -1), (0, 0, 1), D.r_hoo)], mat='316L stainless, %.0f mm wall, lip of 0.6 mm' % (cw_*1e3), proc='turned in one piece with the ring', dens=7980, locate='part of the ring', fix='the thin tube is laser welded to the lip', access='from outside', insert='with the shell', clear_mm=1.5, why='A tube wall of 0.4 mm cannot be welded to a 10 mm ring: the ring would swallow the heat. The thin lip can')
    add('he_shell', 'Helium vessel outer shell', 'cryostat', '#7d9db5', 'he_close', [0, 0, -1.7], [Ring(D.r_hoi, D.r_hoo, -D.zs_tap, D.zs_tap)], cuts=[Tube(a_, b_, ro_+.0003) for a_, b_, ro_, _ in rings_],
        mat='316L stainless, %.0f mm' % (D.t_ho*1e3), proc='rolled, longitudinal seam welded, ports cut', dens=8000, locate='butted to the lips of the end plates', fix='full-circumference TIG butt weld in the 6 mm wall', access='weld is outside, 360 degrees free; the bobbin flange 5 mm below carries a chill strip', insert='along z over the cold mass', clear_mm=1e3*D.gap_wh,
        why='Outer wall of the helium bath; also the beam that the straps hang from')
    f_ = D.lip_fil; ra, rz, rs2 = D.r_hbo+D.lip_b, D.r_hoi-D.lip_s, D.r_f2-D.seat
    lip_ = [(D.r_hb, D.zb_tap), (D.r_hbo, D.zb_tap), (ra, D.zb_full-.001), (rs2, D.zb_full), (rs2, D.z_f)] + [q for q in fillet(rs2+f_, D.z_hi-f_, f_, 180, 90, 6) if q[1] > D.z_f+1e-6] + fillet(rz-f_, D.z_hi-f_, f_, 90, 0, 6) + [(rz, D.zs_full), (D.r_hoi, D.zs_tap), (D.r_hoo, D.zs_tap), (D.r_hoo, D.z_ho), (D.r_hb, D.z_ho)]
    for sgn, nm in ((1, 'p'), (-1, 'm')):
        add('he_end_'+nm, 'Helium vessel end plate, %s end' % ('patient' if sgn > 0 else 'service'), 'cryostat', '#8badc6', 'he_close', [0, 0, .75*sgn], [Rev(lip_)], inst=[rotz(0, 0, sgn < 0)], count=1,
            mat='316L stainless forging, %.0f mm plate with lips %.0f mm (bore) and %.0f mm (shell) thicker than the tubes' % (D.t_he*1e3, D.lip_b*1e3, D.lip_s*1e3), proc='forged ring, both lips and their %.0f mm corner radii turned in one chucking' % (D.lip_fil*1e3), dens=8000, locate='lips butt against bore tube and shell', fix='two TIG butt welds', access='bore weld from inside the bore, shell weld from outside', insert='axially, bore lip under the end coil tube', clear_mm=1e3*D.gap_hf,
            why='Closes the helium bath. The thick, rounded lips keep the corner from bending when the vessel is pressure tested'+D.lip_note)
    # ---------------- MLI and shield
    o = .0005
    def skins(r1, r2, z, tb, to, te):       # blankets outside a closed annular box: bore, outer, two ends
        return [Ring(r1-tb-o, r1-o, -z, z), Ring(r2+o, r2+o+to, -z, z), Ring(r1-tb-o, r2+o+to, z+o, z+o+te), Ring(r1-tb-o, r2+o+to, -z-o-te, -z-o)]
    add('mli_he', 'Superinsulation on helium vessel, 10 to 20 layers', 'cryostat', '#e3c65b', 'mli_he', [0, 0, .95], skins(D.r_hb, D.r_hoo, D.z_ho, D.t_mli_cb, D.t_mli_co, D.t_mli_ce), count=1, soft=True,
        mat='double-aluminised 6 um polyester film with polyester net spacer', proc='laser cut blankets, hook-and-loop seams, overlapped', dens=150, locate='tag pins at the seams', fix='tape and nylon tags', access='all outside faces', insert='wrapped; bore blanket drawn through on a sleeve', clear_mm=1e3*(D.gap_sh-D.t_mli_cb-o),
        supplier='Beyond Gravity COOLCAT 2 NW, 10 layer', why='Cuts radiation from the 50 K shield to the helium')
    # Strap: composite from the lug pin at r_i to a steel fork at r_o inside the vacuum; an M20 rod carries on along the same line through the wall.
    ri_a = D.r_hoo + (D.st.get('r_inner_end', .930) - D.st_r0); ro_a = D.r_hoo + (D.st.get('r_outer_end', .968) - D.st_r0)
    Ls = math.sqrt(ro_a**2 - ri_a**2); z_i = D.z_hi + (D.st.get('z_inner', .70) - D.st_z0); dzs = D.st.get('z_outer', .6023) - D.st.get('z_inner', .70)
    A_s = D.st.get('area_mm2', 210.0); t_s = A_s/30e3
    def strap_pts(a, s):
        c_, q = math.cos(math.radians(a)), math.sin(math.radians(a))
        return (ri_a*c_, ri_a*q, z_i), (ri_a*c_ - s*Ls*q, ri_a*q + s*Ls*c_, z_i + dzs)
    D.strap = dict(count=8, length_m=math.hypot(Ls, dzs), section_mm2=A_s, tilt_deg=math.degrees(math.atan2(dzs, Ls)), r_in=ri_a, r_out=ro_a, z_in=z_i, z_out=z_i+dzs)
    strap_def = [(45, +1), (135, -1)]; strap_inst = [rotz(0), rotz(180), rotz(0, 0, True), rotz(180, 0, True)]
    def ext(p, q, f0, f1): return tuple(p[i]+(q[i]-p[i])*f0 for i in range(3)), tuple(p[i]+(q[i]-p[i])*f1 for i in range(3))
    r_po = max(.0240, math.hypot(.026, (t_s+.010)/2)+.0003)      # the fork must pass its port
    slots_s, slots_v, ports_ = [], [], []            # openings for all eight straps, in machine frame
    for M in strap_inst:
        T = lambda v: tuple(M[i]*v[0]+M[4+i]*v[1]+M[8+i]*v[2]+M[12+i] for i in range(3))
        for a, s in strap_def:
            p, q = strap_pts(a, s); an = math.degrees(math.atan2(T(p)[1], T(p)[0]))
            slots_s.append(Box(pol(ri_a, an, T(p)[2]), (.08, .076, .092), an)); slots_s.append(Bar(*ext(T(p), T(q), 0, .75), .046, .020)); e0, e1 = ext(T(p), T(q), .80, 1.6); slots_v.append(Tube(e0, e1, r_po+.0102)); ports_.append(Tube(e0, e1, r_po+.0103))
    rc, rcn = D.sl_ri+.016, D.nk_ri+.016; chim = [Tube(along(D.r_soi-.03), along(D.r_soo+.05), rc+.001)] + nk_tube(D.r_soi-.03, D.r_soo+.05, rcn+.001)
    add('shield_bore', '50 K shield, bore tube', 'cryostat', '#d9a35f', 'shield', [0, 0, 0], [Ring(D.r_sb, D.r_sbo, -D.z_so, D.z_so)],
        mat='6061-T6 aluminium, %.0f mm, slit lengthwise with a glass-epoxy strip in 100 mm pieces, 3 mm apart' % (D.t_s*1e3), proc='rolled sheet', dens=2710, locate='rests in the lips of the end plates', fix='M5 screws to the end plates every 60 mm, a copper-beryllium disc spring under each head', access='from the ends', insert='along z', clear_mm=1e3*D.gap_sh,
        why='Catches %.0f W near 50 K, where cooling is cheap, so that only %.1f W reaches the helium at 4 K' % (D.Q1, D.Q2))
    add('shield_shell', '50 K shield, outer shell', 'cryostat', '#d9a35f', 'shield', [0, 0, -2.6], [Ring(D.r_soi, D.r_soo, -D.z_so, D.z_so)], cuts=slots_s+chim,
        mat='1100-O aluminium, %.0f mm' % (D.t_so*1e3), proc='rolled as three staves, because the strap lugs stand proud of it', dens=2710, locate='rests in the lips of the end plates; hangs on the shield ties', fix='4.8 mm blind rivets, M5 with copper-beryllium disc springs to the end plates', access='outside', insert='radially, three staves closed around the strap lugs', clear_mm=5.0,
        why='Outer wall of the 50 K shield')
    for sgn, nm in ((1, 'p'), (-1, 'm')):
        add('shield_end_'+nm, '50 K shield end plate, %s end' % ('patient' if sgn > 0 else 'service'), 'cryostat', '#e0b174', 'shield', [0, 0, 1.15*sgn], [Ring(D.r_sbo, D.r_soi, D.z_si, D.z_so)], inst=[rotz(0, 0, sgn < 0)], count=1,
            mat='1100-O aluminium, %.0f mm' % (D.t_se*1e3), proc='laser cut in two halves, folded lips', dens=2710, locate='folded lips inside the shells', fix='M5 screws every 60 mm, a copper-beryllium disc spring under each head', access='end face open', insert='axially', clear_mm=0.5, why='Closes the shield')
    add('mli_shield', 'Superinsulation on shield, 30 to 40 layers', 'cryostat', '#f0d77a', 'mli_shield', [0, 0, -1.35], skins(D.r_sb, D.r_soo, D.z_so, D.t_mli_vb, D.t_mli_vo, D.t_mli_ve), count=1, soft=True,
        mat='double-aluminised 6 um polyester with polyester net spacer', proc='laser cut 10-layer blankets, staggered seams', dens=170, locate='tag pins', fix='tape and nylon tags', access='all outside faces', insert='wrapped; bore blanket drawn through on a sleeve', clear_mm=1e3*(D.gap_vs-D.t_mli_vb-o),
        supplier='Beyond Gravity COOLCAT 2 NW, 10 layer blankets', why='Cuts room-temperature radiation from about 400 W/m2 to about 1')
    # ---------------- supports
    sg_ = lambda p, q: tuple((q[i]-p[i])/math.dist(p, q) for i in range(3))
    add('straps', 'Suspension straps', 'cryostat', '#4e8f6d', 'pin_straps', [0, 0, 0], [Bar(*ext(*strap_pts(a, s), -.03, .97), .030, t_s) for a, s in strap_def], inst=strap_inst, count=8, embed=['he_lugs', 'strap_rods'],
        mat='S-glass / epoxy, unidirectional filament-wound racetrack, %.0f mm2 in two legs' % A_s, proc='wound on pins, cured', dens=2000, locate='pin in the helium vessel lug', fix='20 mm Inconel 718 pin at both ends, fork and M20 rod outside', access='pinned before the vacuum shell goes on; tension is set from outside', insert='laid against the shield, rod threaded out through the wall port', clear_mm=3,
        why='Eight straps, tilted %.0f degrees along the bore so that they hold the cold mass in every direction, and leak heat only through glass' % abs(D.strap['tilt_deg']))
    add('strap_rods', 'Strap tension rods and forks', 'cryostat', '#59636d', 'suspend', [0, 0, 0], [q_ for a, s in strap_def for q_ in (Bar(*ext(*strap_pts(a, s), .93, 1.0), .052, t_s+.010), Tube(*ext(*strap_pts(a, s), 1.0, 1.535), .010), Tube(*ext(*strap_pts(a, s), 1.455, 1.525), .016))], inst=strap_inst, count=8, embed=['straps'],
        mat='Inconel 718, aged', proc='turned and milled', dens=8190, locate='spherical washer in the port', fix='M20 x 1.5 nut and lock nut', access='from outside, under the cap', insert='outwards through the wall port as the shell goes on', clear_mm=5, why='Sets each strap to its tension with a load cell; stays at room temperature')
    pin_ = D.st.get('pin') or {}; pd_, ch0, cht = pin_.get('dia', .020), pin_.get('cheek_inner', .0155), pin_.get('cheek_thick', .012)
    lugs = []
    for a, s in strap_def:
        for k in (-1, 1): lugs.append(Box(pol((D.r_hoo-.001+ri_a+.018)/2, a, z_i+k*(ch0+cht/2)), (ri_a+.018-D.r_hoo+.001, .046, cht), a))
        lugs.append(Tube(pol(ri_a, a, z_i-ch0-cht-.002), pol(ri_a, a, z_i+ch0+cht+.002), pd_/2))
    add('he_lugs', 'Strap lugs and pins', 'cryostat', '#6b8aa2', 'he_close', [0, 0, 0], lugs, inst=strap_inst, count=8, embed=['he_shell', 'he_end_p', 'he_end_m', 'straps'], mat='316L stainless clevis, Inconel 718 pin', proc='machined, fillet welded', dens=8000, locate='welding jig off the shell datum', fix='8 mm fillet weld all round, on the thick lip of the end plate', access='outside', insert='welded on after the end plate weld is ground and checked', clear_mm=2.0, why='Where the straps pull on the cold mass: on the thick lip of the end plate, whose other lip carries the former')
    caps = []
    for a, s in strap_def:
        p, q = strap_pts(a, s); caps.append(Tube(*ext(p, q, .80, 1.41), r_po+.010, r_po+.0005)); caps.append(Tube(*ext(p, q, 1.41, 1.56), r_po+.010, r_po+.0045)); caps.append(Tube(*ext(p, q, 1.56, 1.59), r_po+.010))
    add('strap_washers', 'Strap washers', 'cryostat', '#59636d', 'suspend', [0, 0, 0], [Tube(*ext(*strap_pts(a, s), 1.41, 1.455), r_po+.0042, .0106) for a, s in strap_def], inst=strap_inst, count=8, embed=['strap_rods', 'strap_ports'], mat='Inconel 718, aged', proc='turned, spherical pair', dens=8190, locate='step in the port', fix='pressed on the step by the strap itself', access='from outside, under the cap', insert='over the rod, before the nut', clear_mm=0.3, why='Carries the pull of the strap from its nut to the wall of the vacuum vessel')
    add('strap_ports', 'Strap ports and caps', 'cryostat', '#9aa6b0', 'suspend', [0, 0, 0], caps, inst=strap_inst, count=8, embed=['vac_shell'], cuts=[Ring(.4*D.r_voi, D.r_voi-.016, -2, 2)], page_prims=[Tube(*ext(*strap_pts(a, s), 1.02, 1.41), r_po+.010, r_po+.0005) if i_ == 0 else caps[3*k_+i_] for k_, (a, s) in enumerate(strap_def) for i_ in range(3)], mat='304L stainless', proc='turned boss with a step for the washer, welded to the shell; screwed cap with O-ring', dens=8000, locate='bored with the shell', fix='seal weld; cap with FKM O-ring', access='outside', insert='part of the shell; trimmed inside to stand 16 mm proud of the wall, 28 mm clear of the shield', clear_mm=14, why='Lets a technician set each strap tension with a load cell, then seal the vacuum')
    # the shield hangs in the vacuum vessel on eight thin glass ties, same pattern as the straps. (Before: "G-10 buttons" on the helium vessel, never drawn; at 9 mm long they would leak several times the spare cooling at 4 K)
    wt_, tt_ = .012, .003; r1_, r2_ = D.r_soo+.0085, D.r_voi-.0085; za_, zb_t = D.z_so-.022, D.z_so-.055; da_ = math.degrees(.142/((r1_+r2_)/2)); tie_, tlug = [], []
    for a, s in ((18, 1), (162, -1)):
        p, q = pol(r1_, a, za_), pol(r2_, a+s*da_, zb_t); tie_.append(Bar(p, q, wt_, tt_, (0, 0, 1)))
        tlug += [Box(pol((D.r_soo+r1_+.004)/2-.00025, a, za_), (r1_+.004-D.r_soo+.0005, .024, .024), a), Box(pol((D.r_voi+r2_-.004)/2, a+s*da_, zb_t), (D.r_voi-r2_+.004-.0002, .024, .024), a+s*da_)]
    D.shield_kg = sum(math.pi*x for x in ((D.r_sbo**2-D.r_sb**2)*2*D.z_so, (D.r_soo**2-D.r_soi**2)*2*D.z_so, 2*(D.r_soi**2-D.r_sbo**2)*(D.z_so-D.z_si)))*2710; F_t = D.shield_kg*9.81*4/4/math.cos(math.radians(18+da_/2))
    add('shield_ties', 'Shield ties', 'cryostat', '#4e8f6d', 'suspend', [0, 0, 0], tie_, inst=strap_inst, count=8, embed=['shield_tie_lugs'], mat='S-glass / epoxy, unidirectional, 12 x 3 mm', proc='wound on pins, cured', dens=2000, locate='pins in the lugs', fix='M8 pins, set to length by an eccentric', access='from both open ends, before the vacuum end plates go on', insert='sideways through the open end', clear_mm=3,
        why='Hang the 50 K shield (%.0f kg) inside the vacuum vessel. Each carries at most %.1f kN when the machine is dropped with 4 g, %.0f MPa' % (D.shield_kg, F_t/1e3, F_t/(wt_*tt_)/1e6))
    add('shield_tie_lugs', 'Shield tie lugs', 'cryostat', '#97a3ad', 'suspend', [0, 0, 0], tlug, inst=strap_inst, count=16, embed=['shield_shell', 'vac_shell', 'shield_ties'], mat='6061 block on the shield, 304L block on the vessel', proc='milled', dens=5300, locate='drilled with the shells', fix='four rivets on the shield; fillet weld inside the vessel', access='from both open ends', insert='through the open end', clear_mm=3, why='Hold the pins of the shield ties')
    # ---------------- vacuum vessel
    rv = D.sl_ri + .055; rvn = D.nk_ri + .048
    add('vac_shell', 'Vacuum vessel shell', 'cryostat', '#a9b3bc', 'vac_shell', [0, 0, -3.6], [Ring(D.r_voi, D.r_voo, -D.z_vo, D.z_vo)],
        cuts=slots_v+[Tube(along(D.r_voi-.04), along(D.r_voo+.05), rv+.0005)]+nk_tube(D.r_voi-.04, D.r_voo+.05, rvn+.0005),
        mat='304L stainless, %.0f mm' % (D.t_vo*1e3), proc='rolled, seam welded, ports plasma cut, stress relieved', dens=8000, locate='rebate on the end plates', fix='full-circumference TIG weld', access='outside', insert='along z over the shield and its blankets', clear_mm=1e3*(D.gap_sv-D.t_mli_vo-o),
        why='Holds off the atmosphere')
    add('vac_bore', 'Vacuum vessel bore tube', 'cryostat', '#a9b3bc', 'vac_close', [0, 0, 1.9], [Ring(D.r_vb, D.r_vbo, -D.z_vo, D.z_vo)],
        mat='316L stainless, %.0f mm' % (D.t_vb*1e3), proc='rolled, seam welded, planished', dens=8000, locate='rebate on the end plates', fix='full-circumference TIG weld', access='weld lies on the end face', insert='along z from the patient end through the shield bore', clear_mm=1e3*(D.gap_vs-D.t_mli_vb-o), why='The warm wall of the 90 cm magnet bore; thin and resistive so gradient eddy currents die quickly')
    gm = [pol(.60, a, 0) for a in (45, 135, 225, 315)]
    for sgn, nm in ((1, 'p'), (-1, 'm')):
        add('vac_end_'+nm, 'Vacuum vessel end plate, %s end' % ('patient' if sgn > 0 else 'service'), 'cryostat', '#bcc5cd', 'vac_close', [0, 0, 1.6*sgn], [Ring(D.r_vbo, D.r_voi, D.z_vi, D.z_vo)], cuts=[] if sgn > 0 else [Tube((-kvv*x, kvv*y, D.z_vi-.01), (-kvv*x, kvv*y, D.z_vo+.01), q_) for kvv, x, y, q_ in [(D.r_voo/.985, .72*math.cos(math.radians(236)), .72*math.sin(math.radians(236)), .076), (D.r_voo/.985, -.72, -.30, .025)]], inst=[rotz(0, 0, sgn < 0)], count=1,
            mat='304L stainless, %.0f mm' % (D.t_ve*1e3), proc='waterjet, turned weld preparations', dens=8000, locate='sits inside the shell, on the bore tube', fix='two TIG closure welds, 7.0 m of weld per end', access='both welds face outward', insert='axially', clear_mm=1e3*(D.dz_v-D.t_mli_ve-o), why='Closes the vacuum; the flat plate that carries 1 bar and the gradient coil mounts')
    # ---------------- turret and cold head
    rF = D.r_hoo + D.sl_L; r1st = rF - .22; r2nd = D.r_hoo + .035; D.rF = rF
    rc_ = (D.stack.get('turret') or {}).get('ripples') or dict(high_m=.007, pitch_m=.008, starts_above_vessel_m=[.014], number=[20]); Ac_ = dict(A=rc_['high_m'], p=rc_['pitch_m']); wc_ = [(D.r_hoo+a_, min(n_, int((r1st-.014-D.r_hoo-a_)/rc_['pitch_m']))) for a_, n_ in zip(rc_['starts_above_vessel_m'], rc_['number'])]
    braid_ = lambda f, h0, h1, tan: [Bar(f(h0, a), f(h1, a), .012, .0024, tan(a)) for a in [math.pi*(k+.5)/4 for k in range(8)]]       # eight copper braids round a tube: the shield shrinks, the tube does not
    add('ch_sleeve', 'Cold head sleeve', 'cryostat', '#7d9db5', 'turret', [d[0]*.3, d[1]*.3, 0], [Lathe(along(0), d, bellows(D.sl_ri, .0004, D.r_hoi+.0015, rF-.0119, wc_, **Ac_)), Tube(along(rF-.012), along(rF), rv+.030, D.sl_ri)], page_prims=[Lathe(along(0), d, bellows(D.sl_ri, .0004, D.r_hoi+.0015, rF-.0119, wc_, 2, **Ac_)), Tube(along(rF-.012), along(rF), rv+.030, D.sl_ri)], hull=[Lathe(along(0), d, bellows(D.sl_ri, .0004, D.r_hoi+.0015, rF-.0119, wc_, 1, **Ac_)), Tube(along(rF-.012), along(rF), rv+.030, D.sl_ri)], embed=['he_shell', 'turret'],
        mat='316L stainless, 0.4 mm wall, plain above the first stage, rippled (bellows) below it', proc='rolled thin tube, ripples hydroformed for 6 mm of travel along and 2 mm sideways, turned flange, laser welded', dens=7980, holes=['bolts_turret'], locate='port in the helium shell below, turret flange above', fix='TIG weld at both ends', access='from outside, down the open turret', insert='down the turret axis', clear_mm=0.8, why='A pocket of helium gas open to the bath. The cold head hangs in it, so it can be changed without breaking the vacuum')
    sad_ = lambda r_: math.sqrt(D.r_voi**2-r_**2)-.003          # the tube goes down past the lowest point of the round wall and is then cut flush with it; cut square, it left a crescent open on both sides
    add('turret', 'Cold head turret', 'cryostat', '#aeb8c1', 'turret', [d[0]*.6, d[1]*.6, 0], [Lathe(along(0), d, [(rv-.004, sad_(rv)), (rv, sad_(rv))] + [(rv+.024-.024*math.sin(math.radians(q_)), D.r_voo+.022+.024*(1-math.cos(math.radians(q_)))) for q_ in range(0, 91, 18)] + [(rv, rF-.0125), (rv-.004, rF-.0125)])], cuts=[Tube((0, 0, -1), (0, 0, 1), D.r_voi)], page_prims=[Lathe(along(0), d, [(rv-.004, D.r_voi+.001), (rv, D.r_voi+.001)] + [(rv+.024-.024*math.sin(math.radians(q_)), D.r_voo+.022+.024*(1-math.cos(math.radians(q_)))) for q_ in range(0, 91, 18)] + [(rv, rF-.0125), (rv-.004, rF-.0125)])], embed=['vac_shell'],
        mat='304L stainless, 4 mm', proc='rolled tube, saddle cut, welded', dens=8000, locate='bored port in the vacuum shell', fix='TIG weld outside', access='outside', insert='along the turret axis', clear_mm=0.5, why='Vacuum chimney that gives the cold head its length')
    add('sh_chimney', 'Shield chimney', 'cryostat', '#d9a35f', 'turret', [d[0]*.45, d[1]*.45, 0], [Tube(along(D.r_soi+.001), along(r1st-.026), rc, rc-.003), Tube(along(r1st-.006), along(r1st+.006), rc, D.sl_ri+.0004)] + braid_(lambda h, a: tuple(x+(rc-.0042)*(math.cos(a)*u+math.sin(a)*w) for x, u, w in zip(along(h), (d[1], -d[0], 0.), (0., 0., 1.))), r1st-.036, r1st-.0055, lambda a: tuple(-math.sin(a)*u+math.cos(a)*w for u, w in zip((d[1], -d[0], 0.), (0., 0., 1.)))), embed=['shield_shell'],
        mat='1100-O aluminium tube, C10100 copper ring, eight tinned copper braids 12 x 2.4 mm with 5 mm of slack', proc='rolled, riveted; braids soldered to the ring, screwed to the tube', dens=3300, locate='port in the shield shell', fix='M5 screws; ring soldered to the sleeve at the first-stage level', access='through the open turret', insert='down the turret axis', clear_mm=20, why='Carries the shield heat up to the first stage')
    add('recond', 'Condenser', 'cryostat', '#c98a4b', 'coldhead', [d[0]*.75, d[1]*.75, 0], [Tube(along(r2nd-.045), along(r2nd), D.sl_ri-.012)], mat='C10100 copper, wire-cut fins', proc='wire EDM', dens=5500, locate='spigot on the second stage', fix='6 x M5 with disc springs, indium foil', access='on the bench', insert='with the cold head', clear_mm=12, why='Cold fins above the bath: boiled-off helium turns back to liquid here and drips home')
    add('coldhead', 'Two-stage 4 K cold head', 'services', '#3d6fa3', 'coldhead', [d[0]*1.1, d[1]*1.1, 0],
        [Lathe(along(0), d, [(0, r2nd), (.040, r2nd), (.040, r2nd+.012), (.024, r2nd+.014), (.024, r1st-.010), (D.sl_ri-.004, r1st-.008), (D.sl_ri-.003, r1st-.006), (D.sl_ri-.003, r1st+.006), (D.sl_ri-.004, r1st+.008), (.040, r1st+.010), (.040, rF+.0005), (.0895, rF+.0005), (.0895, rF+.018)]
            + [(.058, rF+.018), (.055, rF+.026), (.055, rF+.040)] + [q_ for k in range(5) for q_ in ((.074, rF+.042+.015*k), (.074, rF+.049+.015*k), (.066, rF+.051+.015*k), (.066, rF+.055+.015*k))] + [(.074, rF+.118)] + [(.074-.020+x, rF+.150-.020+y_) for x, y_ in fillet(0, 0, .020, 0, 90)] + [(.036, rF+.150)] + [(.036-.012+x, rF+.225-.012+y_) for x, y_ in fillet(0, 0, .012, 0, 90)] + [(0, rF+.225)]),
         Tube(tuple(a_+.055*b_ for a_, b_ in zip(along(rF+.095), (d[1], -d[0], 0))), tuple(a_+.150*b_ for a_, b_ in zip(along(rF+.095), (d[1], -d[0], 0))), .034),
         Tube(tuple(a_+b_ for a_, b_ in zip(along(rF+.080), (0, 0, .060))), tuple(a_+b_ for a_, b_ in zip(along(rF+.080), (0, 0, .112))), .013), Tube(tuple(a_+b_ for a_, b_ in zip(along(rF+.110), (0, 0, .060))), tuple(a_+b_ for a_, b_ in zip(along(rF+.110), (0, 0, .112))), .013)],
        mat='stainless cylinders, copper stages (bought unit)', proc='bought', dens=None, mass=18.5, locate='spigot of its own flange in the top plate', fix='the tapered copper ring of the first stage seats first; springs under the flange screws keep it pressed; the O-ring slides on the edge of the flange', access='outside, lifts out along the turret axis; needs a ceiling 3.0 m high', insert='along the turret axis', clear_mm=10,
        supplier='Sumitomo (SHI) RDE-418D4 with F-70 compressor', link='https://www.shicryogenics.com/product/rde-418d4-4k-cryocooler-series/', why='Removes %.1f W at 4 K and %.0f W near %.0f K in this design, so no helium boils away' % (D.Q2, D.Q1, D.T1))
    add('ch_plate', 'Turret clamp ring, two halves', 'cryostat', '#97a3ad', 'coldhead', [d[0]*.9, d[1]*.9, 0], [Lathe(along(0), d, [(.0900, rF+.0008), (rv+.030, rF+.0008), (rv+.030, rF+.019), (.104, rF+.019), (.104, rF+.030), (.078, rF+.030), (.078, rF+.018), (.0900, rF+.018)])], cuts=[Bar(along(rF-.01), along(rF+.05), 2*rv+.1, .002, (0, 0, 1))], mat='304L stainless', proc='turned, then sawn in two so that it passes the ports of the cold head', dens=8000, locate='its lip sits on the cold head flange', fix='12 x M10 on disc springs, 0.5 mm of travel: the taper of the first stage is the only stop', access='outside', insert='two halves, sideways under the ports, then down', clear_mm=0.3, holes=['bolts_turret'], why='Holds the cold head down on its O-ring. The atmosphere pushes the same way')
    e1 = (d[1], -d[0], 0.0)
    bt = []
    for i in range(12):
        c, s_ = math.cos(math.pi*(i+.5)/6)*(rv+.017), math.sin(math.pi*(i+.5)/6)*(rv+.017); b0 = along(rF+.019)
        bt.append(Bolt((b0[0]+e1[0]*c, b0[1]+e1[1]*c, b0[2]+s_), (-d[0], -d[1], 0), .010, .0303))
    add('bolts_turret', 'M10 x 30 screws, turret', 'cryostat', '#5b6570', 'coldhead', [d[0]*.95, d[1]*.95, 0], bt, count=12, mat='A4-70 stainless (316)', proc='bought', dens=7980, locate='clearance holes', fix='two disc springs in series under each head, screwed down to 0.5 mm of travel left', access='outside', insert='along the turret axis', clear_mm=60, joins=[('ch_plate', 'ch_sleeve')], supplier='ISO 4762 M10x30 A4-70', why='Clamp the O-ring joint')
    # ---------------- service neck
    nks_ = D.stack.get('necks') or [{}]; rN = D.r_hoo + D.nk_L; D.rN = rN; rq = D.nk_ri; Rb = 2*rq+.002; y0 = rN + .024; yq = y0 + Rb; rp_ = nks_[0].get('ripples') or dict(high_m=.007, pitch_m=.008, starts_above_vessel_m=[.014, .43], number=[36, 8]); wv_ = [(D.r_hoo+a_, n_) for a_, n_ in zip(rp_['starts_above_vessel_m'], rp_['number']) if a_+n_*rp_['pitch_m'] < D.nk_L-.015]; Ap_ = dict(A=rp_['high_m'], p=rp_['pitch_m']); zq = -Rb + .055; Rp = 2*max(.075, rq)+.002; am, hm = -Rb*(1-math.sqrt(.5)), y0+Rb*math.sqrt(.5); rp, tp = max(.0750, rq), .002; zp = -D.z_vo - .20; two = len(D.necks) > 1; rel = []; cold_ = rN-.250     # zq: along the magnet from the neck axis
    D.head_top = max(yq*math.sin(math.radians(az))+rq+.004 for az, _ in D.necks); ytop = rN + round(.088+Rb, 6); bn, bb = [], []
    for n_, (az, opens) in enumerate(D.necks):
        k_ = '' if n_ == 0 else str(n_+1); cap = lambda t_: (('First ', 'Second ', 'Third ')[n_]+t_) if two else t_[0].upper()+t_[1:]; e_ = pol(1, az, 0); ex_ = lambda a, dz=0.: [e_[0]*a, e_[1]*a, dz]; T_ = lambda a, h, t=0.: at(az, h, t, a)
        add('neck_he'+k_, cap('helium neck tube'), 'cryostat', '#7d9db5', 'turret', ex_(.35), [Lathe(at(az, 0), e_, bellows(D.nk_ri, D.nk_t, D.r_hoi+.0015, rN-.0119, wv_, **Ap_)), Tube(at(az, rN-.012), at(az, rN), rvn+.022, D.nk_ri)], page_prims=[Lathe(at(az, 0), e_, bellows(D.nk_ri, D.nk_t, D.r_hoi+.0015, rN-.0119, wv_, 2, **Ap_)), Tube(at(az, rN-.012), at(az, rN), rvn+.022, D.nk_ri)], hull=[Lathe(at(az, 0), e_, bellows(D.nk_ri, D.nk_t, D.r_hoi+.0015, rN-.0119, wv_, 1, **Ap_)), Tube(at(az, rN-.012), at(az, rN), rvn+.022, D.nk_ri)], embed=['he_shell', 'neck_vac'+k_], holes=['bolts_neck'], mat='316L stainless, %.1f mm wall, rippled (bellows): %s ripples, %.0f mm high, %.0f mm apart' % (D.nk_t*1e3, ' and '.join(str(q[1]) for q in wv_), Ap_['A']*1e3, Ap_['p']*1e3), proc='thin rolled tube, ripples hydroformed for 6 mm of travel along and 2 mm sideways, turned flange, laser welded', dens=7980, locate='port in the helium shell above the liquid, turret flange above', fix='TIG weld at both ends', access='from outside, down the open turret', insert='down the neck', clear_mm=0.8,
            why=('The way out for helium in a quench; a steel wall only %.1f mm thick, so it conducts little heat. The ripples let the vessel shrink' % (1e3*D.nk_t)) if n_ == 0 else 'If ice or a blocked pipe closes the first way out, all the helium leaves here. Each neck alone is enough')
        add('neck_sh'+k_, cap('neck shield sleeve'), 'cryostat', '#d9a35f', 'turret', ex_(.5), [Tube(at(az, D.r_soi+.001), at(az, cold_-.020), rcn, rcn-.002), Tube(at(az, cold_-.006), at(az, cold_), rcn, D.nk_ri+D.nk_t)] + braid_(lambda h, a: at(az, h, (rcn-.0032)*math.cos(a), (rcn-.0032)*math.sin(a)), cold_-.030, cold_-.0055, lambda a: tuple(-math.sin(a)*u+math.cos(a)*w for u, w in zip(pol(1, az-90, 0), (0, 0, 1.)))), embed=['shield_shell'], mat='1100-O aluminium, copper ring, eight tinned copper braids 12 x 2.4 mm with 5 mm of slack', proc='rolled; braids soldered to the ring, screwed to the sleeve', dens=2900, locate='port in the shield', fix='M5 with springs; ring soldered to the neck', access='through the open turret', insert='down the neck', clear_mm=8, why='Stops the neck heat at 50 K. The braids let the shield shrink away from the neck')
        add('neck_vac'+k_, cap('service turret'), 'cryostat', '#aeb8c1', 'turret', ex_(.7), [Lathe(at(az, 0), e_, [(rvn-.004, sad_(rvn)), (rvn, sad_(rvn))] + [(rvn+.024-.024*math.sin(math.radians(q_)), D.r_voo+.010+.024*(1-math.cos(math.radians(q_)))) for q_ in range(0, 91, 18)] + [(rvn, rN-.0125), (rvn-.004, rN-.0125)])], cuts=[Tube((0, 0, -1), (0, 0, 1), D.r_voi)], page_prims=[Lathe(at(az, 0), e_, [(rvn-.004, D.r_voi+.001), (rvn, D.r_voi+.001)] + [(rvn+.024-.024*math.sin(math.radians(q_)), D.r_voo+.010+.024*(1-math.cos(math.radians(q_)))) for q_ in range(0, 91, 18)] + [(rvn, rN-.0125), (rvn-.004, rN-.0125)])], embed=['vac_shell'], mat='304L stainless, 4 mm', proc='rolled, saddle cut, welded', dens=8000, locate='port in the vacuum shell', fix='TIG weld', access='outside', insert='down the neck', clear_mm=0.5, why='Vacuum jacket of the neck')
        add('neck_top'+k_, cap('vent header'), 'services', '#8795a1', 'vent', ex_(.95), [Tube(at(az, rN), at(az, rN+.018), rvn+.022), Tube(at(az, rN), at(az, y0), rq+.004), Elbow(at(az, y0), e_, (0, 0, -1), Rb, rq+.004)] + ([Tube(at(az, y0+.05), at(az, ytop), .044)] if n_ == 0 else []), cuts=[Tube(at(az, rN-.01), at(az, y0), rq), Elbow(at(az, y0), e_, (0, 0, -1), Rb, rq), Tube(T_(-Rb, yq), T_(-Rb-.01, yq), rq)] + ([Tube(at(az, y0+.05), at(az, ytop+.01), .040)] if n_ == 0 else []), page_prims=[Tube(at(az, rN), at(az, rN+.018), rvn+.022, rq), Tube(at(az, rN), at(az, y0), rq+.004, rq), Elbow(at(az, y0), e_, (0, 0, -1), Rb, rq+.004, rq)] + ([Tube(at(az, y0+.146), at(az, ytop), .044, .040)] if n_ == 0 else []), mat='304L stainless', proc='DN125 short radius elbow, 127 mm on the centre line, welded to a flange%s' % ('; nozzle for the leads on its back' if n_ == 0 else ''), dens=8000, locate='spigot on the neck flange', fix='12 x M8, indium seal', access='outside', insert='down the neck', clear_mm=0.5, holes=['bolts_neck'], why='Turns the helium toward the burst disc in one smooth bend: a sharp corner here would cost a tenth of a bar in the worst case. Relief valve and %s branch off it' % ('lead port' if n_ == 0 else 'gauge'))
        bn += [Bolt(at(az, rN+.018, math.cos(math.pi*(i+.5)/6)*(rvn+.012), math.sin(math.pi*(i+.5)/6)*(rvn+.012)), [-x for x in e_], .008, .030) for i in range(12)]
        add('burst'+k_, cap('burst disc and holder'), 'services', '#c0564b', 'vent', ex_(.95, -.3), [Tube(T_(-Rb, yq), T_(zq-.085, yq), rq+.003, rq), Tube(T_(zq-.085, yq), T_(zq-.105, yq), rq+.060, rq)], embed=['neck_top'+k_], holes=['bolts_burst'], mat='316L holder, 316L reverse-buckling disc, break wire', proc='bought', dens=8000, locate='welded stub on the header', fix='stub welded to the header; the disc is squeezed between this flange and the pipe flange', access='outside', insert='axially from the service end', clear_mm=5,
            why='DN%d, opens at %.2f bar absolute. ' % (round(2e3*rq), opens) + ('Opens in a quench, about 6 seconds after it starts. The break wire sounds the horn' if n_ == 0 else 'It may open in an ordinary quench too. That is no danger: it has its own pipe. Set below 1.81 bar, where the tank is brim-full of liquid'))
        bb += [Bolt(T_(zq-.125, yq+math.sin(math.pi*(i+.5)/4)*(rq+.045), math.cos(math.pi*(i+.5)/4)*(rq+.045)), (0, 0, 1), .012, .040) for i in range(8)]
        pc = at(az, yq); zb0 = D.z_nk+zq-.125; up_ = lambda h: (pc[0], pc[1]+h, zp); hu_ = max(Rp+.02, min(.55, 2.95+D.floor-pc[1])); P3 = lambda z: (pc[0], pc[1], z)
        add('quench_pipe'+k_, cap('quench pipe'), 'services', '#8795a1', 'vent', ex_(1.1, -.6), [Tube(P3(zb0+.020), P3(zb0), rq+.060), Tube(P3(zb0), P3(zp+Rp), rp+tp), Elbow(P3(zp+Rp), (0, 0, -1), (0, 1, 0), Rp, rp+tp), Tube(up_(Rp), up_(hu_), rp+tp)], holes=['bolts_burst'], cuts=[Tube(P3(zb0+.03), P3(zb0+.010), rq), Lathe(P3(zb0+.0101), (0, 0, -1), [(0, 0), (rq, 0), (rp, .0125), (0, .0125)]), Tube(P3(zb0-.002), P3(zp+Rp), rp), Elbow(P3(zp+Rp), (0, 0, -1), (0, 1, 0), Rp, rp), Tube(up_(Rp), up_(hu_+.01), rp)], page_prims=[Tube(P3(zb0+.020), P3(zb0), rq+.060, rp), Tube(P3(zb0), P3(zp+Rp), rp+tp, rp), Elbow(P3(zp+Rp), (0, 0, -1), (0, 1, 0), Rp, rp+tp, rp), Tube(up_(Rp), up_(hu_), rp+tp, rp)], mat='304L stainless, DN150, 38 mm closed-cell lagging, white jacket', proc='bought spool pieces', dens=8000, locate='flange on the burst disc', fix='8 x M12 at the disc, V-band clamps after that; drawn up to 2.95 m above the floor, its way outdoors is not drawn', access='outside', insert='axially', clear_mm=20,
            why=('Sends %s helium gas outdoors in a quench, not into the room' % ('about %.0f cubic metres of' % D.gas_m3 if D.gas_m3 else 'the')) if n_ == 0 else 'A way outdoors that shares nothing with the first, so one bird\'s nest cannot close both')
        rel += [Tube(T_(am, hm, -(rq+.0035)), T_(am, hm, -(rq+.110)), .017), Tube(T_(am, hm, -(rq+.090)), T_(zq-.190, hm, -(rq+.090)), .014), Tube(T_(zq-.180, hm, -(rq+.095)), T_(zq-.180, hm, -(math.sqrt((rp+tp)**2-(yq-hm)**2)-.002)), .014)]
    add('bolts_neck', 'M8 x 30 screws, vent header', 'cryostat', '#5b6570', 'vent', [0, .95, 0], bn, count=len(bn), mat='A4-70 stainless (316)', proc='bought', dens=7980, locate='clearance holes in the header flange', fix='20 N m, greased, tapped neck flange', access='outside', insert='from above', clear_mm=8, joins=[('neck_top', 'neck_he')], supplier='ISO 4762 M8x30 A4-70', why='Squeeze the indium seal on top of the helium neck')
    add('bolts_burst', 'M12 x 40 screws, burst disc', 'services', '#4d565f', 'vent', [0, 1.1, -.6], bb, count=len(bb), mat='A4-80 stainless (316)', proc='bought', dens=7980, locate='clearance holes in the pipe flange', fix='60 N m, greased, tapped holder flange', access='service end', insert='axially', clear_mm=60, joins=[('quench_pipe', 'burst')], supplier='ISO 4762 M12x40 A4-80', why='Squeeze the burst disc between two flanges')
    add('relief_valve', 'Helium relief valves', 'services', '#5d7f9c', 'vent', [-.3, .95, 0], rel, count=len(D.necks), embed=['neck_top', 'neck_top2', 'quench_pipe', 'quench_pipe2'], mat='stainless, cold-rated', proc='bought', dens=5000, locate='DN25 stub on the header', fix='KF25 clamps; outlet welded into the pipe behind its own disc, with a flap against air', access='outside', insert='sideways', clear_mm=5, why='DN25, open at 1.15 bar absolute on the first neck and 1.20 on the second. They let slow boil-off out when the cooler stops. Without them a cooler stopped for 33 hours would burst the disc')
    az0 = D.necks[0][0]
    add('leads', 'Retractable current leads', 'services', '#b06a3a', 'vent', [0, 1.5, 0], [Tube(at(az0, D.r_hoi-.12, x), at(az0, ytop+.14, x), .010) for x in (-.020, .020)] + [Tube(at(az0, ytop), at(az0, ytop+.034), .047)], embed=['neck_top'], mat='gas-cooled phosphor-bronze/copper leads', proc='foil bundle in a corrugated hose that bends to 120 mm: it is %.2f m long and the ceiling leaves %.2f m above its nozzle (assumed, no such lead chosen)' % (ytop+.26-D.r_hoi, 3.0+D.floor-ytop), dens=6000, locate='plug on the lead port, 20 mm of contact in the socket', fix='bayonet plug, multi-contact socket inside', access='outside, pulled out after ramping', insert='down the neck', clear_mm=8, why='382 A in for a few hours, then pulled out so they leak no heat')
    add('instr', 'Level probe and sensor feedthrough', 'services', '#5d7f9c', 'vent', [.3, .95, 0], [Tube(at(az0, hm, rq+.0035, am), at(az0, hm, rq+.075, am), .022), Tube(at(az0, hm, rq+.075, am), at(az0, hm, rq+.115, am), .017)], embed=['neck_top'], mat='316L shell, glass-sealed pins', proc='bought', dens=5000, locate='KF40 flange', fix='KF40 clamp', access='outside', insert='sideways', clear_mm=10, why='Helium level, temperatures, switch heater, and the two separate quench heater circuits')
    zv = -D.z_vo; kv = D.r_voo/.985; vx, vy, vy2 = -.72*kv, -.30*kv, -.30*kv-.08
    add('vac_valve', 'Pump-out valve', 'services', '#5d7f9c', 'vac_close', [.4, 0, -.5], [Tube((vx, vy, zv+.002), (vx, vy, zv-.050), .030, .025), Tube((vx, vy, zv-.050), (vx, vy, zv-.140), .040)], embed=['vac_end_m'], mat='304 stainless body, FKM seals', proc='bought', dens=4000, locate='KF50 stub on the end plate', fix='KF50 clamp', access='service end', insert='axially', clear_mm=10, supplier='Edwards/VAT DN50 KF right-angle valve', why='Pump the insulation vacuum once, then close for years')
    xr_, yr_, _ = pol(.72*kv, 236, 0)
    add('vac_relief', 'Vacuum relief plate', 'services', '#8795a1', 'vac_close', [0, -.2, -.5], [Tube((xr_, yr_, zv+.002), (xr_, yr_, zv-.018), .098, .076), Tube((xr_, yr_, zv-.018), (xr_, yr_, zv-.030), .092)], embed=['vac_end_m'], mat='304L stainless plate, FKM O-ring', proc='turned', dens=8000, locate='welded ring on the service end plate', fix='held by the vacuum; three guide pins and a short chain', access='service end', insert='axially', clear_mm=60, why='DN150, lifts when the pressure inside passes the room by 0.5 bar or less. If the tank leaks into the vacuum space it follows a hole of 28 cm2; the 64 mm plate drawn before followed 5')
    # ---------------- gradient
    Lg = D.L_g/2; rt, sw, sl, sp, tmax, npk, ntr = P.R_SHIM, P.SHIM_W, P.SHIM_L, P.SHIM_PITCH, P.SHIM_TMAX, P.N_POCKET, P.N_TRAY
    if 'R_SHIM' not in (D.over or {}): rt = (P.R_GZ+P.R_SX)/2
    wt, hs = sw + .008, .022; da = 360/ntr; D.tray = (rt, wt, hs)
    tr = [Bar(pol(rt, da*(i+.5), -Lg-.001), pol(rt, da*(i+.5), Lg+.001), wt+.002, hs+.002, pol(1, 90+da*(i+.5), 0)) for i in range(ntr)]
    add('grad_body', 'Gradient coil body', 'gradient', '#d8d2c0', 'grad_vpi', [0, 0, 2.6], [Ring(D.g_ri, D.g_ro, -Lg, Lg)], cuts=tr, embed=['grad_X', 'grad_Y', 'grad_Z', 'grad_cool'], page_split=True,
        mat='epoxy (alumina and silica filled, 65 % by mass) on E-glass cloth', proc='vacuum impregnated in a steel mould, cured 80 then 140 C', dens=1900, locate='mould core sets the bore; end faces machined after cure', fix='wedge mounts at both ends', access='ends', insert='along z from the patient end into the warm bore', clear_mm=1e3*(P.R_BORE_WARM-D.g_ro),
        why='Locks six windings, water tubes and shim slots into one stiff tube; its stiffness sets how loud the scanner is')
    for ax, rp, rs, col in (('X', P.R_GX, P.R_SX, '#d1495b'), ('Y', P.R_GY, P.R_SY, '#3a9d5d'), ('Z', P.R_GZ, P.R_SZ, '#3b6fd1')):
        tc = .0035 if ax == 'Z' else .002
        add('grad_'+ax, ax + ' gradient winding, primary and shield', 'gradient', col, 'grad_wind', [0, 0, 2.6], [Ring(rp-tc, rp+tc, -Lg+.02, Lg-.02), Ring(rs-tc, rs+tc, -Lg+.02, Lg-.02)], external='patterns', count=2,
            mat='C10200 oxygen-free copper' + (' plate, 4 mm, 8 fingerprint patterns per layer' if ax != 'Z' else ', square hollow conductor 7 x 7 mm with a 4 mm water bore'), proc='waterjet from 4 mm plate, rolled to radius, brazed crossovers' if ax != 'Z' else 'wound on the layer below', dens=8940, locate='pins in the layer below at the eye of each quadrant' if ax != 'Z' else 'pitch comb', fix='glass tape, then the common impregnation', access='outside of the stack while it is built', insert='radially (quadrants), or wound', clear_mm=0.5,
            why='Makes the field lean along %s so position turns into frequency' % ax.lower())
    tl, zl_ = [], -Lg+.03
    for j_, (rp, rs) in enumerate(((P.R_GX, P.R_SX), (P.R_GY, P.R_SY), (P.R_GZ, P.R_SZ))):
        a_ = 165+15*j_; zj = -Lg-.012
        tl += [Tube(pol(rp, a_, zl_), pol(rp, a_, zj-.004), .004), Bar(pol(rp-.004, a_, zj), pol(rs+.004, a_, zj), .010, .008, (0, 0, 1)), Tube(pol(rs, a_, zl_), pol(rs, a_, zj+.004), .004)]
        tl += [Tube(pol(rs-.001, a_+k, zl_), pol(rs-.001, a_+k, -Lg-.10), .004) for k in (-1.6, 1.6)]
    add('grad_leads', 'Gradient jumpers and terminals', 'gradient', '#b8703a', 'grad_wind', [0, 0, 2.6], tl, count=9, embed=['grad_body', 'grad_X', 'grad_Y', 'grad_Z'], mat='C10200 copper, 8 mm', proc='bent, brazed to the winding ends', dens=8940, locate='jig on the end face, between shim slots', fix='brazed, cast into the end face', access='service end', insert='with the stack', clear_mm=8, page_note='turn-to-turn links are not drawn', why='Join each primary to its shield and bring two ends of every axis out side by side, so the lead field cancels')
    cool = []
    npit = int(2*(Lg-.05)/.026)
    for r in (P.R_GZ + .0085, P.R_SX - .0085):
        for i in range(npit+1):
            z = -(Lg-.05) + i*2*(Lg-.05)/npit; cool.append(Ring(r-.004, r+.004, z-.004, z+.004))
    add('grad_cool', 'Gradient cooling tubes', 'gradient', '#4aa3c7', 'grad_wind', [0, 0, 2.6], cool, count=2, embed=['grad_body'], page_note='wound as helices of 8 mm tube; each ring drawn here stands for a group of four', page_prims=[Ring(r_-.004, r_+.004, z_-.016, z_+.016) for r_ in (P.R_GZ+.0085, P.R_SX-.0085) for z_ in [-(Lg-.08)+2*(Lg-.08)*k/12 for k in range(13)]],
        mat='PA12 tube, 8 x 6 mm', proc='wound as 6 parallel helices per layer', dens=1500, locate='pitch comb', fix='epoxy', access='manifold at the service end', insert='wound', clear_mm=0, why='Together with the hollow Z conductor, takes away up to 17.5 kW of heat')
    add('shim_trays', 'Passive shim trays', 'gradient', '#c7a14a', 'shim', [0, 0, -1.6], [Bar((rt, 0, -Lg+.005), (rt, 0, Lg-.005), wt, hs, (0, 1, 0))], inst=[rotz(da*(i+.5)) for i in range(ntr)],
        cuts=[Box((rt+.003, 0, (k-(npk-1)/2)*sp), (tmax+.012, sw+.001, sl+.001)) for k in range(npk)],
        mat='glass-filled PA66', proc='injection moulded in three lengths, bonded on a solid rib, never in a pocket (joints not drawn)', dens=1400, locate='slots cast in the gradient body', fix='end screw good for 900 N and pull tab; a lid and a 4 mm filler above the steel. None of these three is drawn', access='service end, only with the magnet ramped down: a loaded tray pulled halfway out in the field is at its breaking point', insert='along z from the service end', clear_mm=1.0, why='%d drawers of %d pockets each. Steel leaves in the pockets correct what tolerances did to the field' % (ntr, npk))
    try: T_ = json.load(open(os.path.join(ROOT, 'tolerances/mc.json')))['builds']['median']; kg = T_['kg']; used = T_['used']
    except Exception: kg, used = 8.4, 207
    tk = kg/(7650*ntr*npk*sw*sl); D.iron = dict(kg=kg, mean_leaf_stack_mm=tk*1e3)
    add('shim_iron', 'Shim steel', 'gradient', '#4d5661', 'shim', [0, 0, -1.75], [Box((rt+.003-(tmax+.012)/2+tk/2, 0, (k-(npk-1)/2)*sp), (tk, sw, sl)) for k in range(npk)], inst=[rotz(da*(i+.5)) for i in range(ntr)], count=ntr*npk, mass=kg, embed=['shim_trays'],
        mat='3 % silicon steel, not oriented, 0.102 mm leaves (Arnon 4), one leaf per step', proc='punched', dens=7650, locate='pocket, 50 x 60 mm', fix='snap lid', access='tray on the bench', insert='into the tray', clear_mm=0.5, why='%.1f kg in a typical build (tolerances/mc.json, %d of %d pockets used). Drawn here as an even %.1f mm in every pocket; the real stacks run from 0 to %.0f mm' % (kg, used, ntr*npk, tk*1e3, tmax*1e3))
    gmz = Lg
    add('grad_mounts', 'Gradient mounts', 'gradient', '#4a4f57', 'grad_in', [0, 0, 2.2], [Bar((P.R_BORE_WARM-.012+.0005, 0, gmz-.09), (P.R_BORE_WARM-.012+.0005, 0, gmz-.01), .080, .020, (0, 1, 0))][:0] + [Arc(D.g_ro+.0005, P.R_BORE_WARM-.0003, gmz-.09, gmz-.01, a-6, a+6) for a in (-135, -45, 45, 135)], inst=[rotz(0), rotz(0, 0, True)], count=8,
        mat='natural rubber 60 Shore A on 304 taper wedges', proc='bonded', dens=1500, locate='bore wall', fix='wedge drawn up by an M10 screw at the end face', access='both ends of the bore', insert='along z', clear_mm=0.5, why='Hold about a tonne of vibrating coil without passing the noise to the vessel')
    # ---------------- RF
    R = P.R_RF; Lb = D.L_bc/2
    add('rf_shield', 'RF shield', 'rf', '#c58a5a', 'rf_shield', [0, 0, 3.4], [Ring(P.R_RFSHIELD, P.R_RFSHIELD+.0035, -D.L_rs/2, D.L_rs/2)], mat='18 um copper on FR-4, slotted, on a 3.5 mm glass-epoxy tube', proc='etched foil laminated to a filament-wound tube', dens=1900, locate='spacer rings at each end of the gradient bore', fix='6 x M6 nylon at each end', access='ends', insert='along z', clear_mm=1e3*(D.g_ri-P.R_RFSHIELD-.0035), why='A mirror for 64 MHz that kilohertz gradients pass straight through')
    add('bore_liner', 'Patient bore tube and coil former', 'rf', '#f2f3f5', 'rf_coil', [0, 0, 4.1], [Ring(P.R_PATIENT, R-.0005, -D.L_ln/2, D.L_ln/2)], mat='E-glass / epoxy filament-wound tube, %.1f mm, UL 94 V-0' % (1e3*(R-.0005-P.R_PATIENT)), proc='filament wound, turned, gel coated inside', dens=1900, locate='in the bore ring at each end', fix='8 x M6 nylon per end', access='ends', insert='along z', clear_mm=20.0, why='The 60 cm wall the patient sees; carries the birdcage outside')
    zr_, Lr2 = D.L_ln/2-.002, D.L_rs/2-.005
    add('rf_spacers', 'RF shield spacer rings', 'rf', '#a08f6a', 'rf_shield', [0, 0, 3.0], [Ring(P.R_RFSHIELD+.0035, D.g_ri, *((Lr2-.020, Lr2) if sg > 0 else (-Lr2, .020-Lr2))) for sg in (1, -1)], count=2, mat='G-10 glass / epoxy, faced with 2 mm of rubber', proc='turned, slit once', dens=1850, locate='sprung into the bore of the gradient coil', fix='6 x M6 nylon at each end', access='ends', insert='along z with the shield', clear_mm=0, why='Hold the shield tube centred in the gradient coil')
    add('bore_rings', 'Bore tube rings', 'rf', '#a08f6a', 'covers', [0, 0, 4.4], [Arc(R-.0005, R+.016, zr_-.036, zr_, 0, 180), Arc(R-.0005, R+.016, zr_-.036, zr_, 180, 360)] + [q_ for a in (45, 135, 225, 315) for q_ in (Bar(pol(R+.010, a, zr_-.018), pol(P.R_BORE_WARM-.012, a, D.z_vo+.008), .050, .012, pol(1, a+90, 0)), Box(pol(P.R_BORE_WARM+.014, a, D.z_vo+.008), (.060, .060, .016), a))], inst=[rotz(0), rotz(0, 0, True)], count=2, mat='G-10 glass / epoxy', proc='ring wound and turned, four arms bonded', dens=1850, locate='spigot round the bore tube', fix='4 x M8 titanium per end into the vessel end plate', access='both ends, before the covers', insert='axially over the end of the bore tube', clear_mm=0, why='Carry the bore tube and the coil on it from the magnet vessel, not from the shaking gradient coil')
    add('bc_rungs', 'Birdcage rungs', 'rf', '#e0813a', 'rf_coil', [0, 0, 4.1], [Bar((R, 0, -Lb+.0202), (R, 0, Lb-.0202), .025, .001, (0, 1, 0))], inst=[rotz(360/D.n_rung*(i+.5)) for i in range(D.n_rung)], mat='C11000 copper strip, 25 x 1 mm', proc='sheared, silver plated', dens=8940, locate='milled flats on the bore tube', fix='nylon rivets, soldered to the end rings', access='outside of the bore tube on the bench', insert='radially on the bench', clear_mm=20, why='Sixteen rungs carry a sine of current round the bore: that makes a uniform rotating field')
    rings = [Arc(R-.0005, R+.0005, sg*Lb-.020, sg*Lb+.020, 360/D.n_rung*(i+.5)+1.0-360/D.n_rung/2, 360/D.n_rung*(i+.5)-1.0+360/D.n_rung/2) for sg in (1, -1) for i in range(D.n_rung)]
    add('bc_rings', 'Birdcage end rings', 'rf', '#e8955a', 'rf_coil', [0, 0, 4.1], rings, count=2*D.n_rung, embed=['bc_rungs', 'bc_caps'], mat='C11000 copper strip, 40 x 1 mm, segmented', proc='sheared, silver plated', dens=8940, locate='shoulder on the bore tube', fix='nylon rivets; solder', access='bench', insert='radially on the bench', clear_mm=20, why='Close the loop between rungs')
    add('bc_caps', 'Birdcage capacitors', 'rf', '#3b3f46', 'rf_coil', [0, 0, 4.1], [Box((R+.0055, 0, sg*Lb), (.010, .022, .022)) for sg in (1, -1)], inst=[rotz(360/D.n_rung*i) for i in range(D.n_rung)], count=2*D.n_rung, mat='porcelain multilayer', proc='bought', dens=4000, locate='solder pads', fix='solder with stress-relief tabs', access='bench', insert='radially on the bench', clear_mm=9, supplier='Kyocera AVX (ATC) 100E series, 7200 V', why='Tune the cage to 63.87 MHz: 32 of them, 111 pF each with 10 percent of trim (computed in analysis/rf), 1.5 kV peak')
    # ---------------- covers
    zc, Rc = D.z_vo + .16, D.r_voo + .085
    def funnel(z0, zf, R0, t):
        """trumpet mouth into a softly domed face, then a 90 mm radius round the rim; offset inwards by t for the back"""
        a_, b_ = (zf-z0)*1.05, zf-z0-.012; rf, o_ = .090, []
        o_ += [(R0+a_*(1-math.cos(math.radians(q_))), z0+b_*math.sin(math.radians(q_))) for q_ in range(0, 91, 6)]
        r_e = R0+a_; o_ += [(r_e+(Rc-rf-r_e)*k/5, zf-.012*(1-k/5)**2*0-.012+.012*math.sin(math.pi*k/5*.5)) for k in range(1, 5)]
        o_ += [(Rc-rf+rf*math.sin(math.radians(q_)), zf-rf+rf*math.cos(math.radians(q_))) for q_ in range(0, 91, 10)] + [(Rc, D.z_vo+.045)]
        out = []
        for k, (x, z) in enumerate(o_):                       # inward normal offset
            x0, z0_ = o_[max(k-1, 0)]; x1, z1_ = o_[min(k+1, len(o_)-1)]; n_ = math.hypot(x1-x0, z1_-z0_) or 1
            out.append((x+t*(z1_-z0_)/n_, z-t*(x1-x0)/n_) if x1 >= x0 and k < 16 else (x-t*abs(z1_-z0_)/n_, z-t*abs(x1-x0)/n_))
        return o_ + out[::-1]
    zl = D.L_ln/2 + .005
    R_ = P.R_PATIENT; kb_ = R_/.300      # as low as the bridge goes with 7.3 mm under its rails and 4 mm at its lower corners
    yb = -round(min(math.sqrt((R_-.0073)**2-(kb_*.11+.010)**2)-.032, math.sqrt((R_-.0041)**2-(kb_*.15)**2)-.020), 3)
    kbr, ybf = kb_*.11, -math.sqrt((P.R_BORE_WARM+.055)**2-(kb_*.11+.02)**2); ybr = (yb-.020+ybf)/2       # brackets of the table bridge, and their slots in the covers
    add('cover_front', 'Front cover', 'patient', PL, 'covers', [0, 0, 3.6], [Rev(funnel(zl, zc, P.R_PATIENT, .005))], cuts=[Box((sx*kbr, ybr, 1*(D.z_vo+.0125)), (.046, yb-ybf+.02, .031)) for sx in (1, -1)], mat='glass-reinforced polyester, 5 mm, RAL 9003 gel coat', proc='resin transfer moulded in two halves', dens=1700, locate='bore tube rim and four studs on the vessel', fix='quarter-turn latches, no steel', access='front', insert='axially', clear_mm=10, why='Flared mouth: easier to enter, less like a tunnel')
    add('cover_rear', 'Rear cover', 'patient', PL, 'covers', [0, 0, -3.0], [Rev([(r, -z) for r, z in reversed(funnel(zl, zc, P.R_PATIENT, .005))])], cuts=[Box((sx*kbr, ybr, -1*(D.z_vo+.0125)), (.046, yb-ybf+.02, .031)) for sx in (1, -1)], mat='glass-reinforced polyester, 5 mm', proc='resin transfer moulded in two halves', dens=1700, locate='bore tube rim and four studs', fix='quarter-turn latches', access='rear', insert='axially', clear_mm=10, why='Closes the service end; hides the shim slots')
    from shapely.geometry import Polygon as Pg_, LineString as Ls_
    rs_ = .5*(P.R_BORE_WARM+Rc); zi_ = Ls_([(rs_, zl), (rs_, zc+.05)]).intersection(Pg_(funnel(zl, zc, P.R_PATIENT, .005))).bounds[1]
    add('cover_studs', 'Cover studs', 'patient', '#97a3ad', 'covers', [0, 0, 2.6], [Tube(pol(rs_, a, D.z_vo), pol(rs_, a, zi_), .012) for a in (30, 150, 210, 330)], inst=[rotz(0), rotz(0, 0, True)], count=8, embed=['cover_front', 'cover_rear'], mat='glass-filled PA66, brass thread', proc='bought spacer, cut to length', dens=1500, locate='tapped blocks on the vessel end plate', fix='M8 stud in the plate, quarter-turn latch in the cover', access='both ends', insert='axially', clear_mm=5, why='Carry the covers on the magnet vessel')
    zb = D.z_vo + .0445; bump = lambda u: (lambda q: q*q*(3-2*q))(max(0., 1-u*u))      # flat at the top and at the foot, so the spline through it does not ring
    zmid, zw = (D.z_ch+D.z_nk)/2, min(zb-.04, abs(D.z_ch-D.z_nk)/2+.52); am = 90-D.th_ch/2
    H_ = .26*min(1., D.r_voo/.985)
    def rs(a_, z): return Rc + H_*bump((a_-am)/58)*bump((z-zmid)/zw)
    grid = [[pol(rs(a_, z), a_, z) for z in [-zb+2*zb*k/32 for k in range(33)]] for a_ in [-38+256*i_/52 for i_ in range(53)]]
    add('cover_barrel', 'Barrel cover', 'patient', '#dfe3e7', 'covers', [0, .55, 0], [Skin(grid, .005)], count=3, cuts=[Tube(along(D.r_voo+.02), along(D.r_voo+.9), rv+.034)]+nk_tube(D.r_voo+.02, D.r_voo+.9, rvn+.026), mat='glass-reinforced polyester, 5 mm', proc='resin transfer moulded, two sides and a hood', dens=1700, locate='rebates on front and rear covers', fix='quarter-turn latches', access='sides', insert='hood from above, sides sideways', clear_mm=4, why='Hides the vessel and the two turrets. Every piece lifts off for service; the underside is open for the feet')
    # ---------------- patient table
    zt0 = zc + .10; kb = P.R_PATIENT/.300
    add('bridge', 'Table bridge in the bore', 'patient', '#9fb2c1', 'table', [0, -.0, 2.6], [Box((0, yb-.010, .0), (kb*.300, .020, 2*zc-.02)), Box((-kb*.11, yb-.026, 0), (.020, .012, 2*zl-.03)), Box((kb*.11, yb-.026, 0), (.020, .012, 2*zl-.03))] + [Box((sx*kb*.12, yb+.002, 0), (.030, .004, 2*zc-.02)) for sx in (1, -1)], mat='carbon-free glass / epoxy sandwich, PMI foam core', proc='press moulded', dens=900, locate='brackets from the vessel end plates, through a slot under each funnel', fix='4 x M10 titanium', access='both ends', insert='along z', clear_mm=5, why='Rail the tabletop rolls on. It rests on the vessel, not on the bore tube, so the patient is not shaken by the gradient coil')
    add('bridge_brackets', 'Bridge brackets', 'patient', '#97a3ad', 'table', [0, 0, 2.2], [Box((sx*kbr, ybr, D.z_vo+.0125), (.040, yb-.020-ybf, .025)) for sx in (1, -1)], inst=[rotz(0), rotz(0, 0, True)], count=4, mat='EN AW-6082-T6', proc='milled', dens=2700, locate='dowels on the vessel end plate', fix='4 x M10 titanium', access='both ends', insert='axially, before the covers, whose two halves close round them', clear_mm=3, why='Carry the table bridge on the magnet vessel')
    add('tabletop', 'Tabletop', 'patient', '#2f4a63', 'table', [0, .35, 2.6], [Box((0, yb+.022, zt0+1.15), (kb*.370, .036, 2.30)), Box((-kb*.177, yb+.047, zt0+1.15), (.016, .014, 2.30)), Box((kb*.177, yb+.047, zt0+1.15), (.016, .014, 2.30))], mat='glass / epoxy skins on PMI foam', proc='press moulded', dens=450, locate='slides on two polyethylene strips on the bridge and the pedestal', fix='belt clamp', access='front', insert='along z', clear_mm=2, why='Carries up to 200 kg into the bore, 2.0 m of travel')
    add('pedestal', 'Table pedestal', 'patient', '#c9d1d8', 'table', [0, 0, 2.6], [Box((0, yb-.060, zt0+1.12), (.44, .10, 2.10))] + [Box((sx*kb*.12, yb-.003, zt0+1.12), (.030, .014, 2.10)) for sx in (1, -1)] + [ Box((0, (yb-.110+D.floor+.06)/2, zt0+1.12), (.34, yb-.110-D.floor-.06, .60)), Box((0, D.floor+.03, zt0+1.05), (.60, .06, 1.70))], mat='EN AW-6082-T6 frame, 316 fasteners', proc='welded, anodised', dens=500, locate='floor anchors and docking pins on the vessel foot', fix='4 x M12 floor anchors', access='all round', insert='wheeled in from the front', clear_mm=30, why='Lifts the patient and houses the drive motor, kept 1.2 m or more from the bore')
    # ---------------- feet
    xf = .609*D.r_voo; yf = -math.sqrt(D.r_voo**2 - xf**2); Zf = min(.38, D.z_vo-.47) if D.z_vo > .70 else D.z_vo*.4
    fp = [Box((s*xf, (D.floor+.045+yf+.025)/2, 0), (.20, yf+.025-D.floor-.045, .22)) for s in (1, -1)]
    # doubler plates where the weight enters and leaves the vacuum shell, laid out as in analysis/structure/shell_loads.py
    ang = lambda x: math.degrees(math.acos(x/D.r_voo)); f1, f2 = -ang(xf-.10)-7, -ang(xf+.10)+7; dbl = [Arc(D.r_voo, D.r_voo+D.t_dbl, zq_-.18, zq_+.18, *t_) for zq_ in (Zf, -Zf) for t_ in ((f1, f2), (180-f2, 180-f1))]
    rm_ = D.r_voo-D.t_vo/2; dth = math.degrees(math.acos(ri_a/rm_)); ht_ = math.degrees(.0345/math.sin(math.radians(dth))/rm_)*.8+3; hz_ = .0345/math.cos(math.radians(D.strap['tilt_deg']))+.02; zp_ = z_i+dzs*math.sqrt(rm_**2-ri_a**2)/Ls
    for a_ in (45+dth, 135-dth, 225+dth, 315-dth): dbl += [Arc(D.r_voo, D.r_voo+D.t_dbl, q_-hz_, q_+hz_, a_-ht_, a_+ht_) for q_ in (zp_, -zp_)]
    add('doublers', 'Doubler plates', 'cryostat', '#8f9aa5', 'vac_shell', [0, -.1, 0], dbl, count=len(dbl), embed=['vac_shell'], cuts=ports_, mat='304L stainless, %.0f mm' % (D.t_dbl*1e3), proc='rolled to the shell, laser cut with round corners', dens=8000, locate='marked on the shell', fix='6 mm fillet weld, left open for 10 mm at one corner so that no helium hides under the plate in the leak test', access='outside', insert='laid on', clear_mm=0, why='The weight enters the thin vacuum shell at eight strap ports and leaves it at four feet. These plates spread it there')
    add('feet', 'Vessel feet', 'services', '#7f8a94', 'feet', [0, -.35, 0], fp, inst=[rotz(0, Zf), rotz(0, -Zf)], count=4, cuts=[Tube((0, 0, -.2), (0, 0, .2), D.r_voo+D.t_dbl+.0002)], embed=['doublers'], mat='304L stainless weldment, 12 mm plate', proc='laser cut, welded; tops bored to the shell radius', dens=2600, locate='bored saddle against the doubler plate', fix='10 mm fillet weld to the doubler plate', access='from below, vessel on cradle', insert='upward', clear_mm=1, why='Carry the whole magnet to the floor')
    add('pads', 'Isolation pads', 'services', '#2f3338', 'feet', [0, -.5, 0], [Box((s*xf, D.floor+.0225, 0), (.24, .045, .26)) for s in (1, -1)], inst=[rotz(0, Zf), rotz(0, -Zf)], count=4, mat='nitrile/cork-steel sandwich pad', proc='bought', dens=1600, locate='recess in the foot plate', fix='4 x M20 floor anchors through the foot', access='sides', insert='slid under with the magnet jacked', clear_mm=5, why='Keep building vibration out and gradient noise in')
    D.along, D.d = along, d
    for p in A:                      # a negative size draws as an inside-out block on the page and is easy to miss
        for q in list(p.prims) + list(p.cuts or []):
            if q[0] == 'box' and min(q[2]) <= 0 or q[0] == 'tube' and not q[3] > q[4] >= 0: raise ValueError('%s has a part of zero or negative size: %s' % (p.id, q[:4]))
    return A, D
