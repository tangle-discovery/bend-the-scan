"""50 K shield and foil blankets: outer blanket of 30 sheets, aluminium shield with rivets, screws and copper braids, inner blanket of 10 sheets.
The blankets are laid in two panels: the large one ends with ragged, torn edges at the opening of the picture, the other one covers the quarter that is taken away."""
from kit import *
from scipy.spatial import Delaunay
rng = np.random.default_rng(7)
NF, NH, NB, NHB, NHE = 30, 10, 9, 4, 6                                    # sheets drawn: outer blanket, inner blanket, outer bore, inner bore, inner ends
NET = lambda k: k % 3 == 1
SC = (130.4, 209.3)                                                       # cut of the shield metal
def gaps(n): w = rng.choice([.05, .3, .8, 1.5, 3.2], n, p=[.3, .22, .2, .15, .13]); w[0] = max(w[0], .3); return w/w.mean()                 # some sheets touch, some gaps are three times wider
WF, WH, WB, WHB, WHE = (gaps(n) for n in (NF, NH, NB, NHB, NHE))
PA = [125.7+(NF-1-k)*.15+rng.uniform(-.55, .6)-.35*NET(k) for k in range(NF)]; PB = [212.5-(NF-1-k)*.09+rng.uniform(-.5, .4)+.3*NET(k) for k in range(NF)]   # mean edge of sheet k (0 = next to the shield), scattered by some 10 mm
SEAMS = (0., 128.2, 231.8); RIBS = (22., 150., 209.72, 255., 285., 335.); SPL = (128.1, 308.1); ERIB = (209.8, 340., 25., 80., 255., 165.)
FL = at(rx=180); RZ = lambda a: at(rz=a)
HOLE = [(70., 100., 195.), (90., -337.7, 150.), (110., -337.7, 150.)]; TIEA = (18., 162., 198., 342.)
ss = lambda x: (lambda t: t*t*(3-2*t))(np.clip(x, 0, 1))
def da(a, a0): return (np.asarray(a)-a0+180) % 360-180
def noise(na, L0, L1, step):
    """random field over angle (periodic) and length, values -1 to 1, with creases"""
    n1 = int((L1-L0)/step)+3; G = rng.uniform(-1, 1, (na, n1))
    def f(a, z):
        u = (np.asarray(a, float) % 360)/360*na; v = np.clip((np.asarray(z, float)-L0)/step, 0, n1-1.001); i = u.astype(int); j = v.astype(int); s, t = ss(u-i), ss(v-j); i = i % na; I = (i+1) % na
        return G[i, j]*(1-s)*(1-t)+G[I, j]*s*(1-t)+G[i, j+1]*(1-s)*t+G[I, j+1]*s*t
    return f
def skin(X0, X1):
    """closed skin between two open grids"""
    na, nb = X0.shape[:2]; g = np.arange(na*nb).reshape(na, nb); a, b, c, d = g[:-1, :-1].ravel(), g[1:, :-1].ravel(), g[1:, 1:].ravel(), g[:-1, 1:].ravel(); return thick(X0.reshape(-1, 3), X1.reshape(-1, 3), np.concatenate([np.c_[a, b, c], np.c_[a, c, d]]))
def thick(X0, X1, T):
    """closed solid from one triangle net and two sets of points; walls along every open edge"""
    T = np.array(T)
    for _ in range(3):                                                     # a corner that only hangs on a point gets its own point
        E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]); N = len(X0); key = E[:, 0]*N+E[:, 1]; O = E[~np.isin(key, E[:, 1]*N+E[:, 0])]; v, c = np.unique(O[:, 0], return_counts=True); bad = v[c > 1]
        if not len(bad): break
        for q in bad:
            I = list(np.where((T == q).any(1))[0]); fans = []
            while I:
                fan = [I.pop()]; grow = True
                while grow:
                    grow = False
                    for i in list(I):
                        if any(len(set(T[i]) & set(T[j])) > 1 for j in fan): fan.append(i); I.remove(i); grow = True
                fans.append(fan)
            for fan in fans[1:]: X0 = np.vstack([X0, X0[q]]); X1 = np.vstack([X1, X1[q]]); R_ = T[fan]; R_[R_ == q] = len(X0)-1; T[fan] = R_
    use = np.unique(T); m = np.full(len(X0), -1); m[use] = np.arange(len(use)); T = m[T]; X0, X1 = X0[use], X1[use]; N = len(use); E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]); key = E[:, 0]*N+E[:, 1]; O = E[~np.isin(key, E[:, 1]*N+E[:, 0])]; a, b = O[:, 0], O[:, 1]
    F = np.concatenate([T+N, T[:, ::-1], np.c_[a, b, b+N], np.c_[a, b+N, a+N]]).astype('u4'); V = np.concatenate([X0, X1]).astype('f4'); M = Manifold(Mesh(V, F)); M = M if M.volume() > 0 else Manifold(Mesh(V, F[:, ::-1]))
    if M.status() != m3.Error.NoError: raise ValueError('sheet not closed %s' % M.status())
    return M
def rag(ang, length0, length1, tears, amp=5., mm=16.5):
    """a torn edge: function of the length coordinate -> angle; every 9 to 14 mm a point, slow lobes, sharp tears"""
    z = [length0]
    while z[-1] < length1-14: z.append(z[-1]+rng.uniform(9, 19))
    z = np.array(z+[length1]); L_ = length1-length0; g = lambda st: np.interp(z, np.arange(length0-st, length1+2*st, st), rng.uniform(-1, 1, len(np.arange(length0-st, length1+2*st, st)))); d = amp*g(170.)+amp*.55*g(45.)+amp*.4*rng.uniform(-1, 1, len(z))
    for _ in range(tears): c = rng.uniform(length0+.05*L_, length1-.05*L_); i = np.argmin(abs(z-c)); d[i] -= rng.uniform(14, 42); d[max(0, i-1)] += rng.uniform(0, 6)
    return z, ang, d/mm
class Stack:
    """a pack of sheets over one grid. kind 'shell': height = radius, second coordinate = z; kind 'end': height = z, second coordinate = radius (mz = -1: service end). fields(a, b) gives the heights of all under sides"""
    def __init__(s, kind, A, B, fields, n, mz=1, sign=1):
        s.kind, s.A, s.B, s.f, s.n, s.mz, s.sign = kind, np.asarray(A), np.asarray(B), fields, n, mz, sign; AA, BB = np.meshgrid(s.A, s.B, indexing='ij'); s.AA, s.BB, s.H = AA, BB, fields(AA, BB)
    def xyz(s, a, b, h): c, d = np.cos(np.radians(a)), np.sin(np.radians(a)); return np.stack([h*c, h*d, b], -1) if s.kind == 'shell' else np.stack([b*c, b*d, s.mz*h], -1)
    def main(s, k, t, b0, b1, ea, eb, curl):
        """large panel with torn edges. ea, eb: rag() at the end and at the start of the grid"""
        na, nb = s.AA.shape; BB = s.BB.copy(); BB[:, 0] = b0; BB[:, -1] = b1; g = np.arange(na*nb).reshape(na, nb); a, b, c, d = g[:-1, :-1].ravel(), g[1:, :-1].ravel(), g[1:, 1:].ravel(), g[:-1, 1:].ravel(); T = [np.c_[a, b, c], np.c_[a, c, d]]; pa, pb, ph = [s.AA.ravel()], [BB.ravel()], [s.H[k].ravel()]; n = na*nb
        for side, col, sg in ((ea, na-1, 1), (eb, 0, -1)):
            z, ang, dv = side
            mm = 16.4 if s.kind == 'shell' and s.B[0] < 0 and s.H[0][0, 0] > 700 else 8.1 if s.kind == 'shell' else 12.; a0 = s.A[col]; e = ang+(360 if sg > 0 else 0)+sg*dv*(16.5/mm if False else 1); q, w = [], []
            for f_, st in ((.35, 60.), (.7, 30.)):
                zz = np.linspace(b0, b1, max(4, int((b1-b0)/st))); zz[1:-1] += rng.uniform(-.25, .25, len(zz)-2)*st; q.append(a0+f_*(np.interp(zz, z, e)-a0)); w.append(zz)
            q.append(e); w.append(z); q, w = np.concatenate(q), np.concatenate(w); idx = g[col]; Pa = np.r_[np.full(nb, a0), q]; Pb = np.r_[BB[col], w]; D = Delaunay(np.c_[Pa*mm, Pb]).simplices; ca, cb = Pa[D].mean(1), Pb[D].mean(1); D = D[sg*(np.interp(cb, z, e)-ca) > 0]
            ar = (Pa[D[:, 1]]-Pa[D[:, 0]])*(Pb[D[:, 2]]-Pb[D[:, 0]])-(Pa[D[:, 2]]-Pa[D[:, 0]])*(Pb[D[:, 1]]-Pb[D[:, 0]]); D = D[abs(ar) > 1e-6]; ar = ar[abs(ar) > 1e-6]; D[ar < 0] = D[ar < 0][:, ::-1]; M = np.r_[idx, n+np.arange(len(q))]; T.append(M[D]); x = np.clip((q-a0)/(np.interp(w, z, e)-a0), 0, 1); pa.append(q); pb.append(w); ph.append(s.f(q, w, k)+s.sign*curl(w, sg, x)); n += len(q)
        pa, pb, ph = np.concatenate(pa), np.concatenate(pb), np.concatenate(ph); return thick(s.xyz(pa, pb, ph), s.xyz(pa, pb, ph+s.sign*t), np.concatenate(T))
    def panel(s, k, t, b0, b1, a0, a1, inner, nb=12):
        a, b = np.meshgrid(np.r_[a0, inner, a1], np.linspace(b0, b1, nb), indexing='ij'); h = s.f(a, b, k); return skin(s.xyz(a, b, h), s.xyz(a, b, h+s.sign*t))
    def h(s, k, a, b):
        """height at any place; on the large panel on the very triangles of the sheet"""
        a = np.asarray(a, float) % 360; b = np.asarray(b, float); a = np.where(a < s.A[0], a+360, a); ins = a <= s.A[-1]; A_ = np.clip(a, s.A[0], s.A[-1]); i = np.clip(np.searchsorted(s.A, A_, 'right')-1, 0, len(s.A)-2); j = np.clip(np.searchsorted(s.B, b, 'right')-1, 0, len(s.B)-2); u = (A_-s.A[i])/(s.A[i+1]-s.A[i]); v = np.clip((b-s.B[j])/(s.B[j+1]-s.B[j]), 0, 1); H = s.H[k]
        p, q, r, t = H[i, j], H[i+1, j], H[i+1, j+1], H[i, j+1]; o = np.where(u >= v, p+u*(q-p)+v*(r-q), p+v*(t-p)+u*(r-t)); return np.where(ins, o, s.f(a, b, k))
    def frame(s, k, a, b, off=0., turn=0.):
        """place on the sheet: z away from it, x round the circle, turned by `turn`"""
        dA = math.degrees(5/(945. if s.kind == 'shell' else b)); P = [s.xyz(np.float64(a+x*dA), np.float64(b+y*5), s.h(k, a+x*dA, b+y*5)) for x, y in ((-1, 0), (1, 0), (0, -1), (0, 1))]; u, v = P[1]-P[0], P[3]-P[2]; w = np.cross(u, v); ref = np.array(pol(1, a)) if s.kind == 'shell' else np.array([0, 0, s.mz]); w = w if w@ref > 0 else -w
        return frame(s.xyz(np.float64(a), np.float64(b), s.h(k, a, b))+w/np.linalg.norm(w)*off, w, u)@at(rz=turn)
    def patch(s, k, pa, pb, off, t): a, b = np.meshgrid(pa, pb, indexing='ij'); h = s.h(k, a, b)+off; return skin(s.xyz(a, b, h), s.xyz(a, b, h+t))
def slot(poly, r0, r1): return wrap(plate([(math.radians(a)*r0, z) for a, z in poly], r1-r0), r0, 30.)
def four(poly): return [[(f(a), s*z) for a, z in poly] for f in (lambda a: a, lambda a: 180-a, lambda a: 180+a, lambda a: 360-a) for s in (1, -1)]
LUGP = [(42.7, 794), (47.3, 794), (47.3, 758.5), (52.5, 728.5), (52.5, 679.2), (48.4, 703.5), (42.7, 703.5)]        # hole of the old model for lug and strap
BLKP = [(42.2, 796), (48.2, 796), (61.5, 700), (61.5, 640), (56, 640), (42.2, 706)]                                # the strap leaves the blanket further out
def tap(r, a, z, r0, r1, n=0): return cyl(r, r0, r1, n=n or 60).transform(frame((0, 0, z), pol(1, a), (0, 0, 1))[:3])
def flat_rivet(d, l, hd=None, hh=None): hd = hd or d; hh = hh or .28*d; return rev([(0, -l), (d/2, -l), (d/2, 0), (hd, 0), (hd*.93, hh*.55), (hd*.55, hh), (hd*.28, hh), (hd*.2, hh*.6), (0, hh*.6)], 12)
def onsh(a, z, r=933., turn=0.): return frame(pol(r, a, z), pol(1, a), (-math.sin(math.radians(a)), math.cos(math.radians(a)), 0))@at(rz=turn)
def build(): S = Sub('shields', 'shield'); shield(S); blankets(S); return S
# ------------------------------------------------------------------ the metal
def shield(S):
    lug = [slot(p, 924, 936) for p in four(LUGP)]; th = [tap(150, a, z, 900, 1000) for a, z in ((70, 100), (90, -337.7), (110, -337.7))]
    VENT = [(a, z) for a in (12, 38, 115, 142, 172, 194, 218, 246, 270, 300, 322, 350) for z in (-560, -200, 200, 560) if not (a == 115 and z == -200)]
    cuth = union(lug+th+[box(60, 10, 30, (0, 0, 0), 4.9).transform(onsh(a, z, 930, 90)[:3]) for a, z in VENT]); names = ('right', 'top left', 'bottom left')
    for i, (a0, a1) in enumerate(((0, 128.2), (128.2, 231.8), (231.8, 360))): S.add('stave_%d' % (i+1), arc(927, 933, -804, 804, a0+.06, a1-.06)-cuth, 'alu_sheet', name='50 K shield, stave '+names[i], why='1100 aluminium 6 mm, rolled; takes the heat of the room before it reaches the helium; in three staves so that it can be laid round the straps, gap 2 mm (assumed)', cut=SC)
    hw = math.degrees(29/933); S.add('seam_strip', arc(933.02, 934.5, -640, 640, -hw, hw), 'alu_milled', [RZ(a) for a in SEAMS], 'Overlap strip on the stave seam', 'closes the slit between two staves; 1.5 mm, riveted', cut=SC)
    S.add('seam_strip_end', arc(933.02, 934.5, 650, 676, -hw, hw)+arc(933.02, 934.5, 650, 770, -hw, -hw*.25), 'alu_milled', [RZ(a)@at(rx=x) for a in SEAMS for x in (0, 180)], 'Overlap strip, end piece', 'notched beside the strap slot', cut=SC)
    rv = flat_rivet(4, 7.2, 4.1, 1.15); ra = math.degrees(20.5/933); RV = [onsh(a+s*ra, z, 934.5) for a in SEAMS for s in (-1, 1) for z in np.arange(-620, 621, 40)]+[onsh(a+s*ra, x*z, 934.5) for a in SEAMS for x in (-1, 1) for s, z in ((-1, 663), (1, 663), (-x, 700), (-x, 735), (-x, 760))]
    S.add('stiff_angle', arc(933.02, 934.6, -770, 770, 0, .95)+arc(933.02, 941.5, -770, 770, .86, .95), 'alu_milled', [RZ(a-.42) for a in RIBS], 'Stiffening angle', 'stops the rolled shell from drumming when the gradients pulse; 16 x 8.5 x 1.6 mm (assumed)', cut=SC); RV += [onsh(a, z, 934.6) for a in RIBS for z in np.arange(-750, 751, 60)]
    clip = box(1.5, 20, 26, (933.78, 0, 792.5))+box(25.5, 20, 1.5, (921.8, 0, 804.77)); CA = [a for a in np.arange(4.5, 360, 9) if all(abs(da(a, x)) > 2.6 for x in SEAMS+TIEA+RIBS+(209.8,)+SPL) and all(abs(da(-a, x)) > 2.6 for x in SEAMS+TIEA+RIBS) and not any(41 < f < 49.5 for f in (a, 180-a, a-180, 360-a))]; E = [Q@RZ(a) for Q in (np.eye(4), FL) for a in CA]
    S.add('corner_clip', clip, 'alu_sheet', E, 'Corner clip', 'joins end plate and shell, bent from 1.5 mm sheet', cut=SC); RV += [M@at(934.55, y, 788, ry=90) for M in E for y in (-6, 6)]
    S.add('rivet_shell', rv, 'alu_milled', RV, 'Blind rivet 4 x 8', 'rows on seams, angles and clips; pitch 40 to 60 mm (assumed)', cut=SC); S.add('rivet_end', flat_rivet(4, 6, 4.1, 1.15), 'alu_milled', [M@at(913, y, 805.53) for M in E for y in (-6, 6)], 'Blind rivet 4 x 6, end plate', 'holds the corner clips on the end plate', cut=SC)
    # end plates in halves
    g = box(2, 2000, 30, (0, 0, 801.5)).transform(RZ(SPL[0]-90)[:3]); ev = [(a, 700) for a in (15, 45, 100, 150, 178, 195, 225, 270, 315)]; scr = [(r, s*20) for r in range(500, 910, 56) for s in (-1, 1)]; SP = [Q@RZ(a) for Q in (np.eye(4), FL) for a in SPL]
    ep = ring(469.3, 926.6, 799, 804)-g-union([box(60, 10, 30, (0, 0, 0), 4.9).transform((RZ(a)@at(r, 0, 801))[:3]) for a, r in ev]+[cyl(1.7, 798, 805, n=10).transform((RZ(a)@at(r, y))[:3]) for a in SPL for r, y in scr])
    for i, h in enumerate(sorted(ep.decompose(), key=lambda m: -m.volume())[:2]): S.add('end_plate_half_%d' % (i+1), h, 'alu_sheet', [np.eye(4), FL], '50 K shield end plate, half %d' % (i+1), '1100 aluminium 5 mm; two halves with a slit, so that no eddy current can run right round', cut=SC)
    S.add('splice_strip', plate([(473, -26), (905, -26), (905, 26), (473, 26)], 1.5, [(r, y, 2.2) for r, y in scr], 804.02, r=5), 'alu_milled', SP, 'Splice strip', 'bridges the slit of the end plate; varnished on one side as insulation (assumed)', cut=SC)
    S.add('splice_washer', washer(4, .5, 4.4), 'zinc', [M@at(r, y, 805.53) for M in SP for r, y in scr], 'Washer 4', 'under the splice screw', cut=SC); S.add('splice_screw', bolt(4, 6, 'button'), 'bolt', [M@at(r, y, 806.03) for M in SP for r, y in scr], 'M4 x 6 button head screw', 'holds the splice strip', cut=SC)
    S.add('end_angle', box(400, 14, 1.5, (690, -6.2, 804.78))+box(400, 1.5, 7, (690, 0, 807.53)), 'alu_milled', [Q@RZ(a) for Q in (np.eye(4), FL) for a in ERIB], 'Radial stiffening angle', 'keeps the end plate flat', cut=SC); S.add('rivet_end_angle', flat_rivet(4, 6, 4.1, 1.15), 'alu_milled', [Q@RZ(a)@at(r, -7.5, 805.55) for Q in (np.eye(4), FL) for a in ERIB for r in range(510, 880, 60)], 'Blind rivet, radial angle', 'pitch 60 mm (assumed)', cut=SC)
    x, y = np.meshgrid(np.linspace(-34, 34, 9), np.linspace(-14, 17, 9), indexing='ij'); h = 2.2*ss((6-y)/20)*(1+.25*np.sin(x/9))+.12; VP = [onsh(a, z, 933.05, 90) for a, z in VENT]+[Q@RZ(a)@at(r, 0, 804.05) for Q in (np.eye(4), FL) for a, r in ev]
    S.add('vent_flap', skin(np.stack([x, y, h], -1), np.stack([x, y, h+.25], -1)), 'foil', VP, 'Foil flap on a vent slot', 'lets the gas out when the vessel is pumped, but no heat radiation in', cut=SC); S.add('vent_flap_tape', box(66, 11, .12, (0, 11, .5)), 'alu_sheet', VP, 'Tape hinge of the flap', 'aluminium tape', cut=SC)
    # bore tube with slit
    sa = 143.9; zz = [i*103. for i in range(-7, 8)]; bh = [(sa+s*1.75, z+q) for s in (-1, 1) for z in zz for q in (-38, -13, 13, 38)]; CS = [Q@RZ(a) for Q in (np.eye(4), FL) for a in range(2, 360, 45)]
    S.add('bore_tube', ring(466, 469, -804, 804)-box(20, 3, 1700, (467, 0, 0)).transform(RZ(sa)[:3])-union([cyl(1.3, 0, 12, n=8).transform(frame(pol(462, a, z), pol(1, a))[:3]) for a, z in bh]), 'alu_sheet', name='50 K shield, bore tube', why='6061 aluminium 3 mm; slit lengthwise so that the gradient coil cannot drive a current round it', cut='shield_bore')
    S.add('bore_strip', arc(469.03, 470.03, -50, 50, -2.5, 2.5), 'g10', [at(0, 0, z, rz=sa) for z in zz], 'Glass-epoxy strip over the slit', '100 mm pieces, 3 mm apart: joins the edges, carries no current', cut='shield_bore'); S.add('bore_rivet', flat_rivet(2.4, 4.1, 2.5, .7), 'brass', [frame(pol(470.05, a, z), pol(1, a)) for a, z in bh], 'Brass rivet 2.4', 'holds the glass-epoxy strip', cut='shield_bore')
    S.add('bore_collar', arc(463.5, 465.9, 792, 804, 0, 40)+arc(463.5, 478, 804.05, 805.4, 0, 40), 'alu_sheet', CS, 'Bore collar segment', 'closes the corner between bore tube and end plate', cut='shield_bore'); S.add('bore_collar_rivet', flat_rivet(3, 5, 3, .8), 'alu_milled', [M@RZ(d)@at(473.2, 0, 805.45) for M in CS for d in (5, 15, 25, 35)], 'Blind rivet 3', 'holds the bore collar', cut='shield_bore')
    # openings of turret and necks
    for nm, a, z, ri, top, ro in (('coldhead', 70., 100., 95., 962., 163.), ('neck1', 90., -337.7, 83., 951., 160.), ('neck2', 110., -337.7, 83., 951., 160.)):
        F = frame((0, 0, z), pol(1, a), (0, 0, 1)); m = 32 if nm == 'coldhead' else 24; t = (np.arange(m)+.5)*2*math.pi/m; S.add('saddle_'+nm, ring(933.02, 934.8, -600, 600) ^ (tap(ro, a, z, 880, 1000, 72)-tap(ri, a, z, 870, 1100, 60)), 'alu_sheet', name='Saddle flange, '+nm, why='closes the 300 mm assembly hole of the shield round the tube', cut=SC)
        S.add('chimney_'+nm, ((tap(ri+2, a, z, 905, top, 60)+tap(ri+13, a, z, top, top+2, 60))-tap(ri, a, z, 900, top+5, 60))-cyl(934.85, -700, 700, n=240), 'alu_sheet', name='Short chimney with lip, '+nm, why='stops room-temperature radiation that comes down the gap round the tube', cut=SC)
        S.add('rivet_saddle_'+nm, rv, 'alu_milled', [onsh(a+math.degrees(math.asin((ro-5.5)*math.sin(q)/934.8)), z+(ro-5.5)*math.cos(q), 934.8) for q in t], 'Blind rivet, saddle flange '+nm, 'on a circle round the opening', cut=SC); q = np.arange(150)*2*math.pi/150; aa = math.radians(a)+np.arcsin((ri+2)*np.sin(q)/934.8); S.add('weld_chimney_'+nm, weld(np.c_[934.9*np.cos(aa), 934.9*np.sin(aa), z+(ri+2)*np.cos(q)], 5, True, 4), 'weld', name='Weld, chimney '+nm, why='chimney to saddle flange', cut=SC)
        S.add('chimney_rivet_'+nm, flat_rivet(3, 2.2, 3, .8), 'alu_milled', [F@RZ(q*30.)@at(ri+8, 0, top+2) for q in range(12)], 'Rivet, chimney lip '+nm, 'holds the foil cuff on the lip', cut=SC)
        A, R = np.meshgrid(np.r_[np.arange(0, 359, 5.), 359.6], np.linspace(ri+.6, 142 if nm != 'coldhead' else 118, 7), indexing='ij'); h = rng.uniform(-.28, .28, A.shape); h[-1] = h[0]; h = h-(R-ri)**2*.0002*(1+.35*np.cos(np.radians(A*11))); X = lambda o: np.stack([R*np.cos(np.radians(A)), R*np.sin(np.radians(A)), h+o], -1)
        S.add('cuff_'+nm, skin(X(0), X(.3)), 'foil', [F@at(0, 0, top+3.2+q*.9, rz=q*47) for q in range(3)] if nm != 'coldhead' else [F@at(0, 0, 951+q*.9, rz=q*47) for q in range(2)], 'Foil cuff, '+nm, 'carries the blanket on to the chimney', cut=SC)
    braids(S); lugs(S); straps_and_sensors(S)
    for a in [p['id'] for p in S.parts if 'rivet' in p['id'] or 'screw' in p['id']]:
        for b in [p['id'] for p in S.parts if p['id'].startswith(('stave', 'seam_strip', 'stiff', 'corner', 'end_plate', 'end_angle', 'splice_strip', 'bore_tube', 'bore_strip', 'bore_collar', 'saddle', 'chimney', 'cuff', 'crimp', 'pad', 'braid', 'tie_lug'))]: S.fit(a, b)
def braids(S):
    """copper braids from a clamp ring on the chimney of the cold head's first stage down to the shield"""
    F = frame((0, 0, 100), pol(1, 70), (0, 0, 1)); h0 = 976.; T = [22.5+45*i for i in range(8)]; rg = ring(92, 112, h0, h0+11)-box(400, 1.6, 30, (0, 0, h0+5))-union([cyl(2.7, h0-1, h0+12, n=12).translate((104, y, 0)).transform(RZ(t)[:3]) for t in T for y in (-6, 6)]); hv = max(rg.decompose(), key=lambda m: m.bounding_box()[4])
    S.add('stage_ring_half', hv, 'copper_bar', [F, F@RZ(180)], 'Copper clamp ring on the first-stage chimney, half', 'collects the 50 K cooling power for the shield', cut=SC); S.add('stage_ring_ear', box(13, 6, 11, (117.9, 3.9, h0+5.5))-put(cyl(2.7, -10, 10, n=12), at(118.6, 4, h0+5.5, rx=90)), 'copper_bar', [F, F@RZ(180), F@at(z=2*(h0+5.5), rx=180), F@at(z=2*(h0+5.5), rx=180)@RZ(180)], 'Ear of the clamp ring', 'brazed on', cut=SC); S.fit('stage_ring_ear', 'stage_ring_half')
    S.add('stage_ring_bolt', bolt(5, 22, 'socket'), 'bolt', [F@RZ(r)@at(118.6, 6.95, h0+5.5, rx=-90) for r in (0, 180)], 'M5 x 22 screw, clamp ring', 'pulls the halves together', cut=SC); S.add('stage_ring_nut', nut(5), 'bolt', [F@RZ(r)@at(118.6, -6.95, h0+5.5, rx=90) for r in (0, 180)], 'M5 nut, clamp ring', 'counter piece', cut=SC); S.add('stage_ring_shim', ring(91.1, 91.9, h0, h0+11)-box(400, 1.6, 30, (0, 0, h0+5)), 'indium', [F], 'Indium foil under the clamp ring', 'fills the gap for good contact', cut=SC); feet = []
    for j, q in enumerate((22.5, 67.5)):
        c = 'ab'[j]; rp = 182.; hs = math.sqrt(933.**2-(rp*math.sin(math.radians(q)))**2); TT = [t for t in T if abs(abs(math.sin(math.radians(t)))-math.sin(math.radians(q))) < .01]; feet += [(t, hs) for t in TT]; p = spline([(104, 0, h0-2.6), (113, 0, h0-3.5), (120, 0, h0-13), (126, 0, h0-26), (140, 0, hs+17), (152, 0, hs+7.5), (165, 0, hs+4.1), (182, 0, hs+4.1)], 40)
        for m in range(3): S.add('braid_%s%d' % (c, m+1), braid(p, m), 'copper_braid', [F@RZ(t) for t in TT], 'Copper braid, leaf %d' % (m+1), 'flexible: the cold head shakes about once a second and the shield shrinks some mm when it cools', cut=SC); [S.fit('braid_%s%d' % (c, m+1), x) for x in ('crimp_top', 'crimp_foot', 'pad_'+c, 'braid_%s%d' % (c, m))]
        S.add('pad_'+c, (box(38, 26, 14, (184, 0, hs-5.4), 2)-put(cyl(935., -400, 400, n=240), np.linalg.inv(F)))-union([cyl(2.6, hs-20, hs+20, n=12).translate((184, y, 0)) for y in (-7, 7)]), 'copper_bar', [F@RZ(t) for t in TT], 'Contact pad under the braid', 'flat seat on the round shell, indium faced', cut=SC) if False else S.add('pad_'+c, box(38, 26, 8, (188, 0, hs-2.4), 2)-put(cyl(933.03, -400, 400, n=240), np.linalg.inv(F)@np.eye(4))-union([cyl(2.6, hs-20, hs+20, n=12).translate((184, y, 0)) for y in (-7, 7)]) if False else (box(38, 26, 24, (188, 0, hs-10.4), 2)-put(cyl(933.03, -400, 400, n=240), RZ(-TT[0])@np.linalg.inv(F)))-union([cyl(2.6, hs-30, hs+20, n=12).translate((184, y, 0)) for y in (-7, 7)]), 'copper_bar', [F@RZ(t) for t in TT], 'Contact pad under the braid', 'flat seat on the round shell, indium faced', cut=SC)
        FT = [F@RZ(t)@at(184, y, hs+7.1) for t in TT for y in (-7, 7)]; S.add('foot_screw_'+c, bolt(5, 14, 'socket'), 'bolt', FT, 'M5 x 14 screw, braid foot', 'presses the braid on the pad', cut=SC); S.add('foot_washer_'+c, washer(5), 'zinc', [M@at(z=-.85) for M in FT], 'Washer 5', 'under the screw', cut=SC); S.fit('pad_'+c, 'crimp_foot')
    S.add('crimp_foot', box(26, 26, 4.4, (184, 0, 4.0), 2)-union([cyl(2.7, -5, 20, n=12).translate((184, y, 0)) for y in (-7, 7)]), 'copper_tape', [F@RZ(t)@at(z=hs) for t, hs in feet], 'Crimped end sleeve, foot', 'tinned copper, pressed on the braid', cut=SC); S.add('crimp_top', box(17, 23, 5, (104, 0, h0-2.7), 1.5)-union([cyl(2.6, h0-9, h0+9, n=12).translate((104, y, 0)) for y in (-6, 6)]), 'copper_tape', [F@RZ(t) for t in T], 'Crimped end sleeve, top', 'pressed on the braid', cut=SC)
    S.add('top_screw', bolt(5, 22, 'socket'), 'bolt', [F@RZ(t)@at(104, y, h0+11.9) for t in T for y in (-6, 6)], 'M5 x 22 screw, braid top', 'pulls the braid up to the ring', cut=SC); S.add('top_washer', washer(5), 'zinc', [F@RZ(t)@at(104, y, h0+11.05) for t in T for y in (-6, 6)], 'Washer 5, top', 'under the screw', cut=SC); S.add('top_nut', nut(5, 4), 'bolt', [F@RZ(t)@at(104, y, h0-9.3) for t in T for y in (-6, 6)], 'M5 nut, braid top', 'counter piece', cut=SC)
def braid(p, m):
    """flat braid 19 x 0.9 mm: herring-bone relief on both faces"""
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; n = int(d[-1]/1.7); u = np.linspace(0, d[-1], n); X = np.c_[[np.interp(u, d, p[:, i]) for i in range(3)]].T; T = np.gradient(X, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]; N = np.cross((0, 1., 0), T); N *= -1 if N[-1, 2] < 0 else 1; w = np.linspace(-9.5, 9.5, 13); U, W = np.meshgrid(u, w, indexing='ij')
    re = .22*np.abs(np.sin((U/6+W/6)*math.pi))-.22*np.abs(np.sin((U/6-W/6)*math.pi)); e = ss(U/10)*ss((d[-1]-U)/22); c = (m-1)*(1.05+2.0*np.sin(np.pi*np.clip(U/d[-1], 0, 1))*e)+.2*e*np.sin(W/3+m); c0 = (c+re*.6)[..., None]*N[:, None]; B = X[:, None]+W[..., None]*np.array([0, 1., 0]); return skin(B+c0-.42*N[:, None], B+c0+.42*N[:, None])
def lugs(S):
    b = box(24, 24, 12.4, (0, 0, 6.5), 3)-box(3.6, 30, 9, (0, 0, 9.5))-put(cyl(2.7, -20, 20, n=12), at(0, 0, 8.3, ry=90))-union([cyl(2.4, -5, 20, n=10).translate((x, y, 0)) for x, y in ((-8, -8), (8, 8))]); M = [onsh(a, z, 933.05) for a in TIEA for z in (-782, 782)]
    S.add('tie_lug', b, 'alu_milled', M, 'Shield tie lug', 'fork for the 12 x 3 mm glass-epoxy tie that keeps the shield from swinging; 6061 block', cut=SC); S.add('tie_lug_screw', bolt(4, 16, 'socket'), 'bolt', [m@at(x, y, 12.75) for m in M for x, y in ((-8, -8), (8, 8))], 'M4 x 16 screw, tie lug', 'into the shield', cut=SC); S.add('tie_pin', put(bolt(5, 30, 'button'), at(12.1, 0, 8.3, ry=90)), 'bolt', M, 'M5 x 30 pin screw', 'goes through the eye of the tie', cut=SC); S.add('tie_pin_nut', put(nut(5), at(-12.1, 0, 8.3, ry=-90)), 'bolt', M, 'M5 nut, tie pin', 'secures the pin', cut=SC)
def straps_and_sensors(S):
    AX = [(33, 120, 640), (57, 270, 640), (100, 120, 760), (160, -760, 760), (180, -760, 760), (204, -760, 760), (268, -760, 760), (295, -760, 760), (345, -760, 760), (33, -640, 80), (57, -640, 80)]; hold = []; K = {}; w = math.degrees(12.5/933)
    for a, z0, z1 in AX: K.setdefault(round(z1-z0), []).append((a, (z0+z1)/2)); hold += [(a, z, 0) for z in np.arange(z0+60, z1-30, 190)]
    for l, Q in K.items(): S.add('cool_strap_%d' % l, arc(933.36, 934.5, -l/2, l/2, -w, w), 'alu_milled', [at(0, 0, z, rz=a) for a, z in Q], 'Cooling strap, %d mm' % l, 'pure aluminium 25 x 1.2 mm, carries heat along the shield to the cold head', cut=SC); S.add('strap_epoxy_%d' % l, arc(933.02, 933.34, -l/2-3, l/2+3, -w*1.2, w*1.2), 'resin', [at(0, 0, z, rz=a) for a, z in Q], 'Epoxy bed of the strap', 'filled epoxy, squeezed out at the edges', cut=SC)
    for nm, a0, a1 in (('left', 81.2, 126.1), ('right', 2.2, 58.8)): S.add('cool_arc_'+nm, arc(933.36, 934.5, 87.5, 112.5, a0, a1), 'copper_bar', name='Cooling strap round the shell, '+nm, why='copper 25 x 1.2 mm from the braids to both sides', cut=SC); S.add('arc_epoxy_'+nm, arc(933.02, 933.34, 85, 115, a0-.2, a1+.2), 'resin', name='Epoxy bed, round strap '+nm, why='filled epoxy', cut=SC); hold += [(a, 100, 90) for a in np.arange(a0+4, a1-2, 9)]
    S.add('hold_tape', box(46, 19, .1), 'kapton', [onsh(a, z, 934.75, t) for a, z, t in hold], 'Polyimide hold-down tape', 'holds the strap while the epoxy cures, stays on', cut=SC)
    E = RZ(SPL[0])@at(0, 0, 805.53); SN = [E@at(640, 19, 0), E@at(864, 19, 0), onsh(148, 300, 933.05), onsh(262, -300, 933.05), onsh(84, 130, 933.05), onsh(216, 380, 933.05)]
    S.add('sensor_block', box(18, 9, 2.6, (0, 0, 1.3), 1.5)-cyl(1.7, -1, 5, n=12).translate((5.5, 0, 0)), 'copper_bar', SN, 'Temperature sensor in its copper block', 'resistance sensor; tells when the shield is cold', cut=SC); S.add('sensor_screw', bolt(3, 5, 'button'), 'brass', [m@at(5.5, 0, 2.62) for m in SN], 'M3 screw, sensor', 'presses the block on the metal', cut=SC); S.add('sensor_glue', ball(3, 12).scale((1, 1, .45)), 'resin', [m@at(-5.5, 0, 2.6) for m in SN], 'Drop of varnish on the sensor', 'holds chip and leads', cut=SC); S.fit('sensor_glue', 'sensor_block')
    t = np.linspace(0, 1, 60)
    for i, (m_, ph) in enumerate((('pvc_red', 0), ('pvc_green', math.pi))): S.add('sensor_lead_%d' % (i+1), sweep(np.c_[-9-t*100, .8*np.sin(t*24+ph), .75+.3*np.cos(t*24+ph)], circ(.42, 6)), m_, SN, 'Varnished sensor lead %d' % (i+1), 'twisted pair, glued to the 50 K metal so that it brings no heat', cut=SC)
    S.add('lead_tape', box(14, 19, .1, (0, 0, 1.65)), 'kapton', [m@at(x) for m in SN for x in (-28, -58, -102)], 'Polyimide tape over the leads', 'every 40 mm', cut=SC)
# ------------------------------------------------------------------ the blankets
bump = lambda a, a0, w, ramp, r: 1-ss((np.abs(da(a, a0))*math.pi/180*r-w)/ramp)
PINA = [7.5+15*i for i in range(24)]; PINZ = (-745, -560, -290, -20, 130, 300, 470, 610); GA = 222.; GB = 478.                       # the grid runs from 222 round to 118 degrees; from there to the edge finer triangles
def grid_a(n, extra=()):
    q = np.linspace(GA, GB, n+1); q[1:-1] += rng.uniform(-.33, .33, n-1)*(GB-GA)/n; E = [e if e > GA else e+360 for e in extra]; E = [e for e in E if GA < e < GB]; return np.array(sorted([x for x in q if all(abs(x-e) > .4 for e in E) or x in (GA, GB)]+E))
def grid_b(z0, z1, n): q = np.linspace(z0, z1, n+1); q[1:-1] += rng.uniform(-.3, .3, n-1)*(z1-z0)/n; return q
def blankets(S):
    say = ' 30 to 40 real foils of 6 micrometre polyester, aluminised on both sides, with net between; the thickness is drawn larger.'; IN = [133., 141, 149, 157, 165, 173, 181, 189, 197, 205]; PC = (118., 222.)
    top = lambda a: ss(da(a, 117)/9.)*ss(-da(a, 141)/7); bot = lambda a: ss(-da(a, 222)/9.)*ss(da(a, 199)/7)
    # ---- outer blanket, shell
    A = grid_a(92, [a+d for a in RIBS for d in (-.9, .9)]); Z = grid_b(-806, 806, 38); u = [noise(24, -830, 830, 105) for _ in range(NF)]; w0 = noise(40, -830, 830, 130); endc = lambda z: ss((790-np.abs(z))/60)
    def near(a, z): x = np.min([np.abs(da(a, p)) for p in PINA], 0)*16.5; y = np.min([np.abs(z-q) for q in PINZ], 0); return np.exp(-(x*x+y*y)/45.**2)
    def fsh(a, z, only=None):
        h = 936.3+(.9*w0(a, z)+.9)*endc(z)
        for r in RIBS: h = np.maximum(h, 936.3+6.4*bump(a, r, 17, 60, 940)*ss((785-np.abs(z))/12))
        t, b = top(a), bot(a); c = 1-.7*near(a, z)*(1-t)*(1-b); fan = .22*t+.17*b; o = [h]
        for k in range((NF if only is None else only+1)-1): h = h+.13+WF[k]*(.49*c*(1+.6*u[k](a, z))+fan); o.append(h)
        return o if only is None else o[-1]
    P = Stack('shell', A, Z, fsh, NF); zl = [806.4+.43*k for k in range(NF)]; HL = union([tap(r, a, z, 900, 1010, 72) for a, z, r in HOLE]+[slot(p, 920, 990) for p in four(BLKP)]+[box(40, 38, 90, (0, 0, 0), 6).transform(onsh(a, z, 945)[:3]) for a in TIEA for z in (-782, 782)])
    def crease(L0, L1, amp):
        z = [L0-40.]
        while z[-1] < L1+40: z.append(z[-1]+rng.uniform(20, 90)*(1 if amp > .7 else .7))
        v = rng.uniform(.35, 1, len(z))*amp*np.where(np.arange(len(z)) % 2, 1, -1)*rng.choice([1, 1, .4], len(z)); return lambda w: np.interp(w, z, v)
    def creaser(n, W, L0, L1, amp):
        """one crease line for the whole pack and one for every pile of touching sheets"""
        G = np.r_[0, np.cumsum(W[:-1] > 1.6)]; al = {s: crease(L0, L1, amp*.6) for s in (1, -1)}; gr = {(g, s): crease(L0, L1, amp*.6) for g in set(G) for s in (1, -1)}; own = {(k, s): crease(L0, L1, .12*amp) for k in range(n) for s in (1, -1)}
        return lambda k, s, w: (.45+.55*k/n)*(al[s](w)+gr[G[k], s](w))+own[k, s](w)
    def pack(St, n, pre, title, why, bounds, a_, b_, mm, tk, tn, W, dp, holes=None, amp=3.5, tears=3, cut=PC, inner=IN, torn=((), ()), loose={}):
        """dp: depth of the creases; torn: sheets with tears at the upper and the lower edge; loose: {(sheet, side): (place, width, height)} corners that bend outwards"""
        L0, L1 = bounds(0); CR = creaser(n, W, L0, L1, dp)
        for k in range(n):
            b0, b1 = bounds(k); net = NET(k) and n > 4 or (n <= 4 and k % 2 == 1); id_ = '%s_%02d' % (pre, k+1); m_ = 'net' if net else 'foil'; tt = tn if net else tk; ea, eb = rag(a_(k), b0, b1, tears if k in torn[0] else 0, amp*(.5 if net else 1), mm), rag(b_(k), b0, b1, tears if k in torn[1] else 0, amp*(.4 if net else .8), mm)
            def cv(w, sg, x, k=k): h = CR(k, sg, w)*x**2; l = loose.get((k, sg)); return h if l is None else h+l[2]*np.exp(-((w-l[0])/l[1])**2)*x**4
            s = St.main(k, tt, b0, b1, ea, eb, cv); q = St.panel(k, tt, b0, b1, a_(k)+12/mm, b_(k)-12/mm, inner)
            if holes is not None: s, q = s-holes, q-holes
            w = 'net spacer: keeps two foils apart, so that heat cannot pass by contact' if net else why+say; S.add(id_, s, m_, name='%s, %s %d of %d' % (title, 'net' if net else 'foil', k+1, n), why=w, cut='none'); S.add(id_+'_panel', q, m_, name='%s, %s %d, second panel' % (title, 'net' if net else 'foil', k+1), why='closes the quarter that is taken away in the picture; butt seam', cut=cut)
    pack(P, NF, 'mli', 'Outer blanket', 'sends the heat radiation of the room back.', lambda k: (-zl[k], zl[k]), lambda k: PA[k], lambda k: PB[k], 16.4, .07, .1, WF, 2.6, HL, amp=4.5, torn=((8, 20, 27), (11, 23)), loose={(27, 1): (560, 60, 15), (22, 1): (-770, 70, 14), (13, 1): (60, 45, 8), (28, -1): (790, 80, 15), (17, -1): (-250, 50, 9)})
    # ---- outer blanket, ends
    ue = [noise(24, 440, 980, 90) for _ in range(NF)]; we = noise(30, 440, 980, 120); DART = [7.5*i+3 for i in range(0, 48, 2)]; Ae = grid_a(84, [a+d for a in ERIB+SPL for d in (-1.6, 1.6)]); Am = grid_a(60, [a+d for a in [-x for x in ERIB+SPL] for d in (-1.6, 1.6)] and [(a+d) % 360 for a in [-x for x in ERIB+SPL] for d in (-1.6, 1.6)])
    def fend(mz):
        def f(a, r, only=None):
            x = a*mz; h = 807.7+(.5*we(x, r)+.5)*ss((930-r)/40)
            for s in SPL: h = h+1.1*bump(x, s, 30, 40, 700)*ss((930-r)/25)
            for s in ERIB: h = np.maximum(h, 807.7+4.3*bump(x, s, 16, 50, 700)*ss((915-r)/22))
            t, b = top(a), bot(a); e = ss((935-r)/30+.1); d = np.max([1-np.clip(np.abs(da(x, q))/1.8, 0, 1) for q in DART], 0); o = [h]
            for k in range((NF if only is None else only+1)-1): h = h+.13+WF[k]*(.33*(1+.5*ue[k](x, r))*e+.07*(t+b)*e)+.04*d*(1-t)*(1-b); o.append(h)
            return o if only is None else o[-1]
        return f
    Q = Stack('end', Ae, grid_b(464, 936, 11), fend(1), NF); Qm = Stack('end', Am, grid_b(464, 936, 8), fend(-1), NF, -1)
    for St, nm, tl in ((Q, 'end_p', 'patient end'), (Qm, 'end_m', 'service end')): pack(St, NF, 'mli_'+nm, 'Outer blanket, '+tl, 'the same pack over the end plate, cut as a disc, taken in with darts.', lambda k: (462.6-.2*k, 936.2+.55*k), lambda k: PA[k], lambda k: PB[k], 12.5, .07, .1, WF, 1.6, amp=3.5, tears=2, torn=((9, 24), (18,)), loose={(27, 1): (880, 50, 7), (26, -1): (620, 40, 6)})
    # ---- outer blanket, bore
    ub = [noise(16, -830, 830, 100) for _ in range(NB)]; Ab = np.array([205.]+list(205+np.sort((np.arange(1, 80)+rng.uniform(-.3, .3, 79))*290/80))+[495.]); BA = [146.6+.27*k for k in range(NB)]
    def fbo(a, z, only=None):
        h = 462.4-0*a; o = [h]
        for k in range((NB if only is None else only+1)-1): h = h-.13-.44*WB[k]*(1+.5*ub[k](a, z)); o.append(h)
        return o if only is None else o[-1]
    B = Stack('shell', Ab, grid_b(-805, 805, 18), fbo, NB, sign=-1); pack(B, NB, 'mli_bore', 'Bore blanket', 'the same pack in the 13 mm gap at the bore.', lambda k: (-805., 805.), lambda k: BA[k], lambda k: 340-BA[k], 8.1, .08, .1, WB, .5, torn=((4,), ()), amp=2.5, tears=2, cut=(140., 200.), inner=[152., 159, 166, 174, 181, 188])
    # ---- inner blanket on the helium vessel
    uh = [noise(24, -830, 830, 105) for _ in range(NH)]; hh = union([slot(p, 905, 940) for p in four(LUGP)]+[tap(r, a, z, 880, 960, 60) for a, z, r in ((70, 100, 95), (90, -337.7, 83), (110, -337.7, 83))]); Ah = grid_a(80)
    def fin(a, z, only=None):
        h = 918.7+0*a; fan = .28*top(a)*0+.0; o = [h]
        for k in range((NH if only is None else only+1)-1): h = h+.13+.4*WH[k]*(1+.5*uh[k](a, z)); o.append(h)
        return o if only is None else o[-1]
    pack(Stack('shell', Ah, grid_b(-793, 793, 32), fin, NH), NH, 'mli_he', 'Inner blanket', 'second barrier, between 50 K and 4 K; 10 to 20 real foils.', lambda k: (-793., 793.), lambda k: 130.9+(NH-1-k)*.12, lambda k: 209.2-(NH-1-k)*.09, 16.1, .07, .1, WH, .9, hh, amp=3.5, torn=((6,), (3,)))
    ui = [noise(20, 440, 960, 90) for _ in range(NHE)]
    def fie(a, r, only=None):
        h = 793.6+0*a; o = [h]
        for k in range((NHE if only is None else only+1)-1): h = h+.13+.4*WHE[k]*(1+.5*ui[k](a, r)); o.append(h)
        return o if only is None else o[-1]
    for mz, nm in ((1, 'p'), (-1, 'm')): pack(Stack('end', Ah[::2] if len(Ah) % 2 else np.r_[Ah[:-1:2], Ah[-1]], grid_b(476, 917, 9), fie, NHE, mz), NHE, 'mli_he_end_'+nm, 'Inner blanket, end '+nm, 'covers the end of the helium vessel.', lambda k: (476., 917.), lambda k: 130.9+(NHE-1-k)*.18, lambda k: 209.2-(NHE-1-k)*.12, 12.3, .07, .1, WHE, .5, amp=3.)
    uk = [noise(16, -830, 830, 100) for _ in range(NHB)]
    def fbi(a, z, only=None):
        h = 470.15+.75*bump(a, 143.9, 22, 30, 470); o = [h]
        for k in range((NHB if only is None else only+1)-1): h = h+.13+.38*WHB[k]*(1+.5*uk[k](a, z)); o.append(h)
        return o if only is None else o[-1]
    pack(Stack('shell', Ab, grid_b(-792, 792, 16), fbi, NHB), NHB, 'mli_he_bore', 'Inner bore blanket', 'only a few foils fit in 5 mm.', lambda k: (-792., 792.), lambda k: 145.2-.25*k, lambda k: 194.8+.25*k, 8.2, .07, .1, WHB, .3, amp=2., tears=1, cut=(140., 200.), inner=[150., 158, 166, 174, 182, 190]); fix(S, P, Q, Qm)
def fix(S, P, Q, Qm):
    """tape, tags, velcro, corner petals"""
    n = NF-1; clear = lambda a, z, m: all(math.hypot(da(a, x)*16.5, z-y) > r+m for x, y, r in HOLE) and not any(41-m/16 < f < 63+m/16 and abs(z) > 625-m for f in (a, 180-a, a-180, 360-a)) and not any(abs(da(a, t))*16.5 < 24+m and abs(z) > 758-m for t in TIEA)
    out = 'aluminium tape 0.1 mm (drawn 0.15)'; CO = (125., 213.); t = .1; EE = ((np.eye(4), Q, 1), (FL, Qm, -1))
    PG = [(k, PA[k]-.75, z) for k in range(n) if WF[k] > 1.2 and not NET(k) for z in (-700, -560, -440, -300, -180, -40, 90, 230, 360, 480, 590) if (k*3+int(z/10)) % 4 == 0]; S.add('page_tape', box(21, 24, .1, (-3, 0, .05)), 'alu_sheet', [P.frame(k, a, z, .09) for k, a, z in PG], 'Tape on the edge of a single foil', 'every foil is closed on its own; '+out, cut='none')
    PGB = [(k, PB[k]+.75, z) for k in range(n) if WF[k] > 1.2 and not NET(k) for z in (-740, -640, -520, -410, -290, -180, -60, 60, 180, 280, 400, 500, 610, 700) if (k+int(z/10)) % 4 == 0]; S.add('page_tape_low', box(21, 24, .1, (3, 0, .05)), 'alu_sheet', [P.frame(k, a, z, .09) for k, a, z in PGB], 'Tape on a foil edge, lower side', out, cut='none')
    for i, a in enumerate((14.5, 277.6, 322.3)):
        for j, (z0, z1) in enumerate(((-625, -240), (-235, 180), (185, 625))): S.add('seam_tape_%d%s' % (i+1, 'abc'[j]), P.patch(n, a+np.linspace(-1.55, 1.55, 7), np.arange(z0, z1+1, 14.), t, .15), 'alu_sheet', name='Seam tape, strip %d%s' % (i+1, 'abc'[j]), why='closes the lengthwise seam of the outer foil; '+out, cut=CO)
    S.add('girth_tape', P.patch(n, np.arange(224, 476, .8), 500+np.linspace(-24, 24, 5), t+.17, .15), 'alu_sheet', name='Tape round the drum', why='holds the pack together; '+out, cut=CO); TH = []
    for x, y, r in HOLE:
        m = 28 if r > 160 else 22
        for i in range(m):
            q = 2*math.pi*i/m; a, z = x+math.degrees((r+9)*math.sin(q)/950), y+(r+9)*math.cos(q)
            if all((x == X and y == Y) or math.hypot(da(a, X)*16.5, z-Y) > R+9 for X, Y, R in HOLE): TH.append(P.frame(n, a, z, .5+.18*(i % 2), 90-math.degrees(q)))
    S.add('hole_tape', box(20, 46, .15), 'alu_sheet', TH, 'Tape tab round an opening', 'binds the cut edge of the pack', cut=CO); S.add('slot_tape', box(44, 20, .15), 'alu_sheet', [P.frame(n, a, z, .5, q) for p in four(BLKP) for a, z, q in edge(p) if abs(z) < 790], 'Tape tab round a strap slot', 'binds the slot for the strap', cut=CO)
    M = [P.frame(n, a, z, t) for a in PINA for z in PINZ if clear(a, z, 26)]+[K.frame(n, a, r, t) for _, K, _ in EE for a in PINA for r in (535, 690, 845)]
    S.add('tag_washer', cyl(9, 0, .7, .9, n=20)+ring(6.5, 7.6, .6, 1.1, 20), 'plastic_white', M, 'Nylon washer of a tag pin', 'spreads the load over the foil', cut=CO); S.add('tag_pin', cyl(.75, -13.5, 1.5, n=8)+box(13, 2.2, 1.6, (0, 0, 1.55)), 'plastic_white', M, 'Nylon tag pin', 'like the thread on a price tag: goes through all sheets and holds them loosely', cut=CO); S.add('tag_foot', box(13, 2.2, 1.2, (0, 0, -14)), 'plastic_white', M, 'Foot of the tag pin', 'lies crosswise behind the pack', cut=CO)
    V = [P.frame(n, a+2.9, z, t+.1) for a in (14.5, 277.6, 322.3) for z in (-590, -420, -120, 60, 240, 390, 560) if clear(a+2.9, z, 30)]; S.add('velcro_loop', box(50, 25, 1.1, (0, 0, .55), 2), 'vinyl', V, 'Hook-and-loop patch, loop side', 'lets the pack be opened again for repair', cut=CO); S.add('velcro_hook', box(46, 22, 1.1, (3, 1, 1.7), 2), 'plastic_black', V, 'Hook-and-loop patch, hook side', 'counter piece', cut=CO)
    D = [7.5*i+3 for i in range(0, 48, 2)]; S.add('dart_tab', box(46, 22, .15), 'alu_sheet', [K.frame(n, d*m % 360, r, .45, 90*(r == 755)) for _, K, m in EE for d in D for r in (590, 755)], 'Tape tab over a dart', 'closes a dart in the end blanket; '+out, cut=CO)
    PA_ = lambda a: not (112 < a < 140 or 200 < a < 222) and not (112 < -a % 360 < 140 or 200 < -a % 360 < 222) and all(abs(da(a, 45+90*q)) > 9 for q in range(4)); md = lambda K: (K.A > 235) & (K.A < 455); R1 = float(P.H[n][md(P), -1].max())+.5; Z1 = float(max(Q.H[n][md(Q), -2:].max(), Qm.H[n][md(Qm), -2:].max()))+.5
    for v in range(3):
        AA, SS = np.meshgrid(np.linspace(-5.9, 5.9, 11), np.r_[np.linspace(0, 46, 6), np.linspace(48, 56, 5), np.linspace(62, 104, 7)], indexing='ij'); f = np.clip((SS-60)/44, 0, 1); AA = AA*(1-.38*f**2); rc = 6.; r1, z1 = R1+v*.5, Z1+v*.5; ph = np.clip((SS-46)/rc, 0, math.pi/2); R_ = np.where(SS < 46, r1, r1-rc+rc*np.cos(ph))-np.clip(SS-46-rc*math.pi/2, 0, None); Zz = np.where(SS < 46, z1-rc-(46-SS), z1-rc+rc*np.sin(ph)); cr = .3*rng.uniform(-1, 1, AA.shape)
        X = lambda o: np.stack([(R_+(o+cr)*np.cos(ph))*np.cos(np.radians(AA)), (R_+(o+cr)*np.cos(ph))*np.sin(np.radians(AA)), Zz+(o+cr)*np.sin(ph)], -1); S.add('petal_%d' % (v+1), skin(X(0), X(.3)), 'foil', [T@RZ(a) for T, _, _ in EE for a in np.arange(5+10*v, 360, 30) if PA_(a)], 'Corner petal %d' % (v+1), 'flap of the drum blanket folded over the end, one over the other', cut=CO)
    S.add('petal_tape', box(80, 24, .15), 'alu_sheet', [T@RZ(a)@at(907, 0, Z1+1.9, rz=90) for T, _, _ in EE for a in np.arange(0, 360, 10) if PA_(a)], 'Tape on the petals', out, cut=CO); sh = [p['id'] for p in S.parts if p['id'].startswith('mli')]
    for a in ('page_tape', 'page_tape_low', 'hole_tape', 'slot_tape', 'dart_tab', 'petal_tape', 'velcro_loop', 'petal_1', 'petal_2', 'petal_3', 'tag_washer', 'tag_pin', 'tag_foot', 'girth_tape'):
        for b in sh+['tag_pin', 'petal_1', 'petal_2', 'petal_3']: S.fit(a, b)
    for i, a in enumerate(sh):
        for b in sh[i+1:i+7]: S.fit(a, b)
def edge(p):
    """tab places along an outline [(a, z), ...]: middle of the tab a little outside, turned along the edge"""
    q = [(a*16.5, z) for a, z in p]; cx, cy = np.mean([x for x, _ in q]), np.mean([y for _, y in q]); o = []
    for (x0, y0), (x1, y1) in zip(q, q[1:]+q[:1]):
        l = math.hypot(x1-x0, y1-y0); m = max(1, int(l/38)); nx, ny = (y1-y0)/l, -(x1-x0)/l; s = 1 if ((x0+x1)/2-cx)*nx+((y0+y1)/2-cy)*ny > 0 else -1
        for i in range(m): t = (i+.5)/m; o.append(((x0+(x1-x0)*t+s*nx*5)/16.5, y0+(y1-y0)*t+s*ny*5, math.degrees(math.atan2(y1-y0, x1-x0))))
    return o
