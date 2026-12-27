"""Cables of installation day: coiled in the bore, hanging over the patient end, looms along the vessel, a spare coil on its hook, loose ends on the floor.
The loose cables are laid by a small rope settling run (gravity, bending, contact between round cables and with bore, bridge, lip and floor), so they lie ON each other.
The result is kept in dense/export/cables and is made again when the numbers below change. All cable sizes are ordinary trade diameters, assumed."""
from kit import *
import hashlib
R_BORE, Z_LIN = L.RF['liner_ri']-2., L.RF['liner_half']+1.
R_LIP, Z_LIP = L.VAC['bore_ri']-1., L.VAC['end_zo']+1.
FLOOR = L.FLOOR+2.
# ------------------------------------------------------------------ settling run
_run = None
def settle(P, rad, cab, rest, chord, pin, boxes, steps, g=4., it=7):
    global _run
    if _run: return _run(P, rad, cab, rest, chord, pin, boxes, steps, g, it)
    from numba import njit
    @njit(cache=False, fastmath=True)
    def quad(p, rc, R, Z):                                     # solid: r > R and z < Z
        r = math.sqrt(p[0]*p[0]+p[1]*p[1])+1e-9; dr = R-r; dz = p[2]-Z; hit = 0
        if dr >= rc or dz >= rc: return 0
        if dr > 0 and dz > 0:
            d = math.sqrt(dr*dr+dz*dz)
            if d < rc: q = (rc-d)/d; nr = r-dr*q; p[0] *= nr/r; p[1] *= nr/r; p[2] += dz*q; hit = 1
        elif dz <= 0 and (dr > 0 or -dr < -dz): nr = R-rc; p[0] *= nr/r; p[1] *= nr/r; hit = 1
        else: p[2] = Z+rc; hit = 1
        return hit
    @njit(cache=False, fastmath=True)
    def run(P, rad, cab, rest, chord, pin, boxes, steps, g, it):
        n = len(P); w = 1.-pin; cell = 96.; A = 64; H = np.full((A, A, A), -1, np.int64); nxt = np.full(n, -1, np.int64); pairs = np.zeros((600000, 2), np.int64); m = 0; hit = np.zeros(n, np.int64); lo = np.zeros(3); O = P.copy()
        for s in range(steps):
            if s % 4 == 0:
                for k in range(3): lo[k] = P[:, k].min()-1
                H[:] = -1; m = 0
                for i in range(n-1):
                    if cab[i] != cab[i+1]: continue
                    a, b, c = min(A-1, int((P[i, 0]-lo[0])/cell)), min(A-1, int((P[i, 1]-lo[1])/cell)), min(A-1, int((P[i, 2]-lo[2])/cell)); nxt[i] = H[a, b, c]; H[a, b, c] = i
                for i in range(n-1):
                    if cab[i] != cab[i+1]: continue
                    a, b, c = min(A-1, int((P[i, 0]-lo[0])/cell)), min(A-1, int((P[i, 1]-lo[1])/cell)), min(A-1, int((P[i, 2]-lo[2])/cell))
                    for x in range(max(0, a-1), min(A, a+2)):
                        for y in range(max(0, b-1), min(A, b+2)):
                            for z in range(max(0, c-1), min(A, c+2)):
                                j = H[x, y, z]
                                while j >= 0:
                                    if j > i and not (cab[j] == cab[i] and j-i < 8):
                                        d = (P[i, 0]+P[i+1, 0]-P[j, 0]-P[j+1, 0])**2+(P[i, 1]+P[i+1, 1]-P[j, 1]-P[j+1, 1])**2+(P[i, 2]+P[i+1, 2]-P[j, 2]-P[j+1, 2])**2
                                        q = 2*(rad[i]+rad[j]+26.)
                                        if d < q*q and m < 600000: pairs[m, 0] = i; pairs[m, 1] = j; m += 1
                                    j = nxt[j]
            O[:] = P; hit[:] = 0; gg = g
            for i in range(n): P[i, 1] -= gg*w[i]
            for k in range(it):
                for q in range(n-1):
                    i = q if k % 2 == 0 else n-2-q
                    if cab[i] != cab[i+1]: continue
                    W = w[i]+w[i+1]
                    if W > 0:
                        dx = P[i+1, 0]-P[i, 0]; dy = P[i+1, 1]-P[i, 1]; dz = P[i+1, 2]-P[i, 2]; l = math.sqrt(dx*dx+dy*dy+dz*dz)+1e-9; c = (l-rest[i])/l/W; e = c*w[i]; f = c*w[i+1]
                        P[i, 0] += dx*e; P[i, 1] += dy*e; P[i, 2] += dz*e; P[i+1, 0] -= dx*f; P[i+1, 1] -= dy*f; P[i+1, 2] -= dz*f
                for i in range(2, n-2):
                    if cab[i-2] != cab[i+2] or w[i-2]+w[i+2] == 0: continue
                    dx = P[i+2, 0]-P[i-2, 0]; dy = P[i+2, 1]-P[i-2, 1]; dz = P[i+2, 2]-P[i-2, 2]; l = math.sqrt(dx*dx+dy*dy+dz*dz)+1e-9; c = (l-chord[i])/l/(w[i-2]+w[i+2]); c *= .5 if l < chord[i] else .06; e = c*w[i-2]; f = c*w[i+2]
                    P[i-2, 0] += dx*e; P[i-2, 1] += dy*e; P[i-2, 2] += dz*e; P[i+2, 0] -= dx*f; P[i+2, 1] -= dy*f; P[i+2, 2] -= dz*f
                for q in range(m):
                    i = pairs[q, 0]; j = pairs[q, 1]; rx = P[i, 0]-P[j, 0]; ry = P[i, 1]-P[j, 1]; rz = P[i, 2]-P[j, 2]; t = max(rad[i], rad[i+1])+max(rad[j], rad[j+1])+.5
                    if rx*rx+ry*ry+rz*rz > (t+44)*(t+44): continue
                    ux = P[i+1, 0]-P[i, 0]; uy = P[i+1, 1]-P[i, 1]; uz = P[i+1, 2]-P[i, 2]; vx = P[j+1, 0]-P[j, 0]; vy = P[j+1, 1]-P[j, 1]; vz = P[j+1, 2]-P[j, 2]
                    a = ux*ux+uy*uy+uz*uz; e = vx*vx+vy*vy+vz*vz; f = vx*rx+vy*ry+vz*rz; c = ux*rx+uy*ry+uz*rz; b = ux*vx+uy*vy+uz*vz; D = a*e-b*b
                    x = min(1., max(0., (b*f-c*e)/D)) if D > 1e-6*a*e else .5
                    y = (b*x+f)/e
                    if y < 0: y = 0.; x = min(1., max(0., -c/a))
                    elif y > 1: y = 1.; x = min(1., max(0., (b-c)/a))
                    dx = rx+ux*x-vx*y; dy = ry+uy*x-vy*y; dz = rz+uz*x-vz*y; l = math.sqrt(dx*dx+dy*dy+dz*dz)+1e-9
                    if l < t:
                        wa = (1-x)*w[i]; wb = x*w[i+1]; wc = (1-y)*w[j]; wd = y*w[j+1]; W = wa*(1-x)+wb*x+wc*(1-y)+wd*y
                        if W > 1e-6:
                            c = min(6., t-l)/l/W; dx *= c; dy *= c; dz *= c; hit[i] = 1; hit[j] = 1
                            P[i, 0] += dx*wa; P[i, 1] += dy*wa; P[i, 2] += dz*wa; P[i+1, 0] += dx*wb; P[i+1, 1] += dy*wb; P[i+1, 2] += dz*wb; P[j, 0] -= dx*wc; P[j, 1] -= dy*wc; P[j, 2] -= dz*wc; P[j+1, 0] -= dx*wd; P[j+1, 1] -= dy*wd; P[j+1, 2] -= dz*wd
                for i in range(n):
                    if w[i] == 0: continue
                    p = P[i]; rc = rad[i]+.3
                    if p[1] < FLOOR+rc: p[1] = FLOOR+rc; hit[i] = 1
                    if p[1] > -5 and p[2] < Z_LIP+40:
                        if abs(p[0]) > R_BORE-rc: p[0] = math.copysign(R_BORE-rc, p[0])
                    if p[1] <= -5 and p[1] > -900 and p[2] > 0:
                        if quad(p, rc, R_BORE, Z_LIN): hit[i] = 1
                        if quad(p, rc, R_LIP, Z_LIP): hit[i] = 1
                    for q in range(len(boxes)):
                        B = boxes[q]; cx = min(B[3], max(B[0], p[0])); cy = min(B[4], max(B[1], p[1])); cz = min(B[5], max(B[2], p[2])); dx, dy, dz = p[0]-cx, p[1]-cy, p[2]-cz; d2 = dx*dx+dy*dy+dz*dz
                        if d2 >= rc*rc: continue
                        if d2 > 1e-9: l = math.sqrt(d2); c = (rc-l)/l; p[0] += dx*c; p[1] += dy*c; p[2] += dz*c
                        else:                                   # centre inside: out by the nearest of top, sides and front
                            e = (B[4]-p[1], p[0]-B[0], B[3]-p[0], B[5]-p[2]); k0 = 0
                            for z0 in range(1, 4):
                                if e[z0] < e[k0]: k0 = z0
                            if k0 == 0: p[1] = B[4]+rc
                            elif k0 == 1: p[0] = B[0]-rc
                            elif k0 == 2: p[0] = B[3]+rc
                            else: p[2] = B[5]+rc
                        hit[i] = 1
                for i in range(n-1):                            # the middle of every piece keeps clear of bridge, bracket and table too
                    if cab[i] != cab[i+1] or w[i]+w[i+1] == 0: continue
                    rc = max(rad[i], rad[i+1])+.3; mx = .5*(P[i, 0]+P[i+1, 0]); my = .5*(P[i, 1]+P[i+1, 1]); mz = .5*(P[i, 2]+P[i+1, 2])
                    for q in range(len(boxes)):
                        B = boxes[q]; dx = mx-min(B[3], max(B[0], mx)); dy = my-min(B[4], max(B[1], my)); dz = mz-min(B[5], max(B[2], mz)); d2 = dx*dx+dy*dy+dz*dz
                        if d2 >= rc*rc or d2 < 1e-9: continue
                        l = math.sqrt(d2); c = (rc-l)/l
                        for j in (i, i+1): P[j, 0] += dx*c*w[j]; P[j, 1] += dy*c*w[j]; P[j, 2] += dz*c*w[j]
            for i in range(n):                                  # rubbing: a cable that touches something hardly slides
                if hit[i] and w[i] > 0: f = .55; P[i, 0] = O[i, 0]+f*(P[i, 0]-O[i, 0]); P[i, 2] = O[i, 2]+f*(P[i, 2]-O[i, 2])
        return P
    _run = run; return run(P, rad, cab, rest, chord, pin, boxes, steps, g, it)
# ------------------------------------------------------------------ the list of loose cables
# name, radius, material, coil centre x z, half width, half length, turns, side of the outer turn, exit x, end y, end fitting out, end fitting in, use
def specs():
    Q = [
     ('earth_a',   7, 'earth',     40, 560, 105, 120, 1.0, -1, -176, -610, 'bolted', 'lug', 'earth of the gradient coil to the vessel'),
     ('earth_b',   6, 'earth',    -30, 470, 120, 110, 1.5, 1, 235, -700, 'bolted', 'lug', 'earth of the body coil shield to the vessel'),
     ('grad_x',   20, 'pvc_black',  10, 430, 110, 130, 1.0, -1, -330, -560, 'capL', 'cut', 'gradient power cable, X axis'),
     ('grad_y',   20, 'pvc_black', -20, 420, 105, 120, 0.8, 1, 300, -610, 'lug', 'cut', 'gradient power cable, Y axis'),
     ('grad_z',   20, 'cable_grey',  0, 520, 118, 140, 0.8, -1, -205, -520, 'lug', 'cut', 'gradient power cable, Z axis'),
     ('multi_a',  16, 'cable_grey', 20, 600, 120, 120, 1.0, 1, 200, -545, 'plug', 'plug', 'control cable, 25 cores'),
     ('coax_a1',   6, 'pvc_black', -40, 480, 125, 150, 2.0, -1, -372, -590, 'coax', 'coax', 'body coil feed, 0 degrees'),
     ('coax_a2',   6, 'pvc_black', -40, 480, 111, 136, 2.0, -1, -388, -575, 'coax', 'coax', 'body coil feed, 90 degrees'),
     ('hose_blue_1', 12, 'pvc_blue', 30, 640, 110, 100, 0.7, 1, 345, -560, 'coupB', None, 'cooling water, supply'),
     ('red_a',     5, 'pvc_red',   50, 380, 90, 100, 3.0, -1, -240, -585, 'round', 'round', 'helium level lead A'),
     ('red_b',     5, 'pvc_red',  -50, 600, 85, 95, 3.0, 1, 262, -530, 'round', 'round', 'helium level lead B'),
     ('multi_b',  12, 'cable_grey',-10, 470, 130, 160, 1.6, -1, -290, -500, 'bag', 'plug', 'shim and sensor cable'),
     ('black_a',  10, 'pvc_black',  40, 620, 115, 110, 1.7, 1, 385, -500, 'plug', 'plug', 'table drive supply'),
     ('hose_red_1', 12, 'pvc_red', -20, 560, 125, 130, 0.7, -1, -182, -605, 'coupR', None, 'cooling water, return'),
     ('black_b',   8, 'pvc_black', -50, 400, 100, 90, 2.4, 1, 325, -640, 'plug', 'round', 'patient light and fan supply'),
     ('conduit_a', 14, 'conduit',   0, 640, 130, 110, 0.6, -1, -415, -540, 'gland', None, 'corrugated conduit for the table wiring'),
     ('grey_c',    8, 'cable_grey', 60, 500, 95, 120, 2.2, 1, 215, -600, 'round', 'plug', 'gating leads'),
     ('grey_d',   10, 'cable_grey',-30, 630, 120, 105, 1.7, -1, -345, -625, 'plug', 'plug', 'camera and voice cable'),
     ('red_c',     5, 'pvc_red',   10, 430, 110, 120, 2.6, -1, -222, -480, 'round', 'round', 'quench button lead'),
     ('black_c',  12, 'pvc_black', -40, 510, 118, 135, 1.4, 1, 280, -505, 'bag', 'plug', 'local coil supply'),
     ('coax_b1',   5, 'pvc_black',  30, 590, 100, 115, 2.0, 1, 240, -565, 'coax', 'coax', 'receive line 1'),
     ('coax_b2',   5, 'pvc_black',  30, 590, 88, 103, 2.0, 1, 252, -552, 'coax', 'coax', 'receive line 2'),
     ('grey_e',    6, 'cable_grey',-20, 380, 90, 80, 3.0, -1, -305, -560, 'round', 'round', 'temperature sensors of the gradient coil'),
     ('blue_net',  5, 'pvc_blue',   0, 660, 95, 85, 2.6, -1, -270, -610, 'plug', 'plug', 'network lead'),
     ('earth_c',   8, 'earth',     40, 530, 115, 120, 1.3, 1, 365, -615, 'lug', 'lug', 'earth of the table'),
     ('black_d',   8, 'pvc_black',  20, 610, 105, 115, 2.0, -1, -395, -655, 'plug', 'plug', 'cover light supply'),
     ('grey_f',   12, 'cable_grey',-50, 450, 110, 110, 1.3, 1, 190, -480, 'cap', 'plug', 'display cable'),
     ('red_d',     6, 'pvc_red',    0, 560, 100, 130, 1.8, -1, -198, -545, 'cut', 'round', 'heater supply'),
     ('black_e',   6, 'pvc_black',  60, 640, 80, 90, 2.4, 1, 310, -580, 'round', 'plug', 'door switch lead'),
    ]
    return Q
FL = [  # cables on the floor: name, radius, material, centre x z, half width, half length, turns, way out (points), end fittings
     ('floor_black', 10, 'pvc_black', 588, 1130, 138, 118, 2.4, [(690, 1290), (742, 1410), (705, 1560), (570, 1630)], 'plug', 'plug', 'extension lead')]
def room_of(kind, r):
    """radius and length that a fitting needs beyond the end of the jacket"""
    if not kind or kind == 'bolted': return r*1.1, 0.
    w, l = 3.6*r+12, 44+1.4*r; hr = max(4.2, min(8.4, r*.75)); lw = max(2.3*hr, r*1.5)
    return dict(plug=(w/2+1, l), cap=(w/2+11, l+17), bag=(w/2+9, l+25), round=(r+9.5, 46), coax=(r+4.5, 38), lug=(lw+1, 36+2*lw), capL=(max(r+13, lw), 106), coupB=(r+8, 75), coupR=(r+8, 75), gland=(r+8, 34), cut=(r*1.3, 60))[kind]
def laid():
    """points of every loose cable after settling"""
    C = []; h = 0.; ds = 20.
    for k, (n, r, m, cx, cz, a, b, t, s, xe, ye, e1, e0, use) in enumerate(specs()):
        ph = np.linspace(-2*math.pi*t, 0, int(t*22)+2); f = 1+ph/2/math.pi*2.3*r/a; f = np.maximum(f, .45); wob = 1+.05*np.sin(1.7*ph+k)
        x = cx+s*a*f*wob*np.cos(ph); z = cz+b*f*np.sin(ph); lay = L.TABLE['bridge_y']+14+r; zo = 872+r+5.5*k; pts = [(p, lay+h, q) for p, q in zip(x, z)]
        x0 = pts[-1][0]; sg = 1 if xe > 0 else -1; xl = sg*min(abs(xe), 230)
        pts += [(x0+.35*(xl-x0), lay+h, max(cz+70, 700)), (x0+.8*(xl-x0), lay+h-4, 790), (.4*xl+.6*xe, lay+h-40, zo-20), (xe, lay+h-120-abs(xe)*.25, zo)]
        yb = lay+h-120-abs(xe)*.25; ye2 = ye+h; pts += [(xe+8*math.sin(3*k), (yb+ye2)/2, zo+6), (xe+12*math.sin(2*k), ye2, zo+6+10*math.sin(k))]
        C.append((n, r, pts, e0, e1)); h += 2.25*r
    h = 0.
    for k, (n, r, m, cx, cz, a, b, t, way, e1, e0, use) in enumerate(FL):
        ph = np.linspace(-2*math.pi*t, 0, int(t*22)+2); f = 1+ph/2/math.pi*2.6*r/a; y = L.FLOOR+14+r+h
        pts = [(cx+a*g*math.cos(p)*(1+.06*math.sin(2.3*p)), y, cz+b*g*math.sin(p)) for p, g in zip(ph, f)]+[(p, y+3, q) for p, q in way]; C.append((n, r, pts, e0, e1)); h += 2.3*r
    boxes = np.array([(-153, -266, 0, 153, -236, 1004), (-136, -495, 850, -84, -250, 882), (84, -495, 850, 136, -250, 882), (-186, -262, 1108, 186, -194, 3400), (346, -1090, 560, 804, L.FLOOR+13.4, 1800)], float)
    key = hashlib.md5(repr((C, boxes.tolist(), 'v9')).encode()).hexdigest()[:12]; f = os.path.join(HERE, 'export', 'cables', 'laid_%s.npz' % key)
    if not os.path.exists(f):
        Q = []
        for n, r, pts, e0, e1 in C: q = spline(pts, 1500); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; u = np.linspace(0, d[-1], int(d[-1]/ds)+1); q = np.c_[[np.interp(u, d, q[:, j]) for j in range(3)]].T; n0, n1 = [int(math.ceil(room_of(e, r)[1]/ds)) for e in (e0, e1)]; v = (q[0]-q[2])/np.linalg.norm(q[0]-q[2]); w = (q[-1]-q[-3])/np.linalg.norm(q[-1]-q[-3]); Q.append(np.vstack([q[:1]+v*ds*np.arange(n0, 0, -1)[:, None], q, q[-1:]+w*ds*np.arange(1, n1+1)[:, None]]))
        G = [None]*len(C); aim = {s[0]: s[10]-.8*room_of(s[11], s[1])[1]-25 for s in specs()}
        for rnd, (steps, g, grow, it) in enumerate(((300, 4., 0., 7), (40, 3., .25, 8), (40, 3., .5, 8), (40, 3., .75, 8), (40, 3., 1., 8), (60, 1.5, 1., 12), (90, .4, 1., 14))):   # plugs grow to full size step by step
            rad, cab, rest, chord, pin = [], [], [], [], []
            for i, (n, r, pts, e0, e1) in enumerate(C):
                q = Q[i]
                if rnd == 1 and n in aim and e1 != 'bolted':         # cut the free end to its length, then let everything come to rest again
                    low = np.where((q[:, 1] < aim[n]) & (q[:, 2] > 850))[0]; e = int(low[0])+1 if len(low) else len(q); q = Q[i] = q[:e]; G[i] = (G[i][0][:e], G[i][1][:e])
                m = len(q); R = np.full(m, float(r)); (r0, l0), (r1, l1) = room_of(e0, r), room_of(e1, r); n0, n1 = int(math.ceil(l0/ds)), int(math.ceil(l1/ds)); R[m-n1-1:] = r+(r1-r)*grow; R[:n0+1] = r+(r0-r)*grow
                if not rnd: l = np.linalg.norm(np.diff(q, axis=0), axis=1); ch = np.zeros(m); ch[2:-2] = np.linalg.norm(q[4:]-q[:-4], axis=1); G[i] = (np.r_[l, 0], ch)
                l, ch = G[i][0].copy(), G[i][1].copy(); gr = max(grow, .1); ch[m-6-n1:-2] += gr*(3.99*ds-ch[m-6-n1:-2]); ch[2:6+n0] += gr*(3.99*ds-ch[2:6+n0]); pn = np.zeros(m)
                if e1 == 'bolted': pn[-3:] = 1; q[-3:, 2] = Z_LIP+r+6
                rad.append(R); cab.append(np.full(m, i)); rest.append(l); chord.append(ch); pin.append(pn)
            cab = np.concatenate(cab); X = settle(np.vstack(Q), np.concatenate(rad), cab, np.concatenate(rest), np.concatenate(chord), np.concatenate(pin), boxes, steps, g, it); Q = [X[cab == i].copy() for i in range(len(C))]
        os.makedirs(os.path.dirname(f), exist_ok=True); np.savez(f, X=X, cab=cab)
    Z = np.load(f); o = {}
    for i, (n, r, pts, e0, e1) in enumerate(C):
        q = Z['X'][Z['cab'] == i]; n0, n1 = [int(math.ceil(room_of(e, r)[1]/ds)) for e in (e0, e1)]; P = q[n0:len(q)-n1]; u = q[-1]-P[-2]; v = q[0]-P[1]; o[n] = (P, u/np.linalg.norm(u), v/np.linalg.norm(v))
    return o

# ------------------------------------------------------------------ fittings: z points out of the cable end, origin on the end face of the jacket
class Fit:
    """collects placements, one solid per kind and size"""
    def __init__(s, S): s.S, s.K = S, {}
    def put(s, id_, make, mat, T, name='', why=''):
        k = s.K.setdefault(id_, dict(solid=None, mat=mat, T=[], name=name, why=why))
        if k['solid'] is None: k['solid'] = make()
        k['T'] += T if isinstance(T, list) else [T]
    def flush(s):
        for i, k in s.K.items(): s.S.add(i, k['solid'], k['mat'], k['T'], k['name'], k['why'])
def relief(r, n=6, l=46):
    q = [(r+.05, -l)]; 
    for i in range(n): z = -l+i*l/n; q += [(r+1.6+2.6*i/n, z), (r+1.6+2.6*i/n, z+l/n*.6), (r+.8+2*i/n, z+l/n*.6), (r+.8+2*i/n, z+l/n)]
    return rev(q+[(r+4.4, 2), (r+.05, 2)], 16)
def shell_box(w, h, l, wall, floor, r=4): return box(w, h, l, (0, 0, l/2), r)-box(w-2*wall, h-2*wall, l, (0, 0, l/2+floor), max(.5, r-wall))
def ropes(P, r, n=12, step=9.):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; return spline(P, max(12, int(d[-1]/step)))
def sector(r, a0, a1, n): t = np.radians(np.linspace(a0, a1, n)); return np.r_[[(0, 0)], np.c_[r*np.cos(t), r*np.sin(t)]]
def lay_cable(S, id_, P, r, m, use, step=9.):
    q = ropes(P, r, step=step); nm = id_.replace('_', ' ')
    if m == 'earth': S.add('cable_'+id_, sweep(q, sector(r, 0, 250, 9), twist=len(q)*4), 'pvc_yellow', None, nm+', yellow part of the jacket', use+'; size assumed'); S.add('cable_'+id_+'_stripe', sweep(q, sector(r, 250, 360, 5), twist=len(q)*4), 'pvc_green', None, nm+', green part of the jacket', 'yellow and green together mean earth'); return ['cable_'+id_, 'cable_'+id_+'_stripe']
    if m == 'conduit': S.add('conduit_'+id_, hose(q, r, 0, 6., .22, 12), 'cable_grey', None, nm, use+'; size assumed'); return ['conduit_'+id_]
    S.add('cable_'+id_, sweep(q, circ(r, 12)), m, None, '%s, %d mm' % (nm, round(2*r)), use+'; size assumed'); return ['cable_'+id_]
def lead_end(F, kind, r, M, k=0):
    """hardware on one cable end; M = placement with z out of the end"""
    p = lambda *a, **q: mul(M, at(*a, **q)); s = '_r%g' % r
    if kind in ('plug', 'cap', 'bag'):
        w, h, l = 3.6*r+12, 2.*r+9, 44+1.4*r; nx = max(3, int((w-10)/5.2)); ny = 3 if h > 26 else 2
        F.put('plug_relief'+s, lambda: relief(r), 'plastic_white' if k % 2 else 'rubber', p(), 'ribbed strain relief', 'keeps the cable from breaking at the plug')
        F.put('plug_body'+s, lambda: union([shell_box(w, h, l, 2.4, l-15), box(w+3, h+3, 5, (0, 0, l-20), 5)]+[box(w*.7, h+1.6, 1.8, (0, 0, 9+4*i), 1) for i in range(4)]), 'plastic_white', p(), 'white multi-pin plug', 'joins the lead to its socket; size assumed')
        F.put('plug_insert'+s, lambda: box(w-5.4, h-5.4, 4, (0, 0, 2), 1.5), 'plastic_black', p(z=l-15), 'pin block', 'holds the pins apart')
        F.put('plug_pin', lambda: rev([(0, 0), (1.1, 0), (1.1, 8), (.5, 9.5), (0, 9.5)], 8), 'brass', [M@at(5.2*(i-(nx-1)/2), 5.4*(j-(ny-1)/2), l-11) for i in range(nx) for j in range(ny)], 'plug pin', 'carries one signal')
        F.put('plug_latch'+s, lambda: box(2.2, h*.55, l*.62, (0, 0, l*.31))+box(5, h*.55, 3, (-1.4, 0, l*.6)), 'plastic_white' if k % 3 else 'steel_rolled', [M@at(x*(w/2+2.7), 0, l*.34, rz=0 if x > 0 else 180) for x in (-1, 1)], 'plug latch', 'clicks into the socket')
        F.put('plug_screw', lambda: bolt(3, 5, 'button'), 'zinc', [M@at(x*w*.36, h/2, 22, rx=-90) for x in (-1, 1)], 'M3 screw of the plug shell', 'closes the two halves')
        if kind == 'cap': F.put('foam_cap'+s, lambda: shell_box(w+22, h+22, 34, 9.4, 13, 7), 'foam', p(z=l+16, rx=180), 'foam cap', 'protects the open pins during installation')
        if kind == 'bag':
            def bag():
                t = np.linspace(0, 2*math.pi, 40, endpoint=False); f = 1+.07*np.sin(5*t+1)+.05*np.sin(9*t); sq = lambda q: np.sign(q)*abs(q)**.55; pr = np.c_[(w/2+9)*sq(np.cos(t))*f, (h/2+9)*sq(np.sin(t))*f]; z = np.linspace(-30, l+24, 26); sc = np.interp(z, [-30, -22, -16, -4, l*.6, l+14, l+24], [(r+7)/(w/2+9), (r+7)/(w/2+9), (r+9)/(w/2+9), 1, 1.06, .95, .45])*(1+.03*np.sin(z*.7)); pa = np.c_[2*np.sin(z*.11), 2*np.cos(z*.13), z]
                return sweep(pa, pr, scale=sc)-sweep(np.vstack([pa[0]-(0, 0, 1), pa[1:-1], pa[-1]-(0, 0, 1.5)]), pr, scale=sc*(1-1.1/(h/2+9)))
            F.put('plug_bag'+s, bag, 'glass', p(), 'plastic bag', 'keeps dust and copper chips out of the plug')
            F.put('bag_tie'+s, lambda: ring(r+9.2, r+10.6, -2.4, 2.4, 20)+box(6, 6, 5, (0, r+12, 0))+box(3.6, 26, 1.1, (0, r+24, 0)), 'plastic_white', p(z=-24), 'tie round the bag', 'closes the bag')
    if kind == 'round':
        R = r+5.5
        F.put('round_boot'+s, lambda: relief(r, 5, 30), 'rubber', p(), 'rubber boot', 'strain relief')
        F.put('round_backshell'+s, lambda: rev([(r+.05, 2), (r+4, 2), (R, 12), (R, 26), (3, 26), (3, 20), (r+.05, 14)], 24), 'nickel', p(), 'connector back shell', 'clamps the screen')
        F.put('round_knurl'+s, lambda: CrossSection([np.array([((R+3.4-(.9 if i % 2 else 0))*math.cos(i*math.pi/28), (R+3.4-(.9 if i % 2 else 0))*math.sin(i*math.pi/28)) for i in range(56)])]).extrude(18).translate((0, 0, 14.5))-cyl(R+.15, 0, 60), 'steel_turned', p(), 'knurled ring', 'screws the connector to its socket')
        F.put('round_barrel'+s, lambda: ring(R-2.2, R-.2, 26, 45, 24), 'nickel', p(), 'connector barrel', 'surrounds the pins')
        F.put('round_insert'+s, lambda: cyl(R-2.3, 26, 33, n=24), 'plastic_black', p(), 'pin insert', 'holds the pins')
        F.put('round_pin', lambda: rev([(0, 0), (.8, 0), (.8, 7), (.3, 8), (0, 8)], 8), 'brass', [M@at(*pol((R-2.2)*.6, 60*i, 33)) for i in range(6)]+[M@at(z=33)], 'connector pin', 'carries one signal')
    if kind == 'coax':
        F.put('coax_boot'+s, lambda: relief(r, 3, 24), 'rubber', p(), 'boot', 'strain relief of the coax')
        F.put('coax_ferrule'+s, lambda: ring(r-.6, r+1.2, 2, 12, 20), 'nickel', p(), 'crimp ferrule', 'grips the braid')
        F.put('coax_nut'+s, lambda: ngon(6, 2*r+7, 12, 22)-cyl(r+1, 11, 23, n=20), 'nickel', p(), 'hexagon nut', 'pulls the plug tight')
        F.put('coax_shell'+s, lambda: rev([(r-.4, 12), (r+.9, 12), (r+.9, 27), (r+2.4, 27), (r+2.4, 37), (r-.4, 37)], 24), 'nickel', p(), 'plug shell, type N pattern', 'outer conductor')
        F.put('coax_ptfe'+s, lambda: ring(1.3, r-.5, 14, 30, 20), 'plastic_white', p(), 'insulator', 'keeps the pin in the middle')
        F.put('coax_pin', lambda: rev([(0, 0), (1.25, 0), (1.25, 18), (.5, 20), (0, 20)], 10), 'brass', p(z=14), 'centre pin', 'inner conductor')
    if kind in ('lug', 'bolted'):
        hr = max(4.2, min(8.4, r*.75)); w = max(2.3*hr, r*1.5); d = 2*round(hr-.3); 
        F.put('lug_sleeve'+s, lambda: rev([(r+.05, -26), (r+1.3, -26), (r+1.3, 0), (r*.8+3.2, 6), (r*.8+3.2, 16), (r*.8+2.1, 16), (r*.8+2.1, 6), (r+.05, 0)], 20), 'pvc_black' if r > 10 else 'rubber', p(), 'shrink sleeve', 'seals the lug')
        F.put('lug'+s, lambda: ring(r*.8, r*.8+2, .3, 26, 20)+(plate([(-w, 24), (w, 24), (w, 34+2*w), (-w, 34+2*w)], 4, [(0, 32+w, hr)], -2, r=w*.45).rotate((90, 0, 0)).rotate((0, 0, 0))), 'nickel', p(), 'ring lug, tinned copper', 'carries the current into the bolt')
        F.put('lug_core'+s, lambda: cyl(r*.8-.1, .3, 24, n=20), 'copper_bar', p(), 'bared copper core', 'pressed into the lug')
        if kind == 'lug': F.put('lug_tag_ring'+s, lambda: ring(r+1.4, r+3, -20, -12, 16), 'plastic_white' if k % 2 else 'pvc_red', p(), 'marker ring', 'tells the three phases and the earths apart')
        if kind == 'bolted':
            B = M@at(z=32+w, rx=90); B = B if B[2, 2] > 0 else M@at(z=32+w, rx=-90); zb = B[2, 3]-(L.VAC['end_zo'])
            F.put('earth_boss'+s, lambda: ring(d/2+.3, d*1.25, -zb+.3, -2.1, 24), 'steel_turned', B, 'earth boss', 'welded to the end plate; carries the earth lug; assumed'); F.put('earth_washer'+s, lambda: washer(d), 'zinc', B@at(z=2.1), 'washer', 'spreads the pressure')
            F.put('earth_bolt'+s, lambda: bolt(d, zb+.5), 'zinc', B@at(z=2.1+.16*d), 'M%d bolt, earth' % d, 'holds the lug on the boss')
    if kind in ('capL',):
        lead_end(F, 'lug', r, M, k); F.put('lug_cap'+s, lambda: cyl(r+13, 18, 100, r+9, 20)+cyl(r+13, 96, 104, n=20), 'foam', p(), 'foam cap over the lug', 'keeps the bare lug off the paint')
    if kind in ('coupB', 'coupR'):
        c = kind[-1]; blue = c == 'B'
        F.put('hose_ferrule'+s, lambda: rev([(r+.05, -30), (r+2.2, -30)]+[(r+2.2-(.8 if i % 2 else 0), -28+3*i) for i in range(9)]+[(r+2.2, 0), (r+.05, 0)], 24), 'steel_turned', p(), 'pressed ferrule', 'holds the hose on its tail')
        F.put('hose_tail'+s, lambda: ring(r*.55, r+1.5, .1, 8, 24)+(ngon(6, 2*r+8, 8, 20)-cyl(r*.55, 7, 21)), 'brass', p(), 'hose tail with hexagon', 'joins hose and coupling')
        F.put('coup_ring_'+c, lambda: ring(r-1, r+6, 20.2, 34, 24), 'pvc_blue' if blue else 'pvc_red', p(), 'coupling ring, '+('blue: supply' if blue else 'red: return'), 'colour tells the flow direction')
        F.put('coup_sleeve'+s, lambda: ring(r+.6, r+5, 34.2, 52, 24)+ring(r+4, r+6.5, 46, 50, 24), 'nickel', p(), 'sliding sleeve', 'opens the coupling')
        F.put('coup_nose'+s, lambda: ring(r*.55, r+.4, 34.2, 66, 24), 'brass', p(), 'coupling nose', 'pushes into the valve block')
        F.put('dust_cap_'+c, lambda: rev([(r+.6, 53), (r+4, 53), (r+4, 72), (r+2, 74), (0, 74), (0, 68.5), (r+.6, 68.5)], 24)+box(7, 4, 6, (0, r+5, 60)), 'pvc_blue' if blue else 'pvc_red', p(), 'dust cap', 'keeps the coupling clean')
        n = 9; t = np.linspace(0, 1, n); lk = lambda: sweep(np.c_[5.2*np.cos(np.arange(12)*math.pi/6), 3*np.sin(np.arange(12)*math.pi/6), np.zeros(12)], circ(.7, 5), True)
        F.put('cap_chain_link', lk, 'nickel', [M@at(0, r+9+16*math.sin(math.pi*x), 62-66*x, ry=90, rx=0, rz=0)@at(rx=90*(i % 2)) for i, x in enumerate(t)], 'chain link', 'keeps the cap with its coupling')
        F.put('chain_ring'+s, lambda: ring(r+2.3, r+3.8, -6, -2, 24)+box(4, 8, 4, (0, r+6.5, -4)), 'nickel', p(), 'ring of the chain', 'holds the chain on the hose')
    if kind == 'gland':
        F.put('gland_sleeve'+s, lambda: ring(r+.1, r+4, -22, 0, 24), 'plastic_black', p(), 'conduit gland', 'grips the ribs of the conduit')
        F.put('gland_hex'+s, lambda: ngon(6, 2*r+12, .1, 12)-cyl(r-2, -1, 13), 'nickel', p(), 'gland nut', 'tightens the gland')
        F.put('gland_thread'+s, lambda: stud(2*r+4, 12, 30, 1.5)-cyl(r-2, 11, 31), 'nickel', p(), 'gland thread', 'goes through the box wall')
        F.put('gland_locknut'+s, lambda: ngon(6, 2*r+13, 18, 23)-cyl(r+2.05, 17, 24), 'nickel', p(), 'lock nut', 'holds the gland in the wall')
        F.put('gland_wire', lambda: cable([(0, 0, 0), (3, 1, 25), (9, -4, 55), (6, -14, 90)], 2.2, 14, 7), 'pvc_red', [M@at(*pol(5, 120*i, 6), rz=120*i) for i in range(3)], 'wire in the conduit', 'waits for its terminal')
    if kind == 'cut':
        co = ['pvc_red', 'pvc_blue', 'pvc_black', 'pvc_green']; q = r*.42
        for j in range(4):
            a = 90*j+45; N = M@at(*pol(r*.55, a), rz=a); ln = 26+7*j
            F.put('core_%d' % j+s, lambda: cable([(0, 0, .2), (0, 0, 8), (r*.16, 0, ln*.6), (r*.5, 0, ln)], q, 8, 10), co[j], N, 'core of a cut cable', 'insulated conductor, bared for its terminal'); F.put('core_copper_%d' % j+s, lambda: cable([(r*.5, 0, ln+.1), (r*.75, 0, ln+13)], q*.72, 3, 9), 'copper_wind', N, 'bare strand end', 'copper of the conductor')
def ends(P): u = P[-1]-P[-3]; v = P[0]-P[2]; return P[-1], u/np.linalg.norm(u), P[0], v/np.linalg.norm(v)
def bundle_band(X, i, n, reach, wid, t):
    """band pulled round whatever runs alongside cable i at node n. X: name -> (points, r)"""
    P, r = X[i]; p = P[n]; w = P[n+1]-P[n-1]; w /= np.linalg.norm(w); M = frame(p, w, (0, 1, 0) if abs(w[1]) < .9 else (1, 0, 0)); A = np.linalg.inv(M); hit = [(0., 0., r)]; got = {i}
    cand = []
    for j, (Q, q) in X.items():
        l = Q@A[:3, :3].T+A[:3, 3]; c = np.where((l[:-1, 2] <= 0) & (l[1:, 2] > 0) | (l[:-1, 2] > 0) & (l[1:, 2] <= 0))[0]
        for k in c:
            f = l[k, 2]/(l[k, 2]-l[k+1, 2]); e = l[k]+f*(l[k+1]-l[k]); u = l[k+1]-l[k]; u /= np.linalg.norm(u)
            if abs(u[2]) > .955 and 1 < math.hypot(e[0], e[1]) < reach: cand.append((e[0], e[1], q, j))
    grow = True
    while grow and len(hit) < 6:
        grow = False
        for e in list(cand):
            if any(math.hypot(e[0]-h[0], e[1]-h[1]) < e[2]+h[2]+5 for h in hit): hit.append(e[:3]); got.add(e[3]); cand.remove(e); grow = True; break
    c = CrossSection.batch_hull([CrossSection.circle(h[2]+.15, 20).translate((h[0], h[1])) for h in hit]); o = c.offset(t, m3.JoinType.Round, 2, 24); b = o.bounds(); return M, c, o, b, hit
def looms(S, F, ids):
    """black conduit with two grey cables and one earth cable beside it, along the lower outside of the vessel; both ends still wait for their sockets"""
    r = 5.; rc = 11.4; Rb = 18.8; rng = np.random.default_rng(3); n, a, R = 'a', 219.5, 1020.
    zz = np.arange(-800, 801, 16.); bump = lambda z: 24*np.clip(1-(abs(z+110)-40)/90, 0, 1)**2*(3-2*np.clip(1-(abs(z+110)-40)/90, 0, 1))
    SZ = (768, 592, 128, 0, -592, -768, 240, 496, -256, -496)
    if True:
        e = np.array(pol(1, a)); t = np.array([-e[1], e[0], 0]); C = (R+bump(zz))[:, None]*e+np.c_[0*zz, 0*zz, zz]; g = lambda q, d: C+q*(math.cos(math.radians(d))*e+math.sin(math.radians(d))*t)
        P = g(Rb-rc-.1, 30); X = spline(np.vstack([P[0]+[4, -26, -88], P[0]+[1, -7, -46], P[2:-2:3], P[-1]+[1, -6, 50], P[-1]+[6, -44, 100], P[-1]+[12, -118, 122]]), 420)
        S.add('loom_conduit', hose(X, rc, 0, 5.5, .2, 12), 'pvc_black', None, 'black corrugated conduit along the vessel', 'sleeve for the sensor and control leads; size assumed'); ids.append('loom_conduit'); x1, u1, x0, u0 = ends(X); lead_end(F, 'gland', rc, frame(x1, u1), 1); lead_end(F, 'gland', rc, frame(x0, u0), 2)
        for j, (d, m, w) in enumerate(((210-43.6, 'cable_grey', 190), (210, 'earth', 120), (210+43.6, 'cable_grey', 265))):
            P = g(Rb-r-.15, d); u = (78, 16, -48)[j]; pre = [P[0]+[u*.7, -w*.5, -122-8*j], P[0]+[u*.5, -w*.17, -96-8*j], P[0]+[u*.1, -3, -44]]; post = [P[-1]+[u*.12, -3, 50], P[-1]+[u*.6, -w*.25, 100+11*j], P[-1]+[u, -w*.72, 116+11*j], P[-1]+[u*1.05, -w*1.02, 114+11*j]]; X = spline(np.vstack([pre, P[2:-2:3], post]), 200); ids.extend(lay_cable(S, 'loom_%d' % j, X, r-.05, m, 'runs beside the conduit to the service end', step=14.)); x1, u1, x0, u0 = ends(X); lead_end(F, ('plug', 'lug', 'round')[j], r, frame(x1, u1, (1, .3, .2)), j); lead_end(F, ('round', 'lug', 'plug')[j], r, frame(x0, u0, (1, .3, .2)), j+1)
        B = lambda z: frame(C[int(round((z+800)/16))], (0, 0, 1), -t)                     # y points away from the vessel
        if B(0)[:3, 1]@e < 0: B = lambda z: frame(C[int(round((z+800)/16))], (0, 0, 1), t)
        foot = -(R-L.VAC['shell_ro'])
        for z in SZ:
            dbl = 200 < abs(z) < 560; h = 8.2 if dbl else 0; M = B(z)@at(z=float(rng.uniform(-3, 3)))
            F.put('loom_clip', lambda: (ring(Rb+2.1, Rb+3.6, -8, 8, 28)+box(2*Rb+34, 2, 16, (0, -Rb-4.6, 0)))-cyl(Rb+2.05, -9, 9, n=28)-put(union([cyl(2.8, -9, 9, n=12).translate((x, 0, 0)) for x in (-Rb-11, Rb+11)]), at(y=-Rb-4.6, rx=90)), 'steel_rolled', M, 'P-clip of the loom', 'holds the loom every 150 to 250 mm; assumed')
            F.put('loom_clip_rubber', lambda: ring(Rb+.1, Rb+2.05, -10, 10, 28), 'rubber', M, 'rubber lining of the clip', 'saves the jackets')
            top = Rb+5.7; F.put('loom_pad_'+('low' if dbl else 'high'), lambda: box(2*Rb+32, -foot-top-h-.4, 24, (0, -(top+(-foot-h))/2, 0))-put(union([cyl(2.6, -30, 30, n=12).translate((x, 0, 0)) for x in (-Rb-11, Rb+11)]), at(y=-Rb-8, rx=90)), 'paint_white', M, 'weld-on pad for the clip', 'takes the clip screws; assumed')
            sc = [M@at(x=x, y=-Rb-3.5, rx=-90) for x in (-Rb-11, Rb+11)]; F.put('loom_clip_washer', lambda: washer(5), 'zinc', sc, 'M5 washer', 'under the clip screw'); F.put('loom_clip_screw', lambda: bolt(5, 7, 'button'), 'zinc', [q@at(z=.85) for q in sc], 'M5 button screw', 'holds the P-clip')
        k = 0
        for z in np.arange(-752, 753, 48):
            if min(abs(z-c) for c in SZ) < 20 or 25 < abs(z+110) < 150: continue
            k += 1
            if k % 2: F.put('loom_tie_%d' % (k % 3), lambda: ring(Rb+.1, Rb+1.4, -2.4, 2.4, 24)+box(7, 5.5, 6.4, (0, Rb+3.2, 0))+box(1.2, 9+7*(k % 3), 4, (1, Rb+8+3.5*(k % 3), 0)), 'plastic_black', B(z)@at(rz=(-40, 25, 70)[k % 3]), 'tie band on the loom', 'keeps cables and conduit together')
            else: F.put('lacing_loop', lambda: sweep(np.c_[(Rb+.75)*np.cos(np.arange(28)*math.pi/14), (Rb+.75)*np.sin(np.arange(28)*math.pi/14), np.zeros(28)], circ(.7, 6), True)+ball(1.9, 10).translate((0, Rb+1.2, 0))+cable([(0, Rb+1, 0), (3, Rb+3, 2), (5, Rb+3, 8), (4, Rb+2, 14)], .6, 8, 6), 'sglass', B(z), 'lacing: loop and knot of waxed cord', 'ties the loom the old way, between the tie bands')
def spare_coil(S, F, ids):
    """spare length of the magnet monitor cable, on a hook on the end plate"""
    hx, hy, r = 415., -486., 6.; z0 = L.VAC['end_zo']
    t = np.arange(0, 2*math.pi*6.2, .16); T = t/2/math.pi; A = np.interp(T, range(8), 98+np.array([0, 9, -7, 12, 3, -10, 6, 0])); H = np.interp(T, range(8), 250+np.array([0, 22, -12, 30, 8, -16, 14, 0]))
    y = hy+6+r-(H/2)*(1-np.cos(t)); x = hx+A*np.sin(t)*(.72+.18*(1-np.cos(t))); z = z0+22+r+(2*r+.9)*T
    tail = [(x[-1]+30, y[-1]-46, z[-1]+8), (x[-1]+22, y[-1]-120, z[-1]+10), (x[-1]+26, y[-1]-190, z[-1]+6)]; P = np.vstack([np.c_[x, y, z][::2], tail]); X = spline(P, 420)
    S.add('cable_spare_coil', sweep(X, circ(r, 11)), 'pvc_red', None, 'spare coil, magnet monitor lead', 'six turns kept for the final run to the wall; size assumed'); ids.append('cable_spare_coil'); a, u, b, v = ends(X); lead_end(F, 'round', r, frame(a, u, (1, 0, .2)), 1); lead_end(F, 'round', r, frame(b, v, (0, 0, 1)), 2)
    ex = z0+22+7*(2*r+.9)+4; F.put('hook_plate', lambda: plate([(-22, -34), (22, -34), (22, 34), (-22, 34)], 5, [(0, -22, 3.3), (0, 22, 3.3)], r=6), 'steel_rolled', at(hx, hy, z0+3.1), 'plate of the cable hook', 'spreads the load; assumed'); F.put('hook_glue', lambda: plate([(-21, -33), (21, -33), (21, 33), (-21, 33)], 2.9, r=5), 'rubber', at(hx, hy, z0+.15), 'adhesive pad', 'bonds the hook without drilling the vessel; assumed')
    F.put('hook_bar', lambda: pipe([(0, 0, 8.2), (0, 0, ex-z0), (0, 26, ex-z0+13)], 5.5, 0, 14, 14), 'zinc', at(hx, hy, z0), 'cable hook', 'carries the coil'); F.put('hook_screw', lambda: bolt(6, 4.5, 'button'), 'zinc', [at(hx, hy+q, z0+8.1) for q in (-22, 22)], 'M6 button screw', 'holds the hook plate')
    for k, (fr, tw) in enumerate(((.22, 1), (.5, 0), (.76, 1))):                                         # three straps round the whole coil
        ang = 2*math.pi*fr; c = np.array([np.interp(q*2*math.pi+ang, t, np.arange(len(t))) for q in range(6)]).astype(int); p = np.c_[x, y, z][c]; m = p.mean(0); d = np.c_[x, y, z][c[2]+1]-np.c_[x, y, z][c[2]-1]; d[2] = 0; M = frame(m, d, (0, 0, 1)); l = (p-m)@M[:3, :3]
        cs = CrossSection.batch_hull([CrossSection.circle(r+.8, 16).translate((q[0], q[1])) for q in l]); o = cs.offset(1.6, m3.JoinType.Round, 2, 24); bb = o.bounds(); id_ = 'strap_coil_%d' % k; S.add(id_, (o-cs).extrude(16).translate((0, 0, -8)), 'pvc_blue' if tw else 'rubber', M, 'hook-and-loop strap round the spare coil', 'keeps the turns together'); ids.append(id_)
def plate_clips(S, F, W):
    """P-clips on standoffs where a hanging cable comes near the end plate"""
    k = 0; used = []
    for n, (P, r) in W.items():
        c = [i for i in range(6, len(P)-7) if P[i][1] < -468 and P[i][2]-L.VAC['end_zo'] < 40+r and abs(P[i][0]) < 460]
        for i in c[::6][:2]:
            d = P[i+1]-P[i-1]; d[2] = 0; x = np.cross((0, 0, 1), d); s = 1 if (k % 2) else -1; M = frame(P[i], d, x*s); y = M[:3, 1]; s2 = 1 if y[2] > 0 else -1; g = P[i][2]-L.VAC['end_zo']; tr = '_r%g' % r; k += 1; o = r+14
            Z = M@at(x=o)@at(rx=-90*s2)      # z out of the end plate, at the screw
            if any(math.hypot(Z[0, 3]-a, Z[1, 3]-b) < 34 for a, b in used): continue
            used.append((Z[0, 3], Z[1, 3]))
            F.put('pclip'+tr, lambda: ring(r+1.4, r+2.9, -6, 6, 20)+(box(22, 3, 12, (r+13, 0, 0))-put(cyl(2.7, -5, 5, n=12), at(x=o, rx=90)))-cyl(r+1.35, -7, 7, n=20), 'steel_rolled', M, 'P-clip on the end plate', 'takes the weight of the cable off its lug'); F.put('pclip_rubber'+tr, lambda: ring(r+.1, r+1.35, -7.5, 7.5, 20), 'rubber', M, 'rubber lining of the P-clip', 'saves the jacket')
            h = g-1.7; S.add('standoff_%02d' % k, union([ngon(6, 10, 2.2, h), cyl(15, .2, 2.3, n=24)])-cyl(2.55, h-9, h+1, n=12), 'nickel', Z@at(z=-g), 'standoff with foot plate', 'glued to the end plate, so the vessel is not drilled; assumed'); F.put('pclip_washer', lambda: washer(5), 'zinc', Z@at(z=1.6), 'M5 washer', 'under the clip screw'); F.put('pclip_screw', lambda: bolt(5, 9, 'button'), 'zinc', Z@at(z=2.45), 'M5 button screw', 'holds the P-clip')
def build():
    S = Sub('cables', 'none'); F = Fit(S); X = laid(); sp = {q[0]: (q[1], q[2], q[11], q[12], q[13]) for q in specs()}; sp.update({q[0]: (q[1], q[2], q[9], q[10], q[11]) for q in FL}); W = {}; ids = []
    for k, (n, (r, m, e1, e0, use)) in enumerate(sp.items()):
        P, u, v = X[n]; a, b = P[-1], P[0]; W[n] = (P, r); ids += lay_cable(S, n, P, r, m, use); flat = lambda d: np.cross((0, 1, 0), d) if abs(d[1]) < .9 else np.array((0, 0, 1.))
        up = (0, 0, 1) if e1 == 'bolted' else flat(u) if n.startswith('floor') or abs(u[1]) < .6 else (.3, .2, 1); M = frame(a, u, np.cross(u, up) if e1 == 'bolted' else up); lead_end(F, e1, r, M, k)
        if e0: lead_end(F, e0, r, frame(b, v, flat(v)), k+1)
        for g, nd in enumerate((-9, 9)):                        # printed flags near both ends
            if len(P) > 30 and not (g and k % 3 == 0): w = P[nd+1]-P[nd-1]; T = frame(P[nd], w, (1, .2, .8)); F.put('flag_r%g' % r, lambda: (ring(r+.05, r+.7, -11, 11, 16)+box(40, .9, 22, (r+20, 0, 0))), 'label', T, 'cable flag', 'number of the lead, one at each end'); F.put('flag_print_r%g' % r, lambda: union([box(b, 1.5, 2.2, (r+c, 0, z)) for b, c, z in ((24, 19, 6), (15, 15, 1), (28, 21, -4), (9, 12, -8))]), 'pvc_black', T, 'print on the flag', 'number and destination')
    rng = np.random.default_rng(5); nt = 0
    for k, (n, (P, r)) in enumerate(W.items()):                 # ties, straps, lacing round the settled bundles
        for f in (.10, .22, .34, .47, .60, .74, .86):
            i = int(f*len(P)); 
            if i < 6 or i > len(P)-8: continue
            velcro = (k*7+int(f*100)) % 6 == 0; wid, t = (18., 1.8) if velcro else (4.6, 1.3); M, c, o, b, hit = bundle_band(W, n, i, 44, wid, t)
            if velcro: sol = (o-c).extrude(wid).translate((0, 0, -wid/2))+box(16, t, wid*.96, (0, b[3]+t/2-.2, 0)); S.add('strap_%02d' % nt, sol, ('pvc_blue', 'pvc_red', 'rubber')[k % 3], M, 'hook-and-loop strap', 'holds %d turns of a coil together' % len(hit))
            else: tl = float(rng.uniform(7, 34)); y = b[3]; j = max(hit, key=lambda h: h[1]+h[2]); sol = (o-c).extrude(wid).translate((0, 0, -wid/2))+box(7, 6, wid+2, (j[0], y+2.6, 0))+box(1.2, tl, wid-.6, (j[0], y+5+tl/2, 0)).rotate((0, 0, 0)); S.add('tie_%02d' % nt, sol, 'plastic_white' if (k+int(f*10)) % 3 else 'plastic_black', M, 'tie band with cut tail', 'holds %d cable%s together' % (len(hit), 's' if len(hit) > 1 else ''))
            ids.append(('strap_%02d' if velcro else 'tie_%02d') % nt); nt += 1
    looms(S, F, ids); spare_coil(S, F, ids); plate_clips(S, F, W)
    F.flush(); names = [p['id'] for p in S.parts]
    for n, r in [(n, q[0]) for n, q in sp.items()]:              # moulded or pressed on to the end of their own cable
        for c in [x for x in ('cable_'+n, 'cable_'+n+'_stripe', 'conduit_'+n) if x in names]:
            for q in ('plug_relief', 'plug_body', 'round_boot', 'round_backshell', 'coax_boot', 'coax_ferrule', 'lug_sleeve', 'lug_core', 'lug', 'hose_ferrule', 'hose_tail', 'gland_sleeve', 'gland_hex', 'bag_tie', 'plug_bag', 'flag', 'pclip_rubber'): S.fit(c, '%s_r%g' % (q, r))
    for a in names:
        for b in names:
            if a < b and (a.startswith(('tie_', 'strap_')) or b.startswith(('tie_', 'strap_')) or a.split('_')[0] == b.split('_')[0] == 'lug'): S.fit(a, b)
    return S
