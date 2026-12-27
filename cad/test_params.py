"""Moves the main dimensions and rebuilds the whole machine each time. Fails if a part does not build, is not a valid solid, or round parts collide.
usage: python test_params.py [full]   (full = solid-against-solid clearance for the nominal machine as well, about 6 minutes)"""
import copy, sys, time
import layout as L, machine as M, clearance as C, insertion as I
RAD = ('R_BORE_WARM', 'R_VES_OUT', 'R_PATIENT', 'R_RF', 'R_RFSHIELD', 'R_GX', 'R_GY', 'R_GZ', 'R_SX', 'R_SY', 'R_SZ', 'R_SHIM')
P0 = L.params_copy()
def radii(d): return dict({k: getattr(P0, k)+d for k in RAD}, COILS=[(n, N, Y, z, ri+d, s) for n, N, Y, z, ri, s in P0.COILS], CENTRE=P0.CENTRE[:4]+(P0.CENTRE[4]+d,)+P0.CENTRE[5:])
def coils(**ch):          # name=(d_turns, d_layers, d_z)
    f = lambda q: (q[0], q[1]+ch.get(q[0], (0, 0, 0))[0], q[2]+ch.get(q[0], (0, 0, 0))[1], q[3]+ch.get(q[0], (0, 0, 0))[2], q[4], q[5])
    return dict(COILS=[f(q) for q in P0.COILS], CENTRE=f(P0.CENTRE))
SETS = {'nominal': {}, 'bore and everything round it +20 mm': radii(.020), 'bore and everything round it -15 mm': radii(-.015),
        'M3 8 turns longer and 10 mm further out, S1 6 turns shorter': coils(M3=(8, 0, .010), S1=(-6, 0, 0)),
        'M3 4 layers thinner, S1 4 layers thicker, S0 6 turns wider': coils(M3=(0, -4, 0), S1=(0, 4, 0), S0=(6, 0, 0)),
        'four main pairs instead of three (M2 split, coils only illustrative)': dict(COILS=[('M1',70,12,.0943,.521,1),('M2',34,16,.262,.520,1),('M4',34,16,.352,.520,1),('M3',77,36,.65088,.498,1),('S1',62,26,.60378,.860,-1)]),
        'head-only: bore 600 mm, all coils smaller and closer (illustrative)': dict({k: getattr(P0, k)-d for k, d in dict(R_BORE_WARM=.150, R_PATIENT=.120, R_RF=.120, R_RFSHIELD=.118, R_GX=.118, R_GY=.118, R_GZ=.118, R_SX=.146, R_SY=.146, R_SZ=.146, R_SHIM=.133).items()}, L_GRAD=1.0, N_TRAY=16, N_POCKET=11, SHIM_W=.045,
            COILS=[('M1',50,14,.070,.371,1),('M2',52,18,.225,.370,1),('M3',56,40,.460,.348,1),('S1',46,24,.445,.620,-1)], CENTRE=('S0',18,8,0.,.620,-1)),
        'gradient coil 100 mm shorter, 20 trays': dict(L_GRAD=1.30, N_TRAY=20, N_POCKET=13)}
def main(full):
    bad = 0; st = L.load_stack()
    for name, ov in SETS.items():
        t = time.time()
        try:
            A, D, out = M.build(L.params_copy(**ov), st, log=False); inv = [k for k, v in out.items() for s in v if not s.is_valid or M.vol(s) <= 0 or max(map(abs, (*s.bounding_box().min, *s.bounding_box().max))) > 6000]        # nothing in the room is further than 6 m from the isocentre
            c, _, g, _ = C.run(L.params_copy(**ov), st, log=False, solids=full and name == 'nominal'); w = [x['gap'] for x in C.warm(D) if not x['ok']]; b = [r['part'] for r in I.run(L.params_copy(**ov), st) if not r['free']]
            ok = not (inv or c or w or b); print('%-62s %s  %d parts, bore %.0f mm, OD %.0f mm, length %.0f mm  %.0fs' % (name, 'ok  ' if ok else 'FAIL', len(A), 2e3*D.r_vb, 2e3*D.r_voo, 2e3*D.z_vo, time.time()-t), flush=True)
            if not ok: print('   invalid', inv, 'clashes', c, 'tight', w, 'cannot get in', b, flush=True); bad += 1
        except Exception as e: bad += 1; print(name, 'FAIL', type(e).__name__, e, flush=True)
    # a change that cannot be built must say so instead of drawing nonsense
    try: L.build(L.params_copy(R_BORE_WARM=.470), st); print('impossible bore accepted: FAIL'); bad += 1
    except ValueError as e: print('bore +20 mm with the coils left where they are is refused:', e)
    # nominal must equal the cryostat stack
    D = L.dims(P0, st); S = {p['id']: p for p in st['parts']}
    for n, a, b in (('HV_SHELL', D.r_hoi, 'r_in'), ('RS_SHELL', D.r_soi, 'r_in'), ('VV_SHELL', D.r_voi, 'r_in'), ('VV_SHELL', D.r_voo, 'r_out'), ('HV_END', D.z_hi, 'z1'), ('RS_END', D.z_si, 'z1'), ('VV_END', D.z_vi, 'z1'), ('VV_END', D.z_vo, 'z2'), ('HV_BORE', D.r_hb, 'r_in'), ('RS_BORE', D.r_sb, 'r_in')):
        if abs(S[n][b]-a) > 1e-4: print('differs from stack.json:', n, b, S[n][b], a); bad += 1
    print('all good' if not bad else '%d failures' % bad); return bad
if __name__ == '__main__': sys.exit(main('full' in sys.argv) > 0)
