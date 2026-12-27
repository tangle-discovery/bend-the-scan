"""Oxygen in the scanner room when helium comes in, by time and height; the push on the door; the fan it would take. -> room_air.json. About a minute.
The room is a stack of 5 cm layers at 1 atm. Each holds air and helium at its own temperature. Helium enters under the ceiling, drags air with it, and settles where its
density fits; heavier gas over lighter mixes at once. Walls warm it. What does not fit leaves by the gaps: half at the floor (door), half at the ceiling (ducts).
ASSUMED: room size, gap area, gas arriving at 40 K, air dragged along (5 kg per kg, 2 and 10 tried), stirring, wall warming 8 W/m2K. A sketch, not a fire-safety model: the bounds beside it need no model."""
import json, os, time; HERE = os.path.dirname(os.path.abspath(__file__)); t0 = time.time()
import numpy as np
ev = json.load(open(HERE+'/../quench/event.json')); HT = json.load(open(HERE+'/../cryo/heat.json'))['cold_head_off']
R_, PA, TA, Mh, Ma, ch_, ca_ = 8.314, 1.013e5, 293., 4.0026e-3, 28.96e-3, 5193., 1005.; O2A = 20.9
ROOM = dict(length_m=7.6, width_m=5.0, height_m=3.0, scanner_takes_m3=4.6, door_m=[1.2, 2.1], gaps_m2=.10); SMALL = dict(ROOM, length_m=6.4, width_m=4.7, height_m=2.5)
HEIGHTS = dict(ceiling=-.10, standing_mouth=1.6, lying_on_table=1.0, crawling=.30, wall_sensor=1.5); LEVELS = (19.5, 18., 16., 10., 6.); CD = .6
FAN = 1200*.3048**3/60                                                  # m3/s, GE planning sheet: at least 1200 CFM (34 m3/min)
volume = lambda r: r['length_m']*r['width_m']*r['height_m']-r['scanner_takes_m3']
def settle(nh, na, H):
    """merge neighbours until density falls with height; mass and heat are kept"""
    st = []
    for i in range(len(nh)):
        b = [nh[i], na[i], H[i], 1]
        while st:
            a = st[-1]; d = lambda q: (q[0]*Mh+q[1]*Ma)/((q[0]+q[1])*q[2]/(q[0]*Mh*ch_+q[1]*Ma*ca_))
            if d(b) > d(a)*(1+1e-9): b = [a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3]]; st.pop()
            else: break
        st.append(b)
    n = [b[3] for b in st]; return tuple(np.repeat([b[k]/b[3] for b in st], n) for k in range(3))
def simulate(flow, tend, room=ROOM, fan=0., drag=5., Tin=40., K=.01, dt=.1, h=8., dz=.05, low=.5, keep=.5, zsrc=.8):
    """flow(t) kg/s of helium into the room. Per layer: moles of helium, moles of air, heat content H = sum(m cp T). Volumes are remapped every step."""
    N = int(round(room['height_m']/dz)); A = volume(room)/room['height_m']; v = A*dz; nh = np.zeros(N); na = np.full(N, PA*v/(R_*TA)); H = na*Ma*ca_*TA; zc = (np.arange(N)+.5)*dz
    wall = 2*(room['length_m']+room['width_m'])*dz*np.ones(N); wall[[0, -1]] += room['length_m']*room['width_m']; t = 0.; rows = []; nxt = 0.; acc = []; rec = None; top = zc > room['height_m']-zsrc
    while t <= tend+1e-9:
        x = na/(nh+na)*O2A; T = H/(nh*Mh*ch_+na*Ma*ca_); m = flow(t)*dt; Q = 0.
        rec = None
        if t >= nxt-1e-9:
            rec = [t]+[float(np.interp(z if z > 0 else room['height_m']+z, zc, x)) for z in HEIGHTS.values()]+[float(x.mean()), float(np.interp(1.6, zc, T))]; nxt += keep
            if rows: rows[-1][-2] = float(np.mean(acc))                  # gas pushed out, mean over the last half second
            acc = []
        if m > 0:                                                        # the jet: takes gas from the top zone, mixes, settles as one parcel
            tot = (nh*Mh+na*Ma)[top].sum(); f = min(.5, drag*m/tot); ph, pa, pH = nh[top].sum()*f+m/Mh, na[top].sum()*f, H[top].sum()*f+m*ch_*Tin
            nh[top] *= 1-f; na[top] *= 1-f; H[top] *= 1-f; Tp = pH/(ph*Mh*ch_+pa*Ma*ca_); rp = (ph*Mh+pa*Ma)/((ph+pa)*R_*Tp/PA); r = (nh*Mh+na*Ma)/((nh+na)*R_*T/PA)
            j = min(N-1, int((r > rp).sum())); w = np.exp(-((zc-zc[j])/.15)**2); w /= w.sum(); nh += ph*w; na += pa*w; H += pH*w
        T = H/(nh*Mh*ch_+na*Ma*ca_); H += h*wall*(TA-T)*dt
        a = K*dt/dz**2; k = max(1, int(np.ceil(a/.4)))                    # stirring
        for _ in range(k):
            for q in (nh, na, H): d = np.diff(q)*a/k; q[:-1] += d; q[1:] -= d
        nh, na, H = settle(nh, na, H); T = H/(nh*Mh*ch_+na*Ma*ca_); vol = (nh+na)*R_*T/PA
        def out(V, idx):                                                 # take volume V out, starting at the floor or the ceiling
            for i in idx:
                if V <= 0: break
                g = min(1., V/vol[i]); nh[i] *= 1-g; na[i] *= 1-g; H[i] *= 1-g; V -= g*vol[i]; vol[i] *= 1-g
        ex = vol.sum()-v*N
        if fan: out(fan*dt, range(N-1, -1, -1)); 
        net = vol.sum()-v*N
        if net > 0: out(net*low, range(N)); out(net*(1-low), range(N-1, -1, -1))
        elif net < 0: k_ = -net*PA/(R_*TA); na[0] += k_; H[0] += k_*Ma*ca_*TA; vol[0] += -net
        e0 = np.concatenate([[0], np.cumsum(vol)]); e0 *= v*N/e0[-1]; e1 = np.arange(N+1)*v
        nh, na, H = (np.diff(np.interp(e1, e0, np.concatenate([[0], np.cumsum(q)]))) for q in (nh, na, H))
        acc.append(max(0., ex/dt-fan))
        if rec is not None: rows.append(rec+[acc[-1], flow(t)])
        t += dt
    return np.array(rows)
r3 = lambda v: float(f'{v:.3g}')
def report(z, room=ROOM, every=1):
    n = list(HEIGHTS); g = z[:, -2]; dp = .5*1.2*(g/CD/room['gaps_m2'])**2; Ad = np.prod(room['door_m'])
    d = dict(lowest_oxygen_pct={k: r3(z[:, 1+i].min()) for i, k in enumerate(n)}, seconds_to_pct={k: {str(L): (r3(z[np.argmax(z[:, 1+i] < L), 0]) if (z[:, 1+i] < L).any() else None) for L in LEVELS} for i, k in enumerate(n)}, coldest_at_mouth_C=r3(z[:, -3].min()-273.15), gas_pushed_out_peak_m3_s=r3(g.max()), overpressure_peak_Pa=r3(dp.max()), push_on_door_kN=r3(dp.max()*Ad/1e3), pull_needed_at_handle_kN=r3(dp.max()*Ad/2e3), seconds_door_needs_over_150_N_at_handle=r3((dp*Ad/2 > 150).sum()*(z[1, 0]-z[0, 0])))
    d['trace'] = dict(t_s=[r3(v) for v in z[::every, 0]], **{k: [r3(v) for v in z[::every, 1+i]] for i, k in enumerate(n)}); return d
tq, mq = np.array(ev['t_s']), np.array(ev['vent_kg_s']); vent = lambda f: (lambda t: f*float(np.interp(t, tq, mq))); kg_all = float(max(ev['gas_out_kg'])); peak = float(mq.max()); t_disc = float(tq[np.argmax(mq > 0)])
out = dict(what=__doc__.split('\n')[0], cls='computed on assumed room; helium flow from analysis/quench/event.json', note='teaching design, not a medical device', room=dict(ROOM, air_m3=r3(volume(ROOM)), why='assumed: the box that just holds the 5 gauss line, 2.5 m to each side and 3.8 m to each end; scanner volume computed'), small_room=dict(SMALL, air_m3=r3(volume(SMALL)), why='assumed small site; Siemens Aera sheet gives 6.42 m length and 2.40 m height as least'), helium_out_kg=r3(kg_all), first_disc_opens_at_s=r3(t_disc), clock='seconds count from the start of the quench', heights_m={k: (v if v > 0 else r3(ROOM['height_m']+v)) for k, v in HEIGHTS.items()})
S = {}
def case(k, z, room=ROOM, every=2): S[k] = report(z, room, every); print(k, S[k]['lowest_oxygen_pct'], S[k]['seconds_to_pct']['standing_mouth'], S[k]['push_on_door_kN'], S[k]['coldest_at_mouth_C'], round(time.time()-t0), flush=True)
S['vent_working'] = dict(lowest_oxygen_pct=O2A, note='all the helium goes outdoors; the room does not change. The pipe must be lagged: bare metal this cold drips liquid air')
for f in (.05, .20, 1.):
    k = f'leak_{int(f*100)}_pct' if f < 1 else 'vent_blocked_all_into_room'; case(k, simulate(vent(f), 150.)); case(k+'_fan_on', simulate(vent(f), 150., fan=FAN))
for nm, kw in (('drag_2', dict(drag=2.)), ('drag_10', dict(drag=10.)), ('stir_x5', dict(K=.05)), ('gas_10K', dict(Tin=10.)), ('dt_half', dict(dt=.05))):
    for f in (.05, 1.): case(f'check_{nm}_{int(f*100)}pct', simulate(vent(f), 60., **kw), every=20)
case('small_room_leak_5_pct', simulate(vent(.05), 150., room=SMALL), SMALL); case('small_room_all', simulate(vent(1.), 60., room=SMALL), SMALL)
# a stopped cooler for one night, its gas coming into the room instead of outdoors, fan off
night = HT['boiloff_L_per_day_5d']*.125/86400; hrs = 10.
for nm, K in (('still_air', 7e-5), ('usual_drafts', 1e-3)): z = simulate(lambda t: night, hrs*3600, K=K, dt=10., keep=600., Tin=280.); S['night_'+nm] = report(z, ROOM, 6); S['night_'+nm]['hours_to_19p5_at_ceiling'] = r3(z[np.argmax(z[:, 1] < 19.5), 0]/3600); S['night_'+nm]['hours_to_19p5_standing'] = r3(z[np.argmax(z[:, 2] < 19.5), 0]/3600) if (z[:, 2] < 19.5).any() else None; print('night', nm, S['night_'+nm]['lowest_oxygen_pct'], S['night_'+nm]['hours_to_19p5_standing'], S['night_'+nm]['hours_to_19p5_at_ceiling'], round(time.time()-t0), flush=True)
out['cases'] = S
# bounds that need no model
Vr = volume(ROOM); nr = PA*Vr/(R_*TA); m3 = lambda kg: kg/Mh*R_*TA/PA; H_ = {}
for k, kg in (('leak_5_pct', .05*kg_all), ('leak_20_pct', .2*kg_all), ('all', kg_all), ('night', night*hrs*3600)): H_[k] = dict(helium_kg=r3(kg), at_room_temperature_m3=r3(m3(kg)), if_evenly_mixed_oxygen_pct=r3(O2A*np.exp(-m3(kg)/Vr)), if_layered_pure_helium_layer_m=r3(min(3., m3(kg)/Vr*3)))
out['hand_checks'] = dict(bounds=H_, rule='evenly mixed: 20.9 x exp(-helium volume / room volume)', seconds_to_fill_the_room_once_at_peak=r3(nr*Mh/peak))
need = lambda q, L: q*O2A/(O2A-L)                                         # fan that holds L percent when q m3/s of warm helium comes in, evenly mixed
out['fan'] = dict(GE_least_m3_s=r3(FAN), GE_changes_per_hour_in_our_room=r3(FAN*3600/(38*3)), source='gehc-sp-signa-champ-8-314f.pdf page 15, published', needed_m3_s={k: {f'hold_{L}': r3(need(m3(q), L)) for L in (19.5, 18.)} for k, q in (('all_at_peak', peak), ('leak_5_pct_at_peak', .05*peak), ('night', night))}, GE_fan_holds_18_pct_up_to_g_s=r3(FAN*(O2A-18)/O2A/m3(1.)*1e3))
# the door
Ad = float(np.prod(ROOM['door_m'])); q = S['vent_blocked_all_into_room']['gas_pushed_out_peak_m3_s']; dp = lambda A: .5*1.2*(q/CD/A)**2; dp_ = lambda q, A: .5*1.2*(q/CD/A)**2; Aneed = q/CD*(.6*Ad/2/150)**.5
out['door'] = dict(area_m2=r3(Ad), gaps_assumed_m2=ROOM['gaps_m2'], push_kN_by_total_opening_m2={str(a): r3(dp(a)*Ad/1e3) for a in (.05, .10, .20, .46, .6, .8, 1.)}, published_least_panel_m=[.6, .6], push_with_that_panel_kN=r3(dp(.36+ROOM['gaps_m2'])*Ad/1e3), handle_with_that_panel_N=r3(dp(.36+ROOM['gaps_m2'])*Ad/2), opening_for_150_N_at_handle_m2=r3(Aneed), rule='push = pressure x door area; the handle is at the free edge, so it needs half of the push', push_kN_if_gas_never_warms_or_warms_at_once={k: [r3(dp_(v, A)*Ad/1e3) for A in (.10, .46)] for k, v in (('2.25_m3_s', peak/1.22), ('16.4_m3_s', m3(peak)))}, opens='OUTWARD, as the Siemens sheet asks: then the push opens it')
out['seconds'] = round(time.time()-t0); json.dump(out, open(HERE+'/room_air.json', 'w'), indent=1); print(json.dumps({k: out[k] for k in ('hand_checks', 'fan', 'door', 'seconds')}, indent=1))
