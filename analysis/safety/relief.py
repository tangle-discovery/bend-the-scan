"""What the helium vessel does when the outside vent is closed, and what a second way out must be. -> relief.json. Two minutes.
Same model and the same drawn pipe as analysis/quench/vent.py (its function drawn()): one well-mixed helium volume, heat from the coils through film and insulation, same quench trace (res_design.json).
New here: no way out at all, a partly blocked pipe, a second disc on its own neck, relief valves for a stopped cooler, a leak into the vacuum space.
Three ways the helium can leave, because nobody knows how much liquid goes with the gas: "gas" only gas leaves; "cold_mix" the well-stirred mixture leaves and flashes on the way
(one-speed flow, no heat from the pipe); "warm_mix" the same mixture leaves the tank but the warm pipe has turned it into 40 K gas, which chokes the pipe. The worst of the three decides.
Not modelled: steel warming, the pipe's own strength. A real joint may let go before any pressure below is reached: then the helium is in the room."""
import os, sys, json, time; HERE = os.path.dirname(os.path.abspath(__file__)); t0 = time.time(); sys.path.insert(0, HERE+'/../quench')
import vent as W, numpy as np, CoolProp.CoolProp as CP
bar = 1e5; J = lambda p: json.load(open(HERE+'/../'+p)); PR, VS, HT = J('structure/proof.json'), J('structure/vessels.json'), J('cryo/heat.json')
P_DES = PR['design_pressure_difference_Pa']; P_TEST = PR['test_pressure_difference_Pa']       # the vessel stands in vacuum, so difference = absolute
P_YIELD = P_TEST*PR['result']['factor_on_warm_yield']; P_BUCK = VS['helium_hand']['bore_buckling_bar']*bar
MARKS = dict(first_disc=W.NKS[0].get('opens_bar_abs', 1.31), second_disc=W.NKS[1]['opens_bar_abs'] if len(W.NKS) > 1 else 1.6, design=P_DES/bar, proof_test=P_TEST/bar, first_yield_warm=P_YIELD/bar, bore_tube_buckles=P_BUCK/bar)
def fresh():
    m = W.VL0*np.interp(W.P0, W.psat, W.sat['D0']); g = (W.V-W.VL0)*np.interp(W.P0, W.psat, W.sat['D1']); return m+g, m, m*np.interp(W.P0, W.psat, W.sat['U0'])+g*np.interp(W.P0, W.psat, W.sat['U1'])
d_ = {n: json.load(open(W.HQ+f'/res_{n}.json')) for n in ('design', 'fail')}; x_ = np.linspace(4.2, 300, 3000); Hx = np.concatenate([[0], np.cumsum(W.cv_wire(x_)[:-1]*np.diff(x_))])
vol = np.array([np.pi*(c[1]**2-c[0]**2)*(c[3]-c[2]) for _, c in W.COIL]); Ac = np.array([2*np.pi*(c[0]+c[1])*((c[3]-c[2])+(c[1]-c[0])) for _, c in W.COIL])
g_ = W.GP; r1, r2, z2 = g_['HV_BORE']['r_in'], g_['HV_SHELL']['r_out'], g_['HV_SHELL']['z2']; A4 = 4*np.pi*(r1+r2)*z2+2*np.pi*(r2**2-r1**2)
PG = np.geomspace(1.013, 14., 70)*bar; HG = np.linspace(0., 60e3, 160); RHO = np.full((len(PG), len(HG)), np.nan)
for i_, p_ in enumerate(PG):
    for j_, h_ in enumerate(HG):
        try: RHO[i_, j_] = CP.PropsSI('D', 'P', p_, 'H', h_, 'He')
        except ValueError: pass                                          # colder than liquid helium can be here: never reached, filled from the next one up
    RHO[i_] = np.interp(HG, HG[~np.isnan(RHO[i_])], RHO[i_][~np.isnan(RHO[i_])])
def mixflow(p, h, D, K):
    """one-speed flashing flow at constant heat content, same loss count K as the gas line; the exit pressure that passes most"""
    if p <= W.PA: return 0.
    q = np.linspace(W.PA, p, 60); i = np.clip(np.searchsorted(PG, q)-1, 0, len(PG)-2); w = (q-PG[i])/(PG[i+1]-PG[i]); f = np.clip((h-HG[0])/(HG[1]-HG[0]), 0, len(HG)-1.001); j = int(f); f -= j
    r = (1-w)*((1-f)*RHO[i, j]+f*RHO[i, j+1])+w*((1-f)*RHO[i+1, j]+f*RHO[i+1, j+1]); I = np.concatenate([[0], np.cumsum((r[1:]+r[:-1])/2*np.diff(q))]); I = I[-1]-I
    return np.pi*D*D/4*np.sqrt(2*I[:-1]/(K+2*np.log(np.maximum(r[-1]/r[:-1], 1.)))).max()
def go(name='design', outs=(), tend=120., dt=.04, film=250., ins=.7e-3/.15, q_wall=0., out_as='gas'):
    """outs = [(opens at bar abs, D, L, K, gas K)]. Returns rows t, p, flow out of each, T, heat in so far, mass left."""
    m, mL0, U = fresh(); h = d_[name]['hist'] if name else None; op = [False]*len(outs); t = E_ = 0.; R = []; Q = np.zeros(9)
    if h: t_ = np.array([k['t'] for k in h]); Ein = np.interp(np.array([k['Tavg'] for k in h]), x_, Hx)*vol
    while t < tend:
        p, xx, T, hg = W.state(m, U); q = q_wall*A4*min(1., m/mL0*1.05)
        if h:
            E = np.array([np.interp(t, t_, Ein[:, i]) for i in range(9)])-Q; Tc = np.interp(np.maximum(E, 0)/vol, Hx, x_)
            dq = Ac*np.maximum(Tc-T, 0)/(1/film+ins)*(1 if m > .05*mL0 else .3); Q += dq*dt; q += dq.sum()
        md = [];
        for i, (po, D, L, K, Tl) in enumerate(outs): op[i] |= p > po*bar; md.append(0. if not op[i] else mixflow(p, (U+p*W.V)/m, D, K+.012*L/D) if out_as == 'cold_mix' else W.line(p, D, L, max(Tl, T), K))
        hg = hg if out_as == 'gas' else (U+p*W.V)/m; s = sum(md); k = min(1, .3*m/dt/s) if s else 1; md = [a*k for a in md]; s *= k
        R.append((t, p/bar, s, T, E_/1e6, m)+tuple(md)); U += (q-s*hg)*dt; m -= s*dt; E_ += q*dt; t += dt
        if m < 3: break
    return np.array(R)
f3 = lambda v: float(f'{v:.4g}')
def gas_left(p): d0, d1 = (np.interp(p, W.psat, W.sat[k]) for k in ('D0', 'D1')); return f3(max(0., 100*(d0-fresh()[0]/W.V)/(d0-d1)))      # share of the tank that is gas, nothing let out yet
def when(z, key=1): return {k: (f3(z[np.argmax(z[:, key] > v), 0]) if z[:, key].max() > v else None) for k, v in MARKS.items()}
TB = np.concatenate([np.arange(0., 60.), np.arange(60., 301., 2.)]); TR = lambda z: dict(t_s=[f3(t) for t in TB], bar_abs=[f3(v) for v in np.interp(TB, z[:, 0], z[:, 1])])      # every second to 60 s, then every 2 s
def sm(z): return dict(P_peak_bar_abs=f3(z[:, 1].max()), at_s=f3(z[z[:, 1].argmax(), 0]), flow_peak_kg_s=f3(z[:, 2].max()), helium_out_kg=f3(z[0, 5]-z[-1, 5]))
out = dict(what=__doc__.split('\n')[0], cls='computed; film 250 W/m2K and insulation 0.7 mm are assumed, as in analysis/quench/vent.py', marks_bar_abs={k: f3(v) for k, v in MARKS.items()})
m0, mL, U0 = fresh(); out['helium_kg'] = f3(m0)
# 1. no way out
z = go(tend=300.); B = dict(quench=dict(sm(z), seconds_to=when(z), heat_in_MJ=f3(z[-1, 4]), T_end_K=f3(z[-1, 3]), trace=TR(z))); print('closed', B['quench']['P_peak_bar_abs'], B['quench']['seconds_to'], flush=True)
for nm, kw in (('film_half', dict(film=125.)), ('film_x2', dict(film=500., ins=.35e-3/.15)), ('protection_failed', dict(name='fail')), ('dt_half', dict(dt=.02))): y = go(tend=120., **kw); B[nm] = dict(sm(y), seconds_to=when(y)); print(nm, B[nm]['P_peak_bar_abs'], B[nm]['seconds_to'], flush=True)
Qe = z[-1, 4]*1e6; Pe = CP.PropsSI('P', 'D', m0/W.V, 'U', (U0+Qe)/m0, 'He')/bar; B['hand_check'] = dict(method='gas of single atoms: pressure = 2/3 of the added heat / volume, plus 1 bar', bar_abs=f3(2/3*Qe/W.V/bar+1.05), property_table_same_heat_bar_abs=f3(Pe))
def burst_energy(p):                                                 # heat needed at constant volume to reach p, then expand without heat to 1 atm
    T = CP.PropsSI('T', 'D', m0/W.V, 'P', p*bar, 'He'); s, u = CP.PropsSI('S', 'D', m0/W.V, 'P', p*bar, 'He'), CP.PropsSI('U', 'D', m0/W.V, 'P', p*bar, 'He'); return m0*(u-CP.PropsSI('U', 'P', 1.013*bar, 'S', s, 'He')-1.013*bar*(1/CP.PropsSI('D', 'P', 1.013*bar, 'S', s, 'He')-W.V/m0))/1e6, (m0*u-U0)/1e6, T
B['at_first_yield'] = dict(zip(('work_released_if_it_splits_MJ', 'heat_needed_MJ', 'T_K'), map(f3, burst_energy(P_YIELD/bar)))); out['vent_closed_no_second_path'] = B
# 2. stopped cooler and an iced neck: the slow version
c = HT['cold_head_off']; q4 = lambda t: np.interp(t, np.array(c['trace']['day'])*86400, c['trace']['Q4_W'])
tt = np.arange(0, 40*86400., 600.); qq = np.cumsum(q4(tt))*600.; out['iced_neck_and_cooler_stopped_days_to'] = {k: f3(np.interp((m0*CP.PropsSI('U', 'D', m0/W.V, 'P', v*bar, 'He')-U0), qq, tt)/86400) for k, v in MARKS.items() if v <= 6}; print('slow', out['iced_neck_and_cooler_stopped_days_to'], flush=True)
WAYS = ('gas', 'cold_mix', 'warm_mix'); HARD = dict(quench={}, film_x2=dict(film=500., ins=.35e-3/.15), vacuum_lost=dict(name=None, q_wall=6000.))
def worst(outs, trace=False, tend=60., **kw):
    """all three ways of leaving; the headline is the highest"""
    z = {w: go(outs=outs, tend=300. if trace else tend, out_as=w, **kw) for w in WAYS}; w = max(z, key=lambda k: z[k][:, 1].max()); d = dict(P_peak_bar_abs=f3(z[w][:, 1].max()), worst_way=w, by_way={k: sm(v) for k, v in z.items()})
    if trace: d.update(trace=TR(z[w]), trace_gas_only=TR(z['gas']))
    return d
# 3. first path only, as drawn, and partly blocked (the whole way narrower, same loss number). Loss numbers count on the neck area
def second(d, po=1.6, Lp=8., Tl=40., open_=1., turn=W.TURN[1], **k): return (po, d*open_**.5, 0., W.drawn(d, Lp, turn=turn, **k), Tl)
first = lambda d, **k: second(d, 1.31, turn=W.TURN[0], **k)
ch, po = W.NK, W.NKS[1]['opens_bar_abs'] if len(W.NKS) > 1 else 1.6                # chosen: two equal necks; the first opens at 1.31, the second at 1.6 bar abs
out[f'first_path_alone_DN{ch*1e3:.0f}'] = FA = {k: worst([first(ch)], **kw) for k, kw in HARD.items()}; print('first alone', {k: v['P_peak_bar_abs'] for k, v in FA.items()}, flush=True)
out['pipe_partly_blocked'] = {f'{int(f*100)}_percent_open': worst([first(ch, open_=f)]) for f in (.5, .25, .1)}; print({k: (v['P_peak_bar_abs'], v['by_way']['gas']['P_peak_bar_abs']) for k, v in out['pipe_partly_blocked'].items()}, flush=True)
# 4. the second way out, first one closed: its own neck and its own 150 mm pipe
out['second_path_first_closed'] = {f'DN{int(d*1e3)}': {k: worst([second(d)], **kw) for k, kw in HARD.items()} for d in (.10, .15)}
N = [first(ch), second(ch, po)]
C = {k: worst([second(ch, po)], trace=k == 'quench', **kw) for k, kw in HARD.items()}; C.update(gas_80K=worst([second(ch, po, Tl=80.)]), vacuum_lost_gas_60K=worst([second(ch, po, Tl=60.)], **HARD['vacuum_lost']), vacuum_lost_gas_80K=worst([second(ch, po, Tl=80.)], **HARD['vacuum_lost']), film_x2_and_gas_80K=worst([second(ch, po, Tl=80.)], film=500., ins=.35e-3/.15, tend=45.), pipe_16m=worst([second(ch, po, Lp=16.)]), opens_10_pct_high=worst([second(ch, po*1.1)]), opens_at_1p8=worst([second(ch, 1.8)]), dt_half=worst([second(ch, po)], tend=40., dt=.02),
         both_open_quench=worst(N), both_open_vacuum_lost=worst(N, **HARD['vacuum_lost']), both_open_film_x2=worst(N, **HARD['film_x2']))
LOW = {n: {k: worst([second(ch, po, **q)], **kw)['P_peak_bar_abs'] for k, kw in HARD.items()} for n, q in (('sharp_turn_as_first_drawn', dict(turn=1.0)), ('DN200_pipe', dict(Dp=.20)))}; BL = HT['balance']; q_ = C['both_open_quench']; g_q, w_q = q_['by_way']['gas']['P_peak_bar_abs'], q_['P_peak_bar_abs']
WHY = f'Low enough that there is still gas above the liquid ({gas_left(po*bar):.0f} percent of the tank); at 1.81 bar the tank is brim-full and the disc would open onto liquid. ' + (f'It is not clear of a normal quench: that reaches {g_q:.2f} bar if only gas leaves, {po-g_q:.2f} under this disc, and {w_q:.2f} if liquid goes along. Expect both discs to burst. That is safe: each has its own pipe outdoors, and the tank is built for {P_DES/bar:.1f}.' if g_q < po < w_q else f'A normal quench reaches {g_q:.2f} bar if only gas leaves and {w_q:.2f} at worst.')
for k, v in {'pipe_16m': 'an ordinary quench with the first neck blocked, gas held at 40 K. NOT the double fault: for that with a long pipe see analysis/quench/pipe_gas.json', 'vacuum_lost_gas_60K': 'what the warm gas of a long pipe would do, with the friction of 8 m only. Eight metres of steel cannot keep the gas that warm. Source: analysis/quench/pipe_gas.json', 'vacuum_lost_gas_80K': 'as vacuum_lost_gas_60K. Gas this warm needs about 50 m of pipe, and with the friction of 50 m it is 4.27 bar'}.items(): C[k]['note'] = v
top = max(C[k]['P_peak_bar_abs'] for k in HARD); VJ = J('quench/vent.json')['vent_cases'].get('loss_of_vacuum_6kW_m2_first_blocked', {}).get('P_peak_bar_abs'); out['second_path_chosen'] = dict(same_case_in_vent_json=dict(case='vacuum lost, first neck blocked, gas only', here=C['vacuum_lost']['by_way']['gas']['P_peak_bar_abs'], vent_json=VJ and f3(VJ)), neck_id_m=ch, neck_length_m=W.NKS[0].get('length') or .60, opens_bar_abs=po, first_opens_bar_abs=1.31, own_pipe='DN150, 8 m, two bends (loss 2.0), after a swept bend in the header at neck size (loss %.2f, first neck %.2f)' % W.TURN[::-1], loss_number_on_neck_area=f3(W.drawn(ch, turn=W.TURN[1])), worst_bar_abs=top, rests_on='gas held at 40 K in the pipe. With 8 m of pipe on the reference machine that is on the safe side: the heat in its steel cannot keep the gas that warm, and the double fault then comes to 2.27 bar (analysis/quench/pipe_gas.json). A long pipe can: see the notes on vacuum_lost_gas_60K and _80K. The rule: at most 10 m of pipe and four bends (pipe_gas.json, field rule)', below_design=bool(top < P_DES/bar), quench_first_blocked_below_one_fault_limit=bool(C['quench']['P_peak_bar_abs'] < P_DES/bar/1.3), one_fault_limit_bar_abs=f3(P_DES/bar/1.3), other_shapes=dict(LOW, note='worst way out, second neck alone; neither is drawn now'), heat=dict(heat_4K_W=f3(BL['Q2_W']), heat_50K_W=f3(BL['Q1_W']), shield_K=f3(BL['shield_mean_K']), cooler_carries_W=f3(BL['capacity_at_recondenser_4p05K_W']), margin_W=f3(BL['margin_W']), margin_ratio=f3(BL['margin_ratio']), ratio_20_pct_worn=f3(BL['ratio_with_worn_head_minus20pct']), boil_off_cooler_stopped_L_day=f3(HT['cold_head_off']['boiloff_L_per_day_5d']), sealed_hours_to_1p31_bar=f3(HT['cold_head_off']['sealed_hours_to_relief']), source='analysis/cryo/heat.json, with the necks as drawn'),
  gas_space_left_pct={str(v): gas_left(v*bar) for v in (1.05, 1.31, 1.5, 1.6, 1.7, 1.8)}, why_1p6=WHY, cases=C); print(json.dumps({k: (v['P_peak_bar_abs'], v['worst_way'], v['by_way']['gas']['P_peak_bar_abs']) for k, v in C.items()}), {k: {a: b['P_peak_bar_abs'] for a, b in v.items()} for k, v in out['second_path_first_closed'].items()}, flush=True)
# 5. small things, by hand formula
rho = lambda p, T: CP.PropsSI('D', 'P', p*bar, 'T', T, 'He'); hfg = 20.7e3; mb = c['Q4_after_5d_W']/hfg; G = .6*(2*rho(1.2, 300)*(1.2-1.013)*bar)**.5
out['relief_valve'] = dict(boil_off_g_s=f3(mb*1e3), sets_bar_abs=[1.15, 1.20], need_mm2_at_1p2_bar_warm_gas=f3(mb/G*1e6), DN25_carries_times=f3(np.pi/4*.025**2/(mb/G)), why='without one, a cooler stopped for %.1f h bursts the first disc' % c['sealed_hours_to_relief'])
vac = lambda D, dp: W.line((1.013+dp)*bar, D, .1, 40., 1.5); jet = .6*(2*125*(1.31-1.013)*bar)**.5
out['vacuum_space_relief'] = dict(fitted_DN64_kg_s_at_0p5_bar_gauge=f3(vac(.064, .5)), DN100_kg_s=f3(vac(.10, .5)), DN150_kg_s=f3(vac(.15, .5)), liquid_leak_hole_DN64_can_follow_cm2=f3(vac(.064, .5)/jet*1e4), DN150_hole_cm2=f3(vac(.15, .5)/jet*1e4), note='gas at 40 K, assumed; a full split seam is larger than any plate can follow')
pk = max(q_['by_way']['gas']['flow_peak_kg_s'], C['quench']['by_way']['gas']['flow_peak_kg_s']); v = pk/rho(1.02, 40)/(np.pi/4*.15**2); out['pipe_forces'] = dict(flow_kg_s=pk, note='gas only, a normal quench through one pipe, whichever disc opens', exit_speed_m_s=f3(v), thrust_N=f3(pk*v), push_on_a_cap_at_design_kN=f3((P_DES-1.013e5)*np.pi/4*.15**2/1e3), GE_support_must_hold_N=8229, GE_source='gehc-sp-signa-champ-8-314f.pdf page 17, 203 mm pipe, published')
out['seconds'] = round(time.time()-t0); json.dump(out, open(HERE+'/relief.json', 'w'), indent=1); print(json.dumps({k: out[k] for k in ('relief_valve', 'vacuum_space_relief', 'pipe_forces', 'seconds')}, indent=1)); print(B['hand_check'], B['at_first_yield'])
