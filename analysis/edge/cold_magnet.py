"""Numbers behind frontier/magnet.jsonl. Writes cold_magnet.json. Under a minute on 2 threads, or about 5 with the word `quench`, which adds the part-current quenches.
1 slip     how far a wire may slip before it has heated itself to the current-sharing temperature; bond: the same for a whole coil face and for a crack
2 warm     the same limit, and the flux-jump limit, if the ramp is started warm
3 drift    what a drift reading means in ohms, and why a joint is tested on a tiny loop
4 plug     pressure in the helium vessel if the vent is frozen shut
5 quench   part-current quench with the heaters dead: how much of the coils quenches, and what one shunt has to eat"""
import os, sys, json
for k_ in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(k_, '2')
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H+'/../quench', H+'/..', H+'/../cryo']
import numpy as np; from common import *; import common
M = json.load(open(H+'/../magnet/magnet.json')); L = M['L_H']; MU0 = 4e-7*np.pi; out = {}
r3 = lambda o: {k: r3(v) for k, v in o.items()} if isinstance(o, dict) else [r3(v) for v in o] if isinstance(o, (list, tuple)) else float(f'{o:.3g}') if isinstance(o, (float, np.floating)) else o

# 1 slip. Work done by the field on a wire that moves d is I B d per metre. All of it stays in the wire: no helium, no conduction, so this is the strictest case.
fc = CU_SC/(1+CU_SC); AW = WIRE_Z*WIRE_R
def heat(T0, T1, B, pack):                                           # J per metre of wire; pack=True shares it with insulation and epoxy
    T = np.linspace(T0, max(T1, T0+1e-6), 200)
    c = cv_wire(T, B, FR)*A_P if pack else (fc*8960*cp('Cu', T)+(1-fc)*cv_nbti(T, B, True))*AW
    return float(np.trapezoid(c, T))
def slip(B, I, T0=4.2, pack=False): return heat(T0, float(Tcs(B, I)), B, pack)/(I*B)
def mpz(B, I, T0=4.2):                                               # shortest normal length that grows, one dimension, along the copper
    tcs, tc = float(Tcs(B, I)), float(Tc(B)); rho = float(rho_cu(6., B, 100.)); Tm = (T0+tc)/2
    k = L0*Tm/rho; J = I/A_CU; return float(np.sqrt(2*k*(tc-T0)/rho)/J)
out['slip'] = {n[:2]: dict(B_T=M['coils'][n]['Bpk'], Tcs_K=float(Tcs(M['coils'][n]['Bpk'], I_OP)), slip_um_wire_alone=slip(M['coils'][n]['Bpk'], I_OP)*1e6,
    slip_um_with_epoxy=slip(M['coils'][n]['Bpk'], I_OP, pack=True)*1e6) for n in ('M1+', 'M2+', 'M3+', 'S1+')}
B3 = M['coils']['M3+']['Bpk']; l = mpz(B3, I_OP); out['slip']['M3_detail'] = dict(force_N_per_m=I_OP*B3, zone_mm=l*1e3, energy_mJ_wire_alone=heat(4.2, float(Tcs(B3, I_OP)), B3, False)*l*1e3)

# coil against its bobbin, and a crack at a coil corner. MU_F assumed; push and travel from structure/NOTES.md; 30 MPa is the bonded-corner tension there
MU_F, PUSH, TRAVEL, SIG, WAX = .3, .86e6, .056e-3, 30e6, .1; Em, Ei, fr = .875*125e9+.125*80e9, 12e9, WIRE_R/PITCH_R; Er, Es = (1/(fr/Em+(1-fr)/e) for e in (Ei, Ei/10))
hv = {n: heat(4.2, float(Tcs(M['coils'][n]['Bpk'], I_OP)), M['coils'][n]['Bpk'], True)/A_P for n in ('M3+', 'S1+')}
out['bond'] = dict(friction_assumed=MU_F, M3_push_MPa=PUSH/1e6, M3_travel_um=TRAVEL*1e6, M3_sudden_travel_that_warms_first_layer_um=hv['M3+']*PITCH_R/(MU_F*PUSH)*1e6,
    sudden_travel_that_warms_first_layer_um={f'friction_{m}': hv['M3+']*PITCH_R/(m*PUSH)*1e6 for m in (.3, .08, .04)}, friction_note='0.08 MoS2 spray, titanium on steel, 4.2 K (BAM and CERN poster 2017); 0.04 diamond on graphite, 4.2 K, slowest speed (Iwasa 1996, fig 4)',
    crack_energy_kJ_m3=SIG**2/2/Er/1e3, crack_energy_wax_kJ_m3=SIG**2/2/Er/1e3*WAX**2, crack_energy_wax_ten_times_softer_kJ_m3=SIG**2/2/Es/1e3*WAX**2, breaking_pull_wax_MPa=SIG*WAX/1e6, wax_note='wax takes a tenth of the toughness of epoxy (arXiv 2201.11039 p5); same flaw assumed, so it breaks at a tenth of the pull. Same stiffness as epoxy first, then a filler ten times softer: the paper calls wax low in shear stiffness and gives no number, so ten is our guess',
    margin_M3_kJ_m3=hv['M3+']/1e3, margin_S1_kJ_m3=hv['S1+']/1e3)

# 2 warm start. Slip limit falls with warmth; flux-jump field (thick conductor, no heat escapes) B_j = pi/2 sqrt(mu0 C Jc/|dJc/dT|) rises until near Tc.
# Jc enters only as a ratio, so the size of Jc in the 1964 wire does not matter; the shape is our NbTi fit, not Nb-25%Zr.
def bj(T, B): d = 1e-3; j = float(jc(B, T)); return np.pi/2*np.sqrt(MU0*float(cv_nbti(T, B, True))*j/((float(jc(B, T-d))-float(jc(B, T+d)))/2/d))
def dmax(T, B): j = float(jc(B, T)); return 2*bj(T, B)/(np.pi/2)*np.sqrt(3)/(MU0*j)          # thickest stable filament, slab, no heat escapes
W = []
for T0 in (4.2, 4.6, 5.0, 5.25, 5.6): W.append(dict(T_start_K=T0, slip_um_M3=slip(B3, I_OP, T0)*1e6, flux_jump_field_T_at_0p5T=bj(T0, .5), biggest_quiet_filament_um_at_0p5T=dmax(T0, .5)*1e6, Ic_M3_A=float(jc(B3, T0))*A_SC))
out['warm'] = dict(rows=W, slip_ratio_5p25_over_4p2=W[3]['slip_um_M3']/W[0]['slip_um_M3'], flux_ratio_5p25_over_4p2=W[3]['flux_jump_field_T_at_0p5T']/W[0]['flux_jump_field_T_at_0p5T'], wire_1964_um=254, our_filament_um=float(np.sqrt(4*A_SC/55/np.pi))*1e6, our_filament_note='55 filaments as in catalogue wire-in-channel (refs/published.json nbti_wic_wst); our wire is not bought. Copper damping is left out')

# 3 drift. dB/B per second = R/L
nj = 24; R = lambda perh: perh/3600*L; loop = 1e-6
out['drift'] = dict(L_H=L, joints=nj, R_total_ohm_at_0p1ppm_h=R(1e-7), R_each_ohm_at_0p1ppm_h=R(1e-7)/nj, R_total_ohm_at_first_day_3ppm_h=R(3e-6), first_day_over_steady=3e-6/7e-8,
    days_for_0p01ppm_if_all_joints_1e_12=1e-8/(nj*1e-12/L)/86400, small_loop_H=loop, small_loop_pct_lost_per_hour_at_1e_12=(1-np.exp(-1e-12/loop*3600))*100,
    overshoot_105pct_A=1.05*I_OP, M3_Tcs_at_105pct_K=float(Tcs(1.05*B3, 1.05*I_OP)), M3_Tcs_K=float(Tcs(B3, I_OP)))

# 4 plug: the helium code with a vent that never opens. No plug strength is assumed, only the rise.
import vent
try:
    z = vent.run('design', .15, Popen=1e12, tend=120.); t, p = z[:, 0], z[:, 1]/1e5; at = lambda q: float(t[np.argmax(p >= q)]) if (p >= q).any() else None
    ok = p[(p > 8.99) & (p < 9.01)].size < 3                          # 9e5 is the code's fall-back value, not an answer
    out['plug'] = dict(s_to_1p31_bar_disc=at(1.31), s_to_2_bar=at(2.), s_to_3_bar_vessel_check=at(3.), s_to_5_bar=at(5.), s_to_9p9_bar_buckling_by_hand=at(9.9), bar_at_10_s=float(np.interp(10, t, p)), bar_at_end=float(p[-1]), end_s=float(t[-1]), no_fallback=bool(ok), quench='all heaters fire, 3.37 MJ')
except Exception as e: out['plug'] = dict(error=repr(e))
print(json.dumps(r3(out), indent=1), flush=True)

# 5 part-current quench, heaters dead, coarse grid. Nothing here is written into analysis/quench.
P_ = H+'/cold_magnet.json'; old = json.load(open(P_)) if os.path.exists(P_) else {}
if 'quench' in sys.argv:
    import quench as Q; common.np.savez_compressed = lambda *a, **k: None; rows = []
    res = {'M1': (6, 8), 'M2': (6, 8), 'M3': (8, 10), 'S1': (6, 8), 'S0': (4, 4)}; I0 = I_OP
    for f in (1., .75, .5, .35):
        Q.I_OP = f*I0; o = Q.run('part', heaters=False, res=res, naz=5, dt=.02, tend=400., verbose=False); h = o['hist']; nf = np.max([x['nf'] for x in h], 0)
        v = next((x['t'] for x in h if max(np.array(x['R'])*np.abs(x['I'])) > 10), None)
        rows.append(dict(current_fraction=f, stored_MJ=o['E0_MJ'], coils_that_quench=[n for n, q in zip(NAMES, nf) if q > .01], hot_K=o['T_hot_K'], shunts_MJ=o['E_shunt_MJ'], worst_shunt_MJ=max(o['E_shunt_sections_MJ']), shunt_share=o['E_shunt_MJ']/o['E0_MJ'], s_to_half=o['t_half_s'], s_to_10V_trip=v, left_MJ=o['E_left_MJ'], energy_error=o['energy_error'])); print(r3(rows[-1]), flush=True)
    out['quench'] = dict(start='M3+ peak field', grid='coarse, dt 20 ms', rows=rows)
elif 'quench' in old: out['quench'] = old['quench']
json.dump(r3(out), open(P_, 'w'), indent=1)
