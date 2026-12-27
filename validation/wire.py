"""Does the critical-current curve used for the margin fit wire you can buy, and wire somebody measured? Writes wire.json.
Curve: Bottura fit, LHC-strand constants, scaled by JC_5T_42 in params.py (same as analysis/magnet/magnet.py)."""
import sys, os, json; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path.insert(0, R+'/analysis')
import numpy as np; from params import *; E = {e['id']: e for e in json.load(open(R+'/refs/published.json'))['entries']}; rows = []
def shape(B, T=4.2): b2 = 14.5*(1-(T/9.2)**1.7); b = B/b2; return b**.57*(1-b)**.9*(1-(T/9.2)**1.7)**2.32/B
jc = lambda B: JC_5T_42*shape(B)/shape(5.)
INS = .08                                    # mm, insulation counted once per dimension; ASSUMED, the catalogue gives insulated size only
for g in E['nbti_wic_wst']['value']:
    a = (g['w_mm']-INS)*(g['t_mm']-INS)*1e-6/(1+g['Cu_SC'])
    for B, I in g['Ic_min_A_at_T'].items(): rows.append(dict(kind='published guaranteed minimum', wire=g['grade'], Cu_SC=g['Cu_SC'], B_T=float(B), Ic_published=I, Ic_ours=float(jc(float(B))*a), error_pct=float(100*(jc(float(B))*a/I-1))))
m = E['nbti_eic_measured']['value']; I = {float(k): v for k, v in m['Ic_A'].items()}; s = I[6.]/shape(6.)
for B, v in sorted(I.items()): rows.append(dict(kind='MEASURED strand, shape only (scaled at 6 T)', wire=m['sample'], Cu_SC=1.59, B_T=B, Ic_published=v, Ic_ours=float(s*shape(B)), error_pct=float(100*(s*shape(B)/v-1))))
A = np.pi/4*1.065**2*1e-6/2.59; k = float(I[6.]/A/jc(6.)); mg = json.load(open(R+'/analysis/magnet/magnet.json'))['coils']['M3+']
o = dict(JC_5T_42=JC_5T_42, insulation_assumed_mm=INS, rows=rows, measured_strand_Jc_over_ours_at_6T=k, M3=dict(Bpk_T=mg['Bpk'], Ic_A=mg['Ic_A'], I_over_Ic=mg['I_over_Ic'], loadline=mg['loadline_frac'], Tcs_K=mg['Tcs_K'], margin_K=mg['Tcs_K']-T_OP))
json.dump(o, open(R+'/validation/wire.json', 'w'), indent=1); [print(r['kind'][:22], r['wire'], r['Cu_SC'], r['B_T'], r['Ic_published'], round(r['Ic_ours']), f"{r['error_pct']:+.1f}%") for r in rows]; print(k, o['M3'])
