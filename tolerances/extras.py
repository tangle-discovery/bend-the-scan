"""Energised growth of the coils, and drift from joint resistance. Writes extras.json. Seconds."""
import json, os, numpy as np; H = os.path.dirname(os.path.abspath(__file__)); Z = np.load(H+'/sens.npz'); lab = list(Z['labels']); nd = int(Z['nd']); S = Z['S'][:, :nd]
m = json.load(open(H+'/../analysis/magnet/magnet.json')); E = 100e9; o = dict(assumed_hoop_modulus_GPa=100, growth_mm={}); f = 0
for n, c in m['coils'].items():
    g = c['hoop_mean_MPa']*1e6/E*(c['r1']+c['r2'])/2*1e3; o['growth_mm'][n] = round(g, 3); f = f+g*S[lab.index('dr_'+n)]
o['note_free_growth'] = 'growth_mm is each coil alone, no former: an upper bound'
X = json.load(open(H+'/../analysis/structure/ccx_coldmass.json')); names = [n for n in m['coils'] if '-' not in n]; pairs = [n[:-1] for n in names if n[-1] == '+']; o['energised_displacement_from_structure_fem'] = {}
for run in [r for r in ('free_EM_h3', 'bonded_EM_h3', 'banded_energised_h3') if r in X]:                     # coils on the former: mean radial and axial movement of each coil
    e = 0; t = {}
    for n in pairs:
        u, w = (X[run][n][c]-(X['banded_cold_h3'][n][c] if run[:3] == 'ban' else 0) for c in ('ur_mean_mm', 'uz_mean_mm'));      # banded design: energised minus cold
        t[n] = dict(radial_mm=round(u, 4), axial_mm=round(w, 4)); e = e+sum(u*S[lab.index(f'dr_{n}{q}')]+w*g*S[lab.index(f'dz_{n}{q}')] for q, g in (('+', 1), ('-', -1)))
    o['energised_displacement_from_structure_fem'][run] = dict(coils=t, ppm_pp=float(np.ptp(e)), centre_ppm=float(np.mean(e)))
csf = H+'/../analysis/structure/coil_shift.json'; CS = json.load(open(csf)) if os.path.exists(csf) else {}; e = 0; t = {}                 # the design as bolted: single tie bars, bobbin seat that can lift. A fixed shift, the same at every ramp, not a random error. A quick remix has no such file
for n in [n for n in pairs if n in CS.get('with_bands', {})]:
    u, w = CS['with_bands'][n]['dr_mm'], CS['with_bands'][n]['dz_mm_plus_side']; t[n] = dict(radial_mm=round(u, 4), axial_mm=round(w, 4)); e = e+sum(u*S[lab.index(f'dr_{n}{q}')]+w*g*S[lab.index(f'dz_{n}{q}')] for q, g in (('+', 1), ('-', -1)))
if t: o['energised_displacement_from_structure_fem']['banded_as_bolted'] = dict(coils=t, ppm_pp=float(np.ptp(e)), centre_ppm=float(np.mean(e)), ppm_pp_with_design=float(np.ptp(Z['nom'][:nd]+e)), source='analysis/structure/coil_shift.json')
o['energised_growth_ppm_pp'] = float(np.ptp(f)); o['energised_growth_centre_ppm'] = float(np.mean(f))
o['M3_pair_squeezed_0p1mm_each_ppm_pp'] = float(np.ptp(.1*(-S[lab.index('dz_M3+')]+S[lab.index('dz_M3-')])))
L = m['L_H']; o['L_H'] = L; o['drift_ppm_per_hour_per_nanoohm'] = 1e-9/L*3600*1e6; o['resistance_for_0p1_ppm_per_hour_ohm'] = .1e-6*L/3600
import sys; sys.path.append(H+'/../cad'); import winding_sheet; NJ = winding_sheet.sheet()['joints']      # one joint count for the whole machine
o['assumed'] = dict(joints=NJ, ohm_each=1e-11); R = NJ*1e-11; o['drift_ppm_per_hour_assumed_joints'] = R/L*3600*1e6; o['field_lost_per_year_ppm'] = R/L*3600*8766*1e6
o['published_7T_measured_drift_ppm_per_hour'] = .0494; o['published_7T_implied_resistance_ohm'] = [.0494e-6*x/3600 for x in (211.36, 247.3)]
# is the linear model good enough? move every coil by the exact amounts of the median build (ovality left out of both)
from shimlib import C, bz_moved, PK, B0, DSV; b = json.load(open(H+'/mc.json'))['builds']['median']['errors_mm']; P = Z['P'][:nd]; ex = 0; li = Z['nom'][:nd]
for n, k in C:
    v = {q: b[f'{q}_{n} mm']*1e-3/((k[0]+k[1])/2 if q[0] == 't' else 1) for q in ('dz', 'dx', 'dy', 'tx', 'ty', 'dr', 'dh')}; ex = ex+bz_moved(k, P, **v); li = li+sum(x*1e3*S[lab.index(f'{q}_{n}')] for q, x in v.items())
ex = (ex/B0-1)*1e6; o['linear_model_check'] = dict(exact_ppm_pp=float(np.ptp(ex)), linear_ppm_pp=float(np.ptp(li)), largest_difference_ppm=float(np.abs(ex-li).max()))
json.dump(o, open(H+'/extras.json', 'w'), indent=1); print(json.dumps(o, indent=1))

# small table: what one millimetre does, split into the part the gradient coils can cancel and the part they cannot
q = json.load(open(H+'/sensitivity.json'))['coils']; T = {}; md = ['| Coil | Move | Total, ppm peak to peak per mm | Linear part (gradients can cancel) | Curved remainder |', '|---|---|---|---|---|']
nmz = dict(dz='1 mm along the bore', dx='1 mm sideways', ty='tilt, 1 mm at the coil radius', dr='radius 1 mm larger', dh='1 mm longer', ovc='1 mm out of round')
rc = {n: (c['r1']+c['r2'])/2 for n, c in m['coils'].items()}
for n in names:
    for t, w in nmz.items():
        v = q[f'{t}_{n}']; k = 1/rc[n] if t == 'ty' else 1; h = v['harmonics_ppm']; lin = 2*k*np.sqrt(sum(h.get(a, 0)**2 for a in ('A1_0', 'A1_1', 'B1_1')))
        T.setdefault(n, {})[t] = dict(total=round(v['ppm_pp']*k, 1), linear=round(float(lin), 1), curved=round(v['ppm_pp_without_linear_gradient']*k, 1)); md.append(f"| {n.replace('+', '')} | {w} | {T[n][t]['total']:.0f} | {T[n][t]['linear']:.0f} | {T[n][t]['curved']:.0f} |")
json.dump(dict(units=f'ppm of {B0:g} T peak to peak over the {DSV*100:g} cm sphere per mm (tilt: per mm of run-out at the coil mean radius)', note='linear and curved do not add up to the total: their extremes sit at different places. The - coils mirror the + coils.', coils=T), open(H+'/per_mm.json', 'w'), indent=1); open(H+'/per_mm.md', 'w').write('\n'.join(['# What one millimetre does to the field', '', f'Computed by `sens.py` and `extras.py`. Peak to peak over the {DSV*100:g} cm sphere, in ppm of {B0:g} T.'+' The linear part is a plain slope: the scanner takes it out with a steady gradient current. The curved remainder needs shims. The two do not add up to the total, because their extremes sit at different places. Mirror coils behave the same.', '']+md)+'\n')
