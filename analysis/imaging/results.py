"""Collects every headline number with its class -> results.json"""
import json, os, sys, glob; H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, '..')]; L = lambda n: json.load(open(os.path.join(H, n)))
v, r, s, q = L('verify.json'), L('_rods.json'), L('slice_check.json'), L('sequences.json')['sequences']; c = r['cases']; h = {}
for f in sorted(glob.glob(os.path.join(H, '_head_*.json'))): h.update(json.load(open(f)))
g = L('gradient_harmonics.json'); e = [x['measured_minus_predicted_mm'] for x in c.values() if x['measured_minus_predicted_mm']]
C = lambda val, unit, how: dict(value=val, unit=unit, cls='computed', how=how)
from params import B0
from mri import TAB, NAMES, FATHZ
o = dict(B0_T=B0, tissue_at_B0={n: dict(PD=t[0], T1_ms=round(t[1]*1e3), T2_ms=round(t[2]*1e3), T2star_ms=round(t[3]*1e3)) for n, t in zip(NAMES, TAB.tolist())}, fat_shift_Hz=round(FATHZ, 1), note='Teaching design, not a medical device. Every number here is computed in this folder unless cls says otherwise; "measured" in a key means measured in the simulated picture.', inputs=dict(gradients=r['gradients'], main_field=r['main_field'], gradient_harmonic_fit_worst_relative=g['fit_rel_max']),
 verification={k: dict(error=x.get('max_error'), tol=x.get('tol'), ok=x['ok']) for k, x in v.items() if isinstance(x, dict)},
 distortion_mm={k: C(dict(picture_max=round(x['measured_mm']['max'], 2), picture_mean=round(x['measured_mm']['mean'], 2), predicted_max=round(x['predicted_dB_over_G_mm_all']['max'], 2), landmarks=f"{x['landmarks_found']}/{x['of']}", slice_bend_max=round(x['slice_shift_mm_max'], 1)), 'mm', 'simulate.py rods; landmarks within 115 mm of isocentre') for k, x in c.items()},
 picture_against_dB_over_G=C(dict(worst_rms=round(max(x['rms'] for x in e), 3), worst_single=round(max(x['max'] for x in e), 3), cases=len(e)), 'mm', 'landmark centroids in the picture minus prediction'),
 slice_bend=dict(file='slice_check.json', **{k: C(round(x['slice_moves_mm_max'], 1), 'mm', 'simulate.py bend, |u|,|v| <= 90 mm') for k, x in s['cases'].items() if k.startswith('page')}),
 noise={k[6:]: C({a: float(f'{b:.3g}') for a, b in x.items() if not isinstance(b, str)}, 'SNR', x['cls']) for k, x in h.items() if k.startswith('noise')},
 head_pictures={k: C({a: float(f'{b:.3g}') for a, b in x.items()}, 'relative rms brightness difference from the perfect-field picture; no B1 correction, so B1 shading is included', 'simulate.py head') for k, x in h.items() if ':' in k},
 susceptibility=dict(C(h.get('susceptibility'), 'ppm', 'Fourier dipole kernel, 1 mm'), assumed='air +0.36, soft tissue -9.05, bone -8.86 ppm (textbook values quoted from memory)'),
 sequences={k: C({a: x['check'][a] for a in ('Gmax_mT_m', 'slew_T_m_s', 'b1_peak_uT', 'scan_time_s')}, 'mT/m, T/m/s, uT, s', 'seq.py') for k, x in q.items()},
 tissue=dict(cls='published', source='BrainWeb labels and 1.5 T table via KomaMRI.jl (MIT): https://github.com/JuliaHealth/KomaMRI.jl', exception='skin T2 47 ms assumed'))
json.dump(o, open(os.path.join(H, 'results.json'), 'w'), indent=1); print(json.dumps({k: o[k] for k in ('verification', 'distortion_mm', 'picture_against_dB_over_G', 'noise', 'head_pictures', 'susceptibility')}, indent=0)[:9000])
