"""Runs the team's field code (analysis/em.py) on magnets we did not design and prints every published number beside ours.
MEASURED and CALCULATED references are kept apart. Run: python validation/run.py   (about a minute)"""
import sys, os, json; ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path[:0] = [ROOT+'/analysis', ROOT+'/analysis/magnet']
import numpy as np; from em import *; from peak import pack_field, peak; from scipy.optimize import brentq
E = {e['id']: e for e in json.load(open(ROOT+'/refs/published.json'))['entries']}; V = lambda i: E[i]['value']
rows = []
def add(mag, kind, q, unit, pub, ours, note=''):
    rows.append(dict(magnet=mag, reference_kind=kind, quantity=q, unit=unit, published=pub, ours=round(float(ours), 6), error_pct=round(100*(ours/pub-1), 2), note=note))
def analyse(P, n=8):
    """per pack: peak |B|, energy share, axial force, mean hoop, peak J B r."""
    out = []; tot = 0
    for i, k in enumerate(P):
        r1, r2, z1, z2, NI = k; x = (np.arange(n)+.5)/n; RR, ZZ = np.meshgrid(r1+x*(r2-r1), z1+x*(z2-z1), indexing='ij'); br = np.zeros_like(RR); bz = br*0; A = br*0
        for j, s in enumerate(P):
            mz = max(1, int(np.ceil((s[3]-s[2])/(s[1]-s[0])/2))); m = (4, 5*mz) if j == i else (1, 2*mz)
            R = np.linspace(s[0], s[1], m[0]+1); Z = np.linspace(s[2], s[3], m[1]+1)
            sub = [(R[a], R[a+1], Z[b], Z[b+1], s[4]/m[0]/m[1]) for a in range(m[0]) for b in range(m[1])]
            u, v = pack_field(s, RR, ZZ); br += u; bz += v
            for q in sub: a_, z_, w = pack_nodes(q, 3, 3); A += aphi(a_, z_, RR[..., None], ZZ[..., None])@w
        J = NI/((r2-r1)*(z2-z1)); dA = (r2-r1)*(z2-z1)/n**2; tot += .5*np.sum(J*A*2*np.pi*RR)*dA
        out.append(dict(Bpk=peak(P, i)[0], Fz_kN=-np.sum(J*br*2*np.pi*RR)*dA/1e3, hoop_mean=np.sum(J*bz*RR)*dA/((r2-r1)*(z2-z1))/1e6, BJR=(J*bz*RR).max()/1e6))
    return tot, out
def sph(P, D):
    t = np.linspace(0, np.pi, 361); B = field(P, D/2*np.sin(t), D/2*np.cos(t), 8, 24)[1]; b0 = field(P, 0., 0., 8, 24)[1].item(); return (B.max()-B.min())/b0*1e6, abs(B/b0-1).max()*1e6, b0
def g5(P):
    f = lambda r, z: np.hypot(*[x.item() for x in field(P, r, z, 4, 8)])-5e-4; s = max(max(p[1], p[3]) for p in P)*1.15
    mr = max(brentq(lambda R: f(R*np.sin(a), R*np.cos(a)), s*1.3, 12)*np.sin(a) for a in np.linspace(.6, np.pi/2, 10))
    return brentq(lambda r: f(r, 0.), s, 12), brentq(lambda z: f(1e-6, z), s, 12), mr

# ---------- A. other people's CALCULATIONS ----------
for t, nm in (('osu15', 'OSU 1.5 T whole body'), ('osu3', 'OSU 3.0 T whole body')):
    c, res = V(f'mag_{t}_coils'), V(f'mag_{t}_results'); I = c['Iop_A']; h, w = c['wire_radial_mm']*1e-3, c['wire_axial_mm']*1e-3
    P = [(k['rc_m']-k['Nr_layers']*h/2, k['rc_m']+k['Nr_layers']*h/2, k['zc_m']-k['Nz_turns_per_layer']*w/2, k['zc_m']+k['Nz_turns_per_layer']*w/2, k['polarity']*I*k['Nr_layers']*k['Nz_turns_per_layer']) for k in c['coils']]
    pp, md, b0 = sph(P, .45); Q = 'calculation'; add(nm, Q, 'central field', 'T', res['B0_T'], b0)
    add(nm, Q, 'evenness 45 cm, largest distance from the centre field', 'ppm', res['ppm_table5_45cm'], md, f'the table heads this row peak to peak, but the text defines it as the absolute difference from the centre field; ours peak to peak is {pp:.2f} ppm')
    r, z, mr = g5(P); add(nm, Q, '5 gauss radial (midplane)', 'm', res['r5G_m'], r); add(nm, Q, '5 gauss axial', 'm', res['z5G_m'], z)
    e, o = analyse(P); add(nm, Q, 'stored energy', 'MJ', res['E_MJ'], e/1e6); add(nm, Q, 'inductance', 'H', res['L_H'], 2*e/I**2)
    for i in range(4): add(nm, Q, f'peak field bundle {i+1}', 'T', c['coils'][i]['Bmax_T'], o[i]['Bpk'])
    add(nm, Q, 'largest hoop stress (ours: section mean)', 'MPa', res['hoop_max_MPa'], max(x['hoop_mean'] for x in o), f"our largest J B r is {max(x['BJR'] for x in o):.1f} MPa; the paper uses a composite finite element model")
c, res = V('mag_mit_coils'), V('mag_mit_results'); P = []; names = []
for k in c['coils']:
    for q in ((1,) if k['name'] == 'C1' else (1, -1)):
        z = sorted((q*k['z1_mm'], q*k['z2_mm'])); P.append((k['r1_mm']*1e-3, k['r2_mm']*1e-3, z[0]*1e-3, z[1]*1e-3, k['sign']*c['I_A']*k['turns']*k['layers'])); names.append(k['name'] if q > 0 else '')
nm = 'MIT 1.5 T finger magnet'; pp, md, b0 = sph(P, .02); add(nm, Q, 'central field', 'T', 1.5, b0); add(nm, Q, 'peak to peak, 2 cm', 'ppm', res['ppm_pp_2cm'], pp)
r, z, mr = g5(P); add(nm, Q, '5 gauss (radius)', 'm', res['r5G_m'], r, f'axial {z:.3f} m'); e, o = analyse(P); add(nm, Q, 'stored energy', 'kJ', res['E_kJ'], e/1e3); add(nm, Q, 'inductance', 'H', res['L_H'], 2*e/c['I_A']**2)
for n, x in zip(names, o):
    if n:
        add(nm, Q, f'peak field {n}', 'T', res['Bmax_T'][n], x['Bpk']); add(nm, Q, f'hoop {n} (ours: J B r peak)', 'MPa', res['hoop_MPa'][n], x['BJR'], f"section mean {x['hoop_mean']:.1f} MPa")
        if n != 'C1': add(nm, Q, f'axial force {n}', 'kN', res['axial_force_kN'][n], x['Fz_kN'])
c = V('mag_a7_coils'); c = c['coils'] if isinstance(c, dict) else c; res = V('mag_a7_design'); nm = '7 T animal magnet (design)'
P7 = [(k['r1_m'], k['r2_m'], k['z1_m'], k['z2_m'], k['J_A_m2']*(k['r2_m']-k['r1_m'])*(k['z2_m']-k['z1_m'])) for k in c]
pp, md, b0 = sph(P7, .13); add(nm, Q, 'central field', 'T', 7, b0); add(nm, Q, 'peak to peak, 13 cm', 'ppm', res['ppm_130mm'], pp, f'largest deviation {md:.2f} ppm'); r, z, mr = g5(P7)
add(nm, Q, '5 gauss radial (largest)', 'm', res['r5G_m'], mr); add(nm, Q, '5 gauss axial', 'm', res['z5G_m'], z); e, o = analyse(P7)
add(nm, Q, 'stored energy', 'MJ', res['E_MJ'], e/1e6, f"their own L and I give {.5*res['L_H']*res['I_A']**2/1e6:.3f} MJ"); add(nm, Q, 'inductance', 'H', res['L_H'], 2*e/res['I_A']**2)

# ---------- B. MEASURED hardware ----------
D = json.load(open(ROOT+'/validation/data/mice_ss2.json')); T = D['coil_table']; nm = 'MICE spectrometer solenoid 2 (built, mapped)'
S = [(.258, .258+a*1e-3, (z-l/2)*1e-3, (z+l/2)*1e-3, N*I) for a, l, z, N, I in zip(T['thickness_mm'], T['length_mm'], T['centre_z_mm'], T['turns'], T['design_current_A'])]
ax = lambda z: field(S, 0*np.asarray(z), z, 6, 64)[1]
f5 = np.array(D['fig5_their_calc_axis']); far = (f5[:, 1] > .3) & (f5[:, 1] < 3.) & ((f5[:, 0] < 900) | (f5[:, 0] > 3200))
from scipy.optimize import minimize_scalar
best = min(((minimize_scalar(lambda d: np.sum((ax((f5[far, 0]-d)*1e-3)-f5[far, 1])**2), bounds=(b, b+200), method='bounded')) for b in range(500, 1200, 200)), key=lambda s: s.fun); off = best.x
Me = np.array(D['fig7_measured_axis_z_mm_B_T']); Ca = np.array(D['fig7_their_calc_axis']); Me = Me[(Me[:, 0] > 2150) & (Me[:, 0] < 3000)]; ours = ax((Me[:, 0]-off)*1e-3)
mid = (Me[:, 0] > 2300) & (Me[:, 0] < 2700); K = 'MEASURED (3D Hall probe map)'
add(nm, K, 'tracker field on axis, mean z 2300-2700 mm', 'T', Me[mid, 1].mean(), ours[mid].mean(), f'z offset of the mapper frame {off:.0f} mm taken from the authors own calculated curve, not from the measurement; currents = printed design currents')
add(nm, K, 'field per ampere of centre coil', 'mT/A', D['measured_slope_T_per_A']*1e3, ours[mid].mean()/T['design_current_A'][3]*1e3)
d = (ours/Me[:, 1]-1)*100; mice = dict(offset_mm=off, axis_dev_pct_min=d.min(), axis_dev_pct_max=d.max(), shape_rms_pct=float(d.std()))
cc = Ca[(Ca[:, 0] > 2150) & (Ca[:, 0] < 3000)]; oc = ax((cc[:, 0]-off)*1e-3); add(nm, 'calculation (authors own, as-built table)', 'same place, authors calculated curve', 'T', cc[(cc[:, 0] > 2300) & (cc[:, 0] < 2700), 1].mean(), oc[(cc[:, 0] > 2300) & (cc[:, 0] < 2700)].mean())
mice['vs_their_calc_pct'] = [float((oc/cc[:, 1]-1).min()*100), float((oc/cc[:, 1]-1).max()*100)]; mice['their_calc_vs_measured_pct'] = float((np.interp(Me[mid, 0], cc[:, 0], cc[:, 1])/Me[mid, 1]-1).mean()*100)
# The printed currents are each coil's maximum, not necessarily the mapped setting. Solve the five currents from the AUTHORS' CALCULATED curves
# (never from the measurement), then compare that model with the measurement.
from scipy.optimize import minimize_scalar as ms
one = [[s[:4]+(n,)] for s, n in zip(S, T['turns'])]; col = lambda z, d: np.array([field(o_, 0*z, (z-d)*1e-3, 6, 64)[1] for o_ in one]).T
f5a = f5[(f5[:, 0] > 300) & (f5[:, 0] < 3900)]; ca = Ca[Ca[:, 0] > 1900]; zz = np.r_[f5a[:, 0], ca[:, 0]]; yy = np.r_[f5a[:, 1], ca[:, 1]]; ww = np.r_[np.full(len(f5a), 1/3e-3), np.full(len(ca), 1/3e-4)]
def lsq(d): Aq = col(zz, d); I = np.linalg.lstsq(Aq*ww[:, None], yy*ww, rcond=None)[0]; return I, np.sum(((Aq@I-yy)*ww)**2)
o2 = ms(lambda d: lsq(d)[1], bounds=(off-15, off+15), method='bounded').x; I5, _ = lsq(o2); r7 = (col(ca[:, 0], o2)@I5/ca[:, 1]-1)*100; mm = (col(Me[:, 0], o2)@I5/Me[:, 1]-1)*100
mice.update(back_solved_currents_A=dict(zip(T['names'], I5.round(2).tolist())), back_solved_offset_mm=o2, back_solved_vs_their_calc_pct_max=float(abs(r7).max()), back_solved_vs_measured_pct=[float(mm.min()), float(mm.mean()), float(mm.max())])
add(nm, K, 'same, with currents solved from the authors calculation', 'T', Me[mid, 1].mean(), (col(Me[mid, 0], o2)@I5).mean(), 'currents '+', '.join(f'{n} {i:.1f}' for n, i in zip(T['names'], I5)))
if __name__ == '__main__':
    json.dump(dict(code='analysis/em.py', rows=rows, mice=mice), open(ROOT+'/validation/validation.json', 'w'), indent=1, default=float)
    for r in rows: print(f"{r['magnet'][:28]:28s} {r['reference_kind'][:11]:11s} {r['quantity'][:46]:46s} {r['published']:9.4g} {r['ours']:9.4g} {r['error_pct']:+7.1f}%  {r['note'][:90]}")
    print(mice)
