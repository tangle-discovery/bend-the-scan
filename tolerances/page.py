"""Writes analysis/magnet/perturb_page.json: harmonic basis per mm / mrad, and the nominal, as-built and shimmed states of the
median and 95th percentile builds of mc.py. Run sens.py and mc.py first."""
import json; from shimlib import *; from pertlib import nm as orders; H = os.path.dirname(os.path.abspath(__file__)); G, W = sphere(20, 36); d = 1e-3; NB = 8
r = lambda a: [float(f'{x:.4g}') if abs(x) > 5e-4 else 0 for x in a]; m = json.load(open(H+'/mc.json')); bas = {}
for n, k in C: bas[n] = {t: r(harm((bz_moved(k, G, **{q: d})-bz_moved(k, G, **{q: -d}))/2, G, W, NB)/B0*1e6) for t, q in (('dz', 'dz'), ('dx', 'dx'), ('tilt', 'ty'))}
nom = r(harm(sum(bz_moved(k, G) for k in PK.values())-B0, G, W, 14)/B0*1e6); st = {}; b = m['builds']; off = {}
for nm in ('median', 'p95'):
    e = b[nm]['errors_mm']; off[nm] = {n: {t: round(e[f'{q}_{n} mm']*(1/((k[0]+k[1])/2) if q[0] == 't' else 1), 4) for t, q in dict(dz='dz', dx='dx', dy='dy', tilt='ty', tilt_x='tx', dr='dr', dh='dh', oval_c='ovc', oval_s='ovs').items()} for n, k in C}
o = dict(units=f'ppm of {B0:g} T; per mm for dz, dx; per mrad for tilt', r0_m=R0, normalisation=__import__('pertlib').__doc__, order_note='basis: orders 0..8; states: orders 0..14, because the design and shimmed residuals sit at orders 9 to 14',
  labels_basis=[label(*k) for k in orders(NB)], labels_states=[label(*k) for k in orders(14)], rule='dy: the A_n_m (cos) numbers of dx become B_n_m (sin). tilt = about +y through the coil centre, mrad', basis=bas,
  states=dict(nominal=nom, asbuilt=r(b['median']['harmonics_ppm']['before']), shimmed=r(b['median']['harmonics_ppm']['after']), asbuilt_p95=r(b['p95']['harmonics_ppm']['before']), shimmed_p95=r(b['p95']['harmonics_ppm']['after'])),
  sphere_diameter_m=DSV, quick=m.get('quick', False), ppm_pp_45cm=dict(nominal=round(json.load(open(H+'/../analysis/magnet/magnet.json'))['ppm_pp_45cm'], 2), asbuilt=b['median']['before'], shimmed=b['median']['second_fit'], asbuilt_p95=b['p95']['before'], shimmed_p95=b['p95']['second_fit']), iron_kg=b['median']['kg'], iron_kg_p95=b['p95']['kg'],
  sample_offsets=off['median'], sample_offsets_p95=off['p95'], offsets_units='mm; tilt and tilt_x in mrad; dr radius, dh length, oval_c / oval_s cos 2phi / sin 2phi radius amplitude', sigma_mm=m['sigma_mm'], status='computed: median and 95th percentile builds of tolerances/mc.py')
json.dump(o, open(H+'/../analysis/magnet/perturb_page.json', 'w'), separators=(',', ':')); print(len(json.dumps(o)), o['ppm_pp_45cm'], off['median']['M3+'])
