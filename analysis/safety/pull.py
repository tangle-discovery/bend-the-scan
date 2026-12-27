"""How hard our magnet pulls a steel oxygen bottle and a pair of scissors, against distance. -> pull.json. Seconds.
Field from em.py (our nine coils, always on). Steel magnetises along the field until it is full (2.1 T, handbook value from memory); the shape factor is that of a long ellipsoid of the same outside size.
Pull = magnetisation x volume x slope of the field. Bottle and scissors sizes are assumed."""
import json, os, sys, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE+'/..')
import em, params as P
C = [c for _, c in P.coil_list()]; MU0 = 4e-7*np.pi; MS = 2.1/MU0; RHO = 7850.; g = 9.81; ZF = .85                       # ZF: face of the magnet
def B(r, z): br, bz = em.field(C, np.atleast_1d(float(r)), np.atleast_1d(float(z))); return float(np.hypot(br[0], bz[0]))
def slope(r, z, e=5e-3): return float(np.hypot((B(r+e, z)-B(abs(r-e), z))/(2*e) if r > e else 0., (B(r, z+e)-B(r, z-e))/(2*e)))
def shape(a): e = np.sqrt(1-1/a**2); return (1-e*e)/e**2*(np.arctanh(e)/e-1)      # long ellipsoid, length/width a
THINGS = dict(oxygen_bottle=dict(kg=6.0, length=.65, width=.11), scissors=dict(kg=.06, length=.15, width=.018))
def pull(o, r, z):
    V = o['kg']/RHO; f = min(1., V/(np.pi/4*o['width']**2*o['length'])); b = B(r, z); M = min(MS, b/(MU0*shape(o['length']/o['width'])*f)); return M*V*slope(r, z), M/MS
f3 = lambda v: float(f'{v:.3g}'); out = dict(what=__doc__.split('\n')[0], cls='computed from our field; steel, sizes and weights assumed', things=THINGS, along_bore={}, beside={})
for d in (0., .25, .5, .75, 1., 1.25, 1.5, 2., 2.5, 3.): b = B(0, ZF+d); out['along_bore'][f'{d:.2f} m from the face'] = dict(field_mT=f3(b*1e3), slope_T_m=f3(slope(0, ZF+d)), **{k+'_times_own_weight': f3(pull(o, 0, ZF+d)[0]/o['kg']/g) for k, o in THINGS.items()}, bottle_N=f3(pull(THINGS['oxygen_bottle'], 0, ZF+d)[0]))
for d in (0.05, .25, .5, 1., 1.5): out['beside'][f'{d:.2f} m from the side'] = dict(field_mT=f3(B(.985+d, 0)*1e3), bottle_times_own_weight=f3(pull(THINGS['oxygen_bottle'], .985+d, 0)[0]/6/g))
D = np.arange(0, 4, .01); 
for k, o in THINGS.items():
    F = np.array([pull(o, 0, ZF+d)[0] for d in D])/o['kg']/g; far = lambda v: f3(D[np.nonzero(F > v)[0].max()]); z = np.arange(0, ZF+2.01, .01); w = np.array([pull(o, 0, q)[0] for q in z]); face = int(ZF/.01)
    out[k] = dict(slides_on_floor_at_m=far(.3), pulls_its_own_weight_at_m=far(1.), ten_times_at_m=far(10.) if F.max() > 10 else None, speed_at_face_from_2_m_m_s=f3((2*w[face:].sum()*.01/o['kg'])**.5), speed_at_centre_m_s=f3((2*np.where(np.gradient([B(0, q) for q in z]) < 0, w, 0).sum()*.01/o['kg'])**.5))
out['hand_check'] = dict(method='full steel gains speed v = sqrt(2 x magnetisation x field gained / density), whatever its weight', m_s_from_zero_to_1p5_T=f3((2*MS*1.5/RHO)**.5), field_at_centre_T=f3(B(1e-6, 0)))
out['note'] = 'Slides: friction 0.3, assumed. No friction or air drag in the speeds. The pull is a fact of the coils, not of the mains.'
json.dump(out, open(HERE+'/pull.json', 'w'), indent=1); print(json.dumps(out, indent=1))
