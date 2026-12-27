"""Is there enough frozen air in a dying cold head to fill its seals? Hand sizes, all assumed except the ppm (GE, 1990). Writes frost.json."""
import json, os, math
P, V = 16., 20.                                   # bar mean pressure; litres of helium in compressor, hoses and head (assumed)
gas = P*V*1e-3                                    # m3 at 1 bar, 0 C, near enough
cc = {n: ppm*1e-6*gas/22.4e-3*M/rho for n, (ppm, M, rho) in dict(nitrogen_400ppm=(400, 28., 1.0), carbon_dioxide_1000ppm=(1000, 44., 1.6)).items()}   # cm3 of solid
D, L = 3.5, 15.                                   # second displacer, cm (assumed)
o = dict(solid_cm3=cc, seal_gap_cm3={f'{g} mm': math.pi*D*L*g/10 for g in (.02, .05, .1)}, regenerator_space_cm3=math.pi*D*D/4*L*.38)
h = json.load(open(os.path.dirname(os.path.abspath(__file__))+'/../cryo/heat.json'))['balance']; o['our_spare_cooling_W'] = h['margin_W']; o['our_balance_ratio_if_head_loses_a_fifth'] = h['ratio_with_worn_head_minus20pct']
json.dump(o, open(os.path.dirname(os.path.abspath(__file__))+'/frost.json', 'w'), indent=1); print(json.dumps(o, indent=1))
