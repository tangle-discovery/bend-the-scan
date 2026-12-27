"""What the second helium neck costs in heat: analysis/cryo/heat.py run again with other necks. -> neck_heat.json. About a minute. A study behind a choice; the machine's own numbers are in heat.json.
heat.py is read and two of its lines are changed in memory; nothing in analysis/cryo is written. The case that is drawn must give heat.json back, or this stops."""
import builtins, contextlib, io, json, os; HERE = os.path.dirname(os.path.abspath(__file__)); F = os.path.normpath(HERE+'/../cryo/heat.py'); s = open(F).read(); HJ = json.load(open(HERE+'/../cryo/heat.json'))
def patch(s, a, b): assert s.count(a) == 1, 'heat.py changed: '+a; return s.replace(a, b)
s = patch(s, "sleeve=dict(id=.150", "NN=NEW['n']; neck.update(id=NEW['id'],L2=NEW['L2']); sleeve=dict(id=.150"); s = patch(s, "_z=np.linspace(0,RIP['pitch']", "WAVES['neck_cold']=NEW['waves']; _z=np.linspace(0,RIP['pitch']")
c = lambda n, d, L2, w: dict(n=n, id=d, L2=L2, waves=w)                    # waves: 8 mm each, over about four fifths of the cold part
OPT = {'one_DN150_cold_part_0p20': c(1, .15, .20, 20), 'two_DN125_cold_part_0p20': c(2, .125, .20, 20), 'two_DN125_cold_part_0p35': c(2, .125, .35, 36), 'one_DN125_cold_part_0p35': c(1, .125, .35, 36)}; DRAWN = 'two_DN125_cold_part_0p35'
f = lambda v: float(f'{float(v):.4g}'); R = {}
for k, o in OPT.items():
    ns = dict(__name__='heat', __file__=F, NEW=o, open=lambda p, m='r', *x: io.StringIO() if 'w' in m else builtins.open(p, m, *x))
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, F, 'exec'), ns)
    q, h = ns['out']['balance'], ns['out']['cold_head_off']; R[k] = dict(o, heat_4K_W=f(q['Q2_W']), heat_50K_W=f(q['Q1_W']), shield_K=f(q['shield_mean_K']), margin_W=f(q['margin_W']), margin_ratio=f(q['margin_ratio']), ratio_20_pct_worn=f(q['ratio_with_worn_head_minus20pct']), boil_off_cooler_stopped_L_day=f(h['boiloff_L_per_day_5d']), sealed_hours_to_1p31_bar=f(h['sealed_hours_to_relief'])); print(k, R[k], flush=True)
assert abs(R[DRAWN]['heat_4K_W']-HJ['balance']['Q2_W']) < 2e-3, 'the drawn case does not give heat.json back'
json.dump(dict(what=__doc__.split('\n')[0], cls='computed with analysis/cryo/heat.py', options=R, drawn=DRAWN, not_chosen={'disc on the cold head sleeve': 'the first stage ring fills the sleeve: 72 mm in a 75 mm bore (cad/layout.py), a 42 mm hole at best', 'vacuum inside the second neck': 'no gas, so nothing to freeze, but no proven product found for a burst disc at 4 K'}), open(HERE+'/neck_heat.json', 'w'), indent=1)
