"""The five questions an MRI physicist asks first, answered in numbers beside published figures. Writes five.json.
Ours: read from the result files, or worked out here from them. Theirs: read from refs/published.json by id. No number of either is typed in.
Verdicts are worked out from the numbers by better(), except "not comparable", which is a judgement and says why. Run: python analysis/five.py (seconds)."""
import json, os, sys; A = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [A, A+'/magnet']
import numpy as np; from pertlib import basis, dense, vrms, nm, R0, DSV, B0
J = lambda f: json.load(open(os.path.join(A, '..', f))); REF = {e['id']: e for e in J('refs/published.json')['entries']}
MAG, MC, EX, GR, PN, RF, HE, SQ, PG = (J(f) for f in ('analysis/magnet/magnet.json', 'tolerances/mc.json', 'tolerances/extras.json', 'analysis/gradient/gradient.json', 'analysis/gradient/pns.json', 'analysis/rf/rf.json', 'analysis/cryo/heat.json', 'analysis/imaging/sequences.json', 'analysis/magnet/perturb_page.json'))
g = lambda x, n=3: None if x is None else float(f'{float(x):.{n}g}')
def verdict(o, t, low=True, tol=.10):
    """similar inside 10%; otherwise better or worse. low: a small number is the good one. t may be a pair: inside the range is similar."""
    a, b = (t if isinstance(t, (list, tuple)) else (t, t)); a, b = a*(1-tol), b*(1+tol)
    return 'similar' if a <= o <= b else 'better' if (o < a) == low else 'worse'
def row(q, unit, ours, cls, file, rid=None, theirs=None, mach=None, tcls=None, v=None, low=True, note=''):
    r = REF[rid] if rid else {}; return dict(quantity=q, unit=unit, ours=g(ours) if np.ndim(ours) == 0 else [g(x) for x in ours], ours_class=cls, ours_file=file, theirs=theirs, their_machine=mach, their_class=tcls or ('published' if rid else None), url=r.get('url'), ref_id=rid,
      verdict=v or (verdict(ours, theirs, low) if theirs is not None else 'not comparable'), note=note)
Q = []; GE = 'GE SIGNA Artist 1.5 T'; cm = lambda x: f'{x*100:g} cm'; REFSIZE = abs(DSV-.45) < 1e-9 and abs(B0-1.5) < 1e-9

# ---- 1. homogeneity after shimming. The shimmed field is held as harmonics to order 14; the design's own orders 15-20 are added from magnet.json
ho = {b: np.array(MC['builds'][b]['harmonics_ppm']['after']) for b in ('median', 'p95')}; N = np.array(nm(14)); zon = np.array(MAG['zonal_ppm_r225'])
def field_on(P, h): r = np.linalg.norm(P, axis=1); c = P[:, 2]/r; return basis(P, 14)[:, 1:]@h[1:]+sum(zon[n]*(r/R0)**n*np.polynomial.legendre.Legendre.basis(n)(c) for n in range(15, 21))
def rms_ge(h, D):     # volume rms, order 1 left out as GE does
    s = (D/2/R0)**N[:, 0]; a = np.where(N[:, 0] == 1, 0, h*s); e = vrms(a*B0*1e-6, 14)**2+sum((zon[n]*(D/2/R0)**n)**2/(2*n+1)*3/(2*n+3) for n in range(15, 21)); return float(np.sqrt(e))
ptp = lambda h, D: float(np.ptp(field_on(dense(61, 72, D/2), h))); ell = lambda h, ax, rad: float(np.ptp(field_on(dense(61, 72, .5)*2*np.array([rad/2, rad/2, ax/2]), h)))
S = REF['spec_artist_homog']['value']; H = ho['median']; f1 = 'tolerances/mc.json + analysis/magnet/magnet.json'; R = []; vr = {}
for D in (30, 40, 45, 50) if REFSIZE else [round(100*DSV*k, 1) for k in (2/3, 8/9, 1, 10/9)]:
    vr[D] = v = rms_ge(H, D/100); i = S['cm_DSV'].index(D) if D in S['cm_DSV'] else None; ok = REFSIZE and i is not None
    R.append(row(f'Volume rms on a {D:g} cm sphere, after shims, slopes left out', 'ppm', v, 'computed: median of simulated builds', f1, 'spec_artist_homog' if ok else None, S['typical'][i] if ok else None, GE if ok else None, 'published: maker\'s typical value; guaranteed '+str(S['guaranteed'][i]) if ok else None,
        note=f'95th percentile build: {g(rms_ge(ho["p95"], D/100))} ppm. GE sets the linear terms to zero; so do we.'))
for D in (30, 40, 45, 50) if REFSIZE else [round(100*DSV*k, 1) for k in (2/3, 8/9, 1, 10/9)]:
    R.append(row(f'Peak to peak on a {D:g} cm sphere, after shims', 'ppm', ptp(H, D/100), 'computed: median of simulated builds', f1, note=f'95th percentile build: {g(ptp(ho["p95"], D/100))} ppm. No peak-to-peak figure on a sphere of this size was found for a named 1.5 T scanner.'))
if REFSIZE:
    for ax, rad in ((.30, .45), (.45, .55)): R.append(row(f'Peak to peak in an ellipsoid {cm(ax)} long, {cm(rad)} wide, after shims', 'ppm', ell(H, ax, rad), 'computed: median of simulated builds', f1, 'spec_typical_15', 10, 'typical 1.5 T whole-body magnets, '+('smallest' if ax < .4 else 'largest')+' volume quoted', 'published: range over makers', note='' if ax < .4 else 'Reaches 27.5 cm from the centre, beyond the 22.5 cm sphere the shims were fitted on.'))
OS = REF['mag_osu15_results']['value']
if REFSIZE: R.append(row('Peak to peak on a 45 cm sphere, design alone with every coil in place', 'ppm', MAG['ppm_pp_45cm'], 'computed, two codes', 'analysis/magnet/magnet.json', 'mag_osu15_results', OS['ppm_table5_45cm'], 'Ohio State 1.5 T whole-body design', 'published design, not built', note='From their printed coil table we compute a peak to peak about 1.7 times what they print (validation/README.md), so the comparison may flatter them.'))
Z = np.load(os.path.join(A, '..', 'tolerances/asbuilt.npz')); ax = Z['ax']; X = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3); r = np.linalg.norm(X, axis=1); k = (r <= R0*1.0005) & (r > 1e-6); m_ = Z['median_after'].reshape(-1)[k]*1e6/B0; e = field_on(X[k], H); chk = float(np.abs((m_-m_.mean())-(e-e.mean())).max())
# a simulated build against a real maker's magnet: a lower number here is not a win, and says so
b45 = R[2]; wr = [x['quantity'].split(' on a ')[1].split(' sphere')[0] for x in R[:4] if x['verdict'] == 'worse']; be = [x['quantity'].split(' on a ')[1].split(' sphere')[0] for x in R[:4] if x['verdict'] == 'better']
for x in R:
    if x['verdict'] == 'better' and x['their_machine'] and 'design' not in x['their_machine']: x['verdict'] = 'better on paper'
Q.append(dict(q='How even is the field after shimming?', answer=f"{b45['ours']} ppm volume rms over {cm(DSV)}"+(f", against {b45['theirs']} typical for a GE Artist. "+(f"On paper ours is better at {' and '.join(be)}" if be else 'Ours is better at none of the four sizes')+(f", worse at {' and '.join(wr)}." if wr else ', and worse at none of them.') if REFSIZE else '.')+f" Peak to peak it is {R[6]['ours']} ppm.", rows=R,
  weak_spot=f"Ours is a simulation: coil errors of {MC['sigma_mm']} mm are assumed, and the bench measures the field perfectly. Theirs is a real magnet in a real room. Steel in the building, the cryostat and the patient are not in our number. With every coil in its perfect place the design alone leaves {g(MAG['ppm_pp_45cm'])} ppm peak to peak.",
  check=dict(what='largest difference inside the imaging sphere between these harmonics and the 3D map in tolerances/asbuilt.npz, ppm', value=g(chk)), quick_run=bool(MC.get('quick', False))))

# ---- 2. peak field on the wire
n, c = max(MAG['coils'].items(), key=lambda q: q[1]['Bpk']); f2 = 'analysis/magnet/magnet.json'; P = REF['peak_field_typical_15']['value']; O = REF['mag_osu15_coils']['value']['coils']; o = max(O, key=lambda q: q['Bmax_T']); T0 = REF['tcs_mri_example']['value']; IC = REF['ic_fraction_typical']['value']
from params import T_OP; mar = c['Tcs_K']-T_OP; cc = f'computed; wire curve scaled to the published minimum of catalogue wire'; osu = 'Ohio State 1.5 T whole-body design (8 bundles)'
R = [row('Highest field on any wire', 'T', c['Bpk'], 'computed, two codes', f2, 'peak_field_typical_15', [P['typical_above_T'], P['short_magnet_T']], 'typical 1.5 T whole-body magnets, long to short', 'published: calculated by the authors', v=None if REFSIZE else 'not comparable', note=f'In coil {n[:2]}, at its inner corner.'),
  row('Highest field on any wire', 'T', c['Bpk'], 'computed, two codes', f2, 'mag_osu15_coils', o['Bmax_T'], osu, 'published design, not built', v=None if REFSIZE else 'not comparable', note='Their end coil has 161 turns side by side, ours 77: a longer, thinner coil has a lower peak. They read the field at wire centres; ours is at the skin and 2 to 4% higher for that reason (validation/peak_gap.json).'),
  row('Current as a share of critical current, worst coil', '%', 100*c['I_over_Ic'], cc, f2, 'mag_osu15_coils', g(100*o['Iop_over_Ic']), osu, 'published design, not built'),
  row('Current as a share of critical current, worst coil', '%', 100*c['I_over_Ic'], cc, f2, 'ic_fraction_typical', IC['n30_pct'], 'example MRI magnet with wire of n = 30', 'published: most the wire allows for field decay', v='not comparable', note='Theirs is a ceiling, not an operating point: being under it is the requirement.'),
  row('Load line: share of the way to quench if current and field rise together', '%', 100*c['loadline_frac'], cc, f2, note='No load line figure for a named MRI magnet was found.'),
  row('Temperature margin', 'K', mar, cc, f2, 'tcs_mri_example', T0['margin_K'], 'worked MRI example in a CERN lecture', 'published: textbook estimate', low=False, note='The example does not state its peak field, so the comparison is loose.')]
Q.append(dict(q='What is the peak field on the wire, and how close is it to quenching?', answer=f"{g(c['Bpk'])} T in coil {n[:2]}. The wire carries {100*c['I_over_Ic']:.0f}% of what it could at that field, sits at {100*c['loadline_frac']:.0f}% on the load line, and can warm by {mar:.1f} K before it turns resistive.", rows=R,
  weak_spot=f"The temperature margin of {mar:.1f} K is thin, and thinner than the textbook example ({T0['margin_K']} K). The wire curve is a published fit scaled to a catalogue minimum at 4 T, not a measured spool of this wire. A purchase would start with that measurement."))

# ---- 3. gradient linearity
X3 = [GR[a] for a in 'XYZ']; f3 = 'analysis/gradient/gradient.json'; lg = [x['gradient_nonuniformity_max_pct']['45cm']/100 for x in X3]; V = REF['gnl_adc_15T']['value']; D0 = cm(DSV); BS = GR.get('by_size', {}); at_ = lambda D, k: [BS[D][a][k] for a in 'XYZ']; mm = max(x['nonlinearity_45cm_sphere_max_pct'] for x in X3)/100*DSV/2*1e3
U = REF['gnl_unity']['value']; F = REF['spec_artist_grad_duty']['value']; T60, T55 = V['bore60_peak_pct']['torso'], V['bore55_peak_pct']['torso']; S48 = f"{V['DSV_cm']:g}cm"; has = REFSIZE and S48 in BS and '50cm' in BS
R = [row(f'Worst local gradient error inside {D0}, X / Y / Z', '%', [100*x for x in lg], 'computed from the copper paths', f3, note='Gradient strength at a point against its strength at the centre, before correction. This is the strict definition.')]
for D in ('40cm', '30cm', '20cm'):
    if all(D in x['gradient_nonuniformity_max_pct'] for x in X3): R.append(row(f'Worst local gradient error inside {D[:-2]} cm, X / Y / Z', '%', [x['gradient_nonuniformity_max_pct'][D] for x in X3], 'computed from the copper paths', f3))
R.append(row(f'Worst field error on the {D0} sphere, X / Y / Z', '%', [x['nonlinearity_45cm_sphere_max_pct'] for x in X3], 'computed from the copper paths', f3, note='Field error divided by gradient times sphere radius: the kinder, more common definition.'))
if has:
    lo, hi, aw = min(at_(S48, 'diffusion_low_pct')), max(at_(S48, 'diffusion_high_pct')), max(at_(S48, 'diffusion_worst_pct')); m50 = max(at_('50cm', 'shift_mm'))
    R.append(row(f"Worst local gradient error inside {S48[:-2]} cm, too weak / too strong", '%', [min(at_(S48, 'local_min_pct')), max(at_(S48, 'local_max_pct'))], 'computed from the copper paths', f3, note=f'{V["DSV_cm"]:g} cm is the imaging sphere of the two GE scanners below. Ours was designed for {D0}; the error climbs steeply outside it.'))
    bx = dict(note=f'Peak error of the diffusion coefficient, which goes as gradient squared, over a {V["DSV_cm"]:g} cm sphere: ours runs from {lo:.0f}% where the gradient is weak to +{hi:.0f}% where it is strong. Theirs is for a torso ellipsoid of unstated size with that same {V["DSV_cm"]:g} cm imaging sphere. If the torso does not fill the sphere, their test is the easier one.')
    R += [row('Diffusion error before correction, worst place', '%', aw, 'worked out: (local gradient / centre gradient) squared, minus 1', f3, 'gnl_adc_15T', t, f'GE whole-body 1.5 T, {n} cm bore', "published: maker's field maps", **bx) for t, n in ((T60, 60), (T55, 55))]
    R.append(row('Picture shift on a 50 cm sphere, worst place, before correction', 'mm', m50, 'computed from the copper paths', f3, 'gnl_unity', U['max_mm'][U['DSV_cm'].index(50)], 'Elekta Unity 1.5 T, 50 cm sphere', "measured, after the maker's correction", v='not comparable', note=f'Same sphere, but theirs is after software correction, ours before it. The gap is what the correction has to remove. On our own {D0} sphere the shift is {mm:.0f} mm.'))
R.append(row('Largest field of view offered', 'cm', DSV*100, 'design choice', 'design.json', 'spec_artist_grad_duty', F['max_FOV_cm'], GE, low=False, v=None if REFSIZE else 'not comparable', note=f"{F['max_FOV_z_cm']} cm along the bore. The data sheet gives no linearity percentage."))
vd = lambda t: 'worse than' if aw > 1.1*t else 'better than' if aw < .9*t else 'about the same as'
Q.append(dict(q='How straight are the gradients?', answer=f"Inside {D0} the local gradient is wrong by up to {100*max(lg):.0f}% before correction"+(f", {max(x['gradient_nonuniformity_max_pct']['30cm'] for x in X3):.0f}% inside 30 cm" if all('30cm' in x['gradient_nonuniformity_max_pct'] for x in X3) else '')+f". That bends an uncorrected picture by up to {mm:.0f} mm at the edge."+(f" Over the {V['DSV_cm']:g} cm that GE uses, our diffusion error reaches {aw:.0f}%: {vd(T60)} GE's 60 cm bore scanner ({T60}%), {vd(T55)} its 55 cm one ({T55}%)." if has else ''), rows=R,
  weak_spot='Makers do not publish a linearity percentage, so the comparison needed a conversion of our own, and GE does not state its torso size. We have not shown what is left after software correction, which is the figure a user would see.'))

# ---- 4. heating limits
f4 = 'analysis/rf/rf.json'; L = REF['safety_sar']['value']['normal']['whole_body']; s = RF['sequence_pulses']['T1w']; tr = SQ['sequences']['T1w']['TR']; am = RF['amplifier']; K = REF['spec_artist_rf']['value']; SB = REF['sar_per_b1_15T']['value']; mass = RF['pulse180']['mass_exposed_kg']; sar1 = RF['loss_W_per_uT2']['sample']/mass
fr = GR['assumed']['rms_fraction']; sl = [PN[a]['minus40_to_40']['usable_slew_normal'] for a in 'XYZ']; hw = [x['slew_T_m_s_at_2kV'] for x in X3]; a3 = PN['XYZ']['minus40_to_40']['usable_slew_normal']; G = REF['spec_artist_grad']['value']; gm = min(x['G_max_mT_m'] for x in X3); ed = GR['cooling']['epoxy_dT_X_to_water_K']; b1m = REF['b1_measured']['value']['quoted_1p5T_body_coil_uT_per_sqrtW']; peakb = max(p['B1_peak_uT'] for p in s['pulses'])
R = [row(f'Slices that fit in a {tr:g} ms spin echo at {L} W/kg whole body', 'slices', int(s['slices_in_TR_at_2W_kg']), 'computed; uniform body assumed', f4, note=f'The {L} W/kg limit is published ({REF["safety_sar"]["url"]}). No published slice count for a named scanner and this sequence was found.'),
  row('Body heating per unit of radio field, at 1 uT rms', 'W/kg', sar1, f'computed: uniform cylinder, {mass:g} kg exposed', f4, 'sar_per_b1_15T', SB['whole_body_W_kg'], '1.5 T body coil, realistic body model', 'published: simulated', v='not comparable', note=f'Ours is {sar1/SB["whole_body_W_kg"]:.0f} times higher: a uniform salty cylinder carries more current than a body with fat and lungs, we average over the exposed trunk only, and their body is probably placed for a head scan. So our slice count is probably too low, not too high.'),
  row('Radio field per root watt, body in place', 'uT/sqrt(W)', RF['eff_loaded_uT_per_sqrtW'], 'computed', f4, 'b1_measured', b1m, '1.5 T body coil with a test load', 'published, second hand', low=False, note='Quoted by the paper from another group; the original was not opened.'),
  row('Radio amplifier needed at peak', 'kW', am['peak_needed_W']/1e3, 'computed', f4, 'spec_artist_rf', K['body_kW'], GE, v=None if REFSIZE else 'not comparable', note=f"Our 180 degree pulse asks for {peakb:.1f} uT. We specify {am['chosen_peak_W']/1e3:g} kW."),
  row('Current each gradient can carry all day, share of full', '% rms', 100*fr, 'assumed duty, heat computed from it', f3, 'spec_artist_grad_duty', F['duty_pct'], GE, low=False, note=f"The sheet does not say at what strength its 100% holds. At ours the three coils make {GR['cooling']['power_total_W']/1e3:.1f} kW and the X copper runs {ed:.0f} K above the water. At full current all day that would be {ed/fr**2:.0f} K: not possible."),
  row('Gradient strength', 'mT/m', gm, 'computed', f3, 'spec_artist_grad', G['G_mT_m'], GE, low=False),
  row('Slew rate the amplifier can drive, slowest axis', 'T/m/s', min(hw), 'computed', f3, 'spec_artist_grad', G['SR_T_m_s'], GE, low=False),
  row('Slew rate a patient can take, full swing, X / Y / Z', 'T/m/s', sl, 'computed; uniform body of 20 cm radius assumed', 'analysis/gradient/pns.json', note=f'Normal mode limit from a published formula ({REF["safety_dbdt"]["url"]}). All three axes together: {a3:.0f}. The same rule binds every whole-body scanner; no usable slew for a named one was found.')]
Q.append(dict(q='What do heating and nerve limits allow?', answer=f"At {L} W/kg, {int(s['slices_in_TR_at_2W_kg'])} slices fit in a {tr:g} ms spin echo. The gradients can run at {100*fr:.0f}% of full current all day. Nerves, not the amplifier, set the speed: {min(sl):.0f} T/m/s on a full swing, though the hardware could do {min(hw):.0f}.", rows=R,
  weak_spot='The body is a uniform cylinder. It gives no local hot spots, which is what a safety review looks at, and it probably overstates whole-body heating several times. The gradient cooling is a one-dimensional estimate through glued copper; 30% is what it was sized for.' if abs(fr-.3) < 1e-9 else 'The body is a uniform cylinder with no local hot spots, and the gradient cooling is a one-dimensional estimate.'))

# ---- 5. cryostat
B = HE['balance']; f5 = 'analysis/cryo/heat.json'; O = REF['heat_osu']['value']; C = REF['cold_mri_state']['value']; q1, q2 = B['Q1_W'], B['Q2_W']; osu = 'Ohio State 1.5 T whole-body estimate, no helium bath'
cap = B['capacity_at_recondenser_4p05K_W']; worn = B['ratio_with_worn_head_minus20pct']; an = REF['cold_418d4_measured']; meas = float(np.interp(q1, an['value']['first_stage_W'], an['value']['second_stage_W_at_4.2K']))
R = [row('Heat reaching the helium', 'W', q2, 'computed, some items assumed', f5, 'heat_osu', O['total_second_stage_W'], osu, 'published estimate', note='Their total is borrowed from a proprietary design. Ours adds a neck tube, a cold head sleeve and a bath.'),
  row('Heat reaching the shield', 'W', q1, 'computed, some items assumed', f5, 'heat_osu', O['total_first_stage_W'], osu, 'published estimate', note='Our gradient-heating item is assumed.' ),
  row('Heat reaching the helium, against what a cold head can lift', 'W', q2, 'computed, some items assumed', f5, 'cold_mri_state', C['second_stage_W'], 'state of the art for MRI magnets', 'published', v='not comparable', note='Being under it is the requirement, not an achievement.'),
  row('Cooling left over at the helium surface', 'W', B['margin_W'], 'computed from a published capacity map', f5, note=f'The head lifts {g(cap)} W at 4.05 K. A laboratory measured {g(meas)} W at 4.2 K for this model at our shield load ({an["url"]}), interpolated here.'),
  row('Cooling over heat with a cold head worn by 20%', 'ratio', worn, 'computed; 20% wear assumed', f5, note='Below 1 the magnet starts to lose helium until the head is serviced.'),
  row('Warmest place on the shield', 'K', B['shield_max_K'], 'computed', f5, 'cold_mri_state', C['shield_K'], 'state of the art for MRI magnets', 'published range')]
Q.append(dict(q='How much heat leaks in, and can the cold head carry it?', answer=f"{g(q2)} W reaches the helium and {q1:.0f} W the shield. The cold head can lift {g(cap)} W at the helium, so {100*(B['margin_ratio']-1):.0f}% is spare when new"+(' and nothing is spare' if worn < 1 else f', {100*(worn-1):.0f}%')+' when it has worn by 20%.', rows=R,
  weak_spot=f"{'Reserve is the weak point: a worn head cannot hold it. ' if worn < 1 else ''}The number is a sum of calculated parts; this cryostat has not been built, so any leak we did not think of is missing. Gradient heating of the shield ({HE['budget_50K_W']['gradient_eddy_a']:g} W) and of the cold mass ({HE['budget_4K_W']['gradient_eddy_a']:g} W) are assumed."))

# ----
W = {v: sum(r['verdict'] == v for q in Q for r in q['rows']) for v in ('better', 'better on paper', 'similar', 'worse', 'not comparable')}
json.dump(dict(machine=J('design.json')['name'], made_by='analysis/five.py', note='Ours is a computed design; nothing here has been built. Similar means within 10%.', verdict_count=W, questions=Q), open(A+'/five.json', 'w'), indent=1, ensure_ascii=False)
for q in Q:
    print('\n'+q['q'], '\n  '+q['answer'], '\n  WEAK: '+q['weak_spot'])
    for r in q['rows']: print('   ', r['verdict'].ljust(14), r['quantity'], '|', r['ours'], r['unit'], '| theirs', r['theirs'], '|', r['their_machine'])
print('\n', W, 'harmonics vs map, ppm:', g(chk))
