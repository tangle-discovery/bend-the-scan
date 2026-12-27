#!/usr/bin/env python
"""Make a different scanner. One command designs a new magnet and recomputes everything that hangs on it, picture included.

  python remix.py --field 3              a 3 tesla whole-body scanner, in ../remix_3T
  python remix.py --head                 a 1.5 tesla head-only scanner: 32 cm opening, 24 cm imaging sphere
  python remix.py --field 0.55 --bore 0.8 --quick
  python remix.py --here [--quick]       inside a copy: rerun the chain on the design.json you edited by hand, keep the magnet as written
  python remix.py --here --only page     rerun one stage (and nothing else)

The original is never touched. The copy holds its own source, results, page and REMIX.md. Every result file is deleted before
the run, so a number in the copy was computed for the copy or is absent."""
import argparse, os, sys, json, shutil, subprocess, time, threading, math, glob, fnmatch, re, shlex, signal
HERE = os.path.dirname(os.path.abspath(__file__))
REF_CMD = 'reference'
# ------------------------------------------------------------------ what is a result (deleted before a run)
RESULTS = ['analysis/magnet/magnet.json', 'analysis/magnet/hand.json', 'analysis/magnet/fem.json', 'analysis/magnet/perturb.npz', 'analysis/magnet/perturb_page.json', 'analysis/magnet/integer_best.json',
  'analysis/cryo/*.json', 'analysis/quench/*.json', 'analysis/quench/*.npy', 'analysis/quench/*.npz', 'analysis/structure/*.json', 'analysis/structure/work', 'analysis/gradient/*.json', 'analysis/gradient/*.npz', 'analysis/gradient/*.wav',
  'analysis/rf/*.json', 'analysis/rf/*.npz', 'analysis/imaging/*.json', 'analysis/imaging/figs/*.png', 'analysis/five.json', 'tolerances/mc.json', 'tolerances/extras.json', 'tolerances/sweep.json', 'tolerances/sensitivity.json', 'tolerances/per_mm.*',
  'tolerances/*.npz', 'tolerances/shim_iron.csv', 'cad/export/*', 'parts.csv', 'build.json', 'page/index.html', 'page/src/data.json', 'remix_log', 'remix_summary.*']
NOCOPY = ['.git', 'node_modules', '__pycache__', 'remixes', 'work', 'remix_log', '*.pyc', 'influence*.npz']
DATA = ('.json', '.npz', '.npy', '.wav'); KEEP = ('analysis/imaging/phantom_src', 'analysis/edge')      # every data file under analysis/ is a result, except the head phantom's source and the edge studies (which say they describe the reference)
def data_files(R): return {os.path.relpath(os.path.join(d, f), R) for d, _, fs in os.walk(os.path.join(R, 'analysis')) for f in fs if f.endswith(DATA) and not os.path.relpath(d, R).startswith(KEEP)}
# ------------------------------------------------------------------ the dependency graph: name, command, waits for, what it is, skipped by --quick (reason) or None
FEM = os.environ.get('FEM_PY') or None
def graph(quick=False):
    try: import dolfinx; fem = 'python'                       # one environment with everything in it
    except Exception: fem = FEM
    nofem = None if fem else '!FEniCSx not found, and the safety study and the page need it: install environment.yml whole, or set FEM_PY to a python that has it'
    q3 = 'slow; does not feed the page'; lib = os.path.join(sys.prefix, 'lib')
    gl = f'export LD_LIBRARY_PATH={shlex.quote(lib)}${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}; ' if os.path.exists(lib+'/libGL.so.1') else ''       # the CAD kernel wants libGL even without a screen
    return [
     ('magnet',      'python analysis/magnet/magnet.py', [], 'field, 5 gauss line, peak field, margin, forces, energy', None),
     ('magnet_hand', 'python analysis/magnet/hand.py', [], 'the same by hand formulas', None),
     ('magnet_fem',  f'{fem} analysis/magnet/fem.py', ['magnet'], 'the same in a second code (finite elements)', nofem),
     ('pulls',       'python analysis/magnet/pairs.py && python analysis/magnet/hold.py', ['magnet'], 'which coil pulls which, and what holds them', None),
     ('coil_errors', 'python tolerances/sens.py', ['magnet'], 'what each coil does to the field when it moves', None),
     ('shim',        'python tolerances/mc.py && python tolerances/iron.py && python tolerances/page.py', ['coil_errors', 'magnet'], 'random builds, then steel shims', None),
     ('sweep',       'python tolerances/mc.py sweep', ['coil_errors', 'magnet'], 'how careful the build must be: errors from small to large', None),
     ('cryo',        'python analysis/cryo/stack.py && python analysis/cryo/heat.py && python analysis/cryo/stack.py', [], 'vessels, shield, supports, heat balance', None),
     ('quench',      'python analysis/quench/heaters.py && python analysis/quench/quench.py design && python analysis/quench/quench.py fail', ['magnet', 'cryo'], 'a quench with and without heaters', None),
     ('quench_M',    'python analysis/quench/quench.py M1_fail && python analysis/quench/quench.py M2_fail', ['quench'], 'heaters dead, starting in M1 or M2', None),
     ('quench_S',    'python analysis/quench/quench.py S0_fail && python analysis/quench/quench.py S1_fail', ['quench'], 'heaters dead, starting in a shield coil', None),
     ('vent',        'python analysis/quench/vent.py && python analysis/quench/report.py && python analysis/quench/event.py', ['quench', 'quench_M', 'quench_S'], 'helium pressure, summary, page replay', None),
     ('stress',      'python analysis/structure/ccx_coldmass.py', ['cryo', 'magnet'], 'coil and former stress (CalculiX)', None),
     ('stress_fem',  f'{fem} analysis/structure/fem_coldmass.py', ['cryo', 'magnet'], 'the same in a second code', nofem or q3),
     ('vessels',     'python analysis/structure/vessels.py', ['cryo'], 'vacuum and helium vessel stress, buckling', None),
     ('stress_sum',  'python analysis/structure/report.py', ['stress', 'stress_fem', 'vessels', 'magnet'], 'stress in three ways', q3),
     ('proof',       f'{fem} analysis/structure/proof.py', ['cryo'], 'helium vessel in its pressure test, two codes', nofem),
     ('safety',      'cd analysis/safety && python relief.py && python pull.py && python room_air.py && python alarm.py', ['vent', 'vessels', 'proof'], 'steel bottle, blocked vent, air in the room', None),
     ('drift',       'python tolerances/extras.py', ['stress', 'stress_sum?', 'shim', 'coil_errors', 'magnet'], 'coil growth, drift, ppm per millimetre', None),
     ('gradient',    'python analysis/gradient/build.py', [], 'gradient winding patterns and fields', None),
     ('grad_nums',   'python analysis/gradient/analyse.py', ['gradient'], 'gradient strength, slew, heat, force', None),
     ('sequence',    'python analysis/imaging/seq.py', ['grad_nums'], 'pulse sequences inside those limits', None),
     ('radio',       'python analysis/rf/birdcage.py && python analysis/rf/check2.py', ['sequence'], 'radio coil at the new Larmor frequency', None),
     ('nerves',      'python analysis/gradient/pns.py', ['grad_nums', 'sequence'], 'nerve stimulation limits', None),
     ('noise',       'python analysis/gradient/acoustic.py && python analysis/gradient/sound.py'+(' --quick && python analysis/gradient/summary.py' if quick else ''), ['grad_nums', 'sequence', 'radio', 'nerves', 'head_data'], 'how loud it is, and what it sounds like', None),
     ('grad_fem',    'python analysis/gradient/fem2.py && python analysis/gradient/summary.py', ['grad_nums', 'nerves', 'noise'], 'gradients in a second method', q3),
     ('head_data',   'python analysis/imaging/page_export.py', ['gradient', 'shim', 'radio'], 'spins, tissue times at this field, reference picture', None),
     ('picture',     'python analysis/imaging/simulate.py head T1waxial', ['head_data', 'radio'], 'the head, scanned with this magnet', None),
     ('rods',        'python analysis/imaging/simulate.py rods', ['head_data', 'radio'], 'distortion in millimetres, measured in the picture', None),
     ('pictures',    'python analysis/imaging/simulate.py head T1wsagittal && python analysis/imaging/simulate.py head T2waxial && python analysis/imaging/simulate.py grid && python analysis/imaging/simulate.py bend && python analysis/imaging/verify.py && python analysis/imaging/results.py', ['picture', 'rods'], 'more pictures, imaging checks', q3),
     ('cad',         gl+'cd cad && python winding_sheet.py && python build_steps.py && python page_model.py && (python insertion.py || test -s export/insertion.json)', ['cryo', 'quench', 'shim', 'radio', 'grad_nums', 'pulls', 'proof?'], 'light 3D model, winding sheet, build order', None),
     ('solids',      gl+'cd cad && python machine.py && python parts.py && (python clearance.py || test -s export/clearance.json)', ['cad', 'gradient'], 'solid model (STEP, GLB), masses, parts list, collisions', 'about ten minutes; without it the copy has no parts.csv and no STEP'),
     ('five',        'python analysis/five.py', ['shim', 'drift', 'noise', 'nerves', 'radio', 'cryo', 'vent', 'magnet', 'pictures?', 'grad_fem?'], 'five hard questions, answered', None),
     ('page',        'python page/build.py', ['cad', 'sweep', 'pulls', 'safety', 'solids?', 'five', 'head_data', 'vent', 'noise', 'picture', 'magnet_fem?', 'stress_sum?', 'vessels'], 'the interactive page', None)]
# ------------------------------------------------------------------ running it
def run_graph(R, quick, jobs, only=None, limit=5400):
    G = graph(quick); st = {}; T = {}; log = os.path.join(R, 'remix_log'); os.makedirs(log, exist_ok=True); lock = threading.Condition(); t0 = time.time()
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS') or str(max(1, (os.cpu_count() or 4)//jobs)), MPLBACKEND='Agg', PYTHONDONTWRITEBYTECODE='1', PATH=os.path.dirname(sys.executable)+os.pathsep+os.environ['PATH'], NUMBA_CACHE_DIR=os.path.join(log, 'numba'))
    env['OPENBLAS_NUM_THREADS'] = env['OMP_NUM_THREADS']; env['NUMBA_NUM_THREADS'] = env['OMP_NUM_THREADS']; env.pop('QUICK', None)
    if quick: env['QUICK'] = '1'
    live = {}                                                      # running stages; each is its own process group, so that stopping one stops everything it started
    def stop(p):
        try: os.killpg(p.pid, signal.SIGTERM)
        except ProcessLookupError: pass
    say = lambda *a: print(f'[{time.time()-t0:5.0f} s]', *a, flush=True)
    for n, c, w, d, sk in G:
        if only and n not in only: st[n] = 'old' if only else 'skip'
        elif sk and (sk[0] == '!' or quick and not only): st[n] = 'skip'; say(f'skip   {n:12s} {sk.lstrip("!")}')
    def one(n, c, d):
        s = time.time(); f = os.path.join(log, n+'.txt')
        with open(f, 'w') as o:
            p = subprocess.Popen(['bash', '--norc', '-c', 'set -e; '+re.sub(r'(?<![\w/])python ', lambda m: shlex.quote(sys.executable)+' ', c)], cwd=R, stdin=subprocess.DEVNULL, env=env, stdout=o, stderr=subprocess.STDOUT, start_new_session=True); live[n] = p
            try: r = p.wait(limit)
            except subprocess.TimeoutExpired: r = 'timeout'; stop(p); o.write(f'\nstopped: this stage took longer than {limit/60:.0f} minutes\n')
            live.pop(n, None)
        with lock:
            T[n] = time.time()-s; st[n] = 'ok' if r == 0 else 'fail'; say(f'{"done  " if r == 0 else "FAILED"} {n:12s} {T[n]:4.0f} s  {d}')
            if r != 0: tail = [l for l in open(f).read().splitlines() if l.strip()][-3:]; [print('           |', l[:200]) for l in tail]; print(f'           | full log: {f}', flush=True)
            for l in open(f):
                if l.startswith('WARNING') and r == 0: print('           |', l.strip()[:220], flush=True)
            lock.notify_all()
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(1))
    try:
        with lock:
            while True:
                for n, c, w, d, sk in G:
                    if n in st: continue
                    need = [x for x in w if x[-1] != '?']; soft = [x.rstrip('?') for x in w]
                    bad = [x for x in need if st.get(x) in ('fail', 'blocked', 'skip')]
                    if bad: st[n] = 'blocked'; say(f'BLOCKED {n:11s} needs {", ".join(bad)}'); continue
                    if all(st.get(x) in ('ok', 'old', 'fail', 'blocked', 'skip') for x in soft) and sum(v == 'run' for v in st.values()) < jobs: st[n] = 'run'; threading.Thread(target=one, args=(n, c, d), daemon=True).start()
                if all(st.get(g[0]) not in (None, 'run') for g in G): break
                lock.wait(5)
    finally: [stop(p) for p in list(live.values())]                # Ctrl-C or kill: leave nothing running
    return st, T, time.time()-t0
def head_mean(RF, rh=.09):
    """rf.json gives the coil's efficiency at one point, the centre. In a uniform body the radio field piles up exactly there, more so at high field. This is
    the mean over a 9 cm radius (or the whole body cylinder if smaller) divided by the centre, from the same Bessel solution as rf/birdcage.py."""
    import numpy as np; from scipy.special import jv
    A = RF['assumed']; w = 2*np.pi*RF['f0_MHz']*1e6; mu = 4e-7*np.pi; k = np.sqrt(w*w*mu*8.854e-12*A['eps_r']-1j*w*mu*A['sigma_S_m']); R = min(rh, A['body_radius_m']); r = (np.arange(500)+.5)*R/500; return float(np.sum(abs(jv(0, k*r))*r)/np.sum(r))
# ------------------------------------------------------------------ numbers for the table; a missing file gives None, never an old number
def metrics(R):
    def J(f):
        try: return json.load(open(os.path.join(R, f)))
        except Exception: return None
    M, Q, H, S, V, MC, G, A, RF, D, PN, CL, IN, VT, AC, SK, PH, RD, FE = (J(f) for f in ('analysis/magnet/magnet.json', 'analysis/quench/quench.json', 'analysis/cryo/heat.json', 'analysis/structure/ccx_coldmass.json', 'analysis/structure/vessels.json', 'tolerances/mc.json', 'analysis/gradient/gradient.json',
        'analysis/five.json', 'analysis/rf/rf.json', 'design.json', 'analysis/gradient/pns.json', 'cad/export/clearance.json', 'cad/export/insertion.json', 'analysis/quench/vent.json', 'analysis/gradient/acoustic.json', 'analysis/cryo/stack.json', 'analysis/imaging/page_phantom.json', 'analysis/imaging/_rods.json', 'analysis/magnet/fem.json'))
    out = []
    def add(name, unit, f, low=None, high=None, why='', nd=3):
        try: v = f()
        except (KeyError, TypeError, AttributeError, IndexError, ValueError, StopIteration, ZeroDivisionError): v = None
        out.append(dict(name=name, unit=unit, value=None if v is None else (float(v) if not isinstance(v, str) else v), low=low, high=high, why=why, nd=nd))
    mc = lambda k: max(M['coils'].values(), key=lambda c: c[k]); par = lambda k, d: D.get('override', {}).get(k, d)
    band = lambda: next(S[k] for k in ('banded_energised_h3', 'banded_energised_h6') if k in S)
    add('field', 'T', lambda: M['B0_T']); add('imaging sphere', 'cm', lambda: 100*D['DSV']); add('opening for the patient', 'cm', lambda: 200*par('R_PATIENT', .300)); add('magnet length', 'm', lambda: par('L_VES', 1.70)); add('magnet outside diameter', 'm', lambda: 2*par('R_VES_OUT', .985))
    add('cold mass', 't', lambda: H['supports']['weight_kN']/9.81); add('wire', 'km', lambda: M['wire_km']); add('current', 'A', lambda: M['I_op_A'], nd=4); add('stored energy', 'MJ', lambda: M['energy_MJ'])
    add('field error as designed, peak to peak', 'ppm', lambda: M['ppm_pp_45cm'], high=20, why='more than the shim trays should have to start from')
    add('second code against the first, field at centre', 'ppm', lambda: 1e6*abs(FE['fem'][-1]['B0_T']/M['B0_T']-1), high=1000, why='the two field codes disagree')
    add('field error as built, before shims, median', 'ppm', lambda: MC['as_built_ppm_pp_5_50_95'][1]); add('field error after shims, median build', 'ppm', lambda: MC['builds']['median']['second_fit'], high=15, why='whole-body scanners reach about 10 ppm peak to peak or better')
    add('shim steel', 'kg', lambda: MC['builds']['median']['kg']); add('5 gauss line, sideways', 'm', lambda: M['5G_radial_m']); add('5 gauss line, along the bore', 'm', lambda: M['5G_axial_m'])
    add('peak field on the wire', 'T', lambda: mc('Bpk')['Bpk']); add('load line used at 4.2 K', '%', lambda: 100*mc('loadline_frac')['loadline_frac'], high=80, why='too little margin: a small movement of the wire will quench it')
    add('temperature margin', 'K', lambda: min(c['Tcs_K'] for c in M['coils'].values())-4.2, low=1.0, why='less than 1 K between running and quenching')
    add('peak hoop stress in a winding', 'MPa', lambda: max(band()[n]['hoop_max'] for n in ('M1', 'M2', 'M3', 'S1')), high=100, why='above the 100 MPa yield assumed for soft copper wire: needs harder wire, thicker bands or lower current density')
    add('worst steel stress at 4 K', 'MPa', lambda: max(v for k, v in band().items() if k.endswith('vonMises_MPa') and v), high=287, why='less than 1.5 below the 431 MPa yield of 316L at 4 K')
    add('largest axial pull on a coil', 'kN', lambda: max(abs(c['Fz_kN']) for c in M['coils'].values()))
    dead = ('fail', 'M1_fail', 'M2_fail', 'S0_fail', 'S1_fail'); C = lambda k: Q['cases'][k]                 # our machine with its heaters dead, started in each kind of coil. The other cases in quench.json are studies of other builds
    add('hottest spot in a quench from M3, heaters fire', 'K', lambda: C('design')['T_hot_K'], high=150, why='hot enough for thermal stress to crack epoxy'); add('hottest spot in a quench from M3, heaters dead', 'K', lambda: C('fail')['T_hot_K'], high=300, why='above room temperature: the coil could be damaged')
    add('hottest spot, heaters dead, worst starting coil', 'K', lambda: max(C(k)['T_hot_K'] for k in dead), high=300, why='above room temperature: the coil could be damaged')
    add('voltage to ground in a quench from M3, heaters dead', 'V', lambda: C('fail')['V_ground_max'], high=2500, why='above the 2.5 kV the insulation is tested to'); add('voltage to ground, heaters dead, worst starting coil', 'V', lambda: max(C(k)['V_ground_max'] for k in dead), high=2500, why='above the 2.5 kV the insulation is tested to')
    add('helium pressure, worst of quench and lost vacuum', 'bar abs', lambda: max(VT['choice']['P_quench_bar_abs'], VT['choice']['P_loss_of_vacuum_bar_abs']), high=3., why='above the vessel design pressure'); add('vent pipe bore', 'mm', lambda: 1e3*VT['choice']['vent_id_m'])
    add('heat into the helium', 'W', lambda: H['balance']['Q2_W']); add('cold head capacity over heat load', '', lambda: H['balance']['margin_ratio'], low=1.0, why='the cold head cannot keep up: helium boils away')
    add('helium inventory', 'L', lambda: SK['totals']['helium_liquid_L'], nd=4)
    add('vacuum vessel buckling factor', '', lambda: V['safety']['vacuum_shell_buckling_factor'], low=3, why='below the usual minimum of 3'); add('helium bore tube buckling factor at 3 bar', '', lambda: V['safety']['helium_bore_buckling_factor_at_3bar'], low=3, why='below the usual minimum of 3')
    add('vessel yield factor, helium', '', lambda: V['safety']['helium_yield_factor_300K_strength'], low=1, why='yields in the pressure test'); add('vessel yield factor, vacuum', '', lambda: V['safety']['vacuum_yield_factor'], low=1.5, why='less than 1.5 on yield')
    add('gradient strength, weakest axis', 'mT/m', lambda: min(G[a]['G_max_mT_m'] for a in 'XYZ')); add('gradient slew at 2 kV, slowest axis', 'T/m/s', lambda: min(G[a]['slew_T_m_s_at_2kV'] for a in 'XYZ')); add('gradient position error at the sphere edge', '%', lambda: max(G[a]['nonlinearity_45cm_sphere_max_pct'] for a in 'XYZ'), high=10, why='pictures need strong correction near the edge')
    add('gradient heat', 'kW', lambda: G['cooling']['power_total_W']/1e3, high=25, why='more than a standard chiller loop takes'); 
    add('nerve limit: usable slew, X+Y+Z together', 'T/m/s', lambda: PN['XYZ']['0_to_40']['usable_slew_normal'])
    add('nerve limit: hardware slew over first-level limit', '', lambda: PN['XYZ']['0_to_40']['over_first_level'], high=1.0, why='the amplifier can go faster than nerves allow: software must hold it back')
    add('loudest imaging sequence', 'dBA', lambda: max(v['nominal'] for v in AC['sequences_dBA_one_shot_per_50ms'].values()), high=99, why='above the 99 dBA limit at the ear before ear protection')
    add('Larmor frequency', 'MHz', lambda: RF['f0_MHz'], nd=4); add('ring capacitor of the radio coil', 'pF', lambda: RF['C_ring_pF']); add('ring capacitor with stray capacitance counted, change', '%', lambda: 100*abs(RF['second_method']['hand']['C_with_stray_pF']/RF['second_method']['hand']['C_pF']-1), high=20, why='the simple radio model is past its range: real capacitors must be found on the bench or with a full-wave code')
    add('radio pulse power, 1 ms 180', 'kW', lambda: RF['pulse180']['peak_power_W']/1e3, high=35, why='larger than a usual 35 kW amplifier'); add('180 pulses per second at 2 W/kg', '1/s', lambda: RF['pulse180']['pulses_per_s_at_2W_kg'], low=10, why='heating limits fast spin echo')
    add('signal to noise of white matter, T1 picture, head average', '', lambda: PH['noise']['white_matter_snr']*head_mean(RF))
    add('picture error after shims, worst rod', 'mm', lambda: RD['cases']['T1w axial: iron + linear shim']['measured_mm']['max'], high=1.0, why='bends the picture by more than a pixel')
    add('picture error, M3 moved 1 mm', 'mm', lambda: RD['cases']['T1w axial: M3 1 mm along bore']['predicted_dB_over_G_mm_all']['max'])
    add('parts that cannot be got in', '', lambda: sum(not r['free'] for r in IN['checked']), high=0, why='cad/export/insertion.json names them'+(': '+', '.join(r['part'] for r in IN['checked'] if not r['free']) if IN else '')); add('pairs of parts that collide', '', lambda: len(CL['clashes']), high=0, why='cad/export/clearance.json names them'+(': '+', '.join(f'{c[0]} with {c[1]}, {c[2]:.0f} mm3' for c in CL['clashes']) if CL else ''))
    return out
def fmt(v, nd): return 'not run' if v is None else v if isinstance(v, str) else f'{v:.{nd}g}' if abs(v) < 10**nd else f'{v:,.0f}'
def table(old, new, names, extra=(), md=True):
    W = []; L = ['| | '+names[0]+' | '+names[1]+' | |', '|---|---:|---:|---|']
    for a, b in zip(old, new):
        v = b['value']; bad = v is not None and (b['high'] is not None and v > b['high'] or b['low'] is not None and v < b['low'])
        lim = '' if not bad else f"**over {b['high']:g}**" if b['high'] is not None and v > b['high'] else f"**under {b['low']:g}**"
        L.append(f"| {b['name']}{', '+b['unit'] if b['unit'] else ''} | {fmt(a['value'], a['nd'])} | {fmt(v, b['nd'])} | {lim} |")
        if bad: W.append(f"{b['name']} is {fmt(v, b['nd'])} {b['unit']} ({'limit' if b['high'] is not None else 'needs'} {b['high'] if b['high'] is not None else b['low']:g}): {b['why']}.")
    g = lambda t, n: next((r['value'] for r in t if r['name'].startswith(n)), None); q = [g(t, n) for n in ('signal to noise', 'field') for t in (old, new)]
    if None not in q and q[1]/q[0] > 1.2*max(1, q[3]/q[2]): W.append(f'signal to noise rises {q[1]/q[0]:.1f} times for {q[3]/q[2]:.1f} times the field: the usual rule is one for one at the same size. A smaller, closer coil explains part of it; the uniform body in our radio model may flatter the rest.')
    return L, W+list(extra)
def plain(L):
    rows = [[c.strip().replace('*', '') for c in l.strip('|').split('|')] for l in L if not l.startswith('|---')]; w = [max(len(r[i]) for r in rows) for i in range(4)]
    return '\n'.join('  '.join(c.ljust(w[i]) if i in (0, 3) else c.rjust(w[i]) for i, c in enumerate(r)) for r in rows)
# ------------------------------------------------------------------ a new design
def radii(rp):
    """everything between the patient and the vacuum vessel keeps its thickness; only the radius moves. rp: patient opening radius. Reference: 0.300"""
    d = rp-.300; o = {k: round(v+d, 4) for k, v in dict(R_PATIENT=.300, R_RF=.310, R_RFSHIELD=.330, R_GX=.345, R_GY=.352, R_GZ=.359, R_SX=.418, R_SY=.425, R_SZ=.432, R_BORE_WARM=.450).items()}
    rs = (o['R_GZ']+o['R_SX'])/2; o['N_TRAY'] = 2*int(2*math.pi*rs/.1017/2+.01)      # trays as far apart as in the reference (102 mm)
    return o
def new_design(R, a):
    sys.path[:0] = [os.path.join(R, 'analysis', 'magnet'), os.path.join(R, 'analysis')]; import auto
    rp = a.bore/2; o = radii(rp); rb = o['R_BORE_WARM']; kw = {}
    if a.length: kw['zmax'] = a.length/2-.117
    if a.stray: kw['stray'] = tuple(float(x) for x in a.stray.split(','))
    S = auto.spec(a.field, a.dsv, rb, **kw); print(f'Designing a {a.field:g} T magnet: {200*rb:.0f} cm warm bore, {100*a.dsv:.0f} cm sphere, 5 gauss inside {S["stray"][0]} x {S["stray"][1]} m, coils within {2*S["zmax"]:.2f} m', flush=True)
    try: m = auto.design(S, procs=a.jobs)
    except ValueError as e: shutil.rmtree(R); raise SystemExit(f'STOP: {e}.\nGive it more room: a longer --length, a smaller --dsv, or a wider --stray. Nothing was kept.')
    w = m.pop('override_wire'); ref = auto.WIRES['reference, Cu:SC 7']; o.update({k: v for k, v in w.items() if v != ref[k]})
    D = dict(name=a.title, B0=a.field, DSV=a.dsv, I_OP=m['I_OP'], COILS=m['COILS'], CENTRE=m['CENTRE'], override=o, made_by=dict(command='python remix.py '+re.sub(r' ?--out[ =]\S+', '', ' '.join(sys.argv[1:])).strip(), wire=m['wire'], search_seconds=round(m['seconds'], 1), search_score=round(m['cost']), check=m['check']))
    f = os.path.join(R, 'design.json'); wr = lambda: json.dump(D, open(f, 'w'), indent=1)
    o['L_GRAD'] = 1.0; wr()                                     # the vessel is sized from the coils by cryo/stack.py; then the gradient coil fits the vessel
    r = subprocess.run([sys.executable, '-c', 'import sys; sys.path[:0]=["analysis/cryo","analysis"]; import stack as s, json; print("@"+json.dumps([float(s.RVO), float(2*s.H), s.WARN]))'], cwd=R, capture_output=True, text=True)
    l = [x for x in r.stdout.splitlines() if x[0:1] == '@']
    if not l: raise SystemExit('The vessel could not be drawn round these coils:\n'+(r.stdout+r.stderr)[-800:])
    o['R_VES_OUT'], o['L_VES'], _ = json.loads(l[0][1:]); o['R_VES_OUT'] = round(o['R_VES_OUT'], 5); o['L_VES'] = round(o['L_VES'], 5)
    o['L_GRAD'] = round(min(1.40*(1+.6*(o['R_GX']/.345-1)), o['L_VES']-.25), 3); 
    if a.dsv < .30: o['SHIM_PITCH'], o['SHIM_L'] = .050, .040          # a small sphere needs finer steel
    n = int((o['L_GRAD']-.20)/o.get('SHIM_PITCH', .075)+1e-6); o['N_POCKET'] = min(15, n-1+n%2)
    wr(); return D, m
def copy(dst):
    ig = lambda d, fs: [f for f in fs if any(fnmatch.fnmatch(f, p) for p in NOCOPY) or os.path.abspath(os.path.join(d, f)) == dst or (d.endswith('cad/export') and f != '.gitignore')]
    shutil.copytree(HERE, dst, ignore=ig, symlinks=True); nm = os.path.join(HERE, 'page', 'node_modules')
    if os.path.isdir(nm): os.symlink(os.path.realpath(nm), os.path.join(dst, 'page', 'node_modules'))
    else: print('No page/node_modules here: run "npm ci" in page/ first, or the last stage will fail.')
def clean(R):
    n = 0; had = sorted(data_files(R))
    for p in RESULTS:
        for f in glob.glob(os.path.join(R, p)): n += 1; shutil.rmtree(f) if os.path.isdir(f) and not os.path.islink(f) else os.remove(f)
    for f in data_files(R): n += 1; os.remove(os.path.join(R, f))
    for d in ('analysis/imaging/figs', 'cad/export', 'remix_log'): os.makedirs(os.path.join(R, d), exist_ok=True)
    json.dump(had, open(os.path.join(R, 'remix_log/deleted.json'), 'w')); return n
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--field', type=float, default=1.5, help='tesla'); p.add_argument('--head', action='store_true', help='head-only: opening 0.32 m, sphere 0.24 m unless given')
    p.add_argument('--bore', type=float, help='diameter of the opening the patient sees, m (0.60)'); p.add_argument('--dsv', type=float, help='diameter of the imaging sphere, m (0.45)'); p.add_argument('--length', type=float, help='longest vessel allowed, m'); p.add_argument('--stray', help='5 gauss ellipse, m: radius,half length')
    p.add_argument('--name', help='folder name and title'); p.add_argument('--out', help='parent folder (default: next to this one)'); p.add_argument('--quick', action='store_true', help='coarser, and skips slow steps that feed nothing else'); p.add_argument('--jobs', type=int, default=max(2, min(4, (os.cpu_count() or 4)//2)))
    p.add_argument('--here', action='store_true', help='no copy, no new magnet: rerun this folder from its design.json'); p.add_argument('--only', help='comma list of stages, keeps every other result'); p.add_argument('--magnet-only', action='store_true', help='stop after design.json'); p.add_argument('--force', action='store_true', help='replace an existing copy')
    a = p.parse_args(); t0 = time.time(); a.bore = a.bore or (.32 if a.head else .60); a.dsv = a.dsv or (.24 if a.head else .45); mt = 0
    if a.only and set(a.only.split(','))-{g[0] for g in graph()}: p.error('stages are: '+', '.join(g[0] for g in graph()))
    if a.here:
        R = HERE; D = json.load(open(R+'/design.json')); rj = os.path.join(R, 'remix_reference.json')
        if not os.path.exists(rj) and not a.only and os.path.isdir(R+'/.git') and not a.force: p.error('this is the original, not a copy: --here deletes and recomputes its results. Add --force if you mean it')
        old = json.load(open(rj)) if os.path.exists(rj) else metrics(R)
        if not a.only: print(clean(R), 'old result files deleted')
    else:
        kind = 'head-only' if a.head else 'whole-body' if a.bore >= .5 else f'{a.bore*100:.0f} cm bore'; a.name = a.name or f'remix_{a.field:g}T'+('_head' if a.head else '')+(f'_{a.bore*100:.0f}cm' if a.bore not in (.60, .32) else ''); a.title = f'{a.field:g} T {kind}'
        R = os.path.abspath(os.path.join(a.out or os.path.dirname(HERE), a.name))
        if os.path.exists(R):
            if not a.force: p.error(f'{R} exists. Choose another --name, or --force to replace it')
            if not os.path.exists(R+'/remix_reference.json'): p.error(f'{R} was not made by remix.py: not replacing it')
            shutil.rmtree(R)
        copy(R); old = metrics(HERE); json.dump(old, open(R+'/remix_reference.json', 'w'), indent=1); print(f'New copy in {R}; {clean(R)} old result files deleted from it', flush=True)
        t = time.time(); D, m = new_design(R, a); mt = time.time()-t; c = m['check']
        print(f"Magnet found in {mt:.0f} s: {c['ppm_pp']:.1f} ppm raw, peak field {max(c['peak_T'].values()):.2f} T, load line {100*max(c['loadline'].values()):.0f} %, {m['I_OP']:.0f} A, {c['wire_km']:.0f} km of wire ({m['wire']}); vessel {D['override']['L_VES']:.2f} m long, {2*D['override']['R_VES_OUT']:.2f} m across", flush=True)
        if m['cost'] > 300: print(f"WARNING the search missed its targets (score {m['cost']:.0f}, a good magnet scores under 200): longer --length, smaller --dsv or wider --stray", flush=True)
        if a.magnet_only: return
    only = a.only.split(',') if a.only else None; st, T, sec = run_graph(R, a.quick, a.jobs, only)
    sj = R+'/remix_summary.json'; prev = json.load(open(sj)) if only and os.path.exists(sj) else None; again = [k for k in only or [] if st.get(k) == 'ok']; bad = [k for k in only or [] if st.get(k) == 'fail']
    if prev:                                                      # a few stages rerun: the rest keep the state and time of the run before
        for k, v in prev['stages'].items():
            if st.get(k, 'old') == 'old': st[k], T[k] = v['state'], v['s']
    new = metrics(R); ex = [f'stage {k} failed when rerun: its numbers, if any, are from the run before' for k in bad] if only else []
    try: sys.path[:0] = [R+'/analysis/cryo', R+'/analysis']; ex += [l.strip().replace('WARNING ', '') for l in open(R+'/remix_log/cryo.txt') if l.startswith('WARNING')]
    except Exception: pass
    ex = list(dict.fromkeys(ex)); fails = [] if only and not prev else [f'stage {k} {"failed" if v == "fail" else "could not run"}: its numbers are missing' for k, v in st.items() if v in ('fail', 'blocked') and k not in bad]; skipped = [k for k, v in st.items() if v == 'skip']
    if D.get('made_by', {}).get('search_score', 0) > 300: ex.append(f"the magnet search missed its targets (score {D['made_by']['search_score']}, a good magnet scores under 200): give it a longer --length, a smaller --dsv or a wider --stray")
    L, W = table(old, new, ('reference', D['name']), fails+ex); wall = time.time()-t0
    print('\n'+plain(L)); print(f'\n{len(W)} warnings' if W else '\nNo warnings'); [print('  !', w) for w in W]
    gone = [] if a.only else sorted(set(json.load(open(R+'/remix_log/deleted.json')) if os.path.exists(R+'/remix_log/deleted.json') else [])-data_files(R))
    if gone: print(f'{len(gone)} result files of the reference have no counterpart here (list in remix_log/not_remade.txt): '+', '.join(gone[:6])+(' ...' if len(gone) > 6 else '')); open(R+'/remix_log/not_remade.txt', 'w').write('\n'.join(gone)+'\n')
    if skipped: print('Not run:', ', '.join(skipped))
    print(f'{wall/60:.1f} minutes ({mt:.0f} s of it the magnet search).  Page: {R}/page/index.html' + ('' if st.get('page') in ('ok', 'old') else '  (NOT BUILT)'))
    slow = ', '.join(f'{k} {v:.0f} s' for k, v in sorted(T.items(), key=lambda q: -q[1])[:6])
    qk = a.quick or bool(prev and prev['quick']); took = prev['wall_s'] if prev else wall; mt = prev['magnet_search_s'] if prev else mt; again = sorted(set(again) | set(prev.get('rerun', []) if prev else []))
    if not only or prev:
        json.dump(dict(name=D['name'], command=D.get('made_by', {}).get('command'), quick=qk, wall_s=round(took), magnet_search_s=round(mt), rerun=again, stages={k: dict(state=v, s=round(T.get(k, 0))) for k, v in st.items()}, metrics=new, warnings=W), open(R+'/remix_summary.json', 'w'), indent=1)
        open(R+'/REMIX.md', 'w').write(f"# {D['name']}\n\nMade by `{D.get('made_by', {}).get('command', 'python remix.py --here')}`{' (quick: coarser meshes and fewer random builds)' if qk else ''} in {took/60:.1f} minutes.{' Rerun later: '+', '.join(again)+'.' if again else ''} Teaching design, not a medical device.\n\n"
          "Every number below was computed for this machine by the scripts in this folder. **The other .md files still describe the reference 1.5 T scanner**, and so do `refs/`, `validation/` and `analysis/edge/`.\n\n"+'\n'.join(L)+'\n\n## Where it fails or is weak\n\n'+('\n'.join('- '+w for w in W) or 'No limit in the table is broken.')
          +(f"\n\nNot run: {', '.join(skipped)}." if skipped else '')+f'\n\nSlowest stages: {slow}.\n\nChange `design.json`, then `python remix.py --here`.\n')
    return any(v in ('fail', 'blocked') for v in st.values())
if __name__ == '__main__': sys.exit(bool(main()))
