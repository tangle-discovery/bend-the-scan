"""One step past the experiment: what should a builder change first? See the second addendum in METHOD.md. Writes 'builder' into shim_limit.json."""
from rounds import *
NEW = {'15 mm deep': dict(tmax=15.), '20 mm deep, slopes to the gradients': dict(tmax=20., slopes=True), '20 mm deep, double pockets': dict(tmax=20., np=30, pitch=SHIM_PITCH/2, wz=SHIM_L/2)}; ALL.update(NEW)
AT = {'15 mm deep': (.71, 1., 1.19, 1.41, 1.68), '20 mm deep, slopes to the gradients': (1.41, 1.68, 2., 2.38, 2.83), '20 mm deep, double pockets': (1.19, 1.41, 1.68, 2., 2.38)}
RUN = [('15 mm deep', AT['15 mm deep']), ('20 mm deep, slopes to the gradients', (2., 2.38, 1.68, 2.83, 1.41)), ('20 mm deep, double pockets', (1.68, 2., 1.41, 2.38, 1.19))]          # the deciding ones first
def stats():
    """from finished runs only; a coil error counts when all 32 magnets have it. Ratios: to the trays as drawn, two corrections each, same redraw of magnets."""
    e = list(ERR)[0]; T = {}; I = np.random.default_rng(6).integers(0, NMAG, (4000, NMAG)); O = {}
    for f in os.listdir(WORK):
        if f.startswith('rounds_') and f.endswith('.json'): r = json.load(open(f'{WORK}/{f}')); T[r['setting'], r['errors'], r['sigma'], r['magnet']] = r
    X = lambda s, xs: np.minimum.accumulate(np.array([[T[s, e, x, m]['ppm_by_round'] for x in xs] for m in range(NMAG)]), 2); xb = SIG['base']; b0 = np.array([s50(xb, (X('base', xb)[i][:, :, 2] < 10).astype(float)) for i in I]); v0 = s50(xb, (X('base', xb)[:, :, 2] < 10).astype(float))
    for s in AT:
        xs = [x for x in AT[s] if all((s, e, x, m) in T for m in range(NMAG))]
        if len(xs) < 2: O[s] = dict(not_run='cut for time', coil_errors_finished_mm=xs); print(s, O[s]); continue
        best = X(s, xs); G = [[T[s, e, x, m] for m in range(NMAG)] for x in xs]; O[s] = dict(sigma_mm=xs, by_corrections=[], share_perfect_plan=[fl(np.mean([r['plan'] < 10 for r in g])) for g in G], median_kg=[fl(np.median([r['kg'] for r in g])) for g in G], solver_failed=sum('solver failed' in r['solver'] for g in G for r in g))
        for k in range(1, 6): F = (best[:, :, k] < 10).astype(float); b = np.array([s50(xs, F[i]) for i in I]); O[s]['by_corrections'].append(dict(corrections=k, s50_mm=fl(s50(xs, F)) or None, low95=fl(np.quantile(b, .025, method='lower')) or None, high95=fl(np.quantile(b, .975, method='higher')), share=[fl(y) for y in F.mean(0)], **(dict(ratio_to_base=[fl(s50(xs, F)/v0), fl(np.quantile(b/b0, .025, method='lower')), fl(np.quantile(b/b0, .975, method='higher'))]) if k == 2 and s50(xs, F) > 0 else {})))
        print(s, xs, 'perfect', O[s]['share_perfect_plan'], 'kg', O[s]['median_kg']); [print('   ', *y.values()) for y in O[s]['by_corrections']]
    save(builder=O)
if __name__ == '__main__':
    if '--report' not in sys.argv:
        with Pool(int(os.environ.get('EDGE_PROCS', 3))) as p: p.map(one, [(s, list(ERR)[0], m, x) for s, xs in RUN for x in xs for m in range(NMAG)], chunksize=8)
    stats()
