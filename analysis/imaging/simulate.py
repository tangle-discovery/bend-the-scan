"""The experiment. python simulate.py rods | head | grid | gre | bend   (each a minute or so). Results: _*.json, figures in figs/."""
from scan import *; import time, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
GF, gs, gsrc, gfit = gradients(); SAV = lambda n, o: json.dump(o, open(os.path.join(H, n), 'w'), indent=1, default=lambda x: round(float(x), 5) if np.isscalar(x) else x.tolist())
def field_states():
    """tesla, solid harmonics: designed / as built / shimmed; per-coil sensitivity. Same file as the page; compared with the 2 cm maps in tolerances/asbuilt.npz."""
    st, sens, pj = b0_states(); f = os.path.join(H, '../../tolerances/asbuilt.npz'); src = dict(file='analysis/magnet/perturb_page.json', status=str(pj.get('status', ''))[:300], ppm_pp_45cm=pj.get('ppm_pp_45cm'))
    if os.path.exists(f):
        z = np.load(f); ax = z['ax']; X = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3); k = np.linalg.norm(X, axis=1) < .15*R0/.225
        src['max_difference_from_asbuilt_npz_within_15cm_ppm'] = {a: float(np.abs(st[a](*X[k].T)-z['median_'+b].reshape(-1)[k]).max()/B0*1e6) for a, b in (('asbuilt', 'before'), ('shimmed', 'after'))}
    return st, sens, src
ST, SENS, BSRC = field_states(); mv = lambda **k: sum((SENS[n.replace('p', '+').replace('m', '-')][a]*v for n, (a, v) in k.items()), ST['nominal'])
def cases():
    """centre frequency is always locked (order 0 removed). 'lin' = the three gradient offsets also set (orders 0 and 1 removed)."""
    c = {'perfect': (LIN, ZERO), 'as designed': (GF, ST['nominal'].drop([0])), 'as built, unshimmed': (GF, ST['asbuilt'].drop([0])), 'as built, linear shim': (GF, ST['asbuilt'].drop([0, 1])), 'iron shimmed': (GF, ST['shimmed'].drop([0])), 'iron + linear shim': (GF, ST['shimmed'].drop([0, 1]))}
    for lab, k in (('M2 0.1 mm along bore', dict(M2p=('dz', .1))), ('M2 1 mm along bore', dict(M2p=('dz', 1.))), ('M2 1 mm sideways', dict(M2p=('dx', 1.))), ('M3 1 mm along bore', dict(M3p=('dz', 1.)))):
        if any(n.replace('p', '+') not in SENS for n in k): continue          # a remix may have other coils
        c[lab] = (GF, mv(**k).drop([0])); c[lab+', linear shim'] = (GF, mv(**k).drop([0, 1]))
    return {k: Machine(*v, name=k) for k, v in c.items()}

# ---- tissue susceptibility -> field, Fourier dipole kernel
CHI = dict(air=.36e-6, tissue=-9.05e-6, bone=-8.86e-6)        # SI volume; Schenck 1996 values, quoted from memory: assumed
def susceptibility():
    V, ax = head(); L = V[::2, ::2, ::2]; L = np.concatenate([np.repeat(L[:, :, :1], 90, 2), L], 2); n = L.shape; N = (320, 360, 480)      # 1 mm; body continued 90 mm below the cut
    solid = L > 0; c = np.zeros(N, np.float32); c[:n[0], :n[1], :n[2]] = np.where(solid, np.where(L == NAMES.index('skull'), CHI['bone'], CHI['tissue'])-CHI['air'], 0)
    from scipy import fft; k = [fft.fftfreq(N[0])[:, None, None], fft.fftfreq(N[1])[None, :, None], fft.rfftfreq(N[2])[None, None]]; k2 = k[0]**2+k[1]**2+k[2]**2; k2[0, 0, 0] = 1; D = (1/3-k[2]**2/k2).astype(np.float32); D[0, 0, 0] = 0
    b = fft.irfftn(fft.rfftn(c, workers=2)*D, N, workers=2)[:n[0], :n[1], 90:n[2]]*B0; brain = np.isin(V[::2, ::2, ::2], [1, 2, 3]); b -= np.median(b[brain]); o = [ax[i][0] for i in range(3)]
    P = np.percentile(b[brain], (1, 50, 99))/B0*1e6
    def f(x, y, z): return ndi.map_coordinates(b, [(q-a)/1e-3 for q, a in zip((x, y, z), o)], order=1, mode='nearest')
    return f, dict(brain_ppm_p1_p50_p99=P, max_ppm=float(b[brain].max()/B0*1e6), min_ppm=float(b[brain].min()/B0*1e6))
# ---- radio field and noise
def b1map():
    f = os.path.join(H, '../rf/b1.npz')
    if not os.path.exists(f): return (lambda x, y, z: np.ones(np.shape(x))), None
    z = np.load(f); a = z['ax']; i = a.size//2; m = np.abs(z['B1p_xz_loaded'][i:]); m = m/m[0, i]*1.; r = a[i:]; ok = np.isfinite(m).all(1); m = m[ok]/np.abs(np.nanmean(m[ok][:, i])) ; from scipy.interpolate import RegularGridInterpolator as G
    g = G((r[ok], a), m, bounds_error=False, fill_value=None); return (lambda x, y, w: np.clip(g(np.stack([np.minimum(np.hypot(x, y), r[ok][-1]), w], -1)), .3, 1.7)), float(z['uT_per_sqrtW_loaded'])
def noisy(K, s, seed=0): r = np.random.default_rng(seed); return K+s*(r.normal(size=K.shape)+1j*r.normal(size=K.shape))
VOX = 1e-3*1e-3*5e-3; DV = .5e-3*.5e-3*1e-3/VOX

def rods():
    out = {}; t0 = time.time(); fields = {}
    for pn, plane in (('T1w', 'axial'), ('T1w', 'sagittal'), ('T1w_fast', 'axial')):
        p = seq.PROT[pn]
        for k, M in cases().items():
            if pn == 'T1w_fast' and 'M2 1 mm along' not in k and 'as built' not in k: continue
            r, T = phantom_spins(p, plane, M, 'rods'); K = acquire(p, plane, r, T, M, dv=DV); a, f, q = measure(p, plane, M, K); fields[pn, plane, k] = K
            U, V, w, dB = predict(p, plane, M, RODS[:, 0], RODS[:, 1]); d = np.linalg.norm(f-a, axis=1)*1e3; e = np.linalg.norm(f-q, axis=1)*1e3; pd = np.linalg.norm(np.c_[U, V]-RODS, axis=1)*1e3
            o = dict(landmarks_found=len(a), of=len(RODS), measured_mm=dict(mean=d.mean(), max=d.max()) if len(d) else None, predicted_dB_over_G_mm_all=dict(mean=pd.mean(), max=pd.max()), measured_minus_predicted_mm=dict(rms=np.sqrt((e**2).mean()), max=e.max()) if len(d) else None, slice_shift_mm_max=np.abs(w).max()*1e3)
            out[f'{pn} {plane}: {k}'] = o; print(f'{time.time()-t0:5.0f}s {pn} {plane:9s}{k:36s} n {len(a):3d}/{len(RODS)}', 'measured max %.2f mean %.2f | pred-all max %.2f | diff rms %.3f max %.3f | slice %.1f'%(d.max(), d.mean(), pd.max(), np.sqrt((e**2).mean()), e.max(), o['slice_shift_mm_max']) if len(d) else 'none', flush=True)
    SAV('_rods.json', dict(gradients=gsrc, main_field=BSRC, rods='5 mm water rods, 20 mm lattice, radius 115 mm', cases=out))
def gridfig():
    p = seq.PROT['T1w']; C = cases(); show = ['perfect', 'as designed', 'as built, unshimmed', 'as built, linear shim', 'iron shimmed', 'M2 0.1 mm along bore', 'M2 1 mm along bore', 'M2 1 mm along bore, linear shim', 'M2 1 mm sideways', 'M3 1 mm along bore, linear shim']
    for plane in sys.argv[2:] or ('axial', 'sagittal'):
        f, a = plt.subplots(2, 5, figsize=(13, 5.7), facecolor='k'); a = a.ravel()
        for x, k in zip(a, show): r, T = phantom_spins(p, plane, C[k], 'grid'); I = picture(acquire(p, plane, r, T, C[k], dv=DV)); x.imshow(I, origin='lower', cmap='gray', vmin=0, vmax=.9*.8); x.set_title(k, fontsize=8, color='w'); x.axis('off')
        plt.tight_layout(); plt.savefig(os.path.join(H, f'figs/grid_{plane}.png'), dpi=75, facecolor='k'); plt.close()
def heads():
    C = cases(); sus, si = susceptibility(); b1, _ = b1map(); eta = RF_ETA(); res = dict(susceptibility=si, rf_eta=eta); show = ['perfect', 'as designed', 'as built, unshimmed', 'as built, linear shim', 'iron + linear shim', 'M3 1 mm along bore, linear shim']
    for pn, plane, w0 in [q for q in (('T1w', 'axial', 0.), ('T1w', 'sagittal', 0.), ('T2w', 'axial', 0.)) if len(sys.argv) < 3 or q[0]+q[1] == sys.argv[2]]:
        p = seq.PROT[pn]; sg, ni = noise(p, eta); res['noise_'+pn] = ni; f, a = plt.subplots(3, len(show), figsize=(2.6*len(show), 8), facecolor='k'); I0 = None
        for j, k in enumerate(show):
            t = time.time(); M = C[k]; real = k != 'perfect'; M2 = Machine(M.F, M.dB, sus if real else None, b1 if real else None, b1 if real else None, k); r, T = head_spins(p, plane, M, w0); K = acquire(p, plane, r, T, M2, w0, dv=DV); I = picture(K); In = picture(noisy(K, sg)); J = correct(I, p, plane, M, w0)
            I0 = I if I0 is None else I0; vm = np.percentile(I0[I0 > .05], 97) if j == 0 else vm; m = I0 > .1
            for x, q in zip(a[:, j], (I, J, In)): x.imshow(q, origin='lower', cmap='gray', vmin=0, vmax=vm); x.axis('off')
            a[0, j].set_title(k, fontsize=8, color='w'); res[f'{pn} {plane}: {k}'] = dict(spins=len(T), nrmse_vs_perfect=np.linalg.norm((I-I0)[m])/np.linalg.norm(I0[m]), nrmse_corrected=np.linalg.norm((J-I0)[m])/np.linalg.norm(I0[m])); print(pn, plane, k, res[f'{pn} {plane}: {k}'], round(time.time()-t, 1), flush=True)
        for x, s in zip(a[:, 0], ('as reconstructed', 'corrected with computed fields', 'body coil noise, 1 average')): x.text(3, 4, s, color='w', fontsize=7)
        plt.tight_layout(pad=.3); plt.savefig(os.path.join(H, f'figs/head_{pn}_{plane}.png'), dpi=75, facecolor='k'); plt.close()
    SAV('_head%s.json'%('_'+sys.argv[2] if len(sys.argv) > 2 else ''), res)
def bend():
    """Where the excited slice really sits: brute Bloch column of spins along the slice axis against dz = -dB0/Gs."""
    C = cases(); o = {}; w = np.arange(-.09, .09, 1e-4); g = np.arange(-.09, .091, .045); A, Bb = [q.ravel() for q in np.meshgrid(g, g)]
    for lab, Gs in (('page 2 kHz pulse, 9.395 mT/m', 2/(GAMMA*1e-6)/5e-3*1e-0), ('offline protocol 7.34 mT/m', seq.PROT['T1w']['Gs'])):
        p = dict(seq.PROT['T1w'], Gs=Gs)
        for plane in ('axial', 'sagittal'):
            for k in ('M3 1 mm along bore', 'M3 1 mm along bore, linear shim', 'as built, linear shim', 'iron + linear shim'):
                M = C[k]; q, h, s = PLANES[plane]; got = []
                for a, b_ in zip(A, Bb):
                    r = dict(zip((q, h, s), (0*w+a, 0*w+b_, w))); r = [r[c] for c in 'xyz']; T = np.tile(WATER, (w.size, 1)); f, u, v, dB = encode(p, plane, r, T, M); m = np.abs(magnetisation(p, f, T, np.ones(w.size))); got.append((m*w).sum()/m.sum() if m.max() > .1 else np.nan)
                got = np.array(got); mk = lambda ww: [dict(zip((q, h, s), (A, Bb, ww)))[c] for c in 'xyz']; d1 = -M.dB(*mk(0*A))/(Gs*1e-3); d2 = d1
                for _ in range(8): d2 = -M.dB(*mk(d2))/(Gs*1e-3)
                full = predict(p, plane, M, A, Bb)[2]; ok = np.isfinite(got) & (np.abs(full) < .08); e = lambda d: float(np.abs(d-got)[ok].max()*1e3)
                o[f'{lab}; {plane}; {k}'] = dict(points=int(ok.sum()), slice_moves_mm_max=float(np.abs(got[ok]).max()*1e3), error_mm_one_step=e(d1), error_mm_eight_steps=e(d2), error_mm_with_curved_gradient=e(full)); print(lab, plane, k, {a: round(b, 3) for a, b in o[f'{lab}; {plane}; {k}'].items()}, flush=True)
    SAV('slice_check.json', dict(formula='dw = -dB0(u,v,w0+dw)/Gs, iterate from dw=0; w along the slice axis', columns='25 columns of spins 0.1 mm apart, |u|,|v| <= 90 mm; measured = signal-weighted mean height from the Bloch tables', cases=o))
def gre():
    C = cases(); sus, si = susceptibility(); p = seq.PROT['GRE']; f, a = plt.subplots(1, 4, figsize=(11, 3.4), facecolor='k'); o = {}
    for x, (k, s, w0) in zip(a, (('perfect', None, 0.), ('iron + linear shim', sus, 0.), ('perfect', None, -.035), ('iron + linear shim', sus, -.035))):
        M = C[k]; M2 = Machine(M.F, M.dB, s); r, T = head_spins(p, 'axial', M, w0); I = picture(acquire(p, 'axial', r, T, M2, w0, dv=DV)); x.imshow(I, origin='lower', cmap='gray', vmin=0, vmax=np.percentile(I, 99.7)*1.1); x.axis('off'); x.set_title(f'GRE TE 20, z {w0*1e3:.0f} mm\n{k}'+('\n+ air/tissue' if s else ''), color='w', fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(H, 'figs/head_GRE.png'), dpi=80, facecolor='k')
if __name__ == '__main__': dict(rods=rods, grid=gridfig, head=heads, gre=gre, bend=bend)[sys.argv[1]]()
