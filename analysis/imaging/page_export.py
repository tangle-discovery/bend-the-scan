"""Writes page_phantom.json, page_sequence.json, page_ref.json (+ figs/page_ref.png): everything the browser needs to make the picture itself."""
from mri import *; import seq, base64
F, g, src, fit = gradients(); st, sens, pj = b0_states(); V, ax = head()
def maps(n, d):
    """label at the spin centre, majority over the cell. Coordinates (i-n/2)*d: spins sit on pixel centres"""
    p = (np.arange(n)-n/2)*d; k = int(round(d/.5e-3)); off = (np.arange(k)-(k-1)/2)*.5e-3; q = (p[:, None]+off).ravel()
    def idx(c, a): i = np.round((c-a[0])/.5e-3).astype(int); return np.where((i >= 0) & (i < a.size), i, -1)
    def cut(S, a, b):
        i, j = idx(q, a), idx(q, b); W = np.where((i[:, None] >= 0) & (j[None] >= 0), S[np.maximum(i, 0)][:, np.maximum(j, 0)], 0)
        B = W.reshape(n, k, n, k).transpose(0, 2, 1, 3).reshape(n, n, -1); return np.argmax([(B == t).sum(-1) for t in range(12)], 0).T       # [vertical, horizontal]
    A = cut(V[:, :, 181], ax[0], ax[1]); S = cut(V[181], ax[1], ax[2])
    X, Y = np.meshgrid(q, q); R = np.hypot(X, Y); fr = lambda c: np.abs((c+10e-3) % 20e-3-10e-3) < 1.5e-3
    W = np.where(R < .115, 13, 0); W[(fr(X) | fr(Y)) & (R < .112)] = 0
    # two holes near +x and one near +y, so a mirrored or swapped picture shows
    for a_, b_ in ((.07, .01), (.09, .01), (.01, .09)): W[np.hypot(X-a_, Y-b_) < 5e-3] = 0
    B = W.reshape(n, k, n, k).transpose(0, 2, 1, 3).reshape(n, n, -1); G = np.where((B == 13).mean(-1) > .5, 13, 0)
    return dict(axial=A, sagittal=S, grid=G)
def rle(m): m = m.ravel(); e = np.flatnonzero(np.diff(m))+1; b = np.r_[0, e]; n = np.diff(np.r_[b, m.size]); return np.c_[m[b], n].ravel().tolist()
sig = lambda c, k=4: [float(f'{x:.{k}g}') if abs(x) > 1e-11 else 0 for x in c]
tis = {i: dict(name=NAMES[i], PD=TAB[i, 0], T1_ms=round(TAB[i, 1]*1e3), T2_ms=round(TAB[i, 2]*1e3), T2star_ms=round(TAB[i, 3]*1e3), fat=int(TAB[i, 4])) for i in range(12)}
tis[13] = dict(name='doped water (grid phantom)', PD=1., T1_ms=300, T2_ms=100, T2star_ms=80, fat=0); T13 = np.vstack([TAB, TAB[:1], [1, .3, .1, .08, 0]])
planes = dict(axial=dict(u='x', v='y', w='z', w0=0., horizontal='x, +x to the right (patient left/right)', vertical='y, anterior up'), sagittal=dict(u='y', v='z', w='x', w0=0., horizontal='y, anterior to the right', vertical='z, head up'), grid=dict(u='x', v='y', w='z', w0=0., horizontal='x', vertical='y'))
sq = seq.PROT['page']; sgK, ninf = noise(sq, RF_ETA()); wi = NAMES.index('white matter'); tr, te = sq['TR']*1e-3, sq['TE']*1e-3
wm = TAB[wi, 0]*(1-2*np.exp(-(tr-te/2)/TAB[wi, 1])+np.exp(-tr/TAB[wi, 1]))*np.exp(-te/TAB[wi, 2]); sgI = sgK/np.sqrt(sq['N']*sq['Ny'])
nz = dict(sigma_k=float(f'{sgK:.4g}'), sigma_image=float(f'{sgI:.4g}'), white_matter_signal=round(float(wm), 4), sigma_image_over_white_matter=float(f'{sgI/wm:.4g}'), white_matter_snr=round(float(wm/sgI), 1),
  how='add independent Gaussian noise of sigma_k to re and to im of every k-space sample when the spins come from maps["128"]; use 4 x sigma_k with maps["256"] (four spins per voxel). sigma_image is per re/im channel after division by N^2.', cls=ninf['cls'], for_='page sequence, 2 x 2 x 5 mm voxel, 128 lines, 64 s')
from params import _D
out = dict(design=_D.get('name', ''), B0_T=B0, gamma_Hz_per_T=GAMMA, Gr_T_m=float(f"{sq['Gr']*1e-3:.6g}"), Gs_T_m=float(f"{sq['Gs']*1e-3:.6g}"), r0_m=R0, fat_shift_Hz=round(FATHZ, 2), fat_shift_T=float(f'{FATHZ/GAMMA:.6g}'), noise=nz,
  visitor_object=dict(tissue=13, note='anything the visitor draws or loads: treat as doped water, PD = its brightness 0..1, T1 300 ms, T2 100 ms'), field_rule='T1 scales as B0^p: white 0.382, grey 0.376 (Rooney 2007, doi 10.1002/mrm.21122); CSF fixed; others assumed, see mri.py. T2 fixed, reversible T2* rate and fat shift proportional to B0', what='tissue label maps for spins; row-major, first row is the BOTTOM of the picture (v = -max), run-length coded [label,count,label,count,...]', fov_m=.256,
  coordinate='u = (col-n/2)*d, v = (row-n/2)*d', planes=planes, tissues=tis, maps={str(n): dict(n=n, d_m=.256/n, **{k: rle(m) for k, m in maps(n, .256/n).items()}) for n in (128, 256)},
  gradient_fields=dict(source=src, order='A0_0,A1_0,A1_1,B1_1,A2_0,... as labels_basis in analysis/magnet/perturb_page.json, orders 0..9', r0_m=R0, units='metres: effective coordinate = Bz(coil)/sensitivity', **{k: sig(F[k].c[:100]) for k in 'xyz'}),
  source='BrainWeb digital brain phantom (Aubert-Broche, Evans, Collins 2006) as distributed in KomaMRI.jl (MIT licence, phantom_src/LICENSE.KomaMRI); tissue values KomaMRI/BrainWeb 1.5 T table moved to B0 by field_rule, skin T2 assumed 47 ms', not_medical='teaching design, not a medical device')
json.dump(out, open(os.path.join(H, 'page_phantom.json'), 'w'), separators=(',', ':'))
s = seq.PROT['page']; json.dump(dict(units='t ms from the centre of the 90 degree pulse; G mT/m; RF windows', page=dict(seq.rd(s), check=seq.check(s)), T1w=seq.rd(seq.PROT['T1w']), T2w=seq.rd(seq.PROT['T2w']), GRE=seq.rd(seq.PROT['GRE']),
  rf_shape='Hann-windowed sinc: sinc(tbw*s)*(0.5+0.5*cos(2 pi s)), s=(t-t0)/T in [-0.5,0.5]', phase_encode='line l: gy(t) = gy_max(t) * (Ny/2-l)/(Ny/2) (SE)'), open(os.path.join(H, 'page_sequence.json'), 'w'), separators=(',', ':'))
# ---- reference: 128 x 128 spins, 128 x 128 k-space, direct sum, float64
def page_kspace(plane, dB, n=128, N=128, TR=.5, TE=.015, Gr=s['Gr']*1e-3, fov=.256, dwell=30e-6, lab=None):
    p = planes[plane]; d = .256/n; q = (np.arange(n)-n/2)*d; U, Q = np.meshgrid(q, q); c = {p['u']: U, p['v']: Q, p['w']: 0*U+p['w0']}; r = (c['x'], c['y'], c['z'])
    L = maps(n, d)[plane] if lab is None else lab; m = T13[L, 0]*(1-2*np.exp(-(TR-TE/2)/T13[L, 1])+np.exp(-TR/T13[L, 1]))*np.exp(-TE/T13[L, 2])
    u = F[p['u']](*r)+(dB(*r)+T13[L, 4]*FATHZ/GAMMA)/Gr; v = F[p['v']](*r); k = m.ravel() > 0; kx = pix(N, 1/fov); t = TE+pix(N, dwell); z = np.zeros(k.sum())
    return dft_sum(m.ravel()[k], z, u.ravel()[k], v.ravel()[k], 1/T13[L, 2].ravel()[k], kx, kx, t, TE)
if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    b64 = lambda a: base64.b64encode(np.asarray(a, '<f4').tobytes()).decode()
    dB = st['asbuilt'].drop([0, 1]); f, a = plt.subplots(2, 3, figsize=(9, 6)); R = {}
    for j, pl in enumerate(('axial', 'sagittal', 'grid')):
        for i, D in enumerate((ZERO, dB)):
            K = page_kspace(pl, D); I = np.abs(ifft2c(K)); a[i, j].imshow(I, origin='lower', cmap='gray', vmax=np.percentile(I, 99.7)); a[i, j].axis('off'); a[i, j].set_title(pl+(' coils perfect' if i == 0 else ' as built, orders 2+'), fontsize=8)
            if i and pl != 'sagittal': R[pl] = K
    plt.tight_layout(); plt.savefig(os.path.join(H, 'figs/page_ref.png'), dpi=80)
    json.dump(dict(what='reference k-space S[ky row l][kx col i], float32 little-endian base64, interleaved nothing: re then im arrays, 128x128 row-major. 128x128 spins, maps["128"], page sequence', B0_coef_T=sig(dB.c, 6), B0_order='labels_states, orders 0..14', B0_T=B0, fat_shift_T=float(f'{FATHZ/GAMMA:.6g}'), r0_m=R0, Gr_T_m=s['Gr']*1e-3, TR_ms=500, TE_ms=15, dwell_us=30,
      kspace={k: dict(re=b64(v.real), im=b64(v.imag)) for k, v in R.items()}, image_abs_spot={k: [[r_, c_, float(np.abs(ifft2c(v))[r_, c_])] for r_, c_ in ((64, 64), (40, 70), (90, 50), (64, 30))] for k, v in R.items()}, pass_rule='relative rms k-space difference below 1e-3 (float32) with gradient_fields coefficients of page_phantom.json (4 digits)'), open(os.path.join(H, 'page_ref.json'), 'w'), separators=(',', ':'))
    for q in ('page_phantom', 'page_sequence', 'page_ref'): print(q, os.path.getsize(os.path.join(H, q+'.json'))//1024, 'kB')
