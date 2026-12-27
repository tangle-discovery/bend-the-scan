"""Checks of the Bloch code and the picture forming against exact answers. Writes verify.json."""
from scan import *; import time; from scipy.integrate import solve_ivp
R = {}; t00 = time.time()
def rec(k, what, got, exact, tol, unit=''): e = float(np.max(np.abs(np.asarray(got)-np.asarray(exact)))); R[k] = dict(what=what, max_error=float(f'{e:.3g}'), tol=tol, unit=unit, ok=bool(e < tol)); print(k, R[k])
def one(n=1, m=(0, 0, 1.)): return np.tile(np.array(m, float), (n, 1))
free = lambda M, t, f, T1, T2, n=100: bloch(M, np.zeros(n), np.zeros(n), np.full(n, t/n), np.atleast_2d(f), np.full(len(M), 1/T1), np.full(len(M), 1/T2), np.ones(len(M)))
# 1 FID
t = np.linspace(.005, .2, 20); M = [one(1, (1, 0, 0)) for _ in t]; [free(m, q, [[37.]], .5, .07) for m, q in zip(M, t)]
rec('fid', 'free decay 37 Hz off resonance, T2 70 ms, against exp(-t/T2 - 2 pi i f t)', [m[0, 0]+1j*m[0, 1] for m in M], np.exp(-t/.07-2j*np.pi*37*t), 1e-9)
# 2 inversion recovery, with a hard 180
def hard(M, a, ph=0., sc=None): T = 1e-6; b = a/(TP*GAMMA*T); z = np.zeros(len(M)); bloch(M, np.array([b*np.cos(ph)]), np.array([b*np.sin(ph)]), np.array([T]), z[None], z, z, z+1 if sc is None else sc)
M = [one() for _ in t]; TI = t*10; [(hard(m, np.pi), free(m, q, [[0.]], .833, .083)) for m, q in zip(M, TI)]
rec('inversion_recovery', 'Mz after a 180, T1 833 ms, against 1-2exp(-TI/T1)', [m[0, 2] for m in M], 1-2*np.exp(-TI/.833), 1e-6)
# 3 spin echo of 4001 spins spread over +-500 Hz
n = 4001; f = np.linspace(-500, 500, n)[None]; M = one(n); hard(M, np.pi/2); free(M, .04, f, 1e9, .08); mid = abs(np.mean(M[:, 0]+1j*M[:, 1])); hard(M, np.pi, np.pi/2); free(M, .04, f, 1e9, .08)
rec('spin_echo', f'echo of 4001 spins over +-500 Hz at TE 80 ms, T2 80 ms, against exp(-1); just before the 180 the sum was {mid:.1e}', abs(np.mean(M[:, 0]+1j*M[:, 1])), np.exp(-1), 1e-5)
# 4 slice profile: 5 degree pulse vs Fourier transform; 90 degree pulse vs an independent ODE solver
b, dt = sinc_pulse(np.radians(5)); tt = (np.arange(b.size)+.5-b.size/2)*dt; F = RFTable.F; A = RFTable(np.radians(5)); j = A.S.searchsorted(1.-1e-9); ft = TP*GAMMA*dt*np.array([(b*np.cos(TP*q*tt)).sum() for q in F])
rec('slice_profile_small_tip', '5 degree sinc: |Mxy|/sin(5 deg) against the Fourier transform of the pulse', np.abs(A.cxy[:, j])/np.sin(np.radians(5)), np.abs(ft)/np.sin(np.radians(5)), 4e-3)
A = RFTable(np.pi/2); C = RFTable(np.pi, tbw=seq.TBW180, phase=np.pi/2); b, dt = sinc_pulse(np.pi/2); g = TP*GAMMA; T = 2.56e-3; wf = lambda q: np.pi/2/(g*b_int)*np.sinc(4*(q/T-.5))*(.5+.5*np.cos(TP*(q/T-.5)))
from scipy.integrate import quad; b_int = quad(lambda q: np.sinc(4*(q/T-.5))*(.5+.5*np.cos(TP*(q/T-.5))), 0, T)[0]; got, ex = [], []
for f0 in (0., 400., 700., 850., 1200., 2000.):
    w = TP*f0; s = solve_ivp(lambda q, m: [w*m[1], g*wf(q)*m[2]-w*m[0], -g*wf(q)*m[1]], (0, T), [0, 0, 1.], rtol=1e-10, atol=1e-12, max_step=2e-5).y[:, -1]; i = F.searchsorted(f0-1e-6); un = np.exp(1j*TP*f0*T/2); ex.append((s[0]+1j*s[1])*un); got.append(A.cxy[i, j])
rec('slice_profile_90_vs_ODE', '90 degree sinc at six offsets: this code (256 rotations) against scipy RK45 on dM/dt = gamma M x B', got, ex, 2e-3)
P = np.abs(A.cxy[:, j]); w90 = np.ptp(F[P > .5*P.max()]); Q = P*np.abs(C.cr[:, j]); wse = np.ptp(F[Q > .5*Q.max()]); bw = 4/T; R['slice_width'] = dict(what='FWHM of the simulated slice, nominal 5 mm', excitation_mm=round(float(5*w90/bw), 2), spin_echo_mm=round(float(5*wse/bw), 2), ok=True); print(R['slice_width'])
# 5 Ernst angle by brute force
al = np.radians(np.arange(2, 90, .1)); M = one(al.size); TR = .05; T1 = .5
for _ in range(120): hard(M, 1., 0, al); S = np.hypot(M[:, 0], M[:, 1]); M[:, :2] = 0; free(M, TR, [[0.]*al.size], T1, .05, 1)
E1 = np.exp(-TR/T1); i = S.argmax(); c = np.polyfit(al[i-8:i+9], S[i-8:i+9], 2); rec('ernst_angle', 'best flip angle after 120 repetitions, TR 50 ms T1 500 ms, against acos(exp(-TR/T1)) = %.2f deg'%np.degrees(np.arccos(E1)), np.degrees(-c[1]/2/c[0]), np.degrees(np.arccos(E1)), .1, 'deg')
rec('spoiled_gre_signal', 'same run, signal against sin a (1-E1)/(1-cos a E1)', S, np.sin(al)*(1-E1)/(1-np.cos(al)*E1), 1e-4)
# 6 point spread
N = 256; K = nufft(np.ones(1, complex), np.array([.0123]), np.array([-.0071]), 1/.256, 1/.256, N, N); Z = np.zeros((N, N*128), complex); Z[:, N*127//2:N*127//2+N] = K; l = np.abs(ifft2c(Z)[int(N//2-7)]); x = pix(N*128, .001/128)
i = l.argmax(); hm = l.max()/2; a_ = np.interp(hm, l[i-160:i+1], x[i-160:i+1]); b_ = np.interp(-hm, -l[i:i+161], x[i:i+161]); h = [a_, b_]; rec('point_spread_width', 'FWHM of one spin, 1 mm pixel, against 1.2067 pixel of |sinc|', np.ptp(h)*1e3, 1.2067, .01, 'mm'); rec('point_position', 'where it lands', x[l.argmax()]*1e3, 12.3, .02, 'mm')
# 7 Shepp-Logan: analytic k-space of ellipses vs summed spins, direct and NUFFT
from scipy.special import j1
SL = [(1, .69, .92, 0, 0, 0), (-.8, .6624, .874, 0, -.0184, 0), (-.2, .11, .31, .22, 0, -18), (-.2, .16, .41, -.22, 0, 18), (.1, .21, .25, 0, .35, 0), (.1, .046, .046, 0, .1, 0), (.1, .046, .046, 0, -.1, 0), (.1, .046, .023, -.08, -.605, 0), (.1, .023, .023, 0, -.606, 0), (.1, .023, .046, .06, -.605, 0)]; sc = .12
kx, ky = np.meshgrid(pix(128, 1/.256), pix(128, 1/.256)); rel = lambda a, b: np.linalg.norm(a-b)/np.linalg.norm(b); cv = {}
def spins(d):
    n_ = int(.256/d); q = (np.arange(n_)-(n_-1)/2)*d; X, Y = np.meshgrid(q, q); return X, Y, np.zeros_like(X)
for d in (1e-3, .5e-3, .25e-3, .125e-3):
  An = 0; X, Y, I = spins(d)
  for a0, a, bb, x0, y0, ph in SL:
    a, bb, x0, y0, ph = a*sc, bb*sc, x0*sc, y0*sc, np.radians(ph); c, s = np.cos(ph), np.sin(ph); k = np.hypot(a*(kx*c+ky*s), bb*(-kx*s+ky*c)); An = An+a0*np.exp(-2j*np.pi*(kx*x0+ky*y0))*np.where(k < 1e-9, np.pi*a*bb, a*bb*j1(TP*k)/np.maximum(k, 1e-12)); I[((X-x0)*c+(Y-y0)*s)**2/a**2+(-(X-x0)*s+(Y-y0)*c)**2/bb**2 <= 1] += a0
  k = np.abs(I.ravel()) > 1e-9; m = I.ravel()[k]*d*d; u, v = X.ravel()[k], Y.ravel()[k]; Kn = nufft(m+0j, u, v, 1/.256, 1/.256, 128, 128); cv[f'{d*1e3:g} mm'] = float(f'{rel(Kn, An):.3g}')
sub = slice(None, None, 64); mm = m[sub]; Kd = dft_sum(mm, 0*mm, u[sub], v[sub], 0*mm, pix(128, 1/.256), pix(128, 1/.256), pix(128, 1e-5), 0.); Ks = nufft(mm+0j, u[sub], v[sub], 1/.256, 1/.256, 128, 128)
rec('shepp_logan_kspace', 'ten ellipses: summed 0.125 mm spins against the closed-form Bessel k-space, relative rms (edge staircase; falls with spin size)', rel(Kn, An), 0, 5e-3); R['shepp_logan_kspace']['by_spin_size'] = cv; print(cv); rec('nufft_vs_direct', 'fast sum against the plain signal equation, relative rms', rel(Ks, Kd), 0, 1e-5)
# 8 whole spin echo sequence by brute force: every waveform sample, every line, two repetitions, real fields
st, sens, _ = b0_states(); GF, *_ = gradients(); dB = st['asbuilt'].drop([0, 1]); p = seq.spin_echo(500, 15, N=16, Ny=16, dwell=.24, fov=.256); rng = np.random.default_rng(4); n0 = 24
c0 = rng.uniform(-.09, .09, (n0, 2)); nz = 900; w = np.linspace(-.014, .014, nz); r = [np.repeat(c0[:, 0], nz), np.repeat(c0[:, 1], nz), np.tile(w, n0)]; T = np.repeat(TAB[rng.choice([1, 2, 3, 4], n0)], nz, 0); Mc = Machine(GF, dB)
f, uu, vv, db = encode(p, 'axial', r, T, Mc); K1 = acquire(p, 'axial', r, T, Mc, fcut=8000)
ev = [-1.5]+[r_['t']+s*r_['T']/2 for r_ in p['rf'] for s in (-1, 1)]; ts = np.unique(np.round(np.concatenate([np.array(p[q])[:, 0] for q in ('gx', 'gy_max', 'gz')]+[ev, [p['adc'][0]]]+[np.linspace(r_['t']-1.28, r_['t']+1.28, 257) for r_ in p['rf']]), 6)); tm = (ts[1:]+ts[:-1])/2; h = np.diff(ts)*1e-3
b1 = np.zeros(tm.size, complex)
for r_ in p['rf']: q = (tm-r_['t'])/r_['T']; w_, d_ = sinc_pulse(np.radians(r_['flip']), tbw=r_['tbw']); amp = np.radians(r_['flip'])/(g*(np.sinc(r_['tbw']*((np.arange(256)+.5)/256-.5))*(.5+.5*np.cos(TP*((np.arange(256)+.5)/256-.5)))).sum()*d_); b1 += np.where(np.abs(q) < .5, amp*np.sinc(r_['tbw']*q)*(.5+.5*np.cos(TP*q)), 0)*np.exp(1j*np.radians(r_['phase']))
Gx, Gy, Gz = [seq.G_at(p[q], tm)*1e-3 for q in ('gx', 'gy_max', 'gz')]; pre = tm < p['adc'][0]; ta = p['TE']+pix(16, p['dwell']); X, Y, Zf = GF['x'](*r), GF['y'](*r), GF['z'](*r); K2 = np.zeros((16, 16), complex); one_ = np.ones(len(T)); R1, R2 = 1/T[:, 1], 1/T[:, 2]; M = one(len(T)); hs = 0
def prop(M, sel, sg): fr = GAMMA*(Gx[sel, None]*X+sg*Gy[sel, None]*Y+Gz[sel, None]*Zf+db); bloch(M, b1[sel].real, b1[sel].imag, h[sel], fr, R1, R2, one_)
a, b = table(90, 2.56, 4., 0.), table(180, 2.56, seq.TBW180, 90.); q = b(b.cz, f, one_); e1 = np.exp(-7.5e-3*R1); e2 = np.exp(-(p['TR']*1e-3-7.5e-3)*R1); mz0 = (1-e2+e2*q*(1-e1))/(1-e2*q*e1*a(a.cz, f, one_))
def brute(steady):
    K = np.zeros((16, 16), complex); M = one(len(T))
    for l in range(-9 if steady else 0, 16):
        if not steady: M[:, :2] = 0; M[:, 2] = mz0*np.exp(1.5e-3*0)
        sg = (8-l)/8; prop(M, pre, sg); t0 = p['adc'][0]
        if l >= 0:
            Q = M.copy(); fr = GAMMA*(p['Gr']*1e-3*X+db)
            for i, q in enumerate(ta):
                if q > t0+1e-9: bloch(Q, np.zeros(1), np.zeros(1), np.array([(q-t0)*1e-3]), fr[None], R1, R2, one_); t0 = q
                K[l, i] = (T[:, 0]*(Q[:, 0]+1j*Q[:, 1])).sum()
        M[:, :2] = 0; M[:, 2] = 1+(M[:, 2]-1)*np.exp(-(p['TR']-1.5-p['adc'][0])*1e-3*R1)
    return K
e = rel(acquire(p, 'axial', r, T, Mc, fcut=8000, stored=False), brute(False)); R['whole_sequence_one_shot'] = dict(what='16x16 spin echo of 21 600 spins (24 columns through a real bent slice, computed gradients, as-built field): fast engine against brute-force Bloch through every RF, crusher and phase-encode sample, both starting each repetition from the same Mz; relative rms of k-space', max_error=float(f'{e:.3g}'), tol=.02, ok=bool(e < .02)); print(R['whole_sequence_one_shot'])
K2 = brute(True); e = rel(K1, K2); K0 = acquire(p, 'axial', r, T, Mc, fcut=8000, stored=False); R['whole_sequence'] = dict(what='same, brute force carrying Mz through 9 dummy repetitions (phase encoding already stepping) and 16 lines (TR 500 ms) with nothing reset: relative rms of k-space', max_error=float(f'{e:.3g}'), without_stored_magnetisation=float(f'{rel(K0, K2):.3g}'), tol=.02, ok=bool(e < .02), history='was 0.48, then 0.20 (TR 200 ms, and the 180 widened in between): (a) the brute-force run let 0.06 ms of the ADC-side gradient plateau fall between two time steps (test bug); (b) the edges of the 180 store crushed magnetisation as Mz and return it next repetition (engine left it out). (a) fixed in verify.py, (b) added to the engine: mri.echo_all_paths'); print(R['whole_sequence'])
R['seconds'] = round(time.time()-t00, 1); json.dump(R, open(os.path.join(H, 'verify.json'), 'w'), indent=1); print('ALL OK' if all(v['ok'] for v in R.values() if isinstance(v, dict)) else 'FAIL', R['seconds'])
