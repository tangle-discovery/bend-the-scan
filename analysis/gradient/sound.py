"""The scanner's sound as a small bank of resonators for the page. For each axis the full model of acoustic.py (computed J x B, assumed
epoxy tube, open duct) gives the pressure at the patient's ear per unit of gradient slew; vector fitting reduces it to a few complex
one-pole filters. Writes sound.json, sound_preview.wav. Everything follows params.py / design.json. See SOUND.md."""
import sys, os, json, subprocess, numpy as np, wave
from design import *; import acoustic as ac, wires
from scipy.special import jv, jvp
EAR = np.array([.075, -.020, -.030])*min(1, .85*P.R_PATIENT/.081)        # m: right-left, back, towards the feet (assumed: eyes near the magnet centre)
F = np.arange(40., 5001., 10.); GAM = P.GAMMA; NPOLE = 20; BANDLIM = 5000.
_c = {}
def duct(m, dl, freq, k, r):
    """pressure per wall acceleration for each wavenumber; the same for every material case"""
    q = (m, dl, len(freq))
    if q not in _c: a = np.abs(k); u, i = np.unique(a, return_inverse=True); kr = np.sqrt((2*np.pi*freq[:, None]/ac.C0*(1-1j*dl))**2-u**2+0j); _c[q] = (jv(m, kr*r)/(kr*jvp(m, kr*ac.AB)))[:, i]
    return _c[q]
def full(A, freq=F, eta=.05, dl=.04, **kw):
    """complex Pa at the ear per mT/m, e^{+i w t}"""
    m = 0 if A == 'Z' else 1; X, K_, M_, fr = ac.tube(m, **kw); Fo = ac.load(A, X)[fr]; w2, V = ac.spl.eigsh(K_[fr][:, fr].tocsc(), 60, M_[fr][:, fr].tocsc(), sigma=-(2*np.pi*200)**2, which='LM'); w2 = np.abs(w2)
    inn = np.where(np.abs(X[:, 0]-ac.RI) < 1e-9)[0]; inn = inn[np.argsort(X[inn, 1])]; pos = np.full(3*len(X), -1); pos[fr] = np.arange(len(fr)); q = pos[3*inn]; U = np.where(q[:, None] >= 0, V[np.maximum(q, 0)], 0)
    n = 1024; Lz = 24.; z = (np.arange(n)-n//2)*Lz/n; k = 2*np.pi*np.fft.fftfreq(n, Lz/n); s = 1 if m else np.sign(z); UK = np.array([np.fft.fft(np.where(np.abs(z) <= ac.LT, np.interp(np.abs(z), X[inn, 1], u), 0)*s) for u in U.T])
    g = V.T@Fo; r = np.hypot(EAR[0], EAR[1]); ph = np.exp(1j*k*(EAR[2]-z[0]))/n; ang = {'X': EAR[0]/r, 'Y': EAR[1]/r, 'Z': 1.}[A]; eta_ = 1e3/float(np.load(os.path.join(H, 'design.npz'))[A+'_D']); out = []; du = duct(m, dl, freq, k, r)
    for f, d in zip(freq, du):
        w = 2*np.pi*f; u = (g/(w2*(1+1j*eta)-w*w))@UK; out.append(np.sum(ac.RHO0*w*w*u*d*ph))
    return np.array(out)*ang/eta_, np.sort(np.sqrt(w2))[-1]/2/np.pi
def vfit(f, Hs, n, it=30):
    """vector fitting (Gustavsen): Hs(s) ~ sum r/(s-p)+conj, n conjugate pairs, no direct term"""
    s = 2j*np.pi*f; w = 1/np.sqrt(np.abs(Hs)*np.abs(Hs).max())
    p = 2*np.pi*np.geomspace(f[0]*2, f[-1]*.95, n)*(-.03+1j)
    basis = lambda p: np.hstack([1/(s[:, None]-p)+1/(s[:, None]-p.conj()), 1j/(s[:, None]-p)-1j/(s[:, None]-p.conj())])
    ri = lambda M: np.vstack([M.real, M.imag])
    for _ in range(it):
        B = basis(p); A = ri(w[:, None]*np.hstack([B, -Hs[:, None]*B])); d = np.linalg.norm(A, axis=0); c = (np.linalg.lstsq(A/d, ri((w*Hs)[:, None])[:, 0], rcond=1e-13)[0]/d)[2*n:]
        Am = np.block([[np.diag(p.real), np.diag(p.imag)], [-np.diag(p.imag), np.diag(p.real)]]); b = np.r_[2*np.ones(n), np.zeros(n)]; e = np.linalg.eigvals(Am-np.outer(b, c)); e = np.where(e.real > 0, -e.conj(), e)
        q = e[e.imag > 1e-6*np.abs(e)]; re = np.sort(e[np.abs(e.imag) <= 1e-6*np.abs(e)].real)
        for i in range(0, len(re)-1, 2): q = np.r_[q, (re[i]+re[i+1])/2*(1-.05j)]                      # two real poles -> one well-damped pair
        p = np.sort_complex(q.imag+1j*q.real); p = p.imag+1j*p.real; p = p.real+1j*np.abs(p.imag); p = p[:n]
        if len(p) < n: p = np.r_[p, 2*np.pi*f[-1]*(-.1+1j)*np.ones(n-len(p))*(1+.05*np.arange(n-len(p)))]
    B = basis(p); c = np.linalg.lstsq(ri(w[:, None]*B), ri((w*Hs)[:, None])[:, 0], rcond=1e-13)[0]; return p, c[:n]+1j*c[n:]
model = lambda p, r, f: ((r/(2j*np.pi*f[:, None]-p))+(r.conj()/(2j*np.pi*f[:, None]-p.conj()))).sum(1)
def synth(bank, seq, fs, T, gy=1.):
    """the recurrence the browser runs: z <- E z + D u, p = sum Re(C z)"""
    P_ = seq['period_ms']*1e-3; n = int(round(T*fs)); t = np.arange(n+1)/fs; out = np.zeros(n)
    for A, k in zip('XYZ', ('gx', 'gy', 'gz')):
        q = np.array(seq[k], float); G = np.interp(np.mod(t, P_)*1e3, q[:, 0], q[:, 1])*(gy if A == 'Y' else 1); u = np.diff(G)*1e-3*fs            # T/m/s, mean slew over the sample
        R = np.array(bank[A]['resonators']); lam = -2*np.pi*R[:, 0]*R[:, 1]+2j*np.pi*R[:, 0]*np.sqrt(1-R[:, 1]**2); C = R[:, 2]*np.exp(1j*R[:, 3]); E = np.exp(lam/fs); D = (E-1)/lam
        for e, d, c in zip(E, D, C):
            from scipy.signal import lfilter; z = lfilter([d], [1, -e], u.astype(complex)); out += (c*z).real         # out[n] is the pressure at t[n+1]
    return out
def lines(seq, Hd, gy=1., fmax=BANDLIM):
    """steady state by Fourier series: complex pressure line per harmonic of the loop, with transfer Hd[A](f) per T/m/s"""
    T = seq['period_ms']; n = 2**int(np.ceil(np.log2(T/.01))); t = np.arange(n)*T/n; f = np.arange(n//2+1)*1e3/T; i = (f >= F[0]) & (f <= fmax); p = 0
    for A, k in zip('XYZ', ('gx', 'gy', 'gz')): q = np.array(seq[k], float); p = p+2*np.fft.rfft(np.interp(t, q[:, 0], q[:, 1]))[i]/n*(gy if A == 'Y' else 1)*Hd[A](f[i])*2j*np.pi*f[i]*1e-3
    return f[i], p
lev = lambda f, p: 10*np.log10(np.sum(np.abs(p)**2/2*10**(ac.aweight(f)/10))/4e-10)
# ---- waveforms -------------------------------------------------------------------------------------------------------------
def body():
    h = np.arange(24)*np.pi/12; z = np.linspace(-P.L_GRAD/2-.3, P.L_GRAD/2+.3, 81); rb = min(.20, P.R_PATIENT*2/3); Q, Zz = np.meshgrid(h, z); X = np.stack([rb*np.cos(Q), rb*np.sin(Q), Zz], -1).reshape(-1, 3); pat = wires.load()
    return {A: wires.bs(*wires.allsegs(pat[A]), X)*float(np.load(os.path.join(H, 'design.npz'))[A+'_D']) for A in 'XYZ'}
def stim(seq, B):
    """largest dB/dt over the 80 % limit, phase axis at its largest step, both signs. Two readings of the ramp time ts:
    strict: the whole unbroken run of changing gradients. effective: peak-to-peak field change in the run / largest dB/dt, at each point (IEC ts,eff, from memory)"""
    q = [np.array(seq[k], float) for k in ('gx', 'gy', 'gz')]; t = np.unique(np.round(np.concatenate([x[:, 0] for x in q]), 5)); w1 = (0, 0, 0); w2 = 0
    for sg in (1, -1):
        g = np.array([np.interp(t, x[:, 0], x[:, 1]) for x in q]); g['XYZ'.index(seq.get('phase_axis', 'Y'))] *= sg/seq.get('phase_rms_over_peak', 1.); d = np.diff(g, axis=1)/np.diff(t); on = np.abs(d).max(0) > 1e-3; i = 0
        while i < len(on):
            if not on[i]: i += 1; continue
            j = i
            while j < len(on) and on[j]: j += 1
            F_ = np.array([sum(g[a, m]*1e-3*B[A] for a, A in enumerate('XYZ')) for m in range(i, j+1)]); r = np.array([np.linalg.norm(sum(d[a, m]*B[A] for a, A in enumerate('XYZ')), axis=1) for m in range(i, j)]).max(0)
            pp = np.zeros(len(r))
            for m in range(0, len(F_), max(1, len(F_)//40)): pp = np.maximum(pp, np.linalg.norm(F_-F_[m], axis=2).max(0))
            L = 16*(1+.36/(t[j]-t[i])); w1 = max(w1, (r.max()/L, r.max(), L)); w2 = max(w2, (r/(16*(1+.36e-3*r/np.maximum(pp, 1e-12)))).max()); i = j
    return dict(peak_dBdt_T_s=round(float(w1[1]), 1), normal_mode_limit_T_s=round(float(w1[2]), 1), fraction_of_limit=round(float(w1[0]), 2), fraction_effective_ramp_time=round(float(w2), 2))
class Track:
    def __init__(s, S): s.S = S; s.p = [(0., 0.)]
    def lobe(s, t0, G, flat): r = abs(G)/s.S; s.p += [(t0, 0.), (t0+r, G), (t0+r+flat, G), (t0+2*r+flat, 0.)]; return t0+2*r+flat
    def area(s, t0, a, dur):
        """trapezoid of area a (mT/m ms) filling dur ms"""
        r = dur/2-np.sqrt(max(dur*dur/4-abs(a)/s.S, 0)); G = a/(dur-r); s.p += [(t0, 0.), (t0+r, G), (t0+dur-r, G), (t0+dur, 0.)]; return t0+dur
    def out(s, T): p = s.p+[(T, 0.)]; q = [p[0]]; [q.append(x) for x in p[1:] if x[0] > q[-1][0]+1e-6 or abs(x[1]-q[-1][1]) > 1e-9]; return [[round(a, 4), round(b, 4)] for a, b in q]
def sequences(bx, bxyz, kx=.9, kg=30.):
    # the page's own scan, from its own code; phase axis carries the rms step over all lines, so one loop sounds like the average shot
    f = os.path.join(H, 'page_waveforms.json')
    try: pw = json.loads(subprocess.run(['node', os.path.join(H, 'page_waveforms.mjs')], capture_output=True, text=True, check=True).stdout); json.dump(pw, open(f, 'w'))
    except (OSError, subprocess.CalledProcessError): pw = json.load(open(f)); print('page not built: using the stored page_waveforms.json')
    o = {}; rms = lambda N: float(np.sqrt(np.mean(((N/2-np.arange(N))/(N/2))**2)))
    for v, (rd, phs, sl), wd in (('sagittal', 'yzx', 'side view: read-out front to back, phase along the bore, slice left to right'), ('axial', 'xyz', 'view from above: read-out left to right, phase front to back, slice along the bore')):
        q = pw[v]; k = rms(q['N']); w = {rd: q['read'], phs: [[t, g*k] for t, g in q['phase']], sl: q['slice']}
        o['spin_echo_'+v] = dict(what='the scan on the page, '+wd, period_ms=q['TR'], gy_loop=1., phase_axis=phs.upper(), phase_rms_over_peak=round(k, 4), phase_lines=q['N'], page_G_mT_m=q['G'], fov_m=q['fov'], **{'g'+a_: [[round(t, 4), round(g, 4)] for t, g in w[a_]]+[[q['TR'], 0]] for a_ in 'xyz'})
    q = o['spin_echo_sagittal']; rf = json.load(open(os.path.join(H, '../rf/rf.json')))['sequence_pulses']['page']['slices_in_TR_at_2W_kg']; ns = max(1, min(int(rf), int(q['period_ms']/30)))
    o['spin_echo_interleaved'] = {**q, 'what': f'the side view shot with {ns} slices sharing one repetition', 'period_ms': q['period_ms']/ns, **{'g'+a_: q['g'+a_][:-1]+[[q['period_ms']/ns, 0]] for a_ in 'xyz'}}
    # EPI: 64 x 64, 220 mm; read swing slew held inside the nerve limit for that swing
    fov, N, G = min(.22, P.DSV*.9), 64, 15.; S = min(kx*16/(bx-kx*16*.36e-3/(2*G*1e-3)), 150.) if bx > kx*16*.36e-3/(2*G*1e-3) else 150.; A = N/fov/GAM*1e6; ramp = 2*G/S; flat = max(A/G-ramp/2, .05); es = flat+ramp; x, y, z = Track(S), Track(S*.6), Track(S*.6)
    Gs = 4/2.56e-3/GAM/.005*1e3; t = z.lobe(0, Gs, 2.56); z.area(t+.1, -Gs*(2.56+Gs/z.S)/2, 1.6); dk = 1/fov/GAM*1e6; x.area(t+.1, -A/2, 1.6); y.area(t+.1, -dk*N/2, 1.6); t0_ = t+1.8; xs = [(t0_, 0.)]
    for i in range(N): g = G*(-1)**i; a = t0_+i*es; xs += [(a+ramp/2, g), (a+ramp/2+flat, g)]; i and y.area(a-.15, dk, .3)
    x.p += xs+[(t0_+N*es, 0.)]; e = t0_+N*es; z.area(e+.1, 12., 1.6); Tp = np.ceil(e+4); o['epi'] = dict(what=f'echo-planar: a whole {N} x {N} picture in one shot, {1e3/2/es:.0f} Hz read-out tone', period_ms=float(Tp), gy_loop=1., echo_spacing_ms=round(es, 4), read_G_mT_m=G, read_slew_T_m_s=round(S, 1), **{k: v.out(float(Tp)) for k, v in (('gx', x), ('gy', y), ('gz', z))})
    # fast gradient echo: 192 points, 256 mm, dwell 10 us
    S = min(kg*.8146/bxyz, 150.); x, y, z = Track(S), Track(S), Track(S); fv = min(.256, P.DSV); Gs = 3/1.2e-3/GAM/.005*1e3; Gr = 1/(GAM*fv*1e-5)*1e3; Ta = 1.92; t = z.lobe(0, Gs, 1.2); rd = Gr/S; ya = 96/fv/GAM*1e6; pre = max(1., 1.03*2*np.sqrt(max(Gs*(1.2+Gs/S)/2, Gr*(Ta+rd)/2, ya, 10.)/S)); z.area(t, -Gs*(1.2+Gs/S)/2, pre); x.area(t, -Gr*(Ta+rd)/2, pre); y.area(t, ya, pre); e = x.lobe(t+pre, Gr, Ta); y.area(e, -ya, pre); z.area(e, 10., pre); Tp = float(np.ceil((e+pre+.2)*10)/10)
    o['fast_gradient_echo'] = dict(what=f'fast gradient echo: one line every {Tp:g} ms, {1e3/Tp:.0f} Hz buzz', period_ms=Tp, gy_loop=.58, **{k: v.out(Tp) for k, v in (('gx', x), ('gy', y), ('gz', z))}); return o
if __name__ == '__main__':
    bank = {}; HF = {}; HV = {}; var = dict(soft=dict(E1=12e9, E2=5e9), stiff=dict(E1=35e9, E2=16e9), low_loss=dict(eta=.02, dl=.02), high_loss=dict(eta=.10, dl=.08))
    if '--quick' in sys.argv: var = {}                       # skip the four other material cases (a remix preview); the band then uses 6 dB for them
    # --waveforms: only the sequences changed, so reuse the transfer functions (refused if the coil or field has changed)
    cf = os.path.join(H, 'sound_transfer.npz'); key = json.dumps([P.B0, P.R_PATIENT, *np.load(os.path.join(H, 'design.npz'))['X_cp'].round(3).tolist()]); c_ = np.load(cf) if '--waveforms' in sys.argv and os.path.exists(cf) else None
    if c_ is not None and str(c_['key']) != key: raise SystemExit('the coil or field has changed: run sound.py without --waveforms')
    if c_ is not None: bank = json.loads(str(c_['bank'])); HF = {A: c_['HF_'+A] for A in 'XYZ'}; var = {n: 0 for n in var if 'X_'+n in c_}; HV = {A: {n: c_[A+'_'+n] for n in var} for A in 'XYZ'}
    for A in 'XYZ' if c_ is None else '':
        h, top = full(A); hs = h/(2j*np.pi*F)*1e3; p, r = vfit(F, hs, NPOLE); m = model(p, r, F); i = (F >= 100) & (F <= 4000); a = 10**(ac.aweight(F)/20); e = np.abs(m-hs)
        fk, ze = np.abs(p)/2/np.pi, -p.real/np.abs(p); o = np.argsort(fk)
        bank[A] = dict(resonators=[[float('%.7g' % v) for v in (fk[j], ze[j], 2*abs(r[j]), np.angle(r[j]))] for j in o], fit=dict(rms_error_pct=round(100*float(np.sqrt((e[i]**2).sum()/(np.abs(hs[i])**2).sum())), 2), a_weighted_rms_error_pct=round(100*float(np.sqrt(((a*e)[i]**2).sum()/((a*np.abs(hs))[i]**2).sum())), 2), median_error_dB=round(float(np.median(np.abs(20*np.log10(np.abs(m/hs)[i])))), 3), p95_error_dB=round(float(np.percentile(np.abs(20*np.log10(np.abs(m/hs)[i])), 95)), 3), band_Hz=[100, 4000], modes_reach_Hz=round(float(top)))); print(A, bank[A]['fit'], flush=True)
        HF[A] = hs; HV[A] = {n: full(A, **k)[0]/(2j*np.pi*F)*1e3 for n, k in var.items()}
    if c_ is None: np.savez_compressed(cf, key=key, bank=json.dumps(bank), **{'HF_'+A: HF[A].astype('c8') for A in 'XYZ'}, **{A+'_'+n: HV[A][n].astype('c8') for A in 'XYZ' for n in var})
    B = body(); bx = np.linalg.norm(B['X'], axis=1).max(); bxyz = max(np.linalg.norm(a*B['X']+b*B['Y']+B['Z'], axis=1).max() for a in (1, -1) for b in (1, -1)); kx, kg = .9, 30.
    for _ in range(25):                                                                    # slow the two fast sequences until they pass the nerve limit
        S = sequences(bx, bxyz, kx, kg); a, b = [stim(S[k], B)['fraction_of_limit'] for k in ('epi', 'fast_gradient_echo')]
        if max(a, b) <= .95: break
        kx *= .95 if a > .95 else 1; kg *= .95 if b > .95 else 1
    ip = lambda Hd: {A: (lambda f, h=Hd[A]: np.interp(f, F, h.real)+1j*np.interp(f, F, h.imag)) for A in 'XYZ'}; mo = {A: (lambda f, q=np.array(bank[A]['resonators']): model(2*np.pi*q[:, 0]*(-q[:, 1]+1j*np.sqrt(1-q[:, 1]**2)), q[:, 2]/2*np.exp(1j*q[:, 3]), f)) for A in 'XYZ'}
    for n, q in S.items():
        gy = q['gy_loop']; f, pf = lines(q, ip(HF), gy); _, pm = lines(q, mo, gy); v = {k: round(float(lev(f, lines(q, ip({A: HV[A][k] for A in 'XYZ'}), gy)[1])), 1) for k in var}; x = synth(bank, q, 48000, 1.+q['period_ms']*1e-3, gy)[-int(48*q['period_ms']):]
        q['level'] = dict(LAeq_dBA=round(float(lev(f, pm)), 1), LAeq_full_model_dBA=round(float(lev(f, pf)), 1), LAeq_other_materials_dBA=v, peak_Pa=round(float(np.abs(x).max()), 3), rms_Pa=round(float(np.sqrt((x**2).mean())), 4), waveform_error_pct=round(float(100*np.sqrt((np.abs(pm-pf)**2).sum()/(np.abs(pf)**2).sum())), 2), by_axis_dBA={A: round(float(lev(f, lines({**q, **{k: [[0, 0], [q['period_ms'], 0]] for B_, k in zip('XYZ', ('gx', 'gy', 'gz')) if B_ != A}}, mo, gy)[1])), 1) for A in 'XYZ'}); q['nerve'] = stim(q, B); q['fits_nerve_limit'] = q['nerve']['fraction_of_limit'] <= 1; print(n, q['period_ms'], q['level'], q['nerve'], flush=True)
    d = [v-q['level']['LAeq_full_model_dBA'] for q in S.values() for v in q['level']['LAeq_other_materials_dBA'].values()]; sp = float(np.sqrt(np.mean(np.square(d)))) if d else 6.; chk = synth(bank, S['epi'], 8000, 1.)
    out = dict(units='G mT/m, t ms, u = dG/dt in T/m/s, p in Pa', design=dict(B0_T=P.B0, bore_radius_m=P.R_PATIENT), ear_m=[round(float(v), 4) for v in EAR], resonator_columns=['f_Hz', 'zeta', 'amp_Pa_per_s_per_(T/m/s)', 'phase_rad'],
        recurrence='lam=2*pi*f*(-zeta+i*sqrt(1-zeta^2)); E=exp(lam/fs); D=(E-1)/lam; u[n]=(G[n+1]-G[n])*fs/1000; z=E*z+D*u[n]; p[n+1]=sum over axes and resonators of amp*Re(exp(i*phase)*z)', axes=bank, sequences=S,
        band=dict(two_sigma_dB=round(2*float(np.hypot(sp, 6.)), 0), material_spread_rms_dB=round(sp, 1), model_form_1sigma_dB_assumed=6), check=dict(sequence='epi', fs=8000, gy_factor=1, starts='at rest, t=0', every=16, note='c[k] = p[16*(k+1)], Pa, first second', p_Pa=[float('%.5g' % v) for v in chk[15::16]]),
        assumed='tube E 20 GPa (windings) and 10 GPa (epoxy), density 3500 and 1900 kg/m3, loss factor 0.05, air loss 4 %, bore wall moves with the tube, open duct, no patient, no ear protection')
    json.dump(out, open(os.path.join(H, 'sound.json'), 'w'), separators=(',', ':')); print(os.path.getsize(os.path.join(H, 'sound.json'))/1e3, 'kB, material spread', sp)
    fs = 22050; w = np.concatenate([synth(bank, S[k], fs, 1.9, S[k]['gy_loop'])*np.minimum(1, np.minimum(np.arange(int(1.9*fs)), np.arange(int(1.9*fs))[::-1])/200) for k in ('spin_echo_interleaved', 'epi', 'fast_gradient_echo')]); f = wave.open(os.path.join(H, 'sound_preview.wav'), 'w'); f.setnchannels(1); f.setsampwidth(2); f.setframerate(fs); f.writeframes((w/np.abs(w).max()*30000).astype('<i2').tobytes()); f.close()
