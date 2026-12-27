"""Nerve stimulation: worst |dB|/dt on a 0.2 m radius cylinder (the IEC evaluation surface) and the electric field induced in a
uniform conducting cylinder of that radius, from the discrete windings. Limit from refs/published.json safety_dbdt (UK MHRA quoting IEC)."""
import sys, os, json, numpy as np
from design import *; import wires; from numba import njit, prange
from scipy.interpolate import RegularGridInterpolator
RB_, LZ, NP, NZ_ = min(.20, P.R_PATIENT*2/3), 3.0, 24, 150
@njit(parallel=True, fastmath=True, cache=True)
def vecA(P1, P2, X):
    o = np.zeros((X.shape[0], 3))
    for i in prange(X.shape[0]):
        for j in range(P1.shape[0]):
            d = P2[j]-P1[j]; l = np.sqrt((d*d).sum()); r = np.sqrt(((X[i]-P1[j])**2).sum())+np.sqrt(((X[i]-P2[j])**2).sum()); o[i] += 1e-7*np.log((r+l)/(r-l))/l*d
    return o
def run():
    pat = wires.load(); I = pat['I_nom_A']; ph = np.arange(NP)*2*np.pi/NP; z = (np.arange(NZ_)-NZ_//2)*LZ/NZ_; Q, Z_ = np.meshgrid(ph, z, indexing='ij'); X = np.stack([RB_*np.cos(Q), RB_*np.sin(Q), Z_], -1).reshape(-1, 3); er = np.c_[np.cos(Q.ravel()), np.sin(Q.ravel()), 0*Q.ravel()]; ep = np.c_[-er[:, 1], er[:, 0], er[:, 2]]
    M, K_ = np.meshgrid(np.fft.fftfreq(NP, 1/NP), 2*np.pi*np.fft.fftfreq(NZ_, LZ/NZ_), indexing='ij'); am, ak = np.abs(M), np.abs(K_)+1e-6
    B = {}; E = {}
    for A in 'XYZ':
        sg = wires.allsegs(pat[A]); s = 1/(wires.bs(*sg, np.eye(3)['XYZ'.index(A)][None]*.01)[0, 2]/.01)     # per T/m
        B[A] = s*wires.bs(*sg, X); a = -s*vecA(*sg, X)                                                      # E per T/m/s
        Er = np.fft.fft2((a*er).sum(1).reshape(Q.shape)); c = Er/(ak*ivp(am, ak*RB_)); c[0, 0] = 0          # E = a - grad(V), n.E = 0
        V = c*iv(am, ak*RB_); Ep = (a*ep).sum(1)-np.fft.ifft2(1j*M/RB_*V).real.ravel(); Ez = a[:, 2]-np.fft.ifft2(1j*K_*V).real.ravel(); E[A] = np.c_[Ep, Ez]
    o = {'class': 'computed (pns.py)', 'body': f'uniform cylinder, radius {RB_:.3f} m, 3 m long, on axis (assumed); the IEC surface is 0.20 m for whole-body coils', 'limit': '20(1+0.36/ts) T/s, 80 % normal mode, 100 % first level: refs/published.json safety_dbdt', 'E_limit': '2.2(1+0.36/ts) V/m, IEC rheobase, from memory, not in refs: assumed'}
    G = .040; g = json.load(open(os.path.join(H, 'gradient.json')))
    cases = {A: (B[A], E[A], g[A]['slew_T_m_s_at_2kV']) for A in 'XYZ'}
    sg3 = [(a, b) for a in (1, -1) for b in (1, -1)]; best = max(sg3, key=lambda q: np.linalg.norm(B['X']*q[0]+B['Y']*q[1]+B['Z'], axis=1).max()); cases['XYZ'] = (B['X']*best[0]+B['Y']*best[1]+B['Z'], E['X']*best[0]+E['Y']*best[1]+E['Z'], min(g[A]['slew_T_m_s_at_2kV'] for A in 'XYZ'))
    for k, (b, e, S) in cases.items():
        bb = np.linalg.norm(b, axis=1).max(); ee = np.linalg.norm(e, axis=1).max(); ts = lambda S_, dG: 1e3*dG/S_
        # slew at which a full -G..+G ramp just meets the limit: b S = f 20 (1+0.36 S/dG 1e-3)  -> linear in S
        sm = lambda f, dG, c, r: (f*r/(c-f*r*.36e-3/dG)) if c > f*r*.36e-3/dG else np.inf
        fin = lambda x: None if not np.isfinite(x) or x > S else x
        r = dict(B_per_gradient_T_per_T_m=bb, E_per_slew_V_m_per_T_m_s=ee, hardware_slew=S, dBdt_at_hardware_slew=bb*S, E_at_hardware_slew_V_m=ee*S)
        for nm, dG in (('0_to_40', G), ('minus40_to_40', 2*G)):
            t = ts(S, dG); L = 20*(1+.36/t); r[nm] = dict(ramp_ms_at_hardware=t, limit_normal_T_s=.8*L, limit_first_level_T_s=L, over_first_level=bb*S/L, E_over_threshold=ee*S/(2.2*(1+.36/t)),
                usable_slew_normal=fin(sm(.8, dG, bb, 20)), usable_slew_first_level=fin(sm(1, dG, bb, 20)), usable_slew_E_normal=fin(sm(.8, dG, ee, 2.2)))
        o[k] = r
    S = json.load(open(os.path.join(H, '../imaging/sequences.json')))['sequences']; o['sequences_as_played'] = {}
    for nm, q in S.items():
        w = [np.array(q[k], float) for k in ('gx', 'gy_max', 'gz')]; t = np.unique(np.concatenate([x[:, 0] for x in w])); g3 = np.array([np.interp(t, x[:, 0], x[:, 1]) for x in w])*1e-3; worst = 0
        for sy in (1, -1):
            gg = g3*np.array([[1], [sy], [1]]); d = np.diff(gg, axis=1)/np.diff(t)*1e3
            for i in range(d.shape[1]): worst = max(worst, np.linalg.norm(sum(d[k, i]*B[A] for k, A in enumerate('XYZ')), axis=1).max())
        o['sequences_as_played'][nm] = dict(peak_dBdt_T_s=worst, normal_limit_for_0p2ms_ramp=.8*20*(1+.36/.2), normal_limit_for_0p4ms_double_ramp=.8*20*(1+.36/.4), inside=bool(worst < .8*20*(1+.36/.4)))
    o['reading'] = 'null usable slew means the hardware slew is already inside the limit for that ramp'
    fl = lambda x: {k: fl(v) for k, v in x.items()} if isinstance(x, dict) else float('%.4g' % x) if isinstance(x, (float, np.floating)) else x
    json.dump(fl(o), open(os.path.join(H, 'pns.json'), 'w'), indent=1); print(json.dumps(fl(o), indent=1))
if __name__ == '__main__': run()
