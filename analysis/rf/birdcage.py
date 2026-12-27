"""16-rung high-pass birdcage inside a cylindrical RF shield, 63.87 MHz. Quasi-static circuit + fields.
Method 1 (this file): mesh currents as stream functions on the coil cylinder, Fourier-Bessel inductances
with a perfectly conducting shield. Capacitors sit in the end-ring segments."""
import sys, os, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..')); import params as P
from scipy.special import iv, kv, ivp, kvp, jv, jvp
MU0 = 4e-7*np.pi; EPS0 = 8.8541878128e-12
N = 16; F0 = P.GAMMA*P.B0; W0 = 2*np.pi*F0; A = P.R_RF; B = P.R_RFSHIELD
SR = A/.310; CFG = dict(L=round(.50*SR, 4), wr=round(.025*SR, 5), we=round(.040*SR, 5))       # rung centre-to-centre of rings, rung width, ring width
RHO = 1.72e-8; RS = np.sqrt(np.pi*F0*MU0*RHO)  # surface resistance, ohm/square
QCAP = 2000.                                   # unloaded Q of the porcelain capacitors at 64 MHz (assumed, typical data sheet 1000-10000)

def shape(L, wr, we, M, k):
    """Fourier coefficients of psi for ONE mesh carrying 1 A: psi ramps 1->0 over each strip width"""
    dphi = 2*np.pi/N; w = wr/A; m = np.arange(-M, M+1)
    # trapezoid = box(dphi) * box(w)/w
    c = dphi/(2*np.pi)*np.sinc(m*dphi/2/np.pi)*np.sinc(m*w/2/np.pi)
    z = L*np.sinc(k*L/2/np.pi)*np.sinc(k*we/2/np.pi)
    return m, c, z
def lam_mode(mm, cfg=CFG, shield=True, M=160, kmax=1200./SR, nk=6000, a=A, b=B):
    """effective inductance per mesh of circulant mode mm: sum_j M_0j exp(i mm j dphi)"""
    k = (np.arange(nk)+.5)*kmax/nk; dk = kmax/nk; m, c, z = shape(cfg['L'], cfg['wr'], cfg['we'], M, k)
    tot = 0.
    for mi, ci in zip(m, c):
        if (mi-mm) % N: continue
        am = abs(mi); ka = k*a
        # flux pairing: LI^2 = int psi Br dS, Br = -mu0 k^2 a I'm(ka)K'm(ka) psi (1 - shield)
        g = -k**2*a*_ik(am, ka, ka)
        if shield:  g = g+k**2*a*_sh(am, ka, k*b)
        tot += N*ci**2*2*np.pi*a*(1/np.pi)*np.sum(g*z**2)*dk*MU0
    return tot
def _ik(m, x, y):
    with np.errstate(all='ignore'): r = ivp(m, x)*kvp(m, y)
    bad = ~np.isfinite(r) | (np.abs(r) < 1e-280)
    s = lambda t: np.sqrt(m*m+t*t)
    asy = -np.sqrt(s(x)*s(y))/(2*x*y)*np.exp(_eta(m, x)-_eta(m, y)); return np.where(bad, asy, r)
def _eta(m, x): s = np.sqrt(m*m+x*x); return s+(m*np.log(x/(m+s)) if m else 0)
def _sh(m, x, y):
    """I'm(x)^2 K'm(y)/I'm(y)"""
    with np.errstate(all='ignore'): r = ivp(m, x)**2*kvp(m, y)/ivp(m, y)
    s = lambda t: np.sqrt(m*m+t*t); asy = -(s(x)/x**2)*.5*np.exp(2*_eta(m, x)-2*_eta(m, y))
    return np.where(np.isfinite(r) & (np.abs(r) > 1e-280), r, asy)
def capacitor(cfg=CFG, **k):
    L1 = lam_mode(1, cfg, **k); return 2/(W0**2*L1), L1     # each mesh crosses two ring capacitors
def b_unit(cfg, X, shield=True, M=20, nk=500, kmax=200./SR, rmax=A-.015):
    """complex (Bx,By,Bz) in T per ampere of quadrature mode-1 mesh current I_j = exp(i phi_j). NaN beyond rmax (at the strips)."""
    r = np.maximum(np.hypot(X[:, 0], X[:, 1]), 1e-6); ph = np.arctan2(X[:, 1], X[:, 0]); k = (np.arange(nk)+.5)*kmax/nk; dk = kmax/nk
    m, c, z = shape(cfg['L'], cfg['wr'], cfg['we'], M, k); ru, ir = np.unique(np.round(np.minimum(r, rmax), 7), return_inverse=True); zu, iz = np.unique(np.round(X[:, 2], 7), return_inverse=True)
    cz = np.cos(np.outer(k, zu)); sz = np.sin(np.outer(k, zu)); kr = np.outer(ru, k); Br = Bp = Bz = 0
    for mi, ci in zip(m, c):
        if (mi-1) % N: continue
        am = abs(mi); f = -kvp(am, k*A)
        if shield:
            with np.errstate(all='ignore'): f = f+np.nan_to_num(ivp(am, k*A)*kvp(am, k*B)/ivp(am, k*B))
        f = f*k*k*A*z*N*ci*MU0*dk/np.pi; e = np.exp(1j*mi*ph); I = iv(am, kr)          # B = -grad V, V ~ -I_m(kr) cos kz
        Br = Br+e*((ivp(am, kr)*f)@cz)[ir, iz]; Bp = Bp+e*1j*mi/r*((I*(f/k))@cz)[ir, iz]; Bz = Bz-e*((I*f)@sz)[ir, iz]
    cph, sph = np.cos(ph), np.sin(ph); out = np.c_[Br*cph-Bp*sph, Br*sph+Bp*cph, Bz]; out[r > rmax] = np.nan
    return out
SIG, EPSR = 0.60, 70.          # average trunk tissue at 64 MHz (assumed; muscle 0.69 S/m, eps 72; fat 0.04, 6)
RB, LB, RHOB = .17*P.R_PATIENT/.30, CFG['L'], 1000.   # homogeneous torso cylinder in the coil (assumed), 45 kg at the reference size
def kappa(): return np.sqrt(MU0*W0*(W0*EPS0*EPSR-1j*SIG))          # e^{+iwt}
def sample_power(L=LB, R=RB, nr=400):
    """W dissipated in the cylinder per T^2 of centre B1+ (quadrature, 2D full-wave Bessel m=1 field, |B1+| = J0(kr))"""
    r = (np.arange(nr)+.5)*R/nr; Ez = 2*W0/kappa()*jv(1, kappa()*r)   # Ez = w B1 r for small r
    return .5*SIG*np.sum(np.abs(Ez)**2*2*np.pi*r)*R/nr*L, r, np.abs(Ez)
def ring_loss(cfg=CFG, crowd=1.5):
    """copper loss (W) for 1 A peak mesh mode-1 current; current even across each strip times a crowding factor"""
    dphi = 2*np.pi/N; Ir = 2*np.sin(dphi/2); seg = A*dphi
    Rr = RS*cfg['L']/cfg['wr']*crowd; Re = RS*seg/cfg['we']*crowd
    k = (np.arange(3000)+.5)*600/SR/3000; m, c, z = shape(cfg['L'], cfg['wr'], cfg['we'], 80, k); Psh = 0
    for mi, ci in zip(m, c):
        if (mi-1) % N: continue
        with np.errstate(all='ignore'): ps = np.nan_to_num(-A*ivp(abs(mi), k*A)/(B*ivp(abs(mi), k*B)))*N*ci*z
        Psh += .5*RS*2*np.pi*B*np.sum(ps**2*(k**2+(mi/B)**2))*(600/SR/3000)/np.pi
    return dict(rungs=.5*N*Ir**2*Rr, rings=.5*N*2*Re, shield=Psh)
if __name__ == '__main__':
    import warnings; C, L1 = capacitor(); C0 = capacitor(shield=False)[0]; out = {}
    conv = [dict(harmonics=M, kmax=km, C_pF=round(capacitor(M=M, kmax=km/SR, nk=nk)[0]*1e12, 2)) for M, km, nk in ((40, 300., 1500), (80, 600., 3000), (160, 1200., 6000), (320, 2400., 12000))]
    modes = {m: float(np.sqrt(2/(C*lam_mode(m)))/2/np.pi/1e6) for m in range(1, 9)}
    ax = np.round(np.arange(-13, 14)*.02*P.DSV/.45, 5); u, v = np.meshgrid(ax, ax, indexing='ij'); o = 0*u; d = {'ax': ax}
    bc = b_unit(CFG, np.zeros((1, 3)))[0]; b0 = (bc[0]-1j*bc[1])/2
    for nm, X in (('xy', (u, v, o)), ('xz', (u, o, v)), ('yz', (o, u, v))):
        X = np.stack([q.ravel() for q in X], 1); Bf = b_unit(CFG, X); bp = ((Bf[:, 0]-1j*Bf[:, 1])/2).reshape(u.shape); bm = ((Bf[:, 0]+1j*Bf[:, 1])/2).reshape(u.shape)
        d['B1p_'+nm] = bp/b0; d['B1m_'+nm] = bm/b0
        r = np.hypot(X[:, 0], X[:, 1]).reshape(u.shape); d['B1p_'+nm+'_loaded'] = bp/b0*np.where(r <= RB, jv(0, kappa()*np.minimum(r, RB)), np.nan)
    loss = ring_loss(); Icap = 1.; loss['capacitors'] = 2*N*.5*Icap**2/(W0*C*QCAP)     # ring current = mesh current
    Pc = sum(loss.values())/abs(b0)**2; Ps, r, Ez = sample_power()                       # W / T^2
    eta_u, eta_l = 1e6/np.sqrt(Pc), 1e6/np.sqrt(Pc+Ps); d['uT_per_sqrtW_loaded'] = eta_l; d['uT_per_A_mesh'] = abs(b0)*1e6
    np.savez_compressed(os.path.join(H, 'b1.npz'), **d)
    g = np.linspace(-P.DSV/2, P.DSV/2, 19); Y = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3); Rr = np.linalg.norm(Y, axis=1)
    Bf = b_unit(CFG, Y); q = np.abs(Bf[:, 0]-1j*Bf[:, 1])/2/abs(b0)
    hom = {}
    for D in [d for d in (.1, .2, .3, .4) if d < .95*P.DSV][-3:]+[P.DSV]: i = Rr <= D/2+1e-9; hom['sphere_45cm' if D == P.DSV else f'sphere_{round(D*100)}cm'] = dict(sd_pct=round(100*q[i].std()/q[i].mean(), 2), min=round(q[i].min(), 3), max=round(q[i].max(), 3))
    i = (abs(Y[:, 2]) < 1e-9) & (Rr <= P.DSV/2+1e-4); hom['axial_45cm'] = dict(sd_pct=round(100*q[i].std()/q[i].mean(), 2), min=round(q[i].min(), 3), max=round(q[i].max(), 3))
    T = 1e-3; B1 = np.pi/(2*np.pi*P.GAMMA*T); Ppk = B1**2*(Pc+Ps); I = B1/abs(b0); m = RHOB*np.pi*RB**2*LB
    out = dict(cls='computed (birdcage.py) unless named assumed', f0_MHz=F0/1e6, coil=dict(type='16-rung high-pass, quadrature', radius_m=A, shield_radius_m=B, **CFG),
        L_mode1_nH=L1*1e9, C_ring_pF=C*1e12, C_ring_no_shield_pF=C0*1e12, C_convergence=conv, mode_MHz=modes,
        B1p_centre_uT_per_A_mesh=abs(b0)*1e6, B1p_centre_uT_per_A_rung=abs(b0)*1e6/(2*np.sin(np.pi/N)), homogeneity_empty=hom,
        loss_W_per_uT2={k: v/abs(b0)**2*1e-12 for k, v in loss.items()} | {'sample': Ps*1e-12}, eff_empty_uT_per_sqrtW=eta_u, eff_loaded_uT_per_sqrtW=eta_l, Q_ratio=(Pc+Ps)/Pc,
        Q_unloaded=float(W0*N*L1/2/sum(loss.values())), loaded_B1_dip_centre_to_edge=float(abs(jv(0, kappa()*RB))),
        pulse180=dict(shape='1 ms rectangle', B1_uT=B1*1e6, peak_power_W=Ppk, mesh_current_A=I, cap_peak_V=I/(W0*C), energy_J=Ppk*T, energy_in_body_J=B1**2*Ps*T, SAR_avg_during_pulse_W_kg=B1**2*Ps/m,
            SAR_local_max_during_pulse_W_kg=float(.5*SIG*(B1*Ez[-1])**2/RHOB), pulses_per_s_at_2W_kg=2*m/(B1**2*Ps*T), mass_exposed_kg=m),
        assumed=dict(sigma_S_m=SIG, eps_r=EPSR, body_radius_m=RB, body_length_m=LB, cap_Q=QCAP, strip_crowding=1.5))
    # the pulses the imaging sequence really plays (Hann-windowed sinc, read from analysis/imaging/sequences.json)
    S = json.load(open(os.path.join(H, '../imaging/sequences.json')))['sequences']; pl = {}
    for nm, q in S.items():
        rows = []; E = 0
        for r_ in q['rf']:
            t = (np.arange(256)+.5)/256-.5; w = np.sinc(r_['tbw']*t)*(.5+.5*np.cos(2*np.pi*t)); dt = r_['T']*1e-3/256; b1 = np.radians(r_['flip'])/(2*np.pi*P.GAMMA*w.sum()*dt)*w; e = Ps*np.sum(b1**2)*dt; E += e; pk = np.abs(b1).max()
            rows.append(dict(flip=r_['flip'], T_ms=r_['T'], tbw=r_['tbw'], B1_peak_uT=pk*1e6, peak_power_W=pk**2*(Pc+Ps), cap_peak_V=pk/abs(b0)/(W0*C), body_energy_J=e))
        pl[nm] = dict(pulses=rows, body_energy_per_shot_J=E, slices_per_s_at_2W_kg=2*m/E, slices_in_TR_at_2W_kg=2*m/E*q['TR']*1e-3)
    need = max(r_['peak_power_W'] for v in pl.values() for r_ in v['pulses']); zz = np.arange(0, .3*SR, .0025*SR); bz = b_unit(CFG, np.c_[0*zz, 0*zz, zz]); bz = np.abs(bz[:, 0]-1j*bz[:, 1])/2/abs(b0)
    chosen = 5000*int(np.ceil(need*10**.05*1.2/5000)); out['key_note'] = f'45cm in a key name means the imaging sphere, {P.DSV:g} m'
    out['sequence_pulses'] = pl; out['amplifier'] = dict(peak_needed_W=need, line_loss_dB_assumed=.5, chosen_peak_W=chosen, chosen_note='peak, solid state: covers the largest pulse as played plus 0.5 dB of cable and T/R switch with the margin below; doubling the length of the 180 would need a quarter of the power', margin=chosen/(need*10**.05))
    out['useful_length_m'] = {f'on_axis_B1_above_{q}pct': 2*float(zz[bz >= q/100].max()) for q in (90, 80, 70)}
    f = lambda x: {k: f(v) for k, v in x.items()} if isinstance(x, dict) else [f(v) for v in x] if isinstance(x, list) else float('%.4g' % x) if isinstance(x, (float, np.floating)) else x
    old = json.load(open(os.path.join(H, 'rf.json'))) if os.path.exists(os.path.join(H, 'rf.json')) else {}
    old.update(f(out)); json.dump(old, open(os.path.join(H, 'rf.json'), 'w'), indent=1); print(json.dumps(f(out), indent=1))
