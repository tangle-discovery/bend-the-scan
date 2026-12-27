"""Pulse sequences as breakpoints (ms, mT/m), built to the gradient amplitude/slew limits and checked: zeroth moments,
crusher symmetry, slew, amplitude. t = 0 is the centre of the excitation pulse. Run: writes sequences.json."""
import os, sys, json, numpy as np
from mri import H, GAMMA, sinc_pulse
g_ = GAMMA*1e-6                                       # cycles/m per (mT/m ms)
TBW180 = 5.6                                          # refocusing slice 1.4 x the excited one, so the echo keeps most of the slice
GMAX, SMAX = 30., 100.                                # protocol limits used here, mT/m and T/m/s (machine rating checked in check())
def trap(t0, area, dur, r=.2): a = area/(dur-r); return [(t0, 0), (t0+r, a), (t0+dur-r, a), (t0+dur, 0)]
def G_at(bp, t): b = np.array(bp or [(0, 0)], float); return np.interp(t, b[:, 0], b[:, 1], 0, 0)
def moment(bp, a, b, n=20001): t = np.linspace(a, b, n); y = G_at(bp, t); return ((y[1:]+y[:-1])/2).sum()*(t[1]-t[0])
def spin_echo(TR=500., TE=15., N=256, dwell=.030, fov=.256, thick=5e-3, T=2.56, tbw=4., crush=10., Ny=None):
    """crusher lobes 2.2 ms wide each side of the 180"""
    Ny = Ny or N; Gs = tbw/T/(g_*thick); Gr = 1/(g_*fov*dwell); acq = N*dwell; h = T/2; r = .2; c = TE/2
    gz = [(-h-r, 0), (-h, Gs), (h, Gs), (h+r, 0)]+trap(h+r, -Gs*(h+r/2), 1.8)[1:]
    gz += [(c-h-2.3, 0), (c-h-2.1, crush), (c-h-.1, crush), (c-h, Gs), (c+h, Gs), (c+h+.1, crush), (c+h+2.1, crush), (c+h+2.3, 0)]
    a = max(TE-acq/2-.06, c+h+.4); gx = trap(h+r, Gr*(TE-a+r/2), 2.2)+[(a-r, 0), (a, Gr), (TE+acq/2, Gr), (TE+acq/2+r, 0)]
    pe = Ny/2/fov/g_; gy = trap(h+r, pe, 2.2)
    return dict(name='SE', TR=TR, TE=TE, N=N, Ny=Ny, dwell=dwell, fov=fov, thick=thick, Gs=Gs, Gr=Gr, rf=[dict(t=0., T=T, tbw=tbw, flip=90, phase=0.), dict(t=c, T=T, tbw=TBW180, flip=180, phase=90.)],
      gx=gx, gy_max=gy, gz=gz, adc=[TE-acq/2, TE+acq/2])
def grad_echo(TR=400., TE=20., N=256, dwell=.030, fov=.256, thick=5e-3, T=2.56, tbw=4., flip=25., Ny=None):
    Ny = Ny or N; Gs = tbw/T/(g_*thick); Gr = 1/(g_*fov*dwell); acq = N*dwell; h = T/2; r = .2
    gz = [(-h-r, 0), (-h, Gs), (h, Gs), (h+r, 0)]+trap(h+r, -Gs*(h+r/2), 1.8)[1:]+trap(TE+acq/2+r, 40., 4.2)
    a = TE-acq/2-.06; gx = trap(h+r, -Gr*(TE-a+r/2), 2.2)+[(a-r, 0), (a, Gr), (TE+acq/2, Gr), (TE+acq/2+r, 0)]
    return dict(name='GRE', TR=TR, TE=TE, N=N, Ny=Ny, dwell=dwell, fov=fov, thick=thick, Gs=Gs, Gr=Gr, rf=[dict(t=0., T=T, tbw=tbw, flip=flip, phase=0.)], gx=gx, gy_max=trap(h+r, Ny/2/fov/g_, 2.2), gz=gz, adc=[TE-acq/2, TE+acq/2])
def check(s):
    """moments in cycles across the field of view / slice; peak amplitude and slew."""
    se = len(s['rf']) > 1; c = s['rf'][-1]['t'] if se else None; end = s['adc'][1]+6
    def k(bp, t): return g_*((moment(bp, c, t)-moment(bp, 0, c)) if se else moment(bp, 0, t))
    o = dict(kx_at_TE_cycles_per_fov=k(s['gx'], s['TE'])*s['fov'], kz_at_adc_cycles_per_slice=k(s['gz'], s['adc'][0])*s['thick'], ky_max_x_fov=abs(g_*moment(s['gy_max'], 0, s['adc'][0]))*s['fov'],
      kx_adc_start_x_fov=k(s['gx'], s['adc'][0])*s['fov'])
    A = [np.array(s[q], float) for q in ('gx', 'gy_max', 'gz')]; o['Gmax_mT_m'] = max(np.abs(b[:, 1]).max() for b in A)
    o['slew_T_m_s'] = max(np.abs(np.diff(b[:, 1])/np.maximum(np.diff(b[:, 0]), 1e-9)).max() for b in A)
    o['order_ok'] = all((np.diff(b[:, 0]) >= -1e-9).all() for b in A); o['b1_peak_uT'] = max(sinc_pulse(np.radians(r['flip']), r['T']*1e-3, r['tbw'])[0].max()*1e6 for r in s['rf'])
    o['scan_time_s'] = s['TR']*s['Ny']*1e-3; f = os.path.join(H, '../gradient/gradient.json')
    if os.path.exists(f):                             # the protocol must fit the coil that was designed
        d = json.load(open(f)); R = [min(d[a][k] for a in 'XYZ') for k in ('G_max_mT_m', 'slew_T_m_s_at_2kV')]; o['coil_G_max'], o['coil_slew'] = R; assert o['Gmax_mT_m'] < R[0] and o['slew_T_m_s'] < R[1], (o, R)
    assert abs(o['kx_at_TE_cycles_per_fov']) < .01 and abs(o['kz_at_adc_cycles_per_slice']) < .01 and o['Gmax_mT_m'] <= GMAX and o['slew_T_m_s'] <= SMAX and o['order_ok'], o
    return {k: v if isinstance(v, bool) or isinstance(v, str) else round(float(v), 4) for k, v in o.items()}
def rd(o, n=4): return [rd(x, n) for x in o] if isinstance(o, (list, tuple)) else {k: rd(v, n) for k, v in o.items()} if isinstance(o, dict) else round(float(o), n) if isinstance(o, (float, np.floating)) else o
PROT = dict(T1w=spin_echo(500, 15), T2w=spin_echo(4000, 90), GRE=grad_echo(), T1w_fast=spin_echo(500, 15, dwell=.010), page=spin_echo(500, 15, N=128))
if __name__ == '__main__':
    o = {k: dict(rd(s), check=check(s)) for k, s in PROT.items()}
    for k, v in o.items(): print(k, v['check'], 'Gs %.2f Gr %.3f'%(v['Gs'], v['Gr']))
    json.dump(dict(units='ms, mT/m; fov/thick m; flip and phase deg; gy_max is the outermost phase-encode step, line l (0..Ny-1) scales gy_max by (Ny/2-l)/(Ny/2) for SE (the 180 flips it) and (l-Ny/2)/(Ny/2) for GRE, so that ky at the echo is (l-Ny/2)/fov', sequences=o), open(os.path.join(H, 'sequences.json'), 'w'), indent=1)
