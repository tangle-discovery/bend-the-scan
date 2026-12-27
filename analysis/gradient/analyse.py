"""Everything here starts from patterns.json (the copper), not from the stream function: fields, linearity, forces, torque,
inductance (Neumann), resistance, heat, cooling, leakage, eddy response. Writes gradient.json (merges)."""
import sys, os, json, numpy as np, time
from design import *; import wires, build
from numba import njit, prange
from scipy.interpolate import CubicSpline
T_PLATE, KERF, WMAX = 4e-3, 1.2e-3, 8e-3          # X, Y water-jet copper plate; saw-kerf between turns; widest strip kept
Z_OUT, Z_BORE = 7e-3, 4e-3                         # Z: square hollow conductor, round water bore
VAMP = 2000.; HOT = 60.; RHO = lambda T: 1.72e-8*(1+3.93e-3*(T-20)); FRMS = .30
pat = wires.load(); des = np.load(os.path.join(H, 'design.npz')); I = pat['I_nom_A']
@njit(parallel=True, fastmath=True, cache=True)
def neumann(X, W, P1, P2):
    tot = 0.
    for i in prange(X.shape[0]):
        a = 0.
        for j in range(P1.shape[0]):
            dx, dy, dz = P2[j,0]-P1[j,0], P2[j,1]-P1[j,1], P2[j,2]-P1[j,2]; l = np.sqrt(dx*dx+dy*dy+dz*dz)
            r = np.sqrt((X[i,0]-P1[j,0])**2+(X[i,1]-P1[j,1])**2+(X[i,2]-P1[j,2])**2)+np.sqrt((X[i,0]-P2[j,0])**2+(X[i,1]-P2[j,1])**2+(X[i,2]-P2[j,2])**2)
            a += np.log((r+l)/(r-l))/l*(dx*W[i,0]+dy*W[i,1]+dz*W[i,2])
        tot += a
    return tot*1e-7
def sheets(A):
    c = build.CFG[A]; ax = 'Z' if A == 'Z' else 'X'
    return Sheet(ax, c['a'], build.LP, len(des[A+'_cp']), T_PLATE), Sheet(ax, c['b'], build.LS, len(des[A+'_cs']), T_PLATE)
def width(A, sh, c, X):
    """copper width left at each point: local pitch - kerf, capped"""
    if A == 'Z': return np.full(len(X), Z_OUT)
    ph = np.arctan2(X[:, 1], X[:, 0])-(np.pi/2 if A == 'Y' else 0); D = des[A+'_D']
    J = np.hypot(sh.dpsi(X[:, 2])@c*np.cos(ph), sh.psi(X[:, 2])@c/sh.a*np.sin(ph)); return np.clip(D/np.maximum(J, 1e-9)-KERF, 0, WMAX)
def main_field(a):
    z = np.linspace(-P.L_GRAD/2-.02, P.L_GRAD/2+.02, 1441); Br, Bz = em.field([c for _, c in P.coil_list()], np.full(z.size, a), z); return CubicSpline(z, Br), CubicSpline(z, Bz)
def force_torque(A, shift=(0, 0, 0), tilt=0.):
    F = np.zeros(3); T = np.zeros(3); Bcoil = [c for _, c in P.coil_list()]; peak = 0; Fabs = 0
    for n in ('primary', 'shield'):
        p1, p2 = wires.segs(pat[A][n]); c, s = np.cos(tilt), np.sin(tilt); Ry = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]) if A != 'Y' else np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
        p1, p2 = p1@Ry.T+shift, p2@Ry.T+shift; m = (p1+p2)/2; r = np.hypot(m[:, 0], m[:, 1])
        a = r.mean()
        if np.ptp(r) < 1e-3 and not any(shift) and not tilt: fr, fz = main_field(a); Br, Bz = fr(m[:, 2]), fz(m[:, 2])
        else:  # linearise in r about the mean radius
            d = 4e-3; (r1, z1), (r2, z2) = main_field(a-d), main_field(a+d); w = (r-a+d)/(2*d); Br = r1(m[:, 2])*(1-w)+r2(m[:, 2])*w; Bz = z1(m[:, 2])*(1-w)+z2(m[:, 2])*w
        B = np.c_[Br*m[:, 0]/r, Br*m[:, 1]/r, Bz]; dF = I[A]*np.cross(p2-p1, B); F += dF.sum(0); T += np.cross(m, dF).sum(0)
        q = np.linalg.norm(dF, axis=1); peak = max(peak, (q/np.linalg.norm(p2-p1, axis=1)).max()); Fabs += q.sum()
    return F, T, peak, Fabs
def sphere(R, n=33, m=48):
    x = np.cos(np.pi*(np.arange(n)+.5)/n); x = np.r_[x, 1, -1]; p = np.arange(m)*2*np.pi/m; X, Q = np.meshgrid(x, p); s = np.sqrt(1-X**2); return R*np.stack([s*np.cos(Q), s*np.sin(Q), X], -1).reshape(-1, 3)
def grad_axis(sg, A):
    k = 'XYZ'.index(A); X = np.zeros((2, 3)); X[0, k], X[1, k] = .01, -.01; b = wires.bs(*sg, X)[:, 2]; return (b[0]-b[1])/.02
def leakage(A, sg, b=R_EDDY, nph=16, nz=280, Lz=2*P.L_GRAD):
    """Br from the wires on cylinder b; 2D DFT; perfect-conductor response currents; their gradient in the bore"""
    ph = np.arange(nph)*2*np.pi/nph; z = (np.arange(nz)-nz//2)*Lz/nz; Q, Zg = np.meshgrid(ph, z, indexing='ij')
    X = np.stack([b*np.cos(Q), b*np.sin(Q), Zg], -1).reshape(-1, 3); B = wires.bs(*sg, X); Br = (B[:, 0]*np.cos(Q.ravel())+B[:, 1]*np.sin(Q.ravel())).reshape(Q.shape)
    F = np.fft.fft2(Br)/nph/nz; m = np.fft.fftfreq(nph, 1/nph); k = 2*np.pi*np.fft.fftfreq(nz, Lz/nz); M, KK = np.meshgrid(m, k, indexing='ij'); ak = np.abs(KK)+1e-9; am = np.abs(M)
    den = MU0*ak**2*b*ivp(am, ak*b)*kvp(am, ak*b); psi = np.where((ak > 1e-6), F/den, 0)      # Br_response = -Br  (sheet Br = -mu0 k^2 b I'K' psi)
    pts = sphere(RD, 12, 24); r = np.hypot(pts[:, 0], pts[:, 1]); q = np.arctan2(pts[:, 1], pts[:, 0]); bz = np.zeros(len(pts), complex); z0 = z[0]
    for i in range(nph):
        if am[i, 0] > 5: continue
        R = -MU0*b*ak[i]*iv(am[i, 0], np.outer(r, ak[i]))*kvp(am[i, 0], ak[i]*b)*(1j*KK[i]*psi[i]); bz += np.exp(1j*m[i]*q)*np.sum(R*np.exp(1j*np.outer(pts[:, 2]-z0, KK[i])), 1)
    bz = bz.real; k_ = 'XYZ'.index(A); g = (bz@pts[:, k_])/(pts[:, k_]@pts[:, k_])
    Kj = np.sqrt(np.sum(np.abs(psi)**2*(KK**2+(M/b)**2))*2*np.pi*b*Lz)                          # sqrt(int |K|^2 dA)
    return dict(Br_peak_T_per_A=np.abs(Br).max(), eddy_G=g, K2=Kj**2, eddy_max=np.abs(bz).max())
def analyse(A):
    t0 = time.time(); sg = wires.allsegs(pat[A]); out = {}; k = 'XYZ'.index(A); eta = grad_axis(sg, A); S = eta*1e6
    S3 = sphere(RD); e = (wires.bs(*sg, S3)[:, 2]/eta-S3[:, k])/RD; pl = np.c_[RD*np.cos(np.arange(72)*np.pi/36), RD*np.sin(np.arange(72)*np.pi/36), np.zeros(72)]
    if A == 'Z': pl = np.zeros((41, 3)); pl[:, 2] = np.linspace(-RD, RD, 41)
    ep = (wires.bs(*sg, pl)[:, 2]/eta-pl[:, k])/RD; h = np.zeros(3); h[k] = .004
    lg = {}
    for D in [P.DSV]+[d for d in (.40, .30, .20, .15, .10) if d < .95*P.DSV][:3]:
        Y = np.vstack([sphere(f*D/2, 12, 24) for f in (.5, .8, 1.)]); lg['45cm' if D == P.DSV else f'{round(D*100)}cm'] = round(100*float(np.abs((wires.bs(*sg, Y+h)-wires.bs(*sg, Y-h))[:, 2]/.008/eta-1).max()), 2)
    out.update(eta_uT_m_A=eta*1e6, G_max_mT_m=eta*I[A]*1e3, I_nom_A=I[A], nonlinearity_45cm_sphere_max_pct=100*np.abs(e).max(), nonlinearity_rms_pct=100*np.sqrt((e**2).mean()),
        nonlinearity_45cm_inplane_or_axis_max_pct=100*np.abs(ep).max(), gradient_nonuniformity_max_pct=lg)
    # inductance: targets = one octant's loops, GMR offset for a loop's own strip
    ps = sheets(A); W = []; X = []; Rdc = 0; leng = 0; cop = 0; eddy = 0; ohm = 0; wmin = 1; Lz_circ = 0
    for n, sh, cn in (('primary', ps[0], 'p'), ('shield', ps[1], 's')):
        c = des[f'{A}_c{cn}']
        for l in pat[A][n]:
            l = np.asarray(l); a, b = l[:-1], l[1:]; m = (a+b)/2; w = width(A, sh, c, m); dl = np.linalg.norm(b-a, axis=1); ar = w*T_PLATE if A != 'Z' else np.full(len(w), Z_OUT**2-np.pi*Z_BORE**2/4)
            Rdc += (dl/ar).sum(); leng += dl.sum(); cop += (dl*ar).sum(); wmin = min(wmin, w.min()); ce = m.mean(0); kk = k if A != 'Z' else 2
            i_ = slice(None, None, 5); Bn = sum(wires.bs(*sg, m[i_]*np.r_[1+q/sh.a, 1+q/sh.a, 1]) for q in (4e-3, -4e-3))/2; rn = m[i_, :2]/np.hypot(m[i_, 0], m[i_, 1])[:, None]
            bn = np.sqrt((Bn**2).sum(1)) if A == 'Z' else np.abs((Bn[:, :2]*rn).sum(1)); th = T_PLATE if A != 'Z' else Z_OUT
            eddy += ((w[i_]**3*th*(2*np.pi*1e3*bn)**2/(24*RHO(HOT)))*dl[i_]).sum(); ohm += (RHO(HOT)*dl[i_]/ar[i_]/2).sum()      # W per A^2 peak, at 1 kHz
            if ce[2] < 0 or (A != 'Z' and ce[k] < 0): continue
            g = .2235*(w+(T_PLATE if A != 'Z' else Z_OUT)); rad = np.c_[m[:, :2]/np.hypot(m[:, 0], m[:, 1])[:, None], 0*w]
            for u, wt in ((-.7745966692, 5/18), (0, 8/18), (.7745966692, 5/18)): X.append(m+(b-a)/2*u+rad*g[:, None]); W.append((b-a)*wt)
    L = (2 if A == 'Z' else 4)*neumann(np.vstack(X), np.vstack(W), *sg)
    R20, Rh = RHO(20)*Rdc, RHO(HOT)*Rdc; Irms = FRMS*I[A]; F, T, pk, Fa = force_torque(A); lk = leakage(A, sg); lk45 = leakage(A, sg, P.R_BORE_WARM)
    Vr = I[A]*Rh; slew = (VAMP-Vr)/L*eta
    prim = wires.segs(pat[A]['primary']); lkp = leakage(A, prim)
    out.update(turns=dict(primary=len(pat[A]['primary']), shield=len(pat[A]['shield'])), copper_length_m=leng, copper_mass_kg=cop*8960, narrowest_strip_mm=wmin*1e3, L_uH=L*1e6, R20_mOhm=R20*1e3, Rhot_mOhm=Rh*1e3, T_hot_C=HOT, Rac_over_Rdc_1kHz_own_field=1+eddy/ohm,
        slew_T_m_s_at_2kV=slew, slew_zero_current=VAMP/L*eta, rise_time_us=eta*I[A]/slew*1e6, stored_energy_J=.5*L*I[A]**2, I_rms_A=Irms, power_rms_W=Rh*Irms**2,
        net_force_N=F.tolist(), net_torque_Nm=T.tolist(), peak_line_force_N_per_m=pk, sum_of_abs_force_N=Fa,
        force_1mm_axial_offset_N=force_torque(A, shift=(0, 0, 1e-3))[0].tolist(), force_1mm_radial_offset_N=force_torque(A, shift=(0, 1e-3, 0) if A == 'Y' else (1e-3, 0, 0))[0].tolist(), torque_1mrad_tilt_Nm=force_torque(A, tilt=1e-3)[1].tolist(),
        torque_1mm_axial_offset_Nm=force_torque(A, shift=(0, 0, 1e-3))[1].tolist(),
        leak_Br_peak_warm_bore_uT_at_Gmax=lk45['Br_peak_T_per_A']*I[A]*1e6, leak_Br_peak_cold_shield_uT_at_Gmax=lk['Br_peak_T_per_A']*I[A]*1e6, leak_unshielded_uT=lkp['Br_peak_T_per_A']*I[A]*1e6,
        shielding_factor=lkp['Br_peak_T_per_A']/lk['Br_peak_T_per_A'], eddy_gradient_pct_of_G_cold_shield=100*lk['eddy_G']/eta, eddy_gradient_pct_unshielded=100*lkp['eddy_G']/grad_axis(prim, A), eddy_gradient_pct_of_G_warm_bore=100*lk45['eddy_G']/eta,
        eddy_K2_A2_at_Gmax_cold_shield=lk['K2']*I[A]**2)
    print(A, 'time %.0f'%(time.time()-t0)); return out
def cooling(o):
    """water: every watt into the hollow Z conductors plus dedicated tubes; hydraulics of the Z circuits; plate-to-water conduction"""
    P_ = {A: o[A]['power_rms_W'] for A in 'XYZ'}; tot = sum(P_.values()); q = 40/6e4; mu, rho, cp = 6.5e-4, 992., 4180.
    nc = 8; A_ = np.pi*Z_BORE**2/4; v = 2.; Q = v*A_*nc; Re = rho*v*Z_BORE/mu; f = .3164/Re**.25; dp = f*o['Z']['copper_length_m']/nc/Z_BORE*.5*rho*v**2; hz = .023*Re**.8*4.3**.4*.63/Z_BORE
    area = 2*np.pi*P.R_GX*2*build.LP; flux = (P_['X']+P_['Y'])*.8/area     # about 80 % of the X, Y heat is made in the primaries (narrower strips)
    dTe = P_['X']*.8/area*(3e-3+4e-3)/.8+P_['Y']*.8/area*3e-3/.8+flux*2e-3/.8
    return dict(power_total_W=tot, flow_l_min=40, water_rise_K=tot/(q*rho*cp), z_circuits=nc, z_speed_m_s=v, z_flow_l_min=Q*6e4, z_reynolds=Re, z_pressure_drop_bar=dp/1e5, z_film_dT_K=P_['Z']/(hz*np.pi*Z_BORE*o['Z']['copper_length_m']),
        heat_flux_xy_primary_W_m2=flux, epoxy_dT_X_to_water_K=dTe, k_epoxy_W_mK=.8, note='assumed: 40 l/min total, 8 parallel Z circuits, alumina-filled epoxy 0.8 W/mK, one-dimensional conduction outward through 3 mm gaps to the Z layer')
def hand():
    """by hand: exact on-axis sums, and the textbook Maxwell / Golay scaling"""
    h = {}
    zp = np.array([(l[0][2], np.hypot(l[0][0], l[0][1]), np.sign(l[1][1]*l[0][0]-l[1][0]*l[0][1])) for n in ('primary', 'shield') for l in pat['Z'][n]]); z, a, s = zp.T
    h['Z_ring_sum_uT_m_A'] = 1e6*np.sum(1.5*MU0*s*a*a*z/(a*a+z*z)**2.5); n = len(pat['Z']['primary'])/2
    h['Z_maxwell_pair_same_turns_uT_m_A'] = 1e6*.6413*MU0*n/P.R_GZ**2; pr = np.arange(len(z)) < len(pat['Z']['primary']); h['Z_primary_alone_uT_m_A'] = 1e6*np.sum((1.5*MU0*s*a*a*z/(a*a+z*z)**2.5)[pr]); h['Z_shield_robs_pct'] = 100*(1-h['Z_ring_sum_uT_m_A']/h['Z_primary_alone_uT_m_A'])
    for A in 'XY':
        t = []
        for sh, c in zip(sheets(A), (des[A+'_cp'], des[A+'_cs'])): t.append(2*np.sum(sh.wz*(sh.J@c)*MU0*sh.a*(2*sh.a**2-sh.z**2)/4/(sh.a**2+sh.z**2)**2.5)*1e6/des[A+'_D'])
        h[A+'_sheet_integral_uT_m_A'] = sum(t); h[A+'_primary_alone_uT_m_A'] = t[0]; N = len([l for l in pat[A]['primary'] if len(l)])/4; c = des[A+'_cp']; sh = sheets(A)[0]; Np = np.abs(sh.psi(sh.z)@c).max()/des[A+'_D']
        h[A+'_golay_same_turns_uT_m_A'] = 1e6*.918*MU0*Np/sh.a**2
    # inductance of the Z coil: 2W/I^2 with the field of a pair of thick short solenoids is crude; use slab estimate mu0 N^2 pi a^2 / l per half
    return h
if __name__ == '__main__':
    f = os.path.join(H, 'gradient.json'); o = json.load(open(f)) if os.path.exists(f) else {}
    o['class'] = 'computed from the discrete copper paths in patterns.json by analyse.py unless a key says assumed'
    o['DSV_m'] = P.DSV; o['B0_T'] = P.B0; o['key_note'] = '45cm in a key name means the imaging sphere of diameter DSV_m'
    o['assumed'] = dict(plate_mm=T_PLATE*1e3, kerf_mm=KERF*1e3, max_strip_mm=WMAX*1e3, z_conductor='7x7 mm hollow copper, 4 mm bore', amp_V=VAMP, rms_fraction=FRMS, ac_loss='power uses DC resistance; Rac_over_Rdc_1kHz_own_field is the strip eddy estimate w^3 t (omega B)^2/24 rho in the coil own field')
    for A in 'XYZ': o[A] = analyse(A)
    o['cooling'] = cooling(o); o['hand'] = hand()
    # closed-loop drawing vs series connection: one quadrant's radial link plus return lead 3.5 mm behind, at I
    r = P.R_GX; z0, z1 = .146*LP, .76*LP; q = []
    for sx in (1, -1):
        for sz in (1, -1): q.append(np.array([[sx*r, 0, sz*z0], [sx*r, 0, sz*z1], [sx*(r+.0035), 0, sz*z1], [sx*(r+.0035), 0, sz*z0], [sx*r, 0, sz*z0]])[::sx])
    b = wires.bs(*wires.segs(q), sphere(RD))[:, 2]; o['link_error_X_pct_of_G_R'] = 100*np.abs(b).max()/(o['X']['eta_uT_m_A']*1e-6*RD)
    fl = lambda x: {k: fl(v) for k, v in x.items()} if isinstance(x, dict) else [fl(v) for v in x] if isinstance(x, list) else float('%.5g' % x) if isinstance(x, (float, np.floating)) else x
    json.dump(fl(o), open(f, 'w'), indent=1); import sizes; sizes.run(); print(json.dumps(fl(o), indent=1))
