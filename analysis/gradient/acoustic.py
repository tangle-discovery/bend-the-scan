"""Gradient-tube vibration and bore noise. Semi-analytic finite elements (8-node rings, azimuthal harmonic m) for the epoxy tube,
driven by the computed J x B on all six windings, then the sound field of an open duct whose wall moves with the tube's inner face.
Stiffness, loss and wall coupling are ASSUMED; the band in the output comes from varying them."""
import sys, os, json, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from design import *; import build
from scipy.special import jv, jvp
NM = 40; RI, RO, LT = P.R_GX-.007, P.R_SZ+.008, P.L_GRAD/2; R1_, R2_ = P.R_GZ+.007, P.R_SX-.004; AB = P.R_PATIENT; C0, RHO0 = 343., 1.2
def tube(m, E1=20e9, E2=10e9, rho1=3500., rho2=1900., nu=.3, nz=36):
    """layers: windings (E1) / filled epoxy (E2) / windings (E1). Half length; returns nodes, K, M, free dofs"""
    re = np.r_[np.linspace(RI, R1_, 3), np.linspace(R1_, R2_, 4)[1:], np.linspace(R2_, RO, 3)[1:]]; ze = np.linspace(0, LT, nz+1); nr = len(re)-1
    ids = {}; X = []; nid = lambda i, j: ids.setdefault((i, j), len(ids)); rr = np.interp(np.arange(2*nr+1)/2, np.arange(nr+1), re); zz = np.interp(np.arange(2*nz+1)/2, np.arange(nz+1), ze)
    el = np.array([[nid(2*i+a, 2*j+b) for a, b in ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1))] for i in range(nr) for j in range(nz)]); X = np.array([(rr[i], zz[j]) for (i, j) in ids]); lay = np.repeat(np.arange(nr), nz)
    x, w = np.polynomial.legendre.leggauss(3); K = 0; M = 0; xi = np.array([-1, 1, 1, -1, 0, 1, 0, -1.]); et = np.array([-1, -1, 1, 1, -1, 0, 1, 0.]); rc = X[el, 0].mean(1); stiff = (rc < R1_) | (rc > R2_)
    E = np.where(stiff, E1, E2); rho = np.where(stiff, rho1, rho2); la, mu = E*nu/(1+nu)/(1-2*nu), E/2/(1+nu)
    D = np.zeros((len(el), 6, 6)); D[:, :3, :3] = la[:, None, None]; D[:, range(3), range(3)] += 2*mu[:, None]; D[:, range(3, 6), range(3, 6)] = mu[:, None]
    for a, wa in zip(x, w):
        for b, wb in zip(x, w):
            c = np.arange(8) < 4; N = np.where(c, (1+a*xi)*(1+b*et)*(a*xi+b*et-1)/4, np.where(xi == 0, (1-a*a)*(1+b*et)/2, (1+a*xi)*(1-b*b)/2))
            dN = np.array([np.where(c, xi*(1+b*et)*(2*a*xi+b*et)/4, np.where(xi == 0, -a*(1+b*et), xi*(1-b*b)/2)), np.where(c, et*(1+a*xi)*(2*b*et+a*xi)/4, np.where(xi == 0, (1-a*a)*et/2, -b*(1+a*xi)))])
            J = np.einsum('ga,eai->egi', dN, X[el]); G = np.linalg.solve(J, np.broadcast_to(dN, (len(el), 2, 8))); dt = np.abs(np.linalg.det(J)); r = X[el, 0]@N
            B = np.zeros((len(el), 6, 24)); nr_ = N/r[:, None]; B[:, 0, 0::3] = G[:, 0]; B[:, 1, 0::3] = nr_; B[:, 1, 1::3] = m*nr_; B[:, 2, 2::3] = G[:, 1]; B[:, 3, 0::3] = G[:, 1]; B[:, 3, 2::3] = G[:, 0]; B[:, 4, 0::3] = -m*nr_; B[:, 4, 1::3] = G[:, 0]-nr_; B[:, 5, 1::3] = G[:, 1]; B[:, 5, 2::3] = -m*nr_
            q = wa*wb*dt*r*(np.pi if m else 2*np.pi); K = K+np.einsum('e,eki,ekl,elj->eij', q, B, D, B, optimize=True); n = np.zeros((3, 24)); [n.__setitem__((i, slice(i, None, 3)), N) for i in range(3)]; M = M+np.einsum('e,ij->eij', q*rho, n.T@n)
    dof = (el[:, :, None]*3+np.arange(3)).reshape(len(el), 24); r_, c_ = np.repeat(dof, 24, 1).ravel(), np.tile(dof, (1, 24)).ravel(); nd = 3*len(X); mk = lambda A: sp.csr_matrix((A.ravel(), (r_, c_)), (nd, nd))
    fx = np.zeros(nd, bool); s = np.where(X[:, 1] < 1e-9)[0]
    if m: fx[3*s+2] = True
    else: fx[3*s] = True; fx[1::3] = True          # no torsion
    return X, mk(K), mk(M), np.where(~fx)[0]
def load(A, X):
    """nodal forces per ampere: fr = Jphi Bz, fphi = Jz Br, fz = -Jphi Br"""
    des = np.load(os.path.join(H, 'design.npz')); c = build.CFG[A]; ax = 'Z' if A == 'Z' else 'X'; F = np.zeros(3*len(X)); m = 0 if A == 'Z' else 1; C = [q for _, q in P.coil_list()]
    for a, L, k in ((c['a'], build.LP, 'p'), (c['b'], build.LS, 's')):
        sh = Sheet(ax, a, L, len(des[f'{A}_c{k}']), 0); co = des[f'{A}_c{k}']/des[A+'_D']; Br, Bz = em.field(C, np.full(NZ, a), sh.z); Jp = sh.J@co; Jz = sh.psi(sh.z)@co/a*(m > 0); q = sh.wz*a*(np.pi if m else 2*np.pi)
        rs = np.unique(np.round(X[:, 0], 9)); i = np.searchsorted(rs, a)-1; t = (a-rs[i])/(rs[i+1]-rs[i])
        for r, w in ((rs[i], 1-t), (rs[i+1], t)):
            nd = np.where(np.abs(X[:, 0]-r) < 1e-8)[0]; nd = nd[np.argsort(X[nd, 1])]; zn = X[nd, 1]; j = np.clip(np.searchsorted(zn, sh.z)-1, 0, len(zn)-2); s = (sh.z-zn[j])/(zn[j+1]-zn[j])
            for d, f in enumerate((Jp*Bz, Jz*Br, -Jp*Br)): np.add.at(F, 3*nd[j]+d, w*q*f*(1-s)); np.add.at(F, 3*nd[j+1]+d, w*q*f*s)
    return F
def noise(A, freq, eta=.05, dl=.04, **kw):
    """rms pressure amplitude (Pa per ampere) over the head region against frequency, and the mode list"""
    m = 0 if A == 'Z' else 1; X, K, M, fr = tube(m, **kw); F = load(A, X)[fr]; K_, M_ = K[fr][:, fr].tocsc(), M[fr][:, fr].tocsc(); w2, V = spl.eigsh(K_, NM, M_, sigma=(2*np.pi*200)**2*-1, which='LM'); f = np.sqrt(np.abs(w2))/2/np.pi
    inn = np.where(np.abs(X[:, 0]-RI) < 1e-9)[0]; inn = inn[np.argsort(X[inn, 1])]; full = np.zeros(3*len(X)); U = np.zeros((len(inn), NM))
    for i in range(NM): full[:] = 0; full[fr] = V[:, i]; U[:, i] = full[3*inn]
    g = V.T@F; n = 512; Lz = 8.; z = (np.arange(n)-n//2)*Lz/n; k = 2*np.pi*np.fft.fftfreq(n, Lz/n); out = []; umax = []
    ui = np.array([np.where(np.abs(z) <= LT, np.interp(np.abs(z), X[inn, 1], U[:, i]), 0)*(1 if m else np.sign(z)) for i in range(NM)]); r = AB*np.array([0, 1, 2, 3])/6; sel = np.abs(z) < AB/2
    for fq in freq:
        w = 2*np.pi*fq; q = g/((2*np.pi*f)**2*(1+1j*eta)-w*w); u = q@ui; k0 = w/C0*(1-1j*dl); kr = np.sqrt(k0**2-k**2+0j); uk = np.fft.fft(u); umax.append(np.abs(u).max())
        p = np.array([np.fft.ifft(RHO0*w*w*uk*jv(m, kr*x)/(kr*jvp(m, kr*AB)))[sel] for x in r]); out.append(np.sqrt((np.abs(p)**2).mean()*(.5 if m else 1)))
    return np.array(out), np.array(umax), f
def aweight(f): f = np.maximum(f, 1.); a = 12194**2*f**4/((f*f+20.6**2)*np.sqrt((f*f+107.7**2)*(f*f+737.9**2))*(f*f+12194**2)); return 20*np.log10(a)+2
db = lambda p_amp: 20*np.log10(np.maximum(p_amp, 1e-12)/np.sqrt(2)/2e-5)
def spectrum(wave, TR, fmax=5000.):
    """line amplitudes of a piecewise linear waveform (ms, mT/m) repeated every TR ms"""
    t = np.arange(0, TR, .02); q = np.asarray(wave, float); y = np.interp(t, q[:, 0]-q[0, 0]+1, q[:, 1], left=0, right=0); Y = 2*np.abs(np.fft.rfft(y))/len(t); f = np.fft.rfftfreq(len(t), .02e-3); i = (f > 20) & (f < fmax); return f[i], Y[i]
if __name__ == '__main__':
    fq = np.arange(100, 4001, 30.); eta = {A: 1/float(np.load(os.path.join(H, 'design.npz'))[A+'_D'])*1e3 for A in 'XYZ'}      # mT/m per A
    var = dict(nominal={}, soft=dict(E1=12e9, E2=5e9), stiff=dict(E1=35e9, E2=16e9), low_loss=dict(eta=.02, dl=.02), high_loss=dict(eta=.10, dl=.08)); R = {n: {A: noise(A, fq, **k) for A in 'XYZ'} for n, k in var.items()}
    S = json.load(open(os.path.join(H, '../imaging/sequences.json')))['sequences']; out = {'class': 'computed response (acoustic.py) of an ASSUMED tube: E 20/10 GPa, loss 0.05, density 3500/1900; wall of the patient bore moves with the tube'}
    out['tube_modes_Hz'] = {A: [round(float(x)) for x in np.sort(R['nominal'][A][2]) if 20 < x < 4000][:8] for A in 'XZ'}
    def epi(n, A, f0, G=40., ts=.2):         # trapezoid read-out train, rise time ts ms
        y = [(h*f0, abs(4*G/np.pi/h*np.sinc(h*f0*ts*1e-3))) for h in (1, 3, 5) if h*f0 < 4000]; L = [db(np.interp(f, fq, R[n][A][0])/eta[A]*a)+aweight(f) for f, a in y]; return 10*np.log10(sum(10**(l/10) for l in L))
    def seqdb(n, s):
        tot = 0; T = min(s['TR'], 50.)       # interleaved slices: one shot every 50 ms at most
        for A, w in (('X', 'gx'), ('Y', 'gy_max'), ('Z', 'gz')): f, a = spectrum(s[w], T); L = db(np.interp(f, fq, R[n][A][0])/eta[A]*a*(.58 if A == 'Y' else 1))+aweight(f); tot += (10**(L/10)).sum()
        return 10*np.log10(tot)
    fr = [400, 500, 600, 700, 800, 900, 1000, 1200]; out['epi_40mTm_dBA'] = {A: {n: {f: round(float(epi(n, A, f)), 1) for f in fr} for n in var} for A in 'XYZ'}
    names = list(S) if isinstance(S, dict) else range(len(S)); out['sequences_dBA_one_shot_per_50ms'] = {str(s): {n: round(float(seqdb(n, S[s])), 1) for n in var} for s in names}
    allv = [v for A in 'XYZ' for n in var for v in out['epi_40mTm_dBA'][A][n].values()]; nom = [v for A in 'XYZ' for v in out['epi_40mTm_dBA'][A]['nominal'].values()]; d = [out['epi_40mTm_dBA'][A][n][f]-out['epi_40mTm_dBA'][A]['nominal'][f] for A in 'XYZ' for n in var for f in fr]
    model = 6.; sp_ = float(np.sqrt(np.mean(np.square(d))/.8)); band = 2*float(np.hypot(sp_, model)); out['headline'] = dict(epi_worst_nominal_dBA=max(nom), epi_median_nominal_dBA=float(np.median(nom)), spread_of_material_cases_rms_dB=sp_, model_form_1sigma_dB_assumed=model, band_2sigma_dB=band,
        published='1.5 T EPI: 123 dB peak, 115 dB SPL line at 1 kHz (refs/published.json spec_noise_15)', wall_motion_um_per_40mTm_peak={A: float(1e6*np.max(R['nominal'][A][1][(fq > 300) & (fq < 1500)])*40/eta[A]) for A in 'XYZ'})
    np.savez_compressed(os.path.join(H, 'acoustic.npz'), f=fq, **{f'{n}_{A}_Pa_per_mTm': R[n][A][0]/eta[A] for n in var for A in 'XYZ'}); json.dump(out, open(os.path.join(H, 'acoustic.json'), 'w'), indent=1); print(json.dumps(out)[:5000])
