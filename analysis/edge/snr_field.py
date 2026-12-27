"""Does signal to noise grow in step with field? Ceiling for ANY receive coil round a sphere of tissue (noise from the sphere only), at depth.
Every field a coil outside can make inside is a sum of spherical waves: TE  E = j_n(kr) X_nm, and TM  E = curl(j_n X_nm)/k. They heat a sphere independently, so
SNR^2 = (w M0)^2 sum |B-(point)|^2 / (2 x power lost). Point on the equator, B0 along z. Relaxation and coil noise left out.
Check: sphere centre, only TE n=1 counts, and the formula agrees with Le Ster 2022 (sphere of 76, 1 S/m; exponent 2.13 +- 0.26 over 3 to 11.7 T; their radius is not restated in the text we could open, 7 to 8.5 cm gives 2.1 to 2.2).
Tissue values are textbook brain averages (grey and white), from memory: assumed. Run: python snr_field.py"""
import json, os, numpy as np
from scipy.special import spherical_jn, lpmv, gammaln
C0, MU, G = 2.99792458e8, 4e-7*np.pi, 42.577e6; H = os.path.dirname(os.path.abspath(__file__))
F = np.array([1, 10, 64, 128, 300, 400, 500, 600])*1e6; EPS = np.array([700, 250, 82, 63, 52, 49.5, 48, 47]); SIG = np.array([.13, .22, .40, .45, .55, .59, .63, .67])
def tissue(f, fixed=None): return fixed or (np.exp(np.interp(np.log(f), np.log(F), np.log(EPS))), np.interp(np.log(f), np.log(F), SIG))
def Y(n, m, th): return np.sqrt((2*n+1)/4/np.pi*np.exp(gammaln(n-abs(m)+1)-gammaln(n+abs(m)+1)))*lpmv(abs(m), n, np.cos(th))*(1 if m >= 0 else (-1)**m)
def X(n, m, th, h=1e-5):                                    # vector harmonic r x grad Y / (i sqrt n(n+1)): (theta, phi) parts at phi=0
    dY = (Y(n, m, th+h)-Y(n, m, th-h))/2/h; y = Y(n, m, th); c = 1/np.sqrt(n*(n+1)); return np.array([-c*m*y/np.sin(th), -1j*c*dY]), y
jn = lambda n, z: spherical_jn(n, z)
def psi(n, z): return jn(n, z)+z*spherical_jn(n, z, derivative=True)              # d(z j)/dz
def snr(B0, r, R=.085, fixed=None, nmax=40):
    f = G*B0; w = 2*np.pi*f; e, s = tissue(f, fixed); k = np.sqrt(w*w*MU*8.8541878e-12*e-1j*w*MU*s); k = k if k.imag < 0 else -k; q = np.linspace(R/2000, R, 1200); dq = q[1]-q[0]; tot = 0.; th = np.pi/2; r = max(r, 1e-5)
    for n in range(1, (2 if r < 1e-4 else nmax)+1):
        z = k*q; J = jn(n, z); PE = s*np.sum(np.abs(J)**2*q*q)*dq; T = n*(n+1)*np.abs(J/z)**2+np.abs(psi(n, z)/z)**2; PM = s*np.sum(T*q*q)*dq
        zr = k*r; a, b, c = jn(n, zr), psi(n, zr)/zr, np.sqrt(n*(n+1))*jn(n, zr)/zr; t = 0.
        for m in range(-n, n+1):
            x, y = X(n, m, th); xr = np.array([-x[1], x[0]])                       # rhat x X
            # curl(j X) = i sqrt(n(n+1)) (j/r) Y rhat + (1/r) d(r j)/dr  rhat x X ;  B = k/w times it for TE, k/w j X for TM
            for (Br, Bt, Bp), P in (((1j*c*y, b*xr[0], b*xr[1]), PE), ((0, a*x[0], a*x[1]), PM)): t += abs((Br+0j)-1j*Bp)**2/P    # at phi=0 on the equator x = r, y = phi, z = -theta
        d = t*abs(k/w)**2; tot += d
        if n > 3 and d < 1e-6*tot: break
    return w*B0*np.sqrt(tot)
B = np.array([.064, .25, .55, 1.5, 3, 7, 9.4, 10.5, 11.7, 14]); o = {}
def slope(b1, b2, *a, **k): return float(np.log(snr(b2, *a, **k)/snr(b1, *a, **k))/np.log(b2/b1))
for R in (.0725, .085): print("check: fixed 76, 1 S/m, centre, R %.4f: exponent 3 to 11.7 T %.2f" % (R, slope(3, 11.7, 0, R=R, fixed=(76, 1.))))
for nm, r in (("centre", 0.), ("half way, 4.25 cm", .0425), ("1.5 cm under the surface", .070), ("0.5 cm under the surface", .080)):
    v = [snr(b, r) for b in B]; e = {"%g-%g T" % (a, b): round(slope(a, b, r), 2) for a, b in ((.064, 1.5), (1.5, 3), (3, 7), (7, 11.7), (3, 9.4))}; fx = round(slope(3, 9.4, r, fixed=tissue(128e6)), 2)
    o[nm] = dict(exponent=e, exponent_3_to_9p4_if_tissue_did_not_change=fx, relative_to_1p5T={str(b): round(float(x/v[3]), 3) for b, x in zip(B, v)}); print(nm, e, "tissue frozen at 3 T:", fx)
# mean of the voxel-by-voxel exponent over the whole ball, skin layer of 0.5 cm left out
rr = (np.arange(8)+.5)/8*.080; W = rr**2/np.sum(rr**2); s = {"%g-%g T" % (a, b): round(float(np.sum(W*np.array([slope(a, b, x) for x in rr]))), 2) for a, b in ((1.5, 3), (3, 7), (3, 9.4), (4, 7), (7, 11.7))}; o["mean over all voxels"] = s; print("mean over voxels", s)
json.dump(dict(cls="computed (snr_field.py)", sphere_radius_m=.085, check_exponent_fixed_76_1=dict(ours_R85=round(slope(3, 11.7, 0, fixed=(76, 1.)), 2), le_ster_theory="2.13 +- 0.26", le_ster_measured="1.94 +- 0.16"), points=o), open(os.path.join(H, "snr_field.json"), "w"), indent=1)
