"""A bright ball on the forehead (our choice of place: the FDA report 9664259 gives none, it says only that a marker close to a coil leaves a ghost half a picture away), a scan taken with half the measurements left out, and where the ball turns up again.
Head from the machine's phantom, plane x = 0 (front-back by head-foot), 1 mm; 16 receive loops in two rings (static Biot-Savart, 4.5 cm radius, 13 cm from the axis: assumed).
The ball: 8 mm, twice as bright as white matter, 1.5 cm off a loop (assumed). Unfolding: least squares (SENSE) with coil maps taken from the 24 x 24 middle of k-space, as a scanner does.
Two ways of leaving out half: every other front-back line; or the same number shifted line by line, so copies move half the picture in BOTH directions (the CAIPIRINHA way).
Our copy comes out dark; the ones on the scanner were taken for metastases. So the place is explained here, the look is not.
Run: python marker_ghost.py"""
import json, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "../imaging"))
from mri import *
from scipy import ndimage as ndi
V, ax = head(); ix = np.argmin(np.abs(ax[0])); L = V[ix]; N, NZ = 256, 176; q, qz = (np.arange(N)-N//2)*1e-3, (np.arange(NZ)-NZ//2)*1e-3     # 176 mm slab head to foot
def idx(a, q): i = np.round((q-a[0])/.5e-3).astype(int); return np.clip(i, 0, a.size-1), (i >= 0) & (i < a.size)
(iy, ky), (iz, kz) = idx(ax[1], q), idx(ax[2], qz); A = np.where(ky[:, None] & kz[None], L[np.ix_(iy, iz)], 0)
s = TAB[:, 0]*(1-np.exp(-.5/TAB[:, 1]))*np.exp(-.015/TAB[:, 2]); s = s/s[NAMES.index("white matter")]; O = s[A]                     # T1-weighted, white matter = 1
Y, Zz = np.meshgrid(q, qz, indexing="ij"); wm = A == NAMES.index("white matter")
# loops
def loop(phi, zc, r=.045, R=.13):
    t = (np.arange(40)+.5)*TP/40; e = np.array([np.cos(phi), np.sin(phi), 0]); u = np.array([-np.sin(phi), np.cos(phi), 0]); w = np.array([0, 0, 1.]); P = R*e+zc*w+r*(np.cos(t)[:, None]*u+np.sin(t)[:, None]*w); d = r*TP/40*(-np.sin(t)[:, None]*u+np.cos(t)[:, None]*w); B = np.zeros((N, NZ, 3)); X = np.stack([0*Y, Y, Zz], -1)
    for p_, d_ in zip(P, d): v = X-p_; B += 1e-7*np.cross(np.broadcast_to(d_, v.shape), v)/(np.maximum((v*v).sum(-1), 1e-4)**1.5)[..., None]
    return B[..., 0]-1j*B[..., 1]
C = np.array([loop(np.pi/2+TP*k/8, zc) for zc in (.03, -.05) for k in range(8)]); C /= np.abs(C[:, wm]).max()
F = lambda x: np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(x, axes=(-2, -1))), axes=(-2, -1)); IF = lambda x: np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(x, axes=(-2, -1))), axes=(-2, -1))
g, gz = np.arange(N)-N//2, np.arange(NZ)-NZ//2
def recon(o, way):
    K = F(C*o); c = np.zeros((N, NZ)); c[N//2-12:N//2+12, NZ//2-12:NZ//2+12] = np.outer(np.hanning(24), np.hanning(24)); low = IF(K*c); S = low/np.sqrt((np.abs(low)**2).sum(0)+1e-12)
    a, b = np.meshgrid(g, gz, indexing="ij"); m = (a % 2 == 0) if way == "lines" else ((a+b) % 2 == 0); D = 2*IF(K*m); sh = (N//2, 0) if way == "lines" else (N//2, NZ//2)
    S2 = np.roll(S, sh, (1, 2)); aa = (np.abs(S)**2).sum(0); dd = (np.abs(S2)**2).sum(0); ab = (S.conj()*S2).sum(0); p, r = (S.conj()*D).sum(0), (S2.conj()*D).sum(0); lam = 1e-3*(aa+dd); return ((dd+lam)*p-ab*r)/((aa+lam)*(dd+lam)-np.abs(ab)**2)
brain = ndi.binary_erosion(np.isin(A, [NAMES.index(k) for k in ("white matter", "grey matter", "CSF")]), iterations=1); o = {}; W = {}
for way in ("lines", "shifted"):
    r0 = recon(O, way); sc = np.median(np.abs(r0[wm])); rows = []
    for zb in np.arange(.0, .061, .005):                                                                                   # the ball at 13 heights on the forehead
        front = np.flatnonzero(A[:, np.argmin(np.abs(qz-zb))] > 0).max(); yb = q[front]+.005; ball = np.hypot(Y-yb, Zz-zb) < .004; r1 = recon(O+2*ball, way); e = (r1-r0)/sc
        y2 = yb-.128; z2 = zb if way == "lines" else zb-.088; spot = np.hypot(Y-y2, Zz-z2) < .0035
        if not brain[spot].mean() > .9: continue
        rows.append((zb*1e3, y2*1e3, z2*1e3, float(np.abs(e[spot]).mean()), float((np.abs(r1)-np.abs(r0))[spot].mean()/sc))); W.setdefault(way, np.abs(r1)/sc)
    R = np.array(rows); print(way, len(R), "of 13 heights put the copy inside the brain\n", R.round(2))
    if len(R): o[way] = dict(heights_with_copy_in_brain=len(R), of=13, copy_moved_mm=[-128, 0 if way == "lines" else -88], copy_strength_white_matter_is_1=[round(float(R[:, 3].min()), 2), round(float(R[:, 3].max()), 2)], brighter_or_darker=[round(float(R[:, 4].min()), 2), round(float(R[:, 4].max()), 2)])
print(json.dumps(o)); print("grey against white here:", s[NAMES.index("grey matter")]-1)
json.dump(dict(cls="computed (marker_ghost.py)", **o), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "marker_ghost.json"), "w"), indent=1)
if len(sys.argv) > 1:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; f, a = plt.subplots(1, len(W), figsize=(12, 5)); [x.imshow(np.clip(W[k], 0, 1.6).T, origin="lower", cmap="gray") for x, k in zip(np.atleast_1d(a), W)]; plt.savefig(sys.argv[1], dpi=70)
