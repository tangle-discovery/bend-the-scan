"""Take one real small feature out of the head and ask what the data still say about it. No reconstruction is run. Our own sum on one phantom slice with one receive coil; two crude models, not proven limits for a real head (for those see arXiv 2605.13146, also one simulated coil).
d' is the distance, in noise standard deviations, between the k-space of the head with the feature and the head without it.
  known   : best possible observer, told the rest of the head, the place and the shape: no reader of these data can do better, so this is a ceiling. d'^2 = sum over measured samples |dK|^2 / sigma^2
  texture : same, but the anatomy round it is not known, only its typical power at each fineness (from this head). Adds that power to the noise. Harsh, and not a proven floor.
Then: how large d' must be if the place is not known (search over as many feature-sized spots as the slice holds), 90 % right.
Masks as in the fastMRI challenge: every R-th line plus a full centre, 8 % at R=4, 4 % at R=8. One receive coil, body coil noise. Run: python lost_feature.py"""
import os, sys, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "../imaging"))
from mri import *; import seq, scan
from scipy import ndimage as ndi
from scipy.stats import norm
p = seq.PROT["T1w"]; N = p["N"]; V, ax = head(); sgK, info = noise(p, RF_ETA())
z0 = np.argmin(np.abs(ax[2])); S = V[:, :, z0]; wm = NAMES.index("white matter")
# features: islands of other tissue wholly inside white matter in this slice
lab, n = ndi.label(S != wm); C = []
for i in range(1, n+1):
    m = lab == i; a = m.sum()*.25
    if 1.5 <= a <= 60:
        ring = ndi.binary_dilation(m, iterations=2) & ~m; t = np.bincount(S[m]).argmax()
        if (S[ring] == wm).all(): C.append((float(a), NAMES[t], i))
C.sort(); print(len(C), "islands (mm2, tissue):", [c[:2] for c in C])
DV = 2.5e-7*.625e-3/((p["fov"]/N)**2*p["thick"]); zz = (np.arange(16)-7.5)*.625e-3        # spins fill 10 mm; the pulse picks its 5 mm
def kspace(i, j, L):                                      # k-space is a sum over spins, so a difference needs only the spins that changed
    x = np.repeat(ax[0][i], 16); y = np.repeat(ax[1][j], 16); T = np.repeat(TAB[L], 16, axis=0); z = np.tile(zz, len(i)); k = T[:, 0] > 0
    return scan.acquire(p, "axial", [x[k], y[k], z[k]], T[k], scan.IDEAL, dv=DV, stored=False) if k.any() else 0.
i_, j_ = np.nonzero(S); K0 = kspace(i_, j_, S[i_, j_]); I0 = scan.picture(K0)
ky = np.arange(N)-N//2; kx = ky; KR = np.hypot(*np.meshgrid(kx, ky)).astype(int)
P = np.bincount(KR.ravel(), (np.abs(K0)**2).ravel())/np.bincount(KR.ravel()); PK = P[KR]             # radial power of this head's own picture
def mask(R):
    if R == 1: return np.ones(N, bool)
    m = (np.arange(N) % R) == 0; c = int(round(N*(.08 if R <= 4 else .04))); m[N//2-c//2:N//2-c//2+c] = True; return m
from scipy.integrate import quad
def need(M, pc=.9):                                       # d' for the right spot to beat M-1 empty ones with probability pc
    f = lambda d: quad(lambda x: norm.pdf(x-d)*norm.cdf(x)**(M-1), -8, d+9, limit=200)[0]
    a, b = 0., 12.
    for _ in range(40): c = (a+b)/2; a, b = (c, b) if f(c) < pc else (a, c)
    return a
brain = np.isin(S, [NAMES.index(q) for q in ("white matter", "grey matter")]).sum()*.25
q = I0[np.abs(I0) > 0]; X = np.round((pix(N, p["fov"]/N)-ax[0][0])/.5e-3).astype(int); Y = np.round((pix(N, p["fov"]/N)-ax[1][0])/.5e-3).astype(int); GX, GY = np.meshgrid(np.clip(X, 0, S.shape[0]-1), np.clip(Y, 0, S.shape[1]-1))
core = ndi.binary_erosion(S == wm, iterations=5)[GX, GY]; WMS = float(np.median(I0[core])/(sgK/N)); print("white matter signal to noise", round(WMS, 1), core.sum())
COILS = dict(body_coil=(sgK, WMS), head_array=(sgK*WMS/40, 40.))                                 # white matter signal to noise 40: assumed for a close-fitting head array
out = []
for a, t, i in C:
    ii, jj = np.nonzero(lab == i); D = kspace(ii, jj, S[ii, jj])-kspace(ii, jj, np.full(ii.size, wm)); nd = need(int(brain/a))
    row = dict(area_mm2=a, across_mm=round(2*np.sqrt(a/np.pi), 1), tissue=t, need_dprime_place_unknown=round(nd, 2), change_in_picture_rms=float("%.2g" % (np.linalg.norm(D)/np.linalg.norm(K0))))
    for nm, (sg, w) in COILS.items():
        for R in (1, 2, 4, 8, 16):
            m = mask(R); e = np.abs(D[m])**2; dk = np.sqrt(e.sum())/sg; dt = np.sqrt((e/(sg**2+PK[m]/2)).sum())
            row["%s_R%d" % (nm, R)] = dict(lines=int(m.sum()), known=round(float(dk), 2), texture=round(float(dt), 2), in_the_data=bool(dk > nd), lost_when_white_matter_snr_below=round(float(w*nd/dk), 1))
    out.append(row); print(a, row["across_mm"], "mm need %.2f" % nd, {k: (v["known"], v["texture"], v["lost_when_white_matter_snr_below"]) for k, v in row.items() if isinstance(v, dict)})
json.dump(dict(cls="computed (lost_feature.py)", protocol="T1w spin echo 1 x 1 x 5 mm, 128 s", sigma_k=float(sgK), white_matter_snr=WMS, slice_brain_mm2=float(brain), rows=out), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lost_feature.json"), "w"), indent=1)
