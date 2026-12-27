"""Why pictures went bad at nine in the morning. A 0.15 T magnet with ordinary copper coils is fed from the mains all day. If the supply lets the current
wander between one line of the picture and the next, the spins turn at another speed and every line starts at a wrong angle. That puts false copies of the head beside it.
Source of the story: Mark Haacke, ISMRM interview, p. 5. Modern case: a 0.2 T copper magnet with random wander up to 1.5 ppm (Broche 2019, PMC6639535).
Head slice of this machine's phantom, 1 mm, 256 lines, gradient echo. The wander is random from line to line (assumed; the real pattern at Picker is not told). Mean of 12 draws.
  haunted : signal in the air round the head / mean signal in the head. Spin echo: a wander that is slow against the echo time cancels, so only what changes inside it counts.
  cure 1  : read the frequency before each line without any place-marking, good to 0.05 ppm, and turn the line back (Haacke mapped the shifts; how is not told, so this way is ours)
  cure 2  : no reading; turn each line until the air is darkest (idea of Broche 2017, our own simple version; no receiver noise here, so it works better than it would)
Run: python nine_oclock.py"""
import json, os, sys, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, "../imaging"))
from mri import *
V, ax = head(); iz = np.argmin(np.abs(ax[2]-.03)); L = V[:, :, iz]; N = 256; q = (np.arange(N)-N//2)*1e-3
def idx(a): i = np.round((q-a[0])/.5e-3).astype(int); return np.clip(i, 0, a.size-1), (i >= 0) & (i < a.size)
(ix, kx), (iy, ky) = idx(ax[0]), idx(ax[1]); A = np.where(kx[:, None] & ky[None], L[np.ix_(ix, iy)], 0)
TR, TE, F0 = .1, .010, GAMMA/TP*.15 if GAMMA > 1e8 else GAMMA*.15                       # Hz at 0.15 T
T15 = tissue_at(.15); m = T15[A, 0]*(1-np.exp(-TR/np.maximum(T15[A, 1], 1e-3)))*np.exp(-TE/np.maximum(T15[A, 2], 1e-3)); m = np.where(A > 0, m, 0)
body = m > .05*m.max(); from scipy import ndimage as ndi; body = ndi.binary_fill_holes(body); air = ~ndi.binary_dilation(body, iterations=4); K = np.fft.fft2(m); rng = np.random.default_rng(9)
def level(k): im = np.abs(np.fft.ifft2(k)); return float(np.sqrt(np.mean(im[air]**2))/m[body].mean())
def cure2(k, rounds=8):                                                                  # one line at a time: with the rest fixed, the best angle is a closed form
    p = np.fft.ifft(k, axis=0); im = np.fft.ifft2(k); e = np.exp(2j*np.pi*np.outer(np.arange(N), np.arange(N))/N)/N; a = air.astype(float); P = np.sum(np.abs(p)**2, 0)
    for _ in range(rounds):
        for n in np.argsort(-P)[1:]:                                                     # the strongest line sets the angle all others turn to
            c = np.vdot(p[:, n], (a*im)@e[n].conj())-np.sum(np.abs(p[:, n])**2*a.sum(1))/N**2; t = -c/abs(c) if abs(c) > 0 else 1.
            im += np.outer((t-1)*p[:, n], e[n]); p[:, n] *= t
    return np.fft.fft(p, axis=0)
o = []
for ppm in (.05, .1, .5, 1.5, 5.):
    turn = lambda p: K*np.exp(2j*np.pi*rng.normal(size=N)*p*1e-6*F0*TE)[None]; k = [turn(ppm) for _ in range(12)]; fix = [turn(.05) for _ in range(12)]; mean = lambda ks: float("%.2g" % np.mean([level(x) for x in ks]))
    o.append(dict(wander_ppm_rms=ppm, hz=round(ppm*1e-6*F0, 2), degrees_per_line=round(360*ppm*1e-6*F0*TE, 1), haunted=mean(k), after_cure_1=mean(fix), after_cure_2=mean([cure2(x) for x in k[:2]]) if ppm >= .5 else None)); print(o[-1])
print("still field", "%.2g" % level(K)); json.dump(dict(cls="computed (nine_oclock.py)", field_T=.15, echo_ms=TE*1e3, still_field=float("%.2g" % level(K)), rows=o), open(os.path.join(D, "nine_oclock.json"), "w"), indent=1)
