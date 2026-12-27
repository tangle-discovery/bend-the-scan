"""Discrete-conductor magnetostatics: exact straight-segment Biot-Savart (numba). No stream function here."""
import json, os, numpy as np
from numba import njit, prange
H = os.path.dirname(os.path.abspath(__file__))
@njit(parallel=True, fastmath=True, cache=True)
def bs(P1, P2, X):
    out = np.zeros((X.shape[0], 3))
    for i in prange(X.shape[0]):
        bx = by = bz = 0.
        for j in range(P1.shape[0]):
            ax, ay, az = X[i,0]-P1[j,0], X[i,1]-P1[j,1], X[i,2]-P1[j,2]
            cx, cy, cz = X[i,0]-P2[j,0], X[i,1]-P2[j,1], X[i,2]-P2[j,2]
            na = np.sqrt(ax*ax+ay*ay+az*az); nc = np.sqrt(cx*cx+cy*cy+cz*cz)
            f = (na+nc)/(na*nc*(na*nc+ax*cx+ay*cy+az*cz))
            bx += (ay*cz-az*cy)*f; by += (az*cx-ax*cz)*f; bz += (ax*cy-ay*cx)*f
        out[i,0], out[i,1], out[i,2] = bx*1e-7, by*1e-7, bz*1e-7
    return out
def segs(loops):
    a = [np.asarray(l) for l in loops]
    return np.vstack([l[:-1] for l in a]), np.vstack([l[1:] for l in a])
def load():
    return json.load(open(os.path.join(H, 'patterns.json')))
def allsegs(coil):
    p = segs(coil['primary']); s = segs(coil['shield']); return np.vstack([p[0], s[0]]), np.vstack([p[1], s[1]])
