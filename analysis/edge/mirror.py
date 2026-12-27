"""Which way round does the picture come out? Same head, this machine's own encoding code. The place of a spin is read from how the small
position-marking fields (gradients) add to the main field. What counts is their sign AGAINST the main field, not which way the spins turn:
  field reversed, gradient settings unchanged : gradients now oppose the field where they used to add, so x, y and z all change sign
  field reversed, gradient settings reversed  : spins still turn the other way, but the picture is right again. This is the cure in FDA report 2036074
  one pair of leads swapped                   : one direction changes sign
Spins are followed in the frame that turns with them, whichever way they turn; the receiver reads that sense. Run: python mirror.py"""
import json, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "../imaging"))
from mri import *; import seq, scan
p = seq.PROT["page"]; V, ax = head(); q = (np.arange(256)-127.5)*1e-3; Z = (np.arange(20)-9.5)*.5e-3; o = {}
def lab(x, y, z): i = [np.round((c-a[0])/.5e-3).astype(int) for c, a in zip((x, y, z), ax)]; k = np.all([(a >= 0) & (a < v.size) for a, v in zip(i, ax)], 0); L = np.zeros(x.size, np.uint8); L[k] = V[i[0][k], i[1][k], i[2][k]]; return L
def scan_(w0, field=1, gx=1, gy=1, gz=1):
    """a machine that THINKS it takes slice w0. field, gx, gy, gz are signs. |B0 + G.r| - |B0| = field*(gx Gx x + gy Gy y + gz Gz z): that product is all the spins report."""
    sx, sy, sz = field*gx, field*gy, field*gz; c = [a.ravel() for a in np.meshgrid(q, q, sz*w0+Z, indexing="ij")]; L = lab(*c); k = TAB[L, 0] > 0; r = [a[k] for a in c]; T = TAB[L[k]].copy(); T[:, 4] = 0
    M = scan.Machine(dict(x=lambda x, y, z: sx*x, y=lambda x, y, z: sy*y, z=lambda x, y, z: sz*z)); return scan.acquire(p, "axial", r, T, M, w0, dv=1., stored=False)
w = .030; right, reversed_, cured, other, swapped = scan_(w), scan_(w, -1), scan_(w, -1, -1, -1, -1), scan_(-w), scan_(w, 1, -1); I = {k: scan.picture(v) for k, v in dict(right=right, rev=reversed_, cured=cured, other=other, swap=swapped).items()}
flip = lambda im, ax_: np.roll(np.flip(im, ax_), 1, ax_); r = lambda a, b: float(np.linalg.norm(a-b)/np.linalg.norm(b)); cc = lambda a, b: float(np.corrcoef(a.ravel(), b.ravel())[0, 1])
o = dict(field_reversed_vs_slice_at_minus_z_turned_both_ways=r(I["rev"], flip(flip(I["other"], 0), 1)), field_and_gradients_reversed_vs_right_picture=r(I["cured"], I["right"]), swapped_leads_vs_mirrored_picture=r(I["swap"], flip(I["right"], 1)), total_signal_ratio_swapped=float(np.sum(I["swap"]**2)/np.sum(I["right"]**2)), likeness_of_head_to_its_own_mirror_image=cc(I["right"], flip(I["right"], 1)))
o = {k: float("%.3g" % v) for k, v in o.items()}; print(o); json.dump(dict(cls="computed (mirror.py)", reason="the sign of the gradients against the main field; the sense in which the spins turn does not matter by itself", **o), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mirror.json"), "w"), indent=1)
