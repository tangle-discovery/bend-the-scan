"""Field inside or on the surface of a winding pack without the lumpy-filament error of plain Gauss sums.
Near a ring the field is that of a straight wire plus a mild (logarithmic) remainder. So: integrate
(ring - straight wire) by Gauss, and add the straight rectangular bar in closed form."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np; from em import ring, pack_nodes, MU0
def _G(u, v):
    q = u*u+v*v; return .5*v*np.log(np.where(q > 0, q, 1.))+u*np.arctan2(v*np.sign(np.where(u == 0, 1, u)), np.abs(u))
def pack_field(k, r, z, m=None, n=6):
    """(Br, Bz) of pack k = (r1,r2,z1,z2,NI) at points r > 0, z, anywhere including inside."""
    r = np.asarray(r, float); z = np.asarray(z, float); s = r.shape; r = r.ravel(); z = z.ravel(); r1, r2, z1, z2, NI = k; m = m or (3, max(6, int(1.5*(z2-z1)/(r2-r1)))); J = NI/((r2-r1)*(z2-z1))
    R = np.linspace(r1, r2, m[0]+1); Z = np.linspace(z1, z2, m[1]+1); br = np.zeros(r.size); bz = br*0
    for i in range(m[0]):
        for j in range(m[1]):
            a, h, w = pack_nodes((R[i], R[i+1], Z[j], Z[j+1], NI/m[0]/m[1]), n, n); u = a-r[:, None]; v = z[:, None]-h; q = np.maximum(u*u+v*v, 1e-16)
            x, y = ring(a, h, r[:, None], z[:, None]); br += (x-MU0/2/np.pi*v/q)@w; bz += (y-MU0/2/np.pi*u/q)@w
    U = (r1-r, r2-r); W = (z-z2, z-z1); c = MU0*J/2/np.pi
    bz += c*(_G(U[1], W[1])-_G(U[0], W[1])-_G(U[1], W[0])+_G(U[0], W[0]))
    br += c*(_G(W[1], U[1])-_G(W[0], U[1])-_G(W[1], U[0])+_G(W[0], U[0]))
    return br.reshape(s), bz.reshape(s)
def total(P, r, z, **kw): x = [pack_field(k, r, z, **kw) for k in P]; return sum(a for a, _ in x), sum(b for _, b in x)
def edge(k, n=61):
    r1, r2, z1, z2, _ = k; t = np.linspace(0, 1, n); a = r1+t*(r2-r1); b = z1+t*(z2-z1); f = np.full(n, 1.)
    return np.r_[np.c_[f*r1, b], np.c_[f*r2, b], np.c_[a, f*z1], np.c_[a, f*z2]]
def peak(P, i):
    e = edge(P[i]); b = np.hypot(*total(P, e[:, 0], e[:, 1])); j = b.argmax(); return b[j], e[j]
if __name__ == '__main__':
    from params import *; import json; C = coil_list(); P = [k for _, k in C]; fem = json.load(open(os.path.dirname(os.path.abspath(__file__))+'/fem.json'))['fem'][-1]['Bpk']
    for i, (n, _) in enumerate(C):
        if '-' not in n: print(n, 'ring-minus-bar %.4f'%peak(P, i)[0], 'FEM %.4f'%fem[n.replace('+', '')])
