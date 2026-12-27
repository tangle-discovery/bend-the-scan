"""Who pulls whom. Lengthwise force on every coil from every other coil, one pair at a time -> pairs.json
Two codes: ring-to-ring sums with exact elliptic integrals (em.field, Gauss nodes), and a second route that never uses a field: F = I1 I2 dM/dz,
the slope of the mutual inductance from Maxwell's formula, with its own midpoint grid. Newton's third law is a third check. + means towards +z."""
import sys,os,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+'/..',H]
import numpy as np; from scipy.special import ellipk,ellipe; from em import field,pack_nodes; from params import coil_list,I_OP
C=coil_list(I_OP); N=[c[0] for c in C]; K=[tuple(c[1:]) if len(c)>2 else c[1] for c in C]; MU=4e-7*np.pi
def F_field(a,b,n=(8,16)):
    """force on a from b: I dl x B"""
    r1,r2,z1,z2,NI=K[a]; u,v=(np.polynomial.legendre.leggauss(q) for q in n); R,Z=np.meshgrid((r1+r2)/2+(r2-r1)/2*u[0],(z1+z2)/2+(z2-z1)/2*v[0],indexing='ij'); W=np.outer(u[1],v[1])/4*NI
    return float(-np.sum(W*field([K[b]],R,Z,8,16)[0]*2*np.pi*R))
def M(a,b,z):
    k2=4*a*b/((a+b)**2+z**2); k=np.sqrt(k2); return MU*np.sqrt(a*b)*((2/k-k)*ellipk(k2)-2/k*ellipe(k2))
def F_mutual(a,b,nr=10,nz=24,h=2e-4):
    def g(k): r1,r2,z1,z2,NI=K[k]; r=r1+(np.arange(nr)+.5)*(r2-r1)/nr; z=z1+(np.arange(nz)+.5)*(z2-z1)/nz; R,Z=np.meshgrid(r,z,indexing='ij'); return R.ravel(),Z.ravel(),NI/nr/nz
    ra,za,ia=g(a); rb,zb,ib=g(b); d=za[:,None]-zb; return float(ia*ib*np.sum(M(ra[:,None],rb,d+h)-M(ra[:,None],rb,d-h))/2/h)
if __name__=='__main__':
    n=len(K); A=np.zeros((n,n)); B=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            if i!=j: A[i,j]=F_field(i,j)/1e3; B[i,j]=F_mutual(i,j)/1e3
    big=np.abs(A)>1; d=float(np.max(np.abs(A-B)[big]/np.abs(A)[big])); newton=float(np.max(np.abs(A+A.T))); m=json.load(open(H+'/magnet.json'))['coils']; tot=A.sum(1); td=float(max(abs(tot[i]-m[N[i]]['Fz_kN']) for i in range(n)))
    ix=N.index; mains=[i for i,q in enumerate(N) if q[0]=='M']; out={}
    for q in ('M1+','M2+','M3+','S1+'):
        i=ix(q); out[q]=dict(total_kN=round(tot[i],1),from_main_coils_kN=round(A[i,mains].sum(),1),from_shield_twin_kN=round(A[i,ix('S1-')],1) if q=='S1+' else None,from_all_shields_kN=round(sum(A[i,k] for k,w in enumerate(N) if w[0]=='S'),1),pairs_kN={N[j]:round(A[i,j],1) for j in range(n) if j!=i})
    json.dump(dict(what='lengthwise force on each coil from each other coil, kN, + is away from the centre for these + coils',cls='computed',amp_turns={q:round(k[4]) for q,k in zip(N,K)},on=out,checks=dict(second_route_worst_fraction=round(d,5),newton_third_law_worst_kN=round(newton,4),sum_against_magnet_json_worst_kN=round(td,3))),open(H+'/pairs.json','w'),indent=1)
    print('on \\ from',*[f'{q:>8}' for q in N]); [print(f'{N[i]:>9}',*[f'{x:8.1f}' for x in A[i]],f'  sum {tot[i]:8.1f}') for i in range(n)]; print('second route worst',d,'newton kN',newton,'vs magnet.json kN',td)
