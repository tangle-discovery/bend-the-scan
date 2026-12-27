"""What holds a coil where it is: the pull of the other coils on it, and how that pull changes when it is nudged. -> hold.json
Rigid coils, fixed current. The field of the others obeys Laplace inside the coil, so its three stiffnesses add to zero (Earnshaw):
sideways stiffness is minus half the lengthwise one. No coil can hold itself in every direction. Steel must.
Checked two ways: the lengthwise force against magnet.json, the sideways stiffness by a direct 3D line integral."""
import sys,os,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+'/..',H]
import numpy as np; from em import field; from params import coil_list,I_OP
C=coil_list(I_OP); N=[c[0] for c in C]; K=[c[1] if len(c)==2 else tuple(c[1:]) for c in C]; g=9.80665
def nodes(k,dz=0,n=(10,20)):
    r1,r2,z1,z2,NI=K[k]; a,b=(np.polynomial.legendre.leggauss(q) for q in n); R,Z=np.meshgrid((r1+r2)/2+(r2-r1)/2*a[0],(z1+z2)/2+(z2-z1)/2*b[0]+dz,indexing='ij'); return R.ravel(),Z.ravel(),(np.outer(a[1],b[1])/4*NI).ravel(),[c for i,c in enumerate(K) if i!=k]
def Fz(k,dz=0): R,Z,I,o=nodes(k,dz); return float(-np.sum(I*field(o,R,Z,8,16)[0]*2*np.pi*R))
def Fy(k,dy,n=96):
    """sideways force on the coil moved dy: I dl x B around every ring, 3D"""
    R,Z,I,o=nodes(k,0,(6,12)); p=(np.arange(n)+.5)/n*2*np.pi; x=R[:,None]*np.cos(p); y=R[:,None]*np.sin(p)+dy; r=np.hypot(x,y); br,bz=field(o,r,np.broadcast_to(Z[:,None],r.shape),6,12)
    return float(np.sum(I[:,None]*(-(-R[:,None]*np.sin(p))*bz)*2*np.pi/n))          # (dl x B)_y = dlz Bx - dlx Bz
m=json.load(open(H+'/magnet.json'))['coils']; out={}
for k,n in enumerate(N):
    h=1e-3; f0=Fz(k); kz=(Fz(k,h)-Fz(k,-h))/2/h; ky=(Fy(k,h)-Fy(k,-h))/2/h
    out[n]=dict(pull_t=round(f0/1e3/g,2),along_kg_per_mm=round(kz/g*1e-3,1),sideways_kg_per_mm=round(ky/g*1e-3,1),laplace_check=round(float(ky/(-kz/2)),4) if abs(kz)>1 else None,magnet_json_t=round(m[n]['Fz_kN']/g,2)); print(n,out[n])
json.dump(dict(what='pull along the bore (tonnes, + is away from the centre for + coils) and change of force per millimetre of movement (kg per mm; + pushes it further, - pulls it back)',cls='computed, analysis/em.py; rigid coils, fixed current',coils=out),open(H+'/hold.json','w'),indent=1)
