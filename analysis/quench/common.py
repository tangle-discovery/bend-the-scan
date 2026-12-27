"""Influence matrices shared by both quench codes: inductance, field, flux and force per ampere of each coil. Cached in influence.npz."""
import sys,os,json; import numpy as np
HQ=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HQ,HQ+'/..',HQ+'/../cryo']
from params import *; from em import *; from props import *
COIL=coil_list(1.0); NAMES=[c[0] for c in COIL]                    # per ampere
LAY={n+t:(L,N) for n,N,L,z,r,s in COILS for t in '+-'}; LAY['S0']=(CENTRE[2],CENTRE[1])
FR=None; BENCH=os.environ.get('BENCH')
if BENCH=='mice':        # MICE coupling coil, OSTI 1171358: 96 layers x 166 turns, r .750, 105.6 x 281 mm, 210.1 A. Conductor .95 x 1.60 mm bare, Cu:SC 4 (assumed)
    PITCH_R,PITCH_Z,WIRE_R,WIRE_Z,CU_SC,I_OP=1.1e-3,281e-3/166,.95e-3,1.60e-3,4.,210.1
    COIL=[('C',(.750,.8556,-.1405,.1405,96*166.))]; NAMES=['C']; LAY={'C':(96,166)}
_w=WIRE_R*WIRE_Z/PITCH_R/PITCH_Z; FR=(_w*CU_SC/(1+CU_SC),_w/(1+CU_SC),1-_w); NC=len(COIL)
DKEY=repr((COILS,CENTRE,round(I_OP,3)))      # results made for another design are ignored by report.py
A_CU=WIRE_Z*WIRE_R*CU_SC/(1+CU_SC); A_SC=WIRE_Z*WIRE_R/(1+CU_SC); A_P=PITCH_Z*PITCH_R; L0=2.45e-8
def bc2(T): return 14.5*(1-(np.minimum(T,9.19)/9.2)**1.7)
def jc(B,T):                                                       # same Bottura fit as magnet.py
    T=np.minimum(T,9.19); a,b_,g=.57,.90,2.32; B=np.maximum(B,.05)
    h=lambda B,T:(1/B)*(B/bc2(T))**a*np.maximum(1-B/bc2(T),1e-9)**b_*(1-(T/9.2)**1.7)**g
    return JC_5T_42*h(B,T)/h(5.,4.2)
_t=np.linspace(4.2,9.19,400)
def Tc(B): return 9.2*(1-B/14.5)**(1/1.7)
def Tcs(B,I):                                                      # temperature where I = Ic
    ic=jc(B,_t)*A_SC; k_=np.where(ic<I)[0]; return _t[k_[0]] if len(k_) else _t[-1]
ST_=json.load(open(HQ+'/../cryo/stack.json')); GP={p['id']:p for p in ST_['parts']}; QUICK=bool(os.environ.get('QUICK'))
def rings():                                                       # passive conductors as shorted rings: name,r,z1,z2,t,rho
    out=[]
    for nm,i_,mat,T,n in (('shield shell','RS_SHELL','Al 1100-O',50.,8),('shield bore','RS_BORE','Al 6061-T6',53.,8),('former','F_CENTRE','316L',4.2,4)):
        q=GP[i_]; r,h,t=(q['r_in']+q['r_out'])/2,q['z2'],q['r_out']-q['r_in']
        rho=5.3e-7 if mat=='316L' else L0*T/k(mat,T)
        e=np.linspace(-h,h,n+1); out+=[(nm,r,a,b,t,float(rho)) for a,b in zip(e[:-1],e[1:])]
    return out
RING=rings() if not BENCH else []
def cells(nm,nl,nt):
    r1,r2,z1,z2,_=dict(COIL)[nm]; r=r1+(np.arange(nl)+.5)*(r2-r1)/nl; z=z1+(np.arange(nt)+.5)*(z2-z1)/nt
    return np.meshgrid(r,z,indexing='ij')
def influence(res):
    """res: dict coil->(nl,nt). Per-ampere Br,Bz,flux per turn at cell centres from every coil and ring."""
    src=[c for _,c in COIL]+[(r-t/2,r+t/2,a,b,1.) for _,r,a,b,t,_ in RING]; out={}
    for nm in NAMES:
        R,Z=cells(nm,*res[nm]); br=np.zeros((R.size,len(src))); bz=br*0; fl=br*0
        nl,nt=res[nm]
        for j,c in enumerate(src):
            q1,q2,p1,p2,ni=c
            if j<NC and NAMES[j]==nm:                              # own coil: source panels line up with the cells, so every field point sits at the middle of a panel, equally far from its nodes.
                q=2*max(1,int(min(6,(6e6/(nl*nt)**2)**.5)//2)); e=np.linspace(q1,q2,nl+1); f=np.linspace(p1,p2,nt+1); nq=q     # panels that did not line up put points almost on a filament and gave false field spikes
            else: e=np.linspace(q1,q2,2); f=np.linspace(p1,p2,3); nq=6
            for i in range(len(e)-1):
                for l in range(len(f)-1):
                    a_,z_,w=pack_nodes((e[i],e[i+1],f[l],f[l+1],ni*(e[i+1]-e[i])*(f[l+1]-f[l])/((q2-q1)*(p2-p1))),nq,nq); x,y=ring(a_,z_,R.ravel()[:,None],Z.ravel()[:,None]); br[:,j]+=x@w; bz[:,j]+=y@w; fl[:,j]+=2*np.pi*R.ravel()*(aphi(a_,z_,R.ravel()[:,None],Z.ravel()[:,None])@w)
        out[nm]=(R.ravel(),Z.ravel(),br,bz,fl)
    return out
def inductance(inf):
    n=NC; nr=len(RING); L=np.zeros((n+nr,n+nr)); sg=np.sign([c[4] for _,c in COIL])
    K=np.zeros((n,n))                                              # Fz_i = I_i sum_j K_ij I_j
    for i,nm in enumerate(NAMES):
        N=LAY[nm][0]*LAY[nm][1]; R,Z,br,bz,fl=inf[nm]; L[i]=sg[i]*N*fl.mean(0); K[i]=-sg[i]*N*(2*np.pi*R[:,None]*br[:,:n]).mean(0)
    L[n:,:n]=L[:n,n:].T
    for i,(_,r,a,b,t,_r) in enumerate(RING):                       # ring-ring: flux at ring centre line averaged over its length
        x,w=np.polynomial.legendre.leggauss(6); z=(a+b)/2+(b-a)/2*x
        for j,(_,r2,a2,b2,t2,_q) in enumerate(RING):
            if i==j: h=b-a; L[n+i,n+i]=MU0*r*(np.log(8*r/(h+t))-.5)
            else:
                a_,z_,W=pack_nodes((r2-t2/2,r2+t2/2,a2,b2,1.),2,10); L[n+i,n+j]=np.sum(w/2*(2*np.pi*r*(aphi(a_,z_,np.full(6,r)[:,None],z[:,None])@W)))
    asym=np.abs(L[:n,:n]-L[:n,:n].T).max()/L[:n,:n].max(); L=(L+L.T)/2
    return L,K,asym
def load(res,tag):
    p=HQ+f'/influence_{tag}.npz'; key='aligned'+repr((res,COILS,CENTRE,PITCH_R,PITCH_Z,RING,CU_SC))
    if os.path.exists(p):
        d=np.load(p,allow_pickle=False)
        if str(d['key'])==key: return {n:tuple(d[f'{n}_{i}'] for i in range(5)) for n in NAMES},d['L'],d['K'],float(d['asym'])
    inf=influence(res); L,K,a=inductance(inf)
    if not all(np.isfinite(q).all() for v in inf.values() for q in v): raise SystemExit("influence matrix has NaN: a field point sits on a source filament")
    np.savez_compressed(p,key=key,L=L,K=K,asym=a,**{f'{n}_{i}':v for n in NAMES for i,v in enumerate(inf[n])}); return inf,L,K,a
if __name__=='__main__':
    inf,L,K,a=load({n:(12,16) for n in NAMES},'a'); Lt=L[:9,:9].sum(); print('L total H',Lt,'E MJ',.5*Lt*I_OP**2/1e6,'asym',a); np.set_printoptions(precision=3,linewidth=160); print(L[:9,:9]); print('Fz kN',dict(zip(NAMES,(K.sum(1)*I_OP**2/1e3).round(1)))); print(np.linalg.eigvalsh(L).min()); print([ (r[0],r[5],L[9+i,9+i]*1e6) for i,r in enumerate(RING)][::4])
