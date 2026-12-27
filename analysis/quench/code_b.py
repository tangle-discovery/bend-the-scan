"""Code B: independent check. No propagation law at all: every turn is a finite-volume cell and heat DIFFUSES between turns through the
insulation, with current sharing between NbTi and copper. RK2 (Heun) in time, dt set by diffusion stability; axisymmetric, so the 1/2-turn
run-round time (about 1 s) is absent. Different discretisation, integrator, circuit reduction and physics of growth from code A.
python code_b.py case [refine]"""
from common import *; import json,time
KT=.10; T_INS=.10e-3; RRR=100.
def run(case,start,heaters,groups=(('M3',),('M1','M2','S0'),('S1',)),Rs=1.,Vd=5.,tend=30.,kt_scale=1.,trip_delay=None,cover=.5,dtmax=7e-4,vsingle=False):
    t0=time.time(); res={n:LAY[n] for n in NAMES}; inf,L,K,_=load({n:tuple(max(1,x) for x in res[n]) for n in NAMES},'turns')
    x=np.linspace(4,400,3000); bb=np.linspace(0,12,49); RH=np.array([rho_cu(x,b,RRR) for b in bb]); CV=cv_wire(np.minimum(x,300)); KI=.10*(np.clip(x,4,300)/8)**.55*np.where(x<8,(x/8)**.5,1.)  # epoxy k(T): 0.10 at 8 K rising to about 0.7 at 300 K (assumed)
    ng=len(groups); P=np.zeros((9,ng)); 
    for j,g in enumerate(groups):
        for i,n in enumerate(NAMES): P[i,j]=n[:2] in g
    Lg=P.T@L[:9,:9]@P; Li=np.linalg.inv(Lg); C=[]; 
    for i,n in enumerate(NAMES):
        nl,nt=LAY[n]; R,Z,br,bz,fl=inf[n]; C.append(dict(n=n,i=i,shape=(nl,nt),br=(br[:,:9]@P).reshape(nl,nt,ng),bz=(bz[:,:9]@P).reshape(nl,nt,ng),R=R.reshape(nl,nt),len=2*np.pi*R.reshape(nl,nt),T=np.full((nl,nt),4.2),g=int(P[i].argmax())))
    I=np.full(ng,I_OP); Il=I_OP; Bs=None; c0=[c for c in C if c['n']==start][0]; B=np.hypot(c0['br']@I,c0['bz']@I); k_=np.unravel_index(B.argmax(),B.shape); 
    lo=tuple(slice(max(0,q-1),q+2) for q in k_); c0['T'][lo]=12.
    A=A_P; fired=None; t=0; H=[]; rate=lambda T,s: None
    def lk(tab,T): y=(np.clip(T,4,399.8)-4)/(x[1]-x[0]); j=y.astype(int); f=y-j; return (1-f)*tab[j]+f*tab[j+1]
    def deriv(I):
        dT=[];Rg=np.zeros(ng)
        for c in C:
            T=c['T']; B=np.hypot(c['br']@I,c['bz']@I); ii=abs(I[c['g']])
            y=(np.clip(T,4,399.8)-4)/(x[1]-x[0]); j=y.astype(int); f=y-j; b=np.clip(B/.25,0,47.9).astype(int); fb=np.clip(B/.25,0,47.9)-b
            rho=(1-f)*((1-fb)*RH[b,j]+fb*RH[b+1,j])+f*((1-fb)*RH[b,j+1]+fb*RH[b+1,j+1]); cv=(1-f)*CV[j]+f*CV[j+1]; ki=(1-f)*KI[j]+f*KI[j+1]
            hot=T>4.6; ic=np.full(T.shape,1e9); m=hot&(T<9.19); 
            if m.any(): ic[m]=jc(B[m],T[m])*A_SC
            ic[T>=9.19]=0.; icu=np.clip(ii-ic,0,None); r=rho/A_CU*icu/max(ii,1e-9)                    # current sharing: E = rho Icu/Acu
            q=r*ii*ii/A; 
            fr=np.zeros((T.shape[0]+1,T.shape[1])); fz=np.zeros((T.shape[0],T.shape[1]+1))
            km=.5*(ki[1:]+ki[:-1]); fr[1:-1]=-km*kt_scale*PITCH_R/T_INS*(T[1:]-T[:-1])/PITCH_R; km=.5*(ki[:,1:]+ki[:,:-1]); fz[:,1:-1]=-km*kt_scale*PITCH_Z/T_INS*(T[:,1:]-T[:,:-1])/PITCH_Z
            dT.append((q-(fr[1:]-fr[:-1])/PITCH_R-(fz[:,1:]-fz[:,:-1])/PITCH_Z)/cv); Rg[c['g']]+=(r*c['len']).sum()*1.
        return dT,Rg
    n=0; Eh=0.
    while t<tend and I.max()>.02*I_OP:
        h=dtmax; d1,R1=deriv(I)
        # circuit: exact-in-R exponential-free 2nd order: solve loop current from sum v = 0 by bisection on diode law, explicit midpoint
        def di(I,R):
            f_=lambda q:np.sum(Rs*(q-I)+Vd*np.tanh(q-I))
            a,b=I.min()-1,I.max()+1
            for _ in range(50):
                m=(a+b)/2
                if f_(m)>0: b=m
                else: a=m
            j=(a+b)/2-I; return (Li@(Rs*j+Vd*np.tanh(j)-R*I)) if ng>1 else np.array([-R[0]*I[0]*Li[0,0]])
        k1=di(I,R1)
        for c,d in zip(C,d1): c['T0']=c['T']; c['T']=c['T']+h*d
        I1=I+h*k1; d2,R2=deriv(I1); k2=di(I1,R2); In=I+h/2*(k1+k2)
        for c,a,b in zip(C,d1,d2): c['T']=c['T0']+h/2*(a+b)
        Eh+=h*.5*((R1*I*I).sum()+(R2*I1*I1).sum()); I=In; t+=h; n+=1
        if heaters and fired is None and (R2*I).max()>10.: fired=t
        if heaters and fired is not None and t>=fired+.05 and t<fired+.05+2*h:
            for c in C:
                nt=c['shape'][1]; 
                for q_ in (.25,-.25): j0=int(round(nt*(.5+q_)))-5; c['T'][-1,j0:j0+10]=np.maximum(c['T'][-1,j0:j0+10],14.)
        if n%25==0: H.append(dict(t=t,I=(P@I).tolist(),Tmax=[float(c['T'].max()) for c in C],Tavg=[float(np.average(c['T'],weights=c['len'])) for c in C],nf=[float((c['T']>7.5).mean()) for c in C],R=R2.tolist()))
    st=NAMES.index(start); E0=.5*I_OP**2*Lg.sum()
    o=dict(case=case,code='B',design_key=DKEY,T_hot_K=max(max(h_['Tmax']) for h_ in H),T_hot_coil=NAMES[int(np.argmax(np.max([h_['Tmax'] for h_ in H],0)))],t_half_s=float(np.interp(-.5,[-h_['I'][st]/I_OP for h_ in H],[h_['t'] for h_ in H])),MIITs=float(np.trapezoid([h_['I'][st]**2 for h_ in H],[h_['t'] for h_ in H])/1e6),dt=dtmax,steps=n,energy_fraction_in_coils=float(Eh/E0),t_full=[next((h_['t'] for h_ in H if h_['nf'][i]>.98),None) for i in range(9)],hist=H,wall_s=time.time()-t0)
    print(case,{k:v for k,v in o.items() if k!='hist'},flush=True); return o
ONE=(('M1','M2','M3','S1','S0'),)
CB=dict(design=dict(start='M3+',heaters=True),fail=dict(start='M3+',heaters=False),bare=dict(start='M3+',heaters=False,groups=ONE),M1_fail=dict(start='M1+',heaters=False))
if __name__=='__main__':
    for c in sys.argv[1:]:
        k=c.split(':')[0]; kw=dict(CB[k])
        if ':' in c: kw['dtmax']=float(c.split(':')[1])
        json.dump(run(c,**kw),open(HQ+f"/resB_{c.replace(':','_dt')}.json",'w'))
