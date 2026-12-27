"""Code A: 3D front-tracking multi-coil quench. Zones grow at the Wilson velocity v(I,B) along the wire and alpha*v across it;
each cell then heats adiabatically with its own field. Coupled circuit of coils, shunts (cold diodes + resistor) and shorted passive rings.
python quench.py [case ...]   -> res_<case>.json ; python quench.py report -> quench.json"""
from common import *; import json,time
KT=.10; T_INS=.10e-3                                   # epoxy conductivity near 6-10 K W/mK, insulation between turns (assumed)
RRR=100.
_T=np.linspace(4,600,2400); _B=np.linspace(0,12,49); RHO=np.array([rho_cu(_T,b,RRR) for b in _B]); CV=cv_wire(np.minimum(_T,300),0.,FR)*(1+np.clip(_T-300,0,None)*2e-4)
dT_=_T[1]-_T[0]; ENT=np.r_[0,np.cumsum((CV[1:]+CV[:-1])/2*dT_)]                  # enthalpy J/m3: stepping T directly from 4.2 K overshot by tens of kelvin, because the heat capacity there is tiny
def tab(T,B):
    x=np.clip((T-4)/dT_,0,2398.99); i=x.astype(int); f=x-i; y=np.clip(B/.25,0,47.99); j=y.astype(int); g=y-j
    return ((1-g)*((1-f)*RHO[j,i]+f*RHO[j,i+1])+g*((1-f)*RHO[j+1,i]+f*RHO[j+1,i+1])), (1-f)*CV[i]+f*CV[i+1]
VLAW=os.environ.get('VLAW','LBNL')
def nzpv(I,B):
    """Default: fit to propagation MEASURED in potted coils (LBNL, 1970s; eq 1, 2 of MICE Note 406, osti.gov/servlets/purl/1171358):
    v = 5.7e-14 (1+B)^0.62 J^1.65 along the wire, transverse ratio 0.7 sqrt(rho k_i/(L0 Tc) b/S (r+1)/r). VLAW='wilson' gives the adiabatic theory instead."""
    if VLAW=='wilson': return nzpv_w(I,B)
    J=max(abs(I),1e-3)/(WIRE_Z*WIRE_R); v=5.7e-14*(1+B)**.62*J**1.65
    return v,.7*np.sqrt(float(rho_cu(7.,B,RRR))*KT/(L0*7.)*(PITCH_R/T_INS)*(CU_SC+1)/CU_SC)
def nzpv_w(I,B):
    """longitudinal velocity and transverse ratio; bare wire heat capacity (Cu+NbTi) averaged between bath and mean transition temperature"""
    I=max(abs(I),1e-3); tc=Tc(B); ts=.5*(Tcs(B,I)+tc); ts=max(ts,4.25); T=np.linspace(4.2,ts,20)
    f=CU_SC/(1+CU_SC); c=np.trapezoid(f*8960*cp('Cu',T)+(1-f)*cv_nbti(T,B,True),T)/(ts-4.2)
    J=I/(WIRE_Z*WIRE_R); v=J/c*np.sqrt(L0*ts/(ts-4.2)); kl=L0*ts/float(rho_cu(ts,B,RRR))*f; kt=KT*PITCH_R/T_INS
    return v,np.sqrt(kt/kl)
SECT={'mice':[['C']],'mirror':[['M3+','M3-'],['M1+','M1-','M2+','M2-','S0'],['S1+','S1-']],'one':[NAMES],'each':[[n] for n in NAMES],
      'mixed':[['M3+','M3-','S1+','S1-'],['M1+','M1-','M2+','M2-','S0']]}
NCELL={'C':(24,21),'M1':(12,14),'M2':(16,15),'M3':(18,22),'S1':(13,16),'S0':(8,7)}; NAZ=5 if QUICK else 9
if QUICK: NCELL={k_:(max(4,a//2),max(4,b//2)) for k_,(a,b) in NCELL.items()}
def run(case,start='M3+',sect='mirror',heaters=True,Rs=1.0,Vd=5.,dt=(8e-3 if QUICK else 4e-3),tend=300.,strips=(.25,-.25),t_delay=.05,V_trip=10.,res=None,naz=NAZ,alpha_scale=1.,verbose=True,heat_at=None,vscale=1.):
    t0=time.time(); res={n:(res or NCELL)[n[:2]] for n in NAMES}; inf,L,K,_=load(res,(BENCH or '')+'_'.join(f'{a}x{b}' for a,b in dict.fromkeys(res.values())))
    G=SECT[sect]; ns=len(G); nr=len(RING); P=np.zeros((NC+nr,ns+nr))
    for j,g in enumerate(G):
        for n in g: P[NAMES.index(n),j]=1
    P[NC:,ns:]=np.eye(nr); LS=P.T@L@P; Rring=np.array([r[5]*2*np.pi*r[1]/(r[4]*(r[3]-r[2])) for r in RING])
    # assemble cells: coil, layer, turn, azimuth (half circumference by symmetry)
    ci,R_,Z_,Br,Bz,Fl,N,az,off=[],[],[],[],[],[],[],[],{}
    k0=0
    for i,n in enumerate(NAMES):
        R,Z,br,bz,fl=inf[n]; m=R.size; off[n]=(k0,k0+m*naz,m); k0+=m*naz
        q=(np.arange(naz)+.5)/naz
        ci.append(np.full(m*naz,i)); R_.append(np.tile(R,naz)); Z_.append(np.tile(Z,naz)); az.append(np.repeat(q,m)*np.pi*np.tile(R,naz))
        Br.append(np.tile(br,(naz,1))); Bz.append(np.tile(bz,(naz,1))); Fl.append(np.tile(fl,(naz,1))); N.append(np.full(m*naz,LAY[n][0]*LAY[n][1]/m/naz))
    ci,R_,Z_,az,N=map(np.concatenate,(ci,R_,Z_,az,N)); Br,Bz,Fl=map(np.vstack,(Br,Bz,Fl)); sg=np.sign([c[4] for _,c in COIL])
    BrS,BzS=Br@P,Bz@P; Lw=N*2*np.pi*R_                               # wire length in a cell
    I=np.r_[np.full(ns,I_OP),np.zeros(nr)]; Il=I_OP; T=np.full(ci.size,4.2); tn=np.full(ci.size,np.inf); arr=np.zeros(ci.size,bool)
    B=np.hypot(BrS@I,BzS@I); a,b,m=off[start]; hs=a+B[a:a+m].argmax()    # quench starts at the peak field cell
    d_r,d_z=R_[a:b]-R_[hs],Z_[a:b]-Z_[hs]; Xl=0.; Xh=np.zeros(NC); trig=None; t=0.; H=[]; E=np.zeros(NC); Esh=0.; Esec=np.zeros(ns); Er=0.
    sec_of=np.array([[j for j,g in enumerate(G) if n in g][0] for n in NAMES]); Lsc=np.r_[np.ones(1)]; TX=[(0.,)*(3+NC)]; step=0; dIo=np.zeros(ns+nr); Tpk=np.zeros(NC)
    rb=np.array([dict(COIL)[n][1] for n in NAMES]); zmid=np.array([(dict(COIL)[n][2]+dict(COIL)[n][3])/2 for n in NAMES]); hz=np.array([(dict(COIL)[n][3]-dict(COIL)[n][2]) for n in NAMES])
    while t<tend and (np.abs(I[:ns]).max()>.01*I_OP or t<.5):
        h=dt if t<8 else 2*dt if t<20 else 6*dt; Ic_=(P@I)[:NC]; Bv=np.hypot(BrS@I,BzS@I); st=NAMES.index(start)
        Bm=[Bv[off[n][0]:off[n][0]+off[n][2]] for n in NAMES]
        if step%10==0:
            vv=[nzpv(Ic_[i],np.sqrt((Bm[i]**2).mean())) for i in range(NC)]; vloc=nzpv(Ic_[st],Bv[hs])
        v,al=vv[st]; al*=alpha_scale; Xl+=v*vscale*h if t>.05 else vloc[0]*vscale*h; a,b,m=off[start]
        d=np.sqrt(az[a:b]**2+(d_r/al)**2+(d_z/al)**2); new=(d<=Xl)&~arr[a:b]; arr[a:b]|=new
        arr[hs]=True
        if heaters and trig is None and ((heat_at is None and Vres_max>V_trip) if step else False): trig=t
        if heaters and heat_at is not None and trig is None and t>=heat_at: trig=t
        if trig is not None and t>trig+t_delay:
            for i,n in enumerate(NAMES):
                Xh[i]+=vv[i][0]*vv[i][1]*alpha_scale*vscale*h; a2,b2,_=off[n]; dz=np.min([np.maximum(np.abs(Z_[a2:b2]-zmid[i]-q_*hz[i])-.010,0) for q_ in strips],0)
                dr_=rb[i]-R_[a2:b2]; arr[a2:b2]|=np.hypot(dr_-dr_.min(),np.maximum(dz-.5*hz[i]/res[n][1],0))<=Xh[i]
        if step%5==0:                                                 # induced over-current or field: cells past critical go normal
            for i in range(NC):
                a2,b2,_=off[NAMES[i]]
                if abs(Ic_[i])>.02*I_OP: arr[a2:b2]|=jc(Bv[a2:b2],np.maximum(T[a2:b2],4.2))*A_SC<abs(Ic_[i])
        rho,cv=tab(T,Bv); Rc=np.where(arr,rho*Lw/A_CU,0.); Rcoil=np.bincount(ci,Rc,NC); Rsec=np.bincount(sec_of,Rcoil,ns)
        T=np.where(arr,np.interp(np.interp(T,_T,ENT)+rho*(Ic_[ci]/A_CU)**2*(A_CU/A_P)*h,ENT,_T),T)
        # circuit: LS dI/dt = -R I + v(j), j = Il - I_sec, sum v = 0 (persistent switch closed). Implicit Euler + Newton
        Rf=np.r_[Rsec,Rring]; I0=I.copy(); X=np.r_[I,Il]
        for it in range(12):
            jx=X[-1]-X[:ns]; e=np.tanh(jx/1.); vx=(Rs*jx+Vd*e) if ns>1 else np.zeros(1); dv=(Rs+Vd*(1-e*e)) if ns>1 else np.ones(1)*1e3
            if ns==1: vx=1e3*jx*0+1e3*jx                                # single loop: loop current equals coil current
            F=np.zeros(ns+nr+1); F[:-1]=LS@(X[:-1]-I0)/h+Rf*X[:-1]; F[:ns]-=vx; F[-1]=vx.sum()
            J=np.zeros((ns+nr+1,)*2); J[:-1,:-1]=LS/h+np.diag(Rf); J[np.arange(ns),np.arange(ns)]+=dv; J[:ns,-1]-=dv; J[-1,:ns]=-dv; J[-1,-1]=dv.sum()
            dx=np.linalg.solve(J,-F); X+=dx
            if np.abs(dx).max()<1e-6*I_OP: break
        I=X[:-1]; Il=X[-1]; dI=(I-I0)/h; Vres_max=(Rsec*np.abs(I[:ns])).max()
        E+=Rcoil*((P@(I+I0)/2)[:NC])**2*h; Esh+=(vx*(Il-I[:ns])).sum()*h if ns>1 else 0; Esec+=vx*(Il-I[:ns])*h if ns>1 else 0; Er+=(Rring*((I[ns:]+I0[ns:])/2)**2).sum()*h
        if step%10==0:
            # internal voltage: cumulative along the winding, layer by layer
            u=Rc*Ic_[ci]+N*sg[ci]*(Fl@(P@dI)); Vint=[];Vlay=[];Vturn=[]
            for i,n in enumerate(NAMES):
                a2,b2,m2=off[n]; q=u[a2:b2].reshape(naz,*res[n]).sum(0); vl=q.sum(1); c=np.r_[0,np.cumsum(vl)]; Vint.append([c.min(),c.max(),c[-1]]); nl=LAY[n][0]/res[n][0]; Vlay.append(np.abs(vl/nl).max()*2)
                Vturn.append(np.abs(q).max()/(LAY[n][0]*LAY[n][1]/m2))
            Tm=np.array([T[off[n][0]:off[n][1]].max() for n in NAMES]); Ta=np.array([np.average(T[off[n][0]:off[n][1]],weights=Lw[off[n][0]:off[n][1]]) for n in NAMES])
            nf=np.array([(arr*Lw)[off[n][0]:off[n][1]].sum()/Lw[off[n][0]:off[n][1]].sum() for n in NAMES])
            H.append(dict(t=t+h,I=(P@I)[:NC].tolist(),Iloop=float(Il),Iring=I[ns:].tolist(),Tmax=Tm.tolist(),Tavg=Ta.tolist(),Tnode=float(T[hs]),R=Rcoil.tolist(),nf=nf.tolist(),Vint=[list(map(float,x)) for x in Vint],Vlay=[float(x) for x in Vlay],Vturn=[float(x) for x in Vturn],Vsec=[float(x) for x in vx] if ns>1 else [0.]))
        if step%10==0: TX.append((t+h,Xl,Xl*al,*Xh))
        t+=h; step+=1
    Tz={}
    E0=.5*I_OP**2*L[:NC,:NC].sum(); Ef=.5*I@LS@I
    tx=np.array(TX)[::max(1,len(TX)//400)]; out=dict(design_key=DKEY,Xl_trace=[tx[:,0].tolist(),tx[:,1].tolist()],Xt_trace=[tx[:,0].tolist(),tx[:,2].tolist()],Xh_t=tx[:,0].tolist(),Xh_trace=tx[:,3:].tolist(),case=case,start=start,sections=G,heaters=heaters,Rs_ohm=Rs,Vd_V=Vd,trip_s=trig,dt=dt,cells=int(ci.size),E0_MJ=E0/1e6,E_coil_MJ=dict(zip(NAMES,(E/1e6).tolist())),E_shunt_MJ=Esh/1e6,E_shunt_sections_MJ=(Esec/1e6).tolist(),strips=list(strips) if heaters else [],t_delay=t_delay,E_ring_MJ=Er/1e6,E_left_MJ=Ef/1e6,
      energy_error=(E.sum()+Esh+Er+Ef-E0)/E0,T_hot_K=max(max(h_['Tmax']) for h_ in H),T_hot_coil=NAMES[int(np.argmax(np.max([h_['Tmax'] for h_ in H],0)))],t_1pct_s=t,t_half_s=float(np.interp(-.5,[-h_['I'][st]/I_OP for h_ in H],[h_['t'] for h_ in H])),
      MIITs=float(np.trapezoid([h_['I'][st]**2 for h_ in H],[h_['t'] for h_ in H])/1e6),nzpv0=nzpv(I_OP,np.hypot(BrS@np.r_[np.full(ns,I_OP),np.zeros(nr)],BzS@np.r_[np.full(ns,I_OP),np.zeros(nr)])[hs]),wall_s=time.time()-t0)
    # potentials to ground: ground at the junction before section 0; sections in series with their shunt voltage
    Vg=0;Vl=0;Vt=0
    for h_ in H:
        p=0
        for j,g in enumerate(G):
            for n in g:
                lo,hi,en=h_['Vint'][NAMES.index(n)]; Vg=max(Vg,abs(p+lo),abs(p+hi)); p+=en
        Vl=max(Vl,max(h_['Vlay']));Vt=max(Vt,max(h_['Vturn']))
    # forces: axial pull per coil, and net push on the cold mass of a +/- pair that has come out of step
    Fz=[(np.array(h_['I'])*(K@np.array(h_['I']))) for h_ in H]; prs=[(NAMES.index(n+'+'),NAMES.index(n+'-')) for n in ('M1','M2','M3','S1')] if not BENCH else []
    if prs: out['pair_force_imbalance_kN']=float(max(max(abs(f[a]+f[b]) for a,b in prs) for f in Fz)/1e3); out['Fz_peak_kN']={n:float(max(np.abs(f[i]) for f in Fz)/1e3) for i,n in enumerate(NAMES)}
    Hs=H; ti=np.array([h_['t'] for h_ in H]); w_=np.unique(np.searchsorted(ti,np.r_[np.linspace(0,min(12,ti[-1]),170),np.linspace(min(12,ti[-1]),ti[-1],110)]).clip(0,len(H)-1)); out['hist']=[H[i] for i in w_]
    out.update(V_ground_max=Vg,V_layer_max=Vl,V_turn_max=Vt,I_max_ratio=float(max(np.abs(h_['I']).max() for h_ in H)/I_OP))
    if verbose: print(case,{k_:(round(float(v_),4) if isinstance(v_,float) else v_) for k_,v_ in out.items() if k_ in('trip_s','T_hot_K','T_hot_coil','t_half_s','MIITs','V_ground_max','V_layer_max','V_turn_max','I_max_ratio','energy_error','E_shunt_MJ','E_ring_MJ','nzpv0','wall_s','t_1pct_s','E_shunt_sections_MJ','pair_force_imbalance_kN')},flush=True)
    return out
CASES=dict(mice=dict(start='C',sect='mice',heaters=False),design=dict(),fail=dict(heaters=False),bare=dict(sect='one',heaters=False),bare_wilson=dict(sect='one',heaters=False),S1_design=dict(start='S1+'),M1_design=dict(start='M1+'),M1_fail=dict(start='M1+',heaters=False),each_fail=dict(sect='each',heaters=False),half=dict(strips=(.25,)),design_fine=dict(dt=2e-3,naz=13,tend=9.,res={'M1':(12,28),'M2':(16,25),'M3':(36,38),'S1':(26,31),'S0':(8,14)}),fail_fine=dict(heaters=False,dt=2e-3,naz=13,tend=9.,res={'M1':(12,28),'M2':(16,25),'M3':(36,38),'S1':(26,31),'S0':(8,14)}),M2_fail=dict(start='M2+',heaters=False),S0_fail=dict(start='S0',heaters=False),S0_design=dict(start='S0'),M2_design=dict(start='M2+'),S0_half=dict(start='S0',strips=(.25,)),S0_fail_fine=dict(start='S0',heaters=False,dt=2e-3,naz=13,tend=60.,res={'M1':(6,7),'M2':(8,8),'M3':(9,11),'S1':(7,8),'S0':(8,28)}),M1_fail_fine=dict(start='M1+',heaters=False,dt=2e-3,naz=13,tend=60.,res={'M1':(12,28),'M2':(8,8),'M3':(9,11),'S1':(7,8),'S0':(4,4)}),one_heat=dict(sect='one'),S1_fail=dict(start='S1+',heaters=False),mixed=dict(sect='mixed'),mixed_fail=dict(sect='mixed',heaters=False))
if __name__=='__main__':
    for c in sys.argv[1:]: o=run(c,**CASES[c]); o=json.loads(json.dumps(o,default=float),parse_float=lambda x:float(f'{float(x):.5g}')); json.dump(o,open(HQ+f'/res_{c}.json','w'))
