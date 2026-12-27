"""How warm is the helium in the quench pipe? vent.py and relief.py take 40 K. Here the steel of the neck and pipe (0.6 m x 0.4 mm, then 2 mm wall) starts at 293 K and is cooled by the gas itself. -> pipe_gas.json
Gas quasi-steady along the pipe, wall through-thickness temperature even, no conduction along the wall. Heat transfer: Dittus-Boelter, properties at the local gas temperature."""
import json,math,os,sys; import numpy as np, CoolProp.CoolProp as CP; HQ=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HQ+'/../cryo']; import props; pi=np.pi
TT=np.concatenate([np.linspace(4.6,20,60),np.linspace(20.5,320,300)]); P=1.3e5; HG,MU,KG,CG=(np.array([CP.PropsSI(q,'T',t,'P',P,'He') for t in TT]) for q in ('H','V','L','C')); HV=CP.PropsSI('H','P',P,'Q',1,'He'); HL=CP.PropsSI('H','P',P,'Q',0,'He')
XW=np.linspace(4.2,293,600); HW=np.concatenate([[0],np.cumsum(props.cp('316L',(XW[1:]+XW[:-1])/2)*np.diff(XW))])                # J/kg of steel above 4.2 K
NH=20000; dH=(HG[-1]-HV)/NH; UH=HV+dH*np.arange(NH+1); UT=np.interp(UH,HG,TT); UF=[(.023*(mu)**-.8*(mu*c/k)**.4*k,c) for mu,k,c in zip(*(np.interp(UT,TT,a) for a in (MU,KG,CG)))]; UT=UT.tolist()      # tables on even steps of heat content, for speed
def run(m=5.,L=8.,wall=.002,liquid=0.,hx=1.,extra_kg=0.,t_end=20.,dt=.04,n=58):
    """m kg/s from the moment the disc opens. liquid: share by mass of the flow that is liquid at the inlet. extra_kg: flanges and header, taken as more wall"""
    seg=np.r_[np.full(8,.6/8),np.full(n-8,L/(n-8))]; D=np.r_[np.full(8,.125),np.full(n-8,.150)]; w=np.r_[np.full(8,4e-4),np.full(n-8,wall)]; M=pi*D*w*seg*7950; M[8:]+=extra_kg/(n-8); H=np.full(n,HW[-1]); t=0; R=[]; G8=((4*m/pi/D)**.8/D).tolist(); AA=(pi*D*seg).tolist(); h0=HV-liquid*(HV-HL); tot=(M*HW[-1]).sum()
    while t<t_end:
        Tw=np.interp(H,HW,XW); h=h0; Tg=np.empty(n); q=np.empty(n)
        for i in range(n):
            wet=h<HV; j=0 if wet else min(NH,int((h-HV)/dH)); T=4.55 if wet else UT[j]; f,c=UF[j]; g=hx*f*G8[i]*AA[i]/(m*c); e=g if wet else 1-math.exp(-g); q[i]=max(0.,min(m*c*(Tw[i]-T)*e,H[i]*M[i]/dt*.5)); h+=q[i]/m; Tg[i]=4.55 if h<HV else UT[min(NH,int((h-HV)/dH))]
        H-=q*dt/M; t+=dt; R.append((t,Tg[-1],Tg[8:].mean(),q.sum()))
    R=np.array(R); at=lambda s,c:float(np.interp(s,R[:,0],R[:,c])); below=lambda T:float(R[np.argmax(R[:,1]<T),0]) if (R[:,1]<T).any() else None
    return dict(gas_at_the_end_of_the_pipe_K={f'{s}_s':round(at(s,1),1) for s in (.5,1,2,5,10,17)},mean_along_the_pipe_K={f'{s}_s':round(at(s,2),1) for s in (.5,1,2,5,10,17)},end_below_80K_after_s=below(80),end_below_60K_after_s=below(60),end_below_40K_after_s=below(40),heat_in_the_steel_MJ=round(tot/1e6,2),steel_kg=round(M.sum(),1))
# ---------- the tank and its one open pipe together: the pressure with the gas temperature that follows from the steel
def tank(L=8.,turn=.32,wall=.002,hx=1.,extra_kg=0.,way='warm_mix',Tfix=None,case='vacuum_lost',opens=1.6e5,dt=.04,t_end=60.,n=58,Dp=.15,per_loss=False,bends=2,pipes=1):
    """second neck only, first blocked. way: 'gas' leaves the tank, or 'warm_mix', gas and liquid in the proportion of the tank. The whole pipe is given the temperature of its hottest gas, at the far end, unless per_loss: then each loss gets the gas temperature where it sits. bends: 1.0 each on the pipe area. pipes=2: both necks open, taken as opening together at the later pressure"""
    import vent as W; mL=W.VL0*np.interp(W.P0,W.psat,W.sat['D0']); m=mL+(W.V-W.VL0)*np.interp(W.P0,W.psat,W.sat['D1']); U=mL*np.interp(W.P0,W.psat,W.sat['U0'])+(m-mL)*np.interp(W.P0,W.psat,W.sat['U1']); K=W.drawn(.125,L,Dp=Dp,turn=turn)+(bends-2)*(.125/Dp)**4; G_=W.GP_; r1,r2,z=G_['HV_BORE']['r_in'],G_['HV_SHELL']['r_out'],G_['HV_SHELL']['z2']; A4=4*pi*(r1+r2)*z+2*pi*(r2**2-r1**2)
    seg=np.r_[np.full(8,.6/8),np.full(n-8,L/(n-8))]; D=np.r_[np.full(8,.125),np.full(n-8,Dp)]; w=np.r_[np.full(8,4e-4),np.full(n-8,wall)]; M=pi*D*w*seg*7950; M[8:]+=extra_kg/(n-8); H=np.full(n,HW[-1]); g8=((4/pi/D)**.8/D).tolist(); AA=(pi*D*seg).tolist(); a4=(.125/Dp)**4; op=False; Te=Tm=4.6; t=0; R=[]
    if case!='vacuum_lost':
        d=json.load(open(HQ+'/res_design.json'))['hist']; t_=np.array([q['t'] for q in d]); x=np.linspace(4.2,300,3000); from common import cv_wire,COIL; Hx=np.concatenate([[0],np.cumsum(cv_wire(x)[:-1]*np.diff(x))]); vol=np.array([pi*(c[1]**2-c[0]**2)*(c[3]-c[2]) for _,c in COIL]); Ac=np.array([2*pi*(c[0]+c[1])*((c[3]-c[2])+(c[1]-c[0])) for _,c in COIL]); Ein=np.interp(np.array([q['Tavg'] for q in d]),x,Hx)*vol; Q=np.zeros(9); ub=1/(1/500+.35e-3/.15) if case=='film_x2' else 1/(1/250+.7e-3/.15)
    while t<t_end and m>3:
        p,xx,T,hg=W.state(m,U); q=6000*A4*min(1.,m/mL*1.05)
        if case!='vacuum_lost': E=np.array([np.interp(t,t_,Ein[:,i]) for i in range(9)])-Q; dq=ub*Ac*np.maximum(np.interp(np.maximum(E,0)/vol,Hx,x)-T,0)*(1 if m>.05*mL else .3); Q+=dq*dt; q=dq.sum()
        op|=p>opens; md=0.; ho=hg if way=='gas' else (U+p*W.V)/m
        if op:
            for _ in range(2):                                                  # flow and gas temperature belong together
                Tl=max(T,Tfix or (Tm if per_loss else Te)); md=min(W.line(p,.125,0.,Tl,K),.3*m/dt/pipes)
                if Tfix or md<=0: break
                Tw=np.interp(H,HW,XW).tolist(); h=ho; mg=md**.8; qq=[0.]*n; Tg=[0.]*n
                for i in range(n):
                    wet=h<HV; j=0 if wet else min(NH,int((h-HV)/dH)); T1=4.55 if wet else UT[j]; f,c=UF[j]; g=hx*f*mg*g8[i]*AA[i]/(md*c); e=g if wet else 1-math.exp(-g); qq[i]=max(0.,min(md*c*(Tw[i]-T1)*e,H[i]*M[i]/dt*.5)); h+=qq[i]/md; Tg[i]=4.55 if h<HV else UT[min(NH,int((h-HV)/dH))]
                Te=Tg[-1]; pm=sum(Tg[8:])/(n-8); s0=1.0+turn+(1-(.125/Dp)**2)**2; Tm=(s0*Tg[7]+.012*.6/.125*Tg[4]+a4*(1.0*pm+(bends-1.)*Te+.012*L/Dp*pm))/K
            if not Tfix: H-=np.array(qq)*dt/M
        R.append((t,p/1e5,md*pipes,Te if op else 0.)); U+=(q-pipes*md*ho)*dt; m-=pipes*md*dt; t+=dt
    R=np.array(R); i=int(R[:,1].argmax()); io=int(np.argmax(R[:,2]>0)); return dict(peak_bar_abs=round(R[i,1],3),at_s=round(R[i,0],1),disc_opens_s=round(R[io,0],1),flow_at_peak_kg_s=round(R[i,2],2),gas_at_pipe_end_at_peak_K=None if Tfix else round(R[i,3],1),gas_at_pipe_end_hottest_K=None if Tfix else round(R[:,3].max(),1))
def one(k): return tank(**k)
if __name__=='__main__':
    from multiprocessing import Pool
    C={'as_drawn_5_kg_s':{},'finer_steps':dict(dt=.02,n=108),'3_kg_s':dict(m=3.),'half_the_flow_liquid':dict(liquid=.5),'heat_transfer_half':dict(hx=.5),'heat_transfer_x2':dict(hx=2.),'16_m':dict(L=16.),'30_m':dict(L=30.)}; O={k:run(**v) for k,v in C.items()}
    T={'as_drawn_8_m':{},'8_m_finer_steps':dict(dt=.02,n=108),'8_m_gas_only':dict(way='gas'),'8_m_each_loss_at_its_own_gas_temperature':dict(per_loss=True),'8_m_heat_transfer_half':dict(hx=.5),'8_m_heat_transfer_x2':dict(hx=2.),'8_m_30_kg_more_steel':dict(extra_kg=30.),'8_m_all_bad_together':dict(turn=.5,extra_kg=30.,hx=2.,bends=4),
       'held_at_40K':dict(Tfix=40.),'held_at_60K':dict(Tfix=60.),'held_at_80K':dict(Tfix=80.),
       **{f'{L}_m':dict(L=float(L)) for L in (12,16,20,30,50)},**{f'{L}_m_four_bends':dict(L=float(L),bends=4) for L in (10,12,16,20,30)},**{f'{L}_m_all_bad_together':dict(L=float(L),turn=.5,extra_kg=30.,hx=2.,bends=4) for L in (10,12)},'10_m_all_bad_together_finer_steps':dict(L=10.,turn=.5,extra_kg=30.,hx=2.,bends=4,dt=.02,n=108),'16_m_30_kg_more_steel':dict(L=16.,extra_kg=30.),'30_m_each_loss_at_its_own_gas_temperature':dict(L=30.,per_loss=True),
       '30_m_DN200':dict(L=30.,Dp=.2),'50_m_DN200':dict(L=50.,Dp=.2),'30_m_1_mm_wall':dict(L=30.,wall=.001),'30_m_DN200_1_mm_wall':dict(L=30.,Dp=.2,wall=.001)}
    T1={**{f'quench_first_blocked_{L}_m':dict(L=float(L),case='quench') for L in (8,16,20,30)},'quench_first_blocked_10_m_four_bends':dict(L=10.,case='quench',bends=4),'quench_first_blocked_10_m_four_bends_film_x2':dict(L=10.,case='film_x2',bends=4),'vacuum_lost_both_open_10_m_four_bends':dict(L=10.,pipes=2,bends=4),'quench_first_blocked_16_m_four_bends':dict(L=16.,case='quench',bends=4),'quench_first_blocked_8_m_film_x2':dict(case='film_x2'),**{f'vacuum_lost_both_open_{L}_m':dict(L=float(L),pipes=2) for L in (8,16,30)}}
    with Pool(2) as po: Z=po.map(one,list(T.values())+list(T1.values()),chunksize=1)
    F=lambda v:json.loads(json.dumps(v,default=float)); A=dict(zip(T,F(Z[:len(T)]))); B=dict(zip(T1,F(Z[len(T):])))
    def upto(lim,pts): return next((round(a[0]+(lim-a[1])/(b[1]-a[1])*(b[0]-a[0]),1) for a,b in zip(pts,pts[1:]) if a[1]<=lim<b[1]),None)
    P_=lambda d,k:d[k]['peak_bar_abs']; L2=[(8,P_(A,'as_drawn_8_m'))]+[(L,P_(A,f'{L}_m')) for L in (12,16,20,30,50)]; L4=[(L,P_(A,f'{L}_m_four_bends')) for L in (10,12,16,20,30)]; Lq=[(L,P_(B,f'quench_first_blocked_{L}_m')) for L in (8,16,20,30)]
    need=lambda T_:5.*(CP.PropsSI('H','T',T_,'P',P,'He')-HV)/1e6; E=O['as_drawn_5_kg_s']['heat_in_the_steel_MJ']
    o=dict(what=__doc__.split('\n')[0].split(' -> ')[0],cls='computed; heat transfer rule from memory; pipe length, bends and heat flux are assumed, as in vent.py',limits_bar_abs=dict(two_faults=3.0,one_fault=2.31,proof_test=4.29),
        rule=dict(longest_pipe_m=10,most_bends=4,wall_mm=2,bore_mm=150,two_faults_bar_abs=P_(A,'10_m_four_bends'),two_faults_all_bad_together_bar_abs=P_(A,'10_m_all_bad_together'),at_12_m_all_bad_together_bar_abs=P_(A,'12_m_all_bad_together'),one_fault_quench_first_blocked_bar_abs=P_(B,'quench_first_blocked_10_m_four_bends'),all_bad_together='turn in the header 0.5 and not 0.32, 30 kg more steel, twice the heat transfer in the pipe, four bends',why='the longest round length run that keeps 3.0 bar with every one of these doubts against us. It was 12 m at first; the doubts had been run at 8 m only',a_longer_pipe='needs a new sum'),
        two_faults_vacuum_lost_first_neck_blocked=A,one_fault=B,longest_pipe_m=dict(two_faults_under_3p0_two_bends=upto(3.0,L2),two_faults_under_3p0_four_bends=upto(3.0,L4),one_fault_quench_first_blocked_under_2p31=upto(3.0/1.3,Lq),how='straight line between the lengths run'),
        gas_through_a_pipe_at_steady_flow=O,hand={f'{x}_K':dict(heating_needed_MW=round(need(x),2),all_the_heat_in_the_steel_lasts_s=round(E/need(x),1)) for x in (40,60,80)},
        not_in_here=['heat from the room and from air freezing on the pipe','the pipe between the room and the open air is assumed, not surveyed','friction and bend losses are handbook size','liquid and gas leave at one speed and one temperature'])
    json.dump(F(o),open(HQ+'/pipe_gas.json','w'),indent=1)
    for k,v in {**A,**B}.items(): print(k,v['peak_bar_abs'],v['at_s'],v['gas_at_pipe_end_at_peak_K'])
    print(o['longest_pipe_m'],o['rule'])
