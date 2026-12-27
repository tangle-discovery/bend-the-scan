"""Helium side of a quench: heat from coils through band and insulation, boiling, vessel pressure, vent line flow. Also loss of insulating vacuum.
Vessel = one well-mixed two-phase volume; vapour leaves first (no liquid carry-over: stated weakness). -> vent.json, vent_<case>.npy trace used for He_L
The way out is the drawn one: the neck, then a 150 mm pipe (drawn()). analysis/safety/relief.py takes the same function, so both files speak of one pipe."""
from common import *; import json,CoolProp.CoolProp as CP; from scipy.interpolate import RegularGridInterpolator as RG
ST=json.load(open(HQ+'/../cryo/stack.json'))['totals']; S_=json.load(open(HQ+'/../cryo/stack.json')); GP_={p['id']:p for p in S_['parts']}; NKS=S_.get('necks') or [S_.get('neck') or dict(vent_tube_id=.15,opens_bar_abs=1.31)]; NK=NKS[0]['vent_tube_id']; V=ST['helium_free_volume_L']*1e-3; VL0=ST['helium_liquid_L']*1e-3; PA=1.013e5; P0=1.05e5
RG_=2077.; G=1.667
psat=np.linspace(.9e5,2.2e5,400); sat={q:np.array([CP.PropsSI(q[0],'P',p,'Q',int(q[1]),'He') for p in psat]) for q in ('D0','D1','U0','U1','H1')}; 
Tsat=np.array([CP.PropsSI('T','P',p,'Q',0,'He') for p in psat])
def state(m,Ut):
    """pressure of m kg with internal energy Ut in V. Two-phase by table; one phase (all gas, or the tank brim-full of liquid) by CoolProp"""
    v=V/m; vl,vg=1/sat['D0'],1/sat['D1']; x=(v-vl)/(vg-vl); u=sat['U0']+x*(sat['U1']-sat['U0']); f=u-Ut/m
    if (x[0]<1) and f[0]<0<f[-1]:
        i=np.argmax(f>0); w=-f[i-1]/(f[i]-f[i-1]); p=psat[i-1]+w*(psat[i]-psat[i-1]); xx=x[i-1]+w*(x[i]-x[i-1])
        if 0<=xx<1: return p,xx,np.interp(p,psat,Tsat),np.interp(p,psat,sat['H1'])
    try: p,T,h=(CP.PropsSI(q,'D',m/V,'U',Ut/m,'He') for q in 'PTH'); return p,1.,T,h
    except ValueError: return 9e5,0.,5.2,3e4
def line(p,D,L,Tl,K0=3.0,f=.012):
    """isothermal compressible flow, vessel p to 1 atm, gas at Tl in the line; choking included"""
    if p<=PA: return 0.
    A=np.pi*D*D/4; K=K0+f*L/D; r=np.linspace(PA/p,.999,300); Gm=p*np.sqrt((1-r**2)/(RG_*Tl*(K-2*np.log(r)))); return A*Gm.max()        # maximum over exit pressure = choked, if it lies inside
TURN=(.5,.32)   # first neck: swept bend with the 80 mm hole for the leads in its outer wall; second: clean bend, bend radius = bore. Handbook size, assumed
def drawn(d,L=8.,Dp=.15,Ln=NKS[0].get('length') or .60,turn=TURN[0]):
    """loss number of the way out as drawn, counted on the area of the neck: into the neck .5, the swept bend in the header TURN (a sharp corner would cost about 1.0), through the disc .5,
    neck Ln long, step up to the 150 mm pipe, two bends 2.0 and L of pipe. Losses are handbook size, assumed. The drawing stops at 2.95 m above the floor: 8 m and two bends are assumed. A neck wider than 150 mm gets a pipe as wide as itself."""
    Dp=max(Dp,d); a=(d/Dp)**4; return .5+turn+.5+(1-(d/Dp)**2)**2+.012*Ln/d+a*(2.0+.012*L/Dp)
def way(p,d,L,Tl,T,straight=False,turn=TURN[0]):
    """kg/s of gas out of one neck. straight: a pipe as wide as the neck all the way, for comparing sizes. The gas is never colder than the tank"""
    return line(p,d,L,max(Tl,T)) if straight else line(p,d,0.,max(Tl,T),drawn(d,L,turn=turn))
def run(name,D,L=8.,Tl=40.,Popen=1.31e5,qv=None,h_film=250.,tend=300.,dt=.02,uins=.7e-3/.15,scale=1.,second=None,straight=False):
    """second: (bore m, opening pressure Pa) of a second way out with its own pipe"""
    d=json.load(open(HQ+f'/res_{name}.json')) if name else None; mL=VL0*np.interp(P0,psat,sat['D0']); m=mL+(V-VL0)*np.interp(P0,psat,sat['D1']); Ut=mL*np.interp(P0,psat,sat['U0'])+(m-mL)*np.interp(P0,psat,sat['U1'])
    if d:
        t_=np.array([h['t'] for h in d['hist']]); Ta=np.array([h['Tavg'] for h in d['hist']]); x=np.linspace(4.2,300,3000); Hx=np.concatenate([[0],np.cumsum(cv_wire(x)[:-1]*np.diff(x))])
        vol=np.array([np.pi*(c[1]**2-c[0]**2)*(c[3]-c[2]) for _,c in COIL]); A=np.array([2*np.pi*(c[0]+c[1])*((c[3]-c[2])+(c[1]-c[0])) for _,c in COIL]); Ein=np.interp(Ta,x,Hx)*vol; Q=np.zeros(9)
        T0=4.2
    t=0; tr=[]; op=op2=False; Eh=0.; mv=0.
    while t<tend:
        p,xx,T,hg=state(m,Ut)
        if d:
            E=np.array([np.interp(t,t_,Ein[:,i]) for i in range(9)])-Q; Tc_=np.interp(np.maximum(E,0)/vol,Hx,x); ub=1/(1/h_film+uins); wet=np.ones(9)*(1 if m>.05*mL else .3); q=scale*ub*A*np.maximum(Tc_-T,0)*wet; Q+=q*dt; Qh=q.sum()
        else: Qh=qv*min(1.,(m/mL)*1.05)
        if p>Popen: op=True
        op2=op2 or bool(second and p>second[1]); md=(way(p,D,L,Tl,T,straight) if op else 0.)+(way(p,second[0],L,Tl,T,turn=TURN[1]) if op2 else 0.); md=min(md,.3*m/dt)
        Ut+=(Qh-md*hg)*dt; m-=md*dt; Eh+=Qh*dt; t+=dt; liq=max(0,(1-xx)*m)
        if round(t/dt)%10==0: tr.append((t,p,md,liq/np.interp(min(p,2.1e5),psat,sat['D0'])*1e3 if xx<1 else 0.,Qh,T,Eh))
        if m<3: break
    return np.array(tr)
if __name__=='__main__':
    out={'vent_cases':{}}; r1_,r2_,z_=GP_['HV_BORE']['r_in'],GP_['HV_SHELL']['r_out'],GP_['HV_SHELL']['z2']; A4=4*np.pi*(r1_+r2_)*z_+2*np.pi*(r2_**2-r1_**2)
    small=max([x for x in (.05,.08,.10,.125,.15,.20,.25) if x<NK-1e-6]); nd=int(round(NK*1e3))
    for D in ((NK,) if QUICK else (small,NK,.20 if NK<.2 else .30)):
        for nm,kw in (('design',{}),('fail',{}),(None,dict(qv=6000*A4,tend=60.))):
            st=D!=NK; z=run(nm,D,straight=st,**kw); k_=nm or 'loss_of_vacuum_6kW_m2'; out['vent_cases'][f'{k_}_DN{round(D*1e3)}']=dict(P_peak_bar_abs=z[:,1].max()/1e5,mdot_peak_kg_s=z[:,2].max(),Q_peak_kW=z[:,4].max()/1e3,boiled_L=VL0*1e3-z[-1,3],t_end_s=z[-1,0],heat_to_helium_MJ=z[-1,6]/1e6,pipe=f'straight, {D*1e3:.0f} mm all the way, 8 m: a comparison, not drawn' if st else f'as drawn: neck {D*1e3:.0f} mm, then {max(150,D*1e3):.0f} mm, 8 m, two bends'); print(k_,D,out['vent_cases'][f'{k_}_DN{round(D*1e3)}'],flush=True)
            if D==NK and nm: np.save(HQ+f'/vent_{nm}.npy',z)
    for k_,kw in () if QUICK else (('film_x2',dict(h_film=500.,uins=.35e-3/.15)),('film_half',dict(h_film=125.)),('dt_half',dict(dt=.01)),('line_80K',dict(Tl=80.)),('line_16m',dict(L=16.))):
        z=run('design',NK,**kw); out['vent_cases'][f'design_DN{nd}_'+k_]=dict(P_peak_bar_abs=z[:,1].max()/1e5,mdot_peak_kg_s=z[:,2].max(),boiled_L=VL0*1e3-z[-1,3]); print(k_,out['vent_cases'][f'design_DN{nd}_'+k_],flush=True)
    pk=out['vent_cases']
    if len(NKS)>1 and not QUICK:
        z2=(NKS[1]['vent_tube_id'],NKS[1]['opens_bar_abs']*1e5)
        for nm,kw in (('design',{}),('design',dict(h_film=500.,uins=.35e-3/.15)),(None,dict(qv=6000*A4,tend=60.))):
            z=run(nm,NK,second=z2,**kw); k_=(nm or 'loss_of_vacuum_6kW_m2')+('_film_x2' if nm and kw else '')+'_both_necks'; pk[k_]=dict(P_peak_bar_abs=z[:,1].max()/1e5,mdot_peak_kg_s=z[:,2].max(),boiled_L=VL0*1e3-z[-1,3]); print(k_,pk[k_],flush=True)
        blocked=run(None,1e-4,Popen=1e9,qv=6000*A4,tend=60.,second=z2); pk['loss_of_vacuum_6kW_m2_first_blocked']=dict(P_peak_bar_abs=blocked[:,1].max()/1e5,mdot_peak_kg_s=blocked[:,2].max(),boiled_L=VL0*1e3-blocked[-1,3])
    q=pk[f'design_DN{nd}']['P_peak_bar_abs']; w=pk[f'loss_of_vacuum_6kW_m2_DN{nd}']['P_peak_bar_abs']; w2=pk.get('loss_of_vacuum_6kW_m2_both_necks',{}).get('P_peak_bar_abs',w); wb=pk.get('loss_of_vacuum_6kW_m2_first_blocked',{}).get('P_peak_bar_abs',w)
    out['choice']=dict(vent_id_m=NK,necks=len(NKS),opens_bar_abs=[n.get('opens_bar_abs',1.31) for n in NKS],P_quench_bar_abs=q,P_loss_of_vacuum_bar_abs=w2,P_loss_of_vacuum_one_neck_blocked_bar_abs=max(w,wb),vessel_design_bar_abs=3.0,limits='one fault: 3.0/1.3 = 2.31 bar. Two faults at once (vacuum lost and a neck blocked): 3.0 bar',pipe=f'as drawn: loss number {drawn(NK):.2f} on the area of the first neck, {drawn(NK,turn=TURN[1]):.2f} on the second. The same function as in analysis/safety/relief.py',pipe_rule=dict(longest_m=10,most_bends=4,why='As computed the double fault reaches 2.60 bar there, and 2.92 with a rougher turn, 30 kg more steel and twice the heat transfer in the pipe together. The heat of a lost vacuum, 6 kW/m2, is assumed and not among these. At 30 m it reaches 3.55, over the design pressure: a longer pipe needs a new sum. Source: analysis/quench/pipe_gas.json, field rule') if NK==.125 and len(NKS)==2 else 'not worked out for these necks',ok=bool(max(q,w2)<3.0/1.3 and max(w,wb)<3.0),not_in_here='gas only leaves. If liquid is thrown into the pipe the peaks are higher: analysis/safety/relief.json. The word ok speaks of gas only'); print(out['choice'])
    json.dump(json.loads(json.dumps(out,default=float)),open(HQ+'/vent.json','w'),indent=1)
