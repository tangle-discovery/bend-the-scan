"""Supports, heat balance against the published cold head map, cold-head-off transient, contraction, cooldown. Writes heat.json, stack_extra.json."""
import sys,os,json; import numpy as np; from math import pi,sqrt,sin,cos,radians
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']
from props import *; from params import *; import CoolProp.CoolProp as CP
from scipy.optimize import brentq
ST=json.load(open(H+'/stack.json')); M=ST['totals']['cold_mass_kg']; VL=ST['totals']['helium_liquid_L']*1e-3; VF=ST['totals']['helium_free_volume_L']*1e-3
G_={p['id']:p for p in ST['parts']}; q_=lambda i,k_:G_[i][k_]; QUICK=bool(os.environ.get('QUICK'))
RSr,RSo,RSz=q_('RS_SHELL','r_in'),q_('RS_SHELL','r_out'),q_('RS_SHELL','z2'); rs_m=(RSr+RSo)/2; t_sh=RSo-RSr; rb1,rb2=q_('RS_BORE','r_in'),q_('RS_BORE','r_out'); rb_m=(rb1+rb2)/2; t_end=q_('RS_END','thickness_axial')
rv1,rv2,ZHV=q_('HV_BORE','r_in'),q_('HV_SHELL','r_out'),q_('HV_SHELL','z2'); LV=ST['vessel']['length']
P0=1.05e5; rL=CP.PropsSI('D','P',P0,'Q',0,'He'); hfg=CP.PropsSI('H','P',P0,'Q',1,'He')-CP.PropsSI('H','P',P0,'Q',0,'He'); g=9.81
out={'class':{'published':'capacity map, MLI flux, NIST fits','assumed':'items flagged a in the budget','computed':'the rest'}}
# ---------- 1 supports: 8 glass-epoxy racetrack straps, tangential, tilted back toward the midplane ----------
W=(M+VL*rL)*g; PIN=dict(dia=.020,strap_width=.030,cheek_inner=.0155,cheek_thick=.012); r1,r2=rv2+.016,ST['vessel']['r_out']-.017; tilt=radians(20); chord=sqrt(r2*r2-r1*r1); Ls=chord/cos(tilt)
a_v,a_ax,a_lat=4.,2.,1.5         # g, total static-equivalent, one direction at a time (assumed handling limit)
az=radians(45)                   # inner lugs at 45 deg; a tangent strap there is 45 deg to vertical
# rigid cold mass on 8 pretensioned springs: only the 4 straps on the loaded side are counted (slack side ignored)
c=sin(az)*cos(tilt); Tv=a_v*W/(4*c); Tl=a_lat*W/(4*c); Ta=a_ax*W/(4*sin(tilt)); T1g=W/(8*c); pre=22e3
Tmax=max(Tv,Tl,Ta)+pre/2; S_ult=1100e6; SF=3.; A=Tmax/(S_ult/SF); A=np.ceil(round(A*1e6/10,6))*10e-6
E=45e9; ks=E*A/Ls; fv=sqrt(8*ks*c*c/(W/g))/(2*pi); fa=sqrt(8*ks*sin(tilt)**2/(W/g))/(2*pi)
dr=r1*float(dl('316L',4.2)); zi=ZHV-.045; dz=zi*float(dl('316L',4.2)); own=Ls*.5*(float(dl('G10 warp',4.2))+float(dl('G10 warp',150.)))
p_in=np.array([r1,0,zi]); p_out=np.array([r1,chord,zi-Ls*sin(tilt)]); L0=np.linalg.norm(p_out-p_in); L1=np.linalg.norm(p_out-(p_in+[dr,0,dz]))
dT=(L1-L0-own)*ks
out['supports']=dict(design='8 filament-wound S-glass/epoxy racetrack straps, 4 per end, tangential at 45 deg azimuth, tilted 20 deg toward the midplane',length_m=Ls,area_each_mm2=A*1e6,
  design_load_g=dict(vertical=a_v,axial=a_ax,lateral=a_lat,note='assumed, one at a time, includes gravity; settled by a shock recorder on a real shipment'),
  weight_kN=W/1e3,T_vertical_kN=Tv/1e3,T_axial_kN=Ta/1e3,T_lateral_kN=Tl/1e3,T_max_kN=Tmax/1e3,strength_MPa=S_ult/1e6,strength_class='assumed, unidirectional S-glass/epoxy typical',SF=S_ult*A/Tmax,
  T_static_1g_kN=T1g/1e3,f_vertical_Hz=fv,f_axial_Hz=fa,cooldown_dr_mm=dr*1e3,cooldown_dz_mm=dz*1e3,strap_shrink_mm=own*1e3,cooldown_tension_change_kN=dT/1e3,pretension_warm_kN=pre/1e3,pretension_cold_kN=(pre+dT)/1e3,lower_strap_cold_at_rest_kN=(pre+dT-T1g)/1e3,
  sag_1g_mm=W/(8*ks*c*c)*1e3)
# ---------- 2 cold head map: SHI RDE-418D4, 50 Hz, digitised from the published map (T1,T2 at Q1,Q2) ----------
Q1g=np.array([0,20,40,60,80.]); Q2g=np.array([0,1.8,5.])
T1g_=np.array([[32.6,37.5,45.0,57.5,81.6],[33.6,39.0,47.8,61.5,84.3],[34.3,41.4,51.2,67.7,96.]])
T2g_=np.array([[2.16,2.20,2.28,2.35,2.41],[4.32,4.26,4.32,4.07,4.00],[6.85,6.85,6.3,6.0,6.1]])
from scipy.interpolate import RegularGridInterpolator as RG
f1=RG((Q2g,Q1g),T1g_,bounds_error=False,fill_value=None); f2=RG((Q2g,Q1g),T2g_,bounds_error=False,fill_value=None)
def head(Q1,Q2): return f1((Q2,Q1)).item(),f2((Q2,Q1)).item()
def cap2(Q1,T2): return brentq(lambda q:head(Q1,q)[1]-T2,0,5)
# ---------- 3 loads as functions of shield temperature ----------
ar=lambda r,L:2*pi*r*L
A50=ar(rb_m,2*RSz)+ar(rs_m,2*RSz)+2*pi*(RSo**2-rb1**2); A4=ar(rv1+.003,2*ZHV)+ar(rv2-.003,2*ZHV)+2*pi*(rv2**2-rv1**2)
lock=lambda Th,Tc,N,nb:8.95e-8*nb**2.56*(Th+Tc)/2*(Th-Tc)/(N+1)+5.39e-10*.031*(Th**4.67-Tc**4.67)/N   # NASA/Lockheed shape
q50=lambda Ts:1.0*lock(300,Ts,30,20)/lock(300,50,30,20)            # published 1 W/m2, 30 layers, 300-50 K (CERN, arXiv 1501.07154)
A4b=ar(rv1+.003,2*ZHV); A4o=A4-A4b
q4b=lambda Ts:.050*lock(Ts,4.2,10,20)/lock(50,4.2,10,20)           # bore: published 0.05 W/m2, 10 layers, 50-1.9 K (same source)
q4o=lambda Ts:q4b(Ts)*lock(Ts,4.2,20,20)/lock(Ts,4.2,10,20)        # shell and ends: 20 layers, scaled by layer count (assumed scaling)
seam=1.15                                                          # straps, neck and seams cut the blanket (assumed)
intercept=.5
DN=[.08,.10,.125,.15,.20,.25,.30]; need=.125*max(ST['energy_MJ']/3.376,A4/17.7)**.5; NN=2; neck=dict(id=next((d for d in DN if d>=.95*need),.30),wall=.4e-3,L1=.25,L2=.35)      # two equal necks, each enough alone if the other is blocked (analysis/safety/relief.json); the longer cold part pays for the second one
sleeve=dict(id=.150,wall=.4e-3,L1=.22,L2=.20)
RIP=dict(high=.007,pitch=.008); WAVES=dict(neck_cold=36,neck_warm=8,sleeve_cold=20,sleeve_warm=0)      # rippled (bellows) stretches: how many waves on each part. Before, the whole tube was taken as rippled, path twice the height; the drawing had short stretches 5 mm deep, which let 1.5 to 1.7 times more heat down
_z=np.linspace(0,RIP['pitch'],2001); ARC=np.hypot(np.diff(_z),np.diff(RIP['high']/2*np.cos(2*pi*_z/RIP['pitch']))).sum()/RIP['pitch']
def path(w,L): return 1+(ARC-1)*WAVES[w]*RIP['pitch']/L                # metal path / height
kHe=lambda a,b:np.trapezoid([CP.PropsSI('L','T',t,'P',1.05e5,'He') for t in np.linspace(max(a,4.4),b,60)],np.linspace(max(a,4.4),b,60))
KH=kHe(50,300); KL=kHe(4.4,50)
tube=lambda d,a,b,L,w:kint('316L',a,b)*pi*d['id']*d['wall']/L/path(w,L)
gasA=pi/4*neck['id']**2; gasS=pi/4*sleeve['id']**2-pi/4*.12**2
grad50,grad4=5.0,.10; wire50,wire4=.6,.03; I_on=False
import os,sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../cad')); import winding_sheet; NJ=winding_sheet.sheet()['joints']      # one joint count for the whole machine: cad/winding_sheet.py
TIE50=dict(area=36e-6,length=.142)      # eight glass ties that hang the shield in the vacuum vessel: cad/layout.py
def L50(Ts): return dict(radiation_MLI=q50(Ts)*A50*seam,supports=8*A*kint('G10 warp',Ts,300)/(Ls*intercept),neck_tube=NN*tube(neck,Ts,300,neck['L1'],'neck_warm'),shield_ties=8*TIE50['area']*kint('G10 warp',Ts,300)/TIE50['length'],
   neck_gas=NN*KH*gasA/neck['L1'],coldhead_sleeve=tube(sleeve,Ts,300,sleeve['L1'],'sleeve_warm')+KH*gasS/sleeve['L1'],residual_gas=.5*2.1*1e-4*(300-Ts)*A50*.1,wiring_a=wire50,gradient_eddy_a=grad50)
def Tbore(Ts):
    """bore tube of the shield: 3 mm 6061, cooled only at its two ends, loaded by its blanket and by all the gradient eddy heat"""
    Ab=ar(rb_m,2*RSz); Qb=q50(Ts)*Ab*seam+grad50; qe=q50(Ts)*2*pi*(RSr**2-rb2**2)*seam/2
    dTe=(Qb/2+qe/2)*np.log(RSr/rb2)/(2*pi*float(k('Al 1100-O',Ts))*t_end); T0=Ts+dTe; dm=Qb/Ab*RSz**2/(2*float(k('Al 6061-T6',T0+2))*(rb2-rb1))
    return T0,T0+dm,T0+2/3*dm
def L4(Ts): return dict(radiation_MLI=(q4b(Tbore(Ts)[2])*A4b+q4o(Ts)*A4o)*seam,supports=8*A*kint('G10 warp',4.2,Ts)/(Ls*(1-intercept)),neck_tube=NN*tube(neck,4.2,Ts,neck['L2'],'neck_cold'),
   neck_gas=NN*KL*(Ts/50)**1.7*gasA/neck['L2'],coldhead_sleeve=tube(sleeve,4.2,Ts,sleeve['L2'],'sleeve_cold')+KL*(Ts/50)**1.7*gasS/sleeve['L2'],residual_gas=.5*2.1*1e-5*(Ts-4.2)*A4,
   wiring_a=wire4,gradient_eddy_a=grad4,joints=NJ*1e-11*I_OP**2,conduction_note=0.)
# shield temperature spread: unrolled outer shell, cold spot at the turret, 2D finite differences (k at local T)
def shield(Tc,Q1,n=61,t=None):
    t=t or t_sh
    r=rs_m; Lz=RSz+(RSr-rb2)/2     # half length plus a slice of the end plate; symmetric halves
    nth=n; nz=n//2*2+1; dx=pi*r/(nth-1); dy=2*Lz/(nz-1); q=Q1/(2*pi*r*2*Lz); T=np.full((nth,nz),Tc+5.)
    import scipy.sparse as sp, scipy.sparse.linalg as sl
    idx=np.arange(nth*nz).reshape(nth,nz)
    for it in range(4):
        R,Cc,V=[],[],[]; b=np.full(nth*nz,q*dx*dy); wx=np.ones(nth); wx[[0,-1]]=.5; wy=np.ones(nz); wy[[0,-1]]=.5; b=(q*dx*dy*np.outer(wx,wy)).ravel()
        K=k('Al 1100-O',T)*t
        for ax,(h1,h2,w) in enumerate(((dy,dx,wy),(dx,dy,wx))):
            a=idx[:-1,:] if ax==0 else idx[:,:-1]; bb=idx[1:,:] if ax==0 else idx[:,1:]
            Km=(K.ravel()[a]+K.ravel()[bb])/2*h1/h2*(w[None,:] if ax==0 else w[:,None])
            a,bb,Km=a.ravel(),bb.ravel(),Km.ravel(); R+=[a,bb,a,bb]; Cc+=[a,bb,bb,a]; V+=[Km,Km,-Km,-Km]
        G=sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(Cc))),shape=(nth*nz,)*2).tolil()
        X,Y=np.meshgrid(np.arange(nth)*dx,(np.arange(nz)-(nz-1)/2)*dy,indexing='ij'); cold=idx[np.hypot(X,Y)<=.20]   # 40 cm copper spreader
        for i in cold: G.rows[i]=[i]; G.data[i]=[1.]; b[i]=Tc
        T=sl.spsolve(G.tocsr(),b).reshape(nth,nz)
    return T.mean(),T.max()
dT_link1,dT_cond=1.0,.15           # K, stage 1 braid and recondenser film (assumed)
Ts=50.
for _ in range(40):
    Q1=sum(L50(Ts).values()); Q2=sum(L4(Ts).values()); T1,T2=head(Q1,Q2); Tm,Tx=shield(T1+dT_link1,Q1,31); Ts=.5*Ts+.5*Tm
Tm61,Tx61=shield(T1+dT_link1,Q1,61); Tm121,Tx121=(Tm61,Tx61) if QUICK else shield(T1+dT_link1,Q1,121)
Tb=T2+dT_cond; C=cap2(Q1,4.2-dT_cond); C42=cap2(Q1,4.2)
out['budget_50K_W']=L50(Ts); out['budget_4K_W']=L4(Ts); out['budget_4K_W'].pop('conduction_note')
meas=np.interp(Q1,[0,10,20,30,40,50],[2.25,2.25,2.0,2.0,1.75,1.49])
out['balance']=dict(cold_head='SHI RDE-418D4 (50 Hz, F-70 compressor)',Q1_W=Q1,Q2_W=Q2,T_stage1_K=T1,T_stage2_K=T2,shield_mean_K=Ts,shield_shell_max_K=Tx61,shield_bore_end_K=Tbore(Ts)[0],shield_bore_middle_K=Tbore(Ts)[1],shield_max_K=max(Tx61,Tbore(Ts)[1]),bath_K_without_heater=Tb,
  shield_mesh_convergence=dict(n=[31,61,121],T_mean=[Tm,Tm61,Tm121],T_max=[Tx,Tx61,Tx121]),
  capacity_4p2K_map_W=C42,capacity_4p2K_measured_ANL_W=meas,capacity_at_recondenser_4p05K_W=C,margin_W=C-Q2,margin_ratio=C/Q2,ratio_with_worn_head_minus20pct=.8*C/Q2,heater_to_hold_4p2K_W=C-Q2,
  ratio_with_408D2_class_1W=1.0/Q2)
# hand check: radiation alone and support conduction by round numbers
out['hand']=dict(MLI50_W=1.0*A50,MLI4_W=.05*A4b+.026*A4o,straps50_W=8*A*150/(Ls/2),areas_m2=[A50,A4b,A4o],note='shield area at 1 W/m2; bore at 0.05 and the rest at 0.026 W/m2; G10 integral 150 W/m')
# ---------- 4 cold head off ----------
Msh=ST['totals']['shield50_kg']; dead50,dead4=10.,.25     # W, stopped cold head leak (assumed)
def off(dt=600.,vent=True,level0=1.,days=60):
    T=Ts; m=VL*rL*level0; m0=m; t=0; tr=[]; mmin=m0*.35
    while m>mmin and t<days*86400:
        q2=sum(L4(T).values())-grad4+dead4; q1=sum(L50(T).values())-grad50+dead50
        md=q2/hfg; q1-=.6*md*5200*(T-4.2)         # leaving gas cools the neck and shield, 60 percent used (assumed)
        T+=q1*dt/(Msh*cp('Al 1100-O',T)); m-=md*dt; t+=dt; tr.append((t/86400,T,q2,m/rL*1e3))
    return np.array(tr)
tr=off(); trh=off(300.)
# sealed: constant volume from 1.05 to 1.31 bar abs (relief lifts)
mg=(VF-VL)*CP.PropsSI('D','P',P0,'Q',1,'He'); mt=VL*rL+mg; rho=mt/VF
Prel=1.31e5; U=lambda P:mt*CP.PropsSI('U','P',P,'D',rho,'He'); dU=U(Prel)-U(P0)
i=np.where(np.cumsum(np.r_[tr[0,2]*600,tr[1:,2]*600])>dU)[0][0]
def cross(L): j=np.where(tr[:,3]<L)[0]; return float(tr[j[0],0]) if len(j) else None
out['cold_head_off']=dict(sealed_hours_to_relief=tr[i,0]*24,relief_bar_abs=Prel/1e5,energy_absorbed_kJ=dU/1e3,Q4_start_W=tr[0,2],Q4_after_5d_W=float(np.interp(5,tr[:,0],tr[:,2])),shield_after_5d_K=float(np.interp(5,tr[:,0],tr[:,1])),
  boiloff_L_per_day_5d=float(np.interp(5,tr[:,0],tr[:,2]))/hfg/rL*1e3*86400,days_to_1300_L=cross(1300) if VL>1.3 else None,days_to_35pct=float(tr[-1,0]),timestep_check_days=[float(tr[-1,0]),float(trh[-1,0])],
  trace=dict(day=tr[::max(1,len(tr)//150),0].round(3).tolist(),shield_K=tr[::max(1,len(tr)//150),1].round(2).tolist(),Q4_W=tr[::max(1,len(tr)//150),2].round(3).tolist(),litres=tr[::max(1,len(tr)//150),3].round(1).tolist()))
# ---------- 5 cooldown ----------
f=ST['totals']['vol_frac']; mc=ST['totals']['coils_kg']; mk=ST['totals']['loose_copper_kg']; ms=M-mc-mk; rw=ST['totals']['winding_density']
def Hc(a,b): x=np.linspace(a,b,1500); return ms*hint('316L',a,b)+mk*hint('Cu',a,b)+mc/rw*np.trapezoid(cv_wire(x),x)
H1=Hc(77.,293.); H2=Hc(4.2,77.); Hs=Msh*hint('Al 1100-O',Ts,293.)
hN=CP.PropsSI('H','P',1.05e5,'Q',1,'N2')-CP.PropsSI('H','P',1.05e5,'Q',0,'N2'); rN=CP.PropsSI('D','P',1.05e5,'Q',0,'N2')
eta=.6; Tav=293-.5*(293-77); LN=H1/((hN+eta*1040*(Tav-77))*rN)*1e3
def LHe(eta,T0=77.):    # gas leaves at a fraction eta of the metal temperature rise
    T=np.linspace(T0,4.3,1500); dH=[Hc(b,a) if 0 else (ms*cp('316L',(a+b)/2)+mk*cp('Cu',(a+b)/2)+mc/rw*cv_wire((a+b)/2))*(a-b) for a,b in zip(T[:-1],T[1:])]
    return sum(d/(hfg+eta*5200*((a+b)/2-4.2)) for d,a,b in zip(dH,T[:-1],T[1:]))/rL*1e3
out['cooldown']=dict(energy_293_77_MJ=H1/1e6,energy_77_4_MJ=H2/1e6,shield_MJ=Hs/1e6,LN2_L=LN,LN2_min_L=H1/((hN+1040*(Tav-77))*rN)*1e3,LHe_cool_from_77K_L=LHe(.5),LHe_ideal_L=LHe(1.),LHe_latent_only_L=H2/hfg/rL*1e3,
  LHe_fill_L=VL*1e3,LHe_total_L=(LHe(.5)+VL*1e3)*1.1,days_LN2=LN/60/24+.5,days_soak_purge_pump=1.0,days_LHe=(LHe(.5)+VL*1e3)*1.1/250/24*1.5+.5,note='60 L/h LN2 and 250 L/h LHe transfer (assumed); nitrogen must be blown out and checked before helium')
out['contraction_mm']=dict(coil_radius_M3=(q_('M3','r_in')+q_('M3','r_out'))/2*float(dl_cu(4.2))*1e3,former_radius_at_M3=q_('M3','r_in')*float(dl('316L',4.2))*1e3,cold_half_length=ZHV*float(dl('316L',4.2))*1e3,shield_half_length_50K=RSz*float(dl('Al',50.))*1e3,shield_bore_radius=rb1*float(dl('Al',50.))*1e3,vessel_bore_radius=rv1*float(dl('316L',4.2))*1e3)
out['gaps_after_cooldown_mm']=dict(bore_tube_to_shield_bore_cold=13.0,machined_shield_bore_radius_mm=1e3*rb1*(1-float(dl('Al',50.))),note='stack.json is drawn cold; the warm shield bore is machined bigger by the shield_bore_radius contraction')
json.dump(out,open(H+'/heat.json','w'),indent=1,default=float)
NECKS=[dict(id=f'NECK{i+1}',vent_tube_id=neck['id'],wall=neck['wall'],length=neck['L1']+neck['L2'],length_cold_part=neck['L2'],azimuth_deg=a,z=round(-.338*LV/1.7,3),opens_bar_abs=p,ripples=dict(high_m=RIP['high'],pitch_m=RIP['pitch'],starts_above_vessel_m=[.014,neck['L2']+.080],number=[WAVES['neck_cold'],WAVES['neck_warm']]),why=w) for i,(a,p,w) in enumerate(((90,1.31,'first way out: relief valve, burst disc and quench pipe; the leads go in here'),(110,1.6,'second way out on a pipe of its own, in case the first is blocked')))]
ex=dict(discrete=[dict(id='STRAP',name='Glass-epoxy support strap',count=8,material='S-glass/epoxy, unidirectional',area_mm2=A*1e6,length=round(Ls,4),r_inner_end=r1,r_outer_end=r2,z_inner=zi,z_outer=round(zi-Ls*sin(tilt),4),inner_azimuth_deg=[45,135,225,315],pin=PIN,swept_azimuth_deg=round(float(np.degrees(np.arctan2(chord,r1))),2),mass_kg_each=round(A*Ls*2*2000,2),stage='300K-50K-4K',why=f'Holds {W/g/1e3:.1f} t at 4 K, carries shipping shock, leaks almost no heat'),
  dict(id='COLDHEAD',name='Sumitomo RDE-418D4 two-stage GM cold head',count=1,material='bought',mass_kg_each=18.5,stage='300K-4K',why='Recondenses the helium; mass is approximate')],
  neck=NECKS[0],necks=NECKS,port_rings=dict(thickness_m=.010,outside_diameter_m=dict(neck=.240,sleeve=.300),collar_m=[.005,.012],flush='outside',why='stiffen the shell round the three holes; thin enough to slide over the cold mass already welded in (analysis/structure/neck.json)'),turret=dict(sleeve_id=sleeve['id'],sleeve_length=sleeve['L1']+sleeve['L2'],ripples=dict(high_m=RIP['high'],pitch_m=RIP['pitch'],starts_above_vessel_m=[.014],number=[WAVES['sleeve_cold']]),azimuth_deg=70,z=round(.10*LV/1.7,3),height_above_shell=.42))
json.dump(ex,open(H+'/stack_extra.json','w'),indent=1,default=float)
if __name__=='__main__':
    o=json.loads(json.dumps(out,default=float)); o['cold_head_off'].pop('trace'); print(json.dumps(o,indent=1))
