"""Radial + axial stack of magnet and cryostat -> stack.json (CAD reads this). Lengths m, masses kg.
Cold parts are given at their COLD size (coil radii in params.py are operating sizes); multiply by warm_scale to machine at 293 K.
mirror=True: a second copy at -z. 'fill' = metal fraction left after holes. Class of all numbers: design choice / computed mass."""
import sys, os, json; from math import pi
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0,ROOT+'/analysis')
from params import *
RHO={'316L':7960.,'304L':7930.,'Al 1100-O':2710.,'Al 6061-T6':2700.,'winding':None,'MLI':None,'CFRP':1600.,'G10-CR':1850.,'copper':8960.}
SC={'316L':1/(1-.00297),'304L':1/(1-.00297),'winding':1/(1-.0031),'Al 1100-O':1/(1-.0039),'Al 6061-T6':1/(1-.0039)}   # integrated contraction 293->4 K (50 K for Al); see heat.py
V_CU=CU_SC/(1+CU_SC)*WIRE_Z*WIRE_R/(PITCH_Z*PITCH_R); V_SC=V_CU/CU_SC; V_EP=1-V_CU-V_SC
RHO_W=V_CU*8960+V_SC*6000+V_EP*1600        # glass-filled epoxy 1600 (assumed)
P=[]
def cyl(id,name,r1,r2,z1,z2,mat,stage,why,mirror=False,fill=1.,form='tube',**k):
    n=2 if mirror else 1; rho={'winding':RHO_W,'MLI':60.}.get(mat) or RHO[mat]
    P.append(dict(id=id,name=name,shape=form,r_in=r1,r_out=r2,z1=z1,z2=z2,mirror=mirror,material=mat,thickness_radial=round(r2-r1,5),thickness_axial=round(z2-z1,5),
      fill=fill,mass_kg_each=round(rho*fill*pi*(r2*r2-r1*r1)*(z2-z1),2),count=n,stage=stage,warm_scale=round(SC.get(mat,1),5) if stage!='300K' else 1.,why=why,**k))
# ---- loads that set thicknesses: quick force, hoop and energy sums (the finer ones are in magnet.json) ----
def loads():
    from em import field_split,aphi,pack_nodes; cl=coil_list(); o={}; E=0
    for nm,c in cl:
        if nm.endswith('-'): continue
        r1,r2,z1,z2,NI=c; n=8; R,Z=np.meshgrid(r1+(np.arange(n)+.5)*(r2-r1)/n,z1+(np.arange(n)+.5)*(z2-z1)/n,indexing='ij'); br=0;bz=0;A=0
        for n2,k in cl:
            m=9 if n2==nm else 1; x,y=field_split([k],R,Z,m,5,5); br=br+x; bz=bz+y; q1,q2,p1,p2,ni=k; e=np.linspace(q1,q2,m+1); f=np.linspace(p1,p2,m+1)
            for i in range(m):
                for j in range(m): a_,z_,w=pack_nodes((e[i],e[i+1],f[j],f[j+1],ni/m/m),4,4); A=A+aphi(a_,z_,R[...,None],Z[...,None])@w
        J=NI/((r2-r1)*(z2-z1)); dA=(r2-r1)*(z2-z1)/n/n; o[nm.rstrip('+')]=dict(Fz_N=float((-J*br*2*pi*R).sum()*dA),hoop_N=float((J*bz*R).sum()*dA)); E+=(2 if '+' in nm else 1)*.5*float((J*A*2*pi*R).sum()*dA)
    return o,E
import numpy as np
cs={n:(N,L,z,ri) for n,N,L,z,ri,s in COILS+[CENTRE]}
if set(cs)!={'M1','M2','M3','S1','S0'}: raise SystemExit('stack.py needs the coils M1, M2, M3, S1, S0; design.json has '+', '.join(cs))
LD,EMAG=loads(); F=lambda n:abs(LD[n]['Fz_N']); Fin=abs(sum(LD[n]['Fz_N'] for n in ('M1','M2','M3')))
ez=lambda n,q:cs[n][2]+q*cs[n][0]*PITCH_Z/2; ro=lambda n:cs[n][3]+cs[n][1]*PITCH_R; ri=lambda n:cs[n][3]; W=lambda n:cs[n][0]*PITCH_Z
r5=lambda x:round(x,5); up=lambda x,q=.0005:np.ceil(round(x/q,6))*q                 # round up to half millimetres
WARN=[]
# bands: thickness grows with the hoop force per metre of coil; reference S1 6 mm, M3 5 mm, M1 M2 3 mm, S0 5 mm
BREF=dict(M1=(.003,200,75.7e3/.147),M2=(.003,200,88.1e3/.1575),M3=(.005,400,178.9e3/.1617),S1=(.006,600,293e3/.1302),S0=(.005,400,27.0e3/.0567))
BAND={n:(float(up(max(.002,t*LD[n]['hoop_N']/W(n)/h-2e-5))),sg) for n,(t,sg,h) in BREF.items()}
RB=R_BORE_WARM; t_hb=None
# ---- axial chain from the coils outwards ----
t_th=max(.012,.0463*(F('M3')/980.5e3)**.5); t_so=float(up(max(.010,.025*(F('S1')/321.2e3)**.5-2e-5))); zw=min(ez('M3',-1)-t_th,ez('S1',-1)-.010); zw=r5(round(zw,4)); lim=ez('M2',1)+.032
if zw<lim: WARN.append('thrust flange squeezed by M2: room for %.0f mm, wants %.0f'%(1e3*(ez('M3',-1)-lim),1e3*(ez('M3',-1)-zw))); zw=r5(lim)
t_web=.015*max(.6,(F('S1')/321.2e3)**.5)**.5; t_web=float(up(t_web-2e-5))
ZF=round(max(ez('M3',1)+.035,ez('S1',1)+t_so+.010),4); ZHI=round(ZF+.0083,4)
# ---- radial chain outwards ----
fS=max(BAND['S1'][0],.004); RW=ro('S1')+fS; RHI=RW+.007; bpl=RHI-(RB+.030); TH=float(up(.018*bpl/.432-2e-5)); ZH=ZHI+TH; t_hs=float(up(max(.004,.006*RHI/.912)-2e-5))
# helium bore tube: Windenburg external pressure buckling at 3 bar with factor 3.3
wb=lambda t,D,L:2.42*193e9/(1-.09)**.75*(t/D)**2.5/(L/D-.45*np.sqrt(t/D)); t_hb=.004
while wb(t_hb,2*(RB+.024),2*ZHI)<3.29*3e5: t_hb+=.0005
t_hb=float(up(t_hb-2e-5)); RHB=RB+.024+t_hb; RF=RHB+.002; RHX=RHI+t_hs
if ri('M3')-RF<.012: raise SystemExit('M3 inner radius %.3f leaves %.0f mm for its former tube; needs R_BORE_WARM <= %.3f or a bigger coil'%(ri('M3'),1e3*(ri('M3')-RF),RB-(.012-ri('M3')+RF)))
RSI=RHX+.009; RSO=RSI+.006; RVI=RSO+.044; RVO=RVI+.008; ZS=ZH+.006; ZSO=ZS+.005; ZVI=ZSO+.031; b=RVI-RB-.003; T_END=float(up(.015*b/.524-2e-5)); H=ZVI+T_END
if abs(RVO-R_VES_OUT)>1e-4 or abs(2*H-L_VES)>1e-3: WARN.append('vessel follows the coils: outer radius %.3f, length %.3f; params.py says %.3f, %.3f'%(RVO,2*H,R_VES_OUT,L_VES))
# ---- warm ----
cyl('VV_BORE','Warm bore tube',RB,RB+.003,-H,H,'316L','300K','Holds vacuum; atmosphere pushes it outward, so it is in tension and cannot buckle in hoop')
cyl('VV_SHELL','Vacuum vessel outer shell',RVI,RVO,-H,H,'304L','300K','Atmosphere pushes in: sized by buckling and by support and lifting loads')
cyl('VV_END','Vacuum vessel end plate',RB+.003,RVI,ZVI,H,'304L','300K','Flat annular plate, welded last',True)
# ---- 50 K shield ----
cyl('MLI_BORE','MLI blanket, bore, 30 layers',RB+.0035,RB+.0135,-ZSO-.021,ZSO+.021,'MLI','gap','Radiation 300 K to shield')
cyl('MLI_OUTER','MLI blanket, outer, 40 layers',RSO+.0005,RSO+.0205,-ZSO-.021,ZSO+.021,'MLI','gap','Radiation 300 K to shield')
cyl('MLI_END','MLI blanket, ends, 40 layers',RB+.016,RSO+.0005,ZSO+.0005,ZSO+.0205,'MLI','gap','Radiation 300 K to shield',True)
cyl('RS_BORE','Radiation shield bore tube',RB+.016,RB+.019,-ZSO,ZSO,'Al 6061-T6','50K','Strong alloy: gradient leakage and quench eddy currents act here')
cyl('RS_SHELL','Radiation shield outer shell',RSI,RSO,-ZSO,ZSO,'Al 1100-O','50K','Pure aluminium spreads the stage 1 cold round the drum. 3 mm was too thin: 12 K spread and no heat balance')
cyl('RS_END','Radiation shield end plate',RB+.019,RSI,ZS,ZSO,'Al 1100-O','50K','Closes the shield',True)
cyl('MLI_COLD_B','MLI, 10 layers on helium vessel bore',RB+.0195,RB+.0235,-ZH,ZH,'MLI','gap','Radiation 50 K to 4 K')
cyl('MLI_COLD_O','MLI, 20 layers on helium vessel shell',RHX+.0005,RHX+.0075,-ZH,ZH,'MLI','gap','Radiation 50 K to 4 K')
cyl('MLI_COLD_E','MLI, 20 layers on helium vessel ends',RB+.024,RHX+.0005,ZH+.0005,ZH+.0055,'MLI','gap','Radiation 50 K to 4 K',True)
# ---- helium vessel ----
cyl('HV_BORE','Helium vessel bore tube',RB+.024,RHB,-ZH,ZH,'316L','4K','Pressure boundary; external-pressure buckling at quench sizes it')
cyl('HV_SHELL','Helium vessel outer shell',RHI,RHX,-ZH,ZH,'316L','4K','Pressure boundary; supports attach here')
cyl('HV_END','Helium vessel end plate',RHB,RHI,ZHI,ZH,'316L','4K','Flat annular plate, bends at quench pressure',True)
# ---- cold mass ----
rc=min(ri('M1'),ri('M2')); t_c=float(up(max(.010,Fin/(2*pi*(rc-.009)*21.05e6))-2e-5)); t_c=min(t_c,rc-RF); SC_MAX=Fin/(pi*(rc**2-(rc-t_c)**2)); hf=max(ro('M2')+.008,rc+.02)
if SC_MAX>100e6: WARN.append('centre tube stress %.0f MPa: no room for more steel'%(SC_MAX/1e6))
cyl('F_CENTRE','Former, centre tube',rc-t_c,rc,-zw,zw,'316L','4K','Carries the full inward pull of the M3, M2, M1 coils as compression')
for n in ('M1','M2'):
    if ri(n)-rc>1e-5: cyl(f'F_{n}LAND',f'Former, land under {n}',rc,ri(n),ez(n,-1),ez(n,1),'316L','4K',f'{n} inner radius is {1e3*(ri(n)-rc):.0f} mm larger than the centre tube',True)
cyl('F_THRUST','Former, M3 thrust flange',RF,ro('M3')+.010,zw,ez('M3',-1),'316L','4K',f"M3 pushes about {F('M3')/9810:.0f} tonnes-force on this face",True)
cyl('F_M3TUBE','Former, M3 end tube',RF,ri('M3'),ez('M3',-1),ZF,'316L','4K','M3 is wound on this',True)
cyl('F_M3KEEP','Former, M3 outer keeper flange',ri('M3'),ro('M3')+.010,ez('M3',1)+.005,ez('M3',1)+.035,'316L','4K','Winding cheek and axial preload ring; 5 mm wedge gap',True)
gap=lambda a,b_,t:min(t,max(.004,(b_-a)/2-.001)); g12=(ez('M1',1),ez('M2',-1)); tf2=gap(*g12,float(up(.020*max(.5,(F('M2')/203.8e3)**.5)-2e-5)))
cyl('F_M2IN','Former, M2 inner flange',rc,ro('M2')+.008,ez('M2',-1)-tf2,ez('M2',-1),'316L','4K',f"M2 pushes {F('M2')/1e3:.0f} kN toward the centre on this",True)
cyl('F_M2OUT','Former, M2 outer cheek',rc,ro('M2')+.008,ez('M2',1),ez('M2',1)+.012,'316L','4K','Winding cheek',True)
cyl('F_M1IN','Former, M1 inner flange',rc,ro('M1')+.008,ez('M1',-1)-gap(-ez('M1',-1),ez('M1',-1),.012),ez('M1',-1),'316L','4K',f"M1 pushes {F('M1')/1e3:.0f} kN toward the centre on this",True)
cyl('F_M1OUT','Former, M1 outer cheek',rc,ro('M1')+.008,ez('M1',1),ez('M1',1)+gap(*g12,.010),'316L','4K','Winding cheek',True)
cyl('WEB','Web plate, main to shield coils',rc,RW,zw-t_web,zw,'316L','4K','One machined face locates M3, S1 and the tie bars; 12 holes let helium and pipes through',True,fill=.75,form='plate with 12 holes')
cyl('S1_INFL','S1 bobbin inner flange',ri('S1')-.015,RW,zw,ez('S1',-1),'316L','4K','Bolts to the web',True)
cyl('S1_TUBE','S1 bobbin tube',ri('S1')-.015,ri('S1'),ez('S1',-1),ez('S1',1)+t_so,'316L','4K','S1 is wound on this',True)
cyl('S1_OUTFL','S1 bobbin outer flange',ri('S1'),RW,ez('S1',1),ez('S1',1)+t_so,'316L','4K',f"The main coils push S1 outward; it lands on this flange with {F('S1')/1e3:.0f} kN",True)
cyl('S0_TUBE','S0 bobbin tube',ri('S0')-.012,ri('S0'),-ez('S0',1)-.01165,ez('S0',1)+.01165,'316L','4K','Clamped to the 12 tie bars')
cyl('S0_FL','S0 bobbin flange',ri('S0'),ro('S0')+.008,ez('S0',1),ez('S0',1)+.01165,'316L','4K','Winding cheek',True)
for n in cs: cyl(n,f'Coil {n}, {cs[n][1]} layers x {cs[n][0]} turns',ri(n),r5(ro(n)),r5(ez(n,-1)),r5(ez(n,1)),'winding','4K','NbTi in copper channel, epoxy',n!='S0')
for n,(t,sig) in BAND.items(): cyl('BAND_'+n,f'Tension band on {n}, 316LN flat wire wound at {sig} MPa',r5(ro(n)),r5(ro(n)+t),r5(ez(n,-1)),r5(ez(n,1)),'316L','4K','Keeps the coil pressed on its former when energised; quench heater strips lie under it',n!='S0',wind_tension_MPa=sig)
# ---- discrete parts ----
def twin(nm):                                                                                # pull between a coil and its mirror image, kN: + is outward on the + side
    from em import field_split; c=dict(coil_list()); r1,r2,z1,z2,NI=c[nm+'+']; n=8; R,Z=np.meshgrid(r1+(np.arange(n)+.5)*(r2-r1)/n,z1+(np.arange(n)+.5)*(z2-z1)/n,indexing='ij'); br,_=field_split([c[nm+'-']],R,Z,2,6,6); return float((-NI/n/n*br*2*pi*R).sum()/1e3)
TW=twin('S1')
dt=float(np.ceil(round(max(.012,.036*(F('S1')/321.2e3)**.5)*1e3-.02,3))/1e3); rt=ri('S1')-.015-dt/2+.001 if abs(dt-.036)>1e-9 else ri('S1')-.032
D=[dict(id='TIE',name=f'Tie bar between webs, {dt*1e3:.0f} mm dia',count=12,material='316L',dia=dt,r_centre=round(rt,4),z1=-(zw-t_web),z2=zw-t_web,mass_kg_each=round(7960*pi*(dt/2)**2*2*(zw-t_web),2),stage='4K',why=f"The main coils push each shield coil outward, net {F('S1')/1e3:.0f} kN at full field; the shield pair itself pulls together with {abs(TW):.0f} kN. The bars hold them, in tension at full field and in compression if the main coils die first")]
# end plate lips (analysis/structure/proof.py) and the quench shunt copper. HV_* parts above stay the plain vessel: CAD sets the lips off from them
LIP=dict(bore=.006,bore_len=.020,shell=.012,shell_len=.035,fillet=.010); lb,ll,ls,lz,lf=(LIP[k] for k in ('bore','bore_len','shell','shell_len','fillet'))
v_lip=2*pi*((RHB+lb/2)*lb*ll+(RHB+lb/3)*2*lb*lb+(RHI-ls/2)*ls*lz+(RHI-ls/3)*2*ls*ls+(1-pi/4)*lf*lf*(RHB+lb+RHI-ls))       # full lip + 1:4 taper + corner fillet, one end
D.append(dict(id='LIP',name='End plate lips and corner fillets',count=2,material='316L',mass_kg_each=round(7960*v_lip,2),stage='4K',**{k+'_m':v for k,v in LIP.items()},why='The plain bore tube bends to twice its yield in the 1.43 times proof test; see analysis/structure/proof.json'))
rl=RHB+lb+.002; zl=ZHI-ll-4*lb-.002; D.append(dict(id='F_RELIEF',name='Former bore opened to clear the lips (mass removed)',count=2,material='316L',mass_kg_each=-round(7960*pi*max(0,rl*rl-RF*RF)*(ZF-zl),2),r_out=r5(rl),z1=r5(zl),z2=r5(ZF),stage='4K',why='Room for the bore tube lip'))
MSH=69.; src='scaled with stored energy from the reference machine'       # kg of copper for the three quench shunts
try:
    qj=json.load(open(ROOT+'/analysis/quench/quench.json'))
    if abs(qj['hand']['energy_MJ']-EMAG/1e6)<.01*EMAG/1e6: MSH=sum(qj['shunts']['copper_kg_each']); src='analysis/quench/quench.json'
    else: MSH*=EMAG/3.376e6
except (OSError,KeyError): MSH*=EMAG/3.376e6
D.append(dict(id='SHUNT',name='Quench shunt heat sinks, diodes, resistors, straps and bolts',count=1,material='copper',mass_kg_each=round(MSH+7.5,1),z1=-.30,z2=-.16,stage='4K',source='heat sinks: '+src+'; 7.5 kg of diodes, straps and bolts from cad/export/mass.json',why='Takes the energy if every heater fails'))
out=dict(units='m, kg',helium='bath',convention='cold parts at cold size; warm_scale converts to machining size',parts=P,discrete=D)
m=lambda f:sum(p['mass_kg_each']*p['count'] for p in P+D if f(p))
VS=sum(p['mass_kg_each']*p['count']/({'winding':RHO_W}.get(p['material']) or RHO[p['material']]) for p in P+D if p['stage']=='4K' and not p['id'].startswith('HV'))
Vtot=pi*(RHI**2-RHB**2)*2*ZHI; Vfree=Vtot-VS
# liquid level y=0.575 above axis: M coils always under; fraction of annulus below that level; the shield coil tops stand in cold vapour
from math import acos,sqrt
y=ro('M3')+.023; R=RHI; seg=R*R*acos(y/R)-y*sqrt(R*R-y*y); full=1-seg/(pi*(RHI**2-RHB**2))
out['totals']=dict(cold_mass_kg=m(lambda p:p['stage']=='4K'),coils_kg=m(lambda p:p['material']=='winding'),loose_copper_kg=m(lambda p:p['material']=='copper'),shield50_kg=m(lambda p:p['stage']=='50K'),vacuum_vessel_kg=m(lambda p:p['stage']=='300K'),
  helium_free_volume_L=Vfree*1e3,fill_fraction=full,helium_liquid_L=Vfree*full*1e3,winding_density=RHO_W,vol_frac=dict(Cu=V_CU,NbTi=V_SC,epoxy=V_EP))
out['loads']={n:{k:round(v,1) for k,v in q.items()} for n,q in LD.items()}; out['energy_MJ']=EMAG/1e6; out['vessel']=dict(r_out=r5(RVO),length=r5(2*H)); out['warnings']=WARN; out['centre_tube_stress_MPa']=SC_MAX/1e6
try: # supports, neck and cold head, added by heat.py once sized
    ex=json.load(open(ROOT+'/analysis/cryo/stack_extra.json')); out['discrete']+=ex['discrete']; out['neck']=ex.get('neck'); out['necks']=ex.get('necks'); out['port_rings']=ex.get('port_rings'); out['turret']=ex.get('turret')
except FileNotFoundError: pass
if __name__=='__main__':
    json.dump(out,open(ROOT+'/analysis/cryo/stack.json','w'),indent=1); print(json.dumps(out['totals'],indent=1)); [print('WARNING',w) for w in WARN]
    for p in P: print(f"{p['id']:11s}{p['r_in']:.4f} {p['r_out']:.4f} {p['z1']:+.4f} {p['z2']:+.4f} x{p['count']} {p['material']:11s}{p['mass_kg_each']:8.1f}")
    # overlap check on cold+warm solids
    S=[(p['id'],p['r_in'],p['r_out'],s*p['z1'] if s>0 else -p['z2'],p['z2'] if s>0 else -p['z1']) for p in P for s in ((1,-1) if p['mirror'] else (1,))]
    e=1e-6
    for i in range(len(S)):
        for j in range(i):
            a,b=S[i],S[j]
            if a[1]<b[2]-e and b[1]<a[2]-e and a[3]<b[4]-e and b[3]<a[4]-e: print('OVERLAP',a,b)
