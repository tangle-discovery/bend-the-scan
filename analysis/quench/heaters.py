"""Quench heaters: strip, insulation, supply, and firing delay from 1D transient heat diffusion (implicit finite volumes). -> heaters.json"""
from common import *; import json
w,t,ins,back=.020,25e-6,.20e-3,.50e-3; rho=5.3e-7                      # 316L strip at 4 K; insulation toward coil: 2 x 50 um polyimide + 100 um glass-epoxy
V0,C=900.,15e-3; rm=rho/(w*t); inf,L,K,_=load({n:(12,16) for n in NAMES},'a')
ln={n:2*np.pi*dict(COIL)[n][1] for n in NAMES}
BR=[['M1+','M2+','M3+'],['M1-','M2-','M3-'],['S1+','S0'],['S1-']]; ball=[0,0,0,5.]
Rb=[rm*sum(ln[n] for n in b)+x for b,x in zip(BR,ball)]; Rp=1/sum(1/r for r in Rb); tau=Rp*C
def cins(T): return cp('G10',T)*1600
def delay(Tc_,q0,h=1.,nf=1,dt=2e-4,tmax=.3):
    """time for the first wire layer to reach Tc_; layers: band steel | back | strip | insulation | wire layers 1.4 mm Cu-NbTi with 0.1 mm epoxy"""
    dx=[];ty=[]
    def add(L_,n,m): dx.extend([L_/n]*n); ty.extend([m]*n)
    add(3e-3,6,'s');add(back,8*nf,'i');add(t,1,'h');add(ins,8*nf,'i')
    for _ in range(4): add(1.4e-3,4*nf,'w'); add(.1e-3,2*nf,'i')
    dx=np.array(dx);ty=np.array(ty);T=np.full(len(dx),4.2);jw=np.where(ty=='w')[0][:4*nf]; js=np.where(ty=='h')[0][0]; tt=0;Tp=4.2
    while tt<tmax:
        c=np.where(ty=='i',cins(T),np.where(ty=='w',cv_wire(T,0,(.875,.125,0.)),7960*cp('316L',T)))
        k_=np.where(ty=='i',.5*k('G10 normal',T),np.where(ty=='w',300.,k('316L',T)))           # factor .5: polyimide and glue lines conduct worse than G10 (assumed)
        G=1/(dx[1:]/2/k_[1:]+dx[:-1]/2/k_[:-1]); n=len(T); A=np.zeros((n,n)); q=np.zeros(n); q[js]=q0*np.exp(-2*tt/tau)
        i=np.arange(n-1); A[i,i]+=G;A[i+1,i+1]+=G;A[i,i+1]-=G;A[i+1,i]-=G; M_=c*dx/dt; T=np.linalg.solve(A+np.diag(M_),M_*T+q); tt+=dt; Tp=max(Tp,T[js])
        if T[jw].mean()>Tc_: return tt,Tp
    return None,Tp
rows={}
for b,r in zip(BR,Rb):
    I=V0/r; q=I*I*rm/w
    for n in b:
        i=NAMES.index(n); R,Z,br,bz,fl=inf[n]; Bv=np.hypot(br[:,:9].sum(1),bz[:,:9].sum(1))*I_OP; k_=R>R.max()-1e-6; Bo=Bv[k_].min(); Tn=Tcs(Bo,I_OP); d,Tp=delay(Tn,q)
        rows[n]=dict(strip_length_m=ln[n],strip_R_ohm=rm*ln[n],I_peak_A=I,power_W_cm2=q/1e4,B_at_strip_min_T=Bo,Tcs_K=Tn,delay_ms=d*1e3,strip_peak_K=Tp)
c=rows['M1+']; d2,_=delay(c['Tcs_K'],c['power_W_cm2']*1e4,nf=2,dt=1e-4); d1=c['delay_ms']
alpha=.5*float(k('G10 normal',30.))/float(cins(30.))
o=dict(units='SI unless named',strip=dict(material='316L foil, annealed',thickness_um=25,width_mm=20,turns=1,insulation_to_coil='2 x 50 um polyimide film + 0.10 mm glass-epoxy',insulation_to_band='0.5 mm G10',place='on the outer face of each coil, under the tension band',per_coil=2,circuit_A_z_offset='+1/4 of coil width',circuit_B_z_offset='-1/4 of coil width',area_covered_fraction_M3=2*w/(dict(COIL)['M3+'][3]-dict(COIL)['M3+'][2])),
  strips=[dict(coil=n,circuit=s_,r=dict(COIL)[n][1],z=(dict(COIL)[n][2]+dict(COIL)[n][3])/2+q*(dict(COIL)[n][3]-dict(COIL)[n][2])/4,width=w,thickness=t) for n in NAMES for s_,q in (('A',1),('B',-1))],
  supply=dict(per_circuit='own capacitor bank, own detector, own feedthrough; mains-charged with battery hold-up',V=V0,C_mF=C*1e3,energy_kJ=.5*C*V0**2/1e3,branches=BR,ballast_ohm=ball,branch_R_ohm=Rb,parallel_R_ohm=Rp,tau_ms=tau*1e3,I_total_A=V0/Rp),
  detector=dict(principle='voltage-tap bridge: each coil against its mirror twin, so ramp voltage cancels',threshold_V=10.,validation_ms=20.),
  coils=rows,delay_worst_ms=max(r['delay_ms'] for r in rows.values()),delay_used_in_quench_s=None,mesh_check_ms=[d1,d2*1e3],hand=dict(diffusion_time_ms=ins**2/(2*alpha)*1e3,strip_energy_J_cm2=q*tau/2/1e4,note='x^2/2a at 30 K properties'),
  redundancy='A and B are independent; case half in quench.py runs with B dead. All dead: case fail.',cls='computed from assumed insulation data; the delay would be measured on a sample strip')
o['delay_used_in_quench_s']=round(.02+max(.030,1.25*o['delay_worst_ms']/1e3),4)    # 30 ms floor: the hand value at 30 K properties; computed 3 ms looks optimistic because it ignores contact resistance
json.dump(json.loads(json.dumps(o,default=float)),open(HQ+'/heaters.json','w'),indent=1)
if __name__=='__main__': print(Rb,Rp,tau,o['delay_worst_ms'],o['delay_used_in_quench_s'],o['mesh_check_ms'],o['hand'],o['supply']['energy_kJ']); [print(n,{a:round(b,2) for a,b in r.items()}) for n,r in rows.items()]
