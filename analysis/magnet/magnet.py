"""Main magnet: homogeneity, stray field, peak field, energy, forces, hoop stress, operating margin."""
import sys, os; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+'/..',H]
import numpy as np, json; from params import *; from em import *; from peak import pack_field, peak
from scipy.optimize import brentq
C=coil_list(); c=[k[1] for k in C]; out={'I_op_A':I_OP}
def bc2(T): return 14.5*(1-(T/9.2)**1.7)
_a,_b,_g=.57,.90,2.32
def jc(B,T):
    t=T/9.2; b=B/bc2(T)
    if b>=1 or t>=1: return 0.
    h=lambda B,T:(1/B)*(B/bc2(T))**_a*(1-B/bc2(T))**_b*(1-(T/9.2)**1.7)**_g
    return JC_5T_42*h(B,T)/h(5.,4.2)
Asc=WIRE_Z*WIRE_R/(1+CU_SC)
# homogeneity on spheres
th=np.linspace(0,np.pi,181)
# the four spheres are 2/3, 8/9, 1 and 10/9 of DSV. Key names say 30, 40, 45, 50 cm (true for the reference); real sizes in sphere_diameter_m
out['DSV_m']=DSV; out['sphere_diameter_m']={}
for D0 in(.30,.40,.45,.50):
    D=D0*DSV/.45; q=f'{int(D0*100)}cm'; out['sphere_diameter_m'][q]=round(D,4)
    _,B=field(c,D/2*np.sin(th),D/2*np.cos(th)); mu=np.cos(th)
    # volume rms from zonal harmonics
    b=zonal(c,16,D/2)/B0*1e6; rms=np.sqrt(sum(b[n]**2/(2*n+1)*3/(2*n+3) for n in range(1,17)))
    out[f'ppm_pp_{q}']=(B.max()-B.min())/B0*1e6; out[f'ppm_vrms_{q}']=rms
out['B0_T']=zonal(c,2,DSV/2)[0]; out['zonal_ppm_r225']=(zonal(c,20,DSV/2)/B0*1e6).round(3).tolist()
# 5 gauss
f=lambda r,z:np.hypot(*[q.item() for q in field(c,r,z,4,6)])
lo=round(max(k[1] for k in c)+.4,1)      # start outside the windings; 1.3 m for the reference
last=lambda g:(lambda i:brentq(g,x5[i[-1]],x5[i[-1]+1]) if len(i) else float(lo))(np.where(np.array([g(x) for x in x5[:-1]])>0)[0]); x5=np.linspace(lo,14,60)
out['5G_radial_m']=last(lambda r:f(r,0.)-5e-4); out['5G_axial_m']=last(lambda z:f(1e-6,z)-5e-4)
ang=np.linspace(0,np.pi/2,46); env=[]
for a in ang:
    R=np.arange(lo,14,.05); v=np.hypot(*field(c,R*np.sin(a),R*np.cos(a),4,6)); i=np.where(v>5e-4)[0]
    env.append([float(R[i[-1]]*np.sin(a)),float(R[i[-1]]*np.cos(a))] if len(i) else [0,0])
env=np.array(env); out['5G_max_r_m'],out['5G_max_z_m']=env.max(0).tolist()
# energy, forces, peak fields. Field sampled on pack grid with subdivided sources
E=0; coils_out={}
for (nm,k) in C:
    r1,r2,z1,z2,NI=k; n=12; R=r1+(np.arange(n)+.5)*(r2-r1)/n; Z=z1+(np.arange(n)+.5)*(z2-z1)/n
    RR,ZZ=np.meshgrid(R,Z,indexing='ij'); src=[]
    br=np.zeros_like(RR); bz=br*0; A=br*0
    for nm2,k2 in C:
        m=9 if nm2==nm else 1      # odd subdivision avoids node coincidence
        x,y=pack_field(k2,RR,ZZ); br+=x; bz+=y
        q1,q2,p1,p2,ni=k2
        for i in range(m):
            for j in range(m):
                a_,z_,w=pack_nodes((q1+(q2-q1)*i/m,q1+(q2-q1)*(i+1)/m,p1+(p2-p1)*j/m,p1+(p2-p1)*(j+1)/m,ni/m/m),4,4)
                A+=aphi(a_,z_,RR[...,None],ZZ[...,None])@w
    J=NI/((r2-r1)*(z2-z1)); dA=(r2-r1)*(z2-z1)/n/n
    e=.5*np.sum(J*A*2*np.pi*RR)*dA; E+=e
    Fz=np.sum(-J*br*2*np.pi*RR)*dA; Fr=np.sum(J*bz*2*np.pi*RR)*dA
    # peak field on the pack boundary (closed-form near field; plain Gauss rings read 2 to 5% high here, see making/moments.md)
    Bp,Pp=peak(c,[q[0] for q in C].index(nm)); B=[Bp]; P=[Pp]; i=0
    Ic=jc(B[i],T_OP)*Asc
    ll=brentq(lambda s:jc(B[i]*s,T_OP)*Asc-I_OP*s,.1,20); Tcs=brentq(lambda T:jc(B[i],T)*Asc-I_OP,T_OP-3,9.19)
    coils_out[nm]=dict(r1=r1,r2=r2,z1=z1,z2=z2,NI=NI,J_A_mm2=abs(J)/1e6,Bpk=B[i],Bpk_at=P[i].tolist(),Ic_A=Ic,I_over_Ic=I_OP/Ic,loadline_frac=1/ll,Tcs_K=Tcs,
        BJR_peak_MPa=abs(J)*r1*(bz*np.sign(NI)).max()/1e6,hoop_mean_MPa=Fr/(2*np.pi)/((r2-r1)*(z2-z1))/1e6,Fz_kN=Fz/1e3,Fr_total_MN=Fr/1e6,
        wire_km=2*np.pi*(r1+r2)/2*abs(NI)/I_OP/1e3)
out['energy_MJ']=E/1e6; out['L_H']=2*E/I_OP**2; out['coils']=coils_out
out['wire_km']=sum(v['wire_km'] for v in coils_out.values()); out['wire_mass_kg']=out['wire_km']*1e3*WIRE_Z*WIRE_R*8700
out['Fz_sum_kN']=sum(v['Fz_kN'] for v in coils_out.values())
out=json.loads(json.dumps(out,default=float)); json.dump(out,open(H+'/magnet.json','w'),indent=1)
if __name__=='__main__':
    for k,v in out.items():
        if k!='coils': print(k,v)
    for k,v in coils_out.items():
        if '-' not in k: print(k,{a:(round(b,3) if not isinstance(b,list) else np.round(b,3).tolist()) for a,b in v.items()})
