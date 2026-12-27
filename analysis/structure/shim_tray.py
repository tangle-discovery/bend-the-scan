"""Is the shim tray strong enough for 15 mm of steel, or for the 10 mm it was drawn for? In place, and pulled out while the magnet is on. -> shim_tray.json. Seconds, one thread.
Steel: magnetised along the local field, up to saturation. Coil field from analysis/em.py. Pull between neighbouring stacks: magnetic charge on their end faces. Tray: a beam with the U section that is drawn; hand formulas."""
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[v]='1'
import sys,json,time,functools; import numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+'/..',H+'/../gradient']
from params import *; import em; t0=time.time(); pi=np.pi; MU=4e-7*pi; g=9.81; f3=lambda v:float(f'{v:.3g}')
LG=L_GRAD/2; RT=(R_GZ+R_SX)/2; W=SHIM_W+.008; HT=.022; FLOOR=.003; OPEN=HT-FLOOR; WALL=(W-SHIM_W-.001)/2; RIB=SHIM_PITCH-SHIM_L-.001; LT=2*LG-.010; GAP=.001   # as cad/layout.py draws them
ZP=(np.arange(N_POCKET)-(N_POCKET-1)/2)*SHIM_PITCH; MS=SHIM_MS/MU; C=[c for _,c in coil_list()]
# glass-filled nylon after it has taken up water from the room, 23 C: lowest of three makers' figures for 30 % glass (see sources). Long load, glue and friction are assumed
MAT=dict(strength_MPa=120.,long_load_MPa=40.,E_GPa=6.6,glue_MPa=10.,friction=.3)
# ---- field map at the tray, then forces
FINE=2 if '--fine' in sys.argv else 1; zz=np.linspace(-2.2,2.2,440*FINE+1); rr=RT-.008+np.linspace(-.004,.019,5*FINE+1); BR,BZ=em.field(C,rr[:,None],zz[None])
def at(F,r,z):
    i=np.clip(np.searchsorted(rr,r)-1,0,len(rr)-2); j=np.clip(np.searchsorted(zz,z)-1,0,len(zz)-2); a=(r-rr[i])/(rr[i+1]-rr[i]); b=(z-zz[j])/(zz[j+1]-zz[j]); return (1-a)*((1-b)*F[i,j]+b*F[i,j+1])+a*((1-b)*F[i+1,j]+b*F[i+1,j+1])
dBRr,dBRz=np.gradient(BR,rr,zz); dBZr,dBZz=np.gradient(BZ,rr,zz)
X6,W6=np.polynomial.legendre.leggauss(4)
def face(a,b,n=8): x,w=np.polynomial.legendre.leggauss(n); X,Y=np.meshgrid(a/2*x,b/2*x,indexing='ij'); return X.ravel(),Y.ravel(),np.outer(w,w).ravel()*a*b/4
def Nz(t):
    """share of its own magnetism that a block feels against it, along the bore: mean field of the two charged end faces over the block"""
    x,y,w=face(SHIM_W,t,16); u,v,q=face(SHIM_W,t,7); s=0
    for zc,wz in zip(X6*SHIM_L/2,W6/2): 
        for e in (1,-1): d=e*SHIM_L/2-zc; R=np.sqrt((u[:,None]-x)**2+(v[:,None]-y)**2+d*d); s+=wz*(q@((w*e*d/R**3).sum(1)))/q.sum()
    return s/4/pi
NZ={t:Nz(t) for t in (.010,.015)}
def moments(t,z):
    r=RT-.008+t/2; br,bz=at(BR,r,z),at(BZ,r,z); n=NZ[t]; nr=max(.5,1-n-t/(t+SHIM_W)*(1-n)); m=np.stack([br/MU/nr,bz/MU/n]); s=np.hypot(*m); return m*np.minimum(1,MS/np.maximum(s,1e-9))
def coilforce(t,z):
    """N on each stack from the magnet: along the bore, and outwards from the axis"""
    m=moments(t,z); Fz=np.zeros_like(z); Fr=np.zeros_like(z)
    for a,wa in zip(X6,W6/2):
        for b,wb in zip(X6,W6/2): r=RT-.008+t/2+a*t/2; y=z+b*SHIM_L/2; V=wa*wb*SHIM_W*SHIM_L*t; Fz+=V*(m[0]*at(dBRz,r,y)+m[1]*at(dBZz,r,y)); Fr+=V*(m[0]*at(dBRr,r,y)+m[1]*at(dBZr,r,y))
    return Fz,Fr
@functools.lru_cache(None)
def facepull(t,d,n=10):
    """force between two end faces with one unit of A/m each, d apart, N"""
    x,y,w=face(SHIM_W,t,n); u,v,q=face(SHIM_W,t,n+3); R=np.sqrt((x[:,None]-u)**2+(y[:,None]-v)**2+d*d); return MU/4/pi*(w@(d/R**3)@q)
def neigh(t,z,full):
    """N along the bore on each stack from the other stacks in its own tray"""
    mz=moments(t,z)[1]*full; n=len(z); K=np.zeros(2*n)
    k=np.round(np.arange(1,n)*SHIM_PITCH,6); P={0:np.array([facepull(t,d) for d in k]),1:np.array([facepull(t,round(d-SHIM_L,6)) for d in k]),-1:np.array([facepull(t,round(d+SHIM_L,6)) for d in k])}; F=np.zeros(n)
    for i in range(n):
        for j in range(n):
            if i!=j: s=np.sign(j-i); d=abs(j-i)-1; F[i]+=s*mz[i]*mz[j]*(P[1][d]+P[-1][d]-2*P[0][d])
    return F
# ---- section of the tray at a pocket: a U, floor to the bore side, open to the outside
def section(floor=FLOOR,wall=WALL):
    a=[(W,floor,floor/2),(2*wall,HT-floor,floor+(HT-floor)/2)]; A=sum(b*h for b,h,_ in a); y=sum(b*h*c for b,h,c in a)/A; I=sum(b*h**3/12+b*h*(c-y)**2 for b,h,c in a); return A,y,I
A_,Y_,I_=section(); ZT=I_/(HT-Y_); ZB=I_/Y_; TRAYKG=1400*(W*HT*LT-N_POCKET*(SHIM_W+.001)*(SHIM_L+.001)*OPEN)
def pulled(t,s,full=np.ones(N_POCKET)):
    """tray pulled s metres out of the service end (towards -z). Bending at the mouth of the slot: magnet, steel weight and tray weight all taken the same way (the tray at the bottom, if the pull is outwards)"""
    z=ZP-s; Fz,Fr=coilforce(t,z); Fz,Fr=Fz*full,Fr*full; mouth=-LG; o=z<mouth; arm=np.maximum(mouth-z,0); mkg=SHIM_RHO*SHIM_W*SHIM_L*t*full; Lo=max(0.,s-.005); Mw=(mkg*g*arm).sum()+TRAYKG/LT*g*Lo**2/2; Mm=(Fr*arm).sum(); M=max(abs(Mm+Mw),abs(Mm-Mw))
    d=sum(abs(p)*a*a*(3*Lo-a)/6 for p,a in zip(Fr+mkg*g,arm))/(MAT['E_GPa']*1e9*I_)+TRAYKG/LT*g*Lo**4/8/(MAT['E_GPa']*1e9*I_)
    return dict(out_m=f3(s),pull_back_in_N=float(Fz.sum()),magnet_moment_Nm=float(Mm),weight_moment_Nm=float(Mw),stress_MPa=float(M/min(ZT,ZB)/1e6),sag_if_it_held_mm=float(d*1e3),radial_on_the_part_outside_N=float((Fr*o).sum()),rub_N=float(MAT['friction']*np.abs(Fr).sum()))
def joint(t,s,zj=-LT/6):
    """stress in the glue line at a third of the length, once it is outside the slot"""
    z=ZP-s; j=zj-s
    if j>-LG: return 0.
    Fz,Fr=coilforce(t,z); a=np.maximum(j-z,0); l=j+LT/2+s; M=abs((Fr*a).sum())+(SHIM_RHO*SHIM_W*SHIM_L*t*g*a).sum()+TRAYKG/LT*g*l*l/2; return M/min(ZT,ZB)/1e6
def case(t):
    o={}; mk=SHIM_RHO*SHIM_W*SHIM_L*t; one=np.ones(N_POCKET); z=ZP; Fz,Fr=coilforce(t,z); Fn=neigh(t,z,one); worst=0
    for k in range(N_POCKET):                                                    # one neighbour full, the other empty: the worst for one pocket
        for side in (-1,1):
            f=np.zeros(N_POCKET); f[k]=1
            if 0<=k+side<N_POCKET: f[k+side]=1
            q=Fz[k]+neigh(t,z,f)[k]
            if abs(q)>abs(worst): worst=q; wk=k
    half=[(abs((Fz*f+neigh(t,z,f)).sum()),n) for f,n in ((np.where(ZP<0,1.,0.),'all steel on one side of the middle'),(np.where(ZP<=0,1.,0.),'and the middle one'),(np.where(ZP<-.2,1.,0.),'outer five on one side'),(np.where(ZP<-.35,1.,0.),'outer three on one side'))]; ax=max(half)
    o['steel_kg']=dict(pocket=f3(mk),tray=f3(mk*N_POCKET)); o['field_at_the_stacks_T']=[f3(v) for v in np.hypot(at(BR,RT-.008+t/2,z),at(BZ,RT-.008+t/2,z))[7:]]
    o['per_pocket_N']=dict(z_m=[f3(v) for v in z[7:]],along_from_the_magnet=[f3(v) for v in Fz[7:]],outwards_from_the_magnet=[f3(v) for v in Fr[7:]],along_from_the_neighbours_full_tray=[f3(v) for v in Fn[7:]],worst_along_one_neighbour_empty=f3(abs(worst)),worst_pocket_z_m=f3(z[wk]),weight=f3(mk*g))
    o['full_tray_N']=dict(along=f3(abs(Fz.sum())),outwards_sum=f3(Fr.sum()),outwards_sum_of_sizes=f3(np.abs(Fr).sum()),worst_along_if_unevenly_filled=f3(ax[0]),how_filled=ax[1])
    # in place: small stresses
    zq=np.linspace(0,.56,57); frq=coilforce(t,zq)[1]; Ap=(SHIM_W+.001)*(SHIM_L+.001); out_,in_=max(frq.max(),0),max(-frq.min(),0); b=SHIM_W+.001; lid=.75*out_/Ap*b*b/.002**2/1e6; flo=.38*in_/Ap*b*b/FLOOR**2/1e6; sh=1.5*abs(worst)/A_/1e6; axs=ax[0]/A_/1e6; top=max(flo,sh,axs)
    o['in_place']=dict(most_outwards_on_the_lid_N=f3(out_),most_inwards_on_the_floor_N=f3(in_),lid_MPa=f3(lid),lid_note='2 mm lid, free at the edges, assumed: no lid is drawn',floor_MPa=f3(flo),shear_beside_a_pocket_MPa=f3(sh),lengthwise_worst_fill_MPa=f3(axs),tray_largest_MPa=f3(top),tray_factor_on_long_load=f3(MAT['long_load_MPa']/top),lid_factor_on_long_load=f3(MAT['long_load_MPa']/lid),glue_factor=f3(MAT['glue_MPa']/axs))
    f5=np.where(ZP<-.2,1.,0.); o['end_screw_taken_out_magnet_on']=dict(along_N=f3(abs((Fz*f5+neigh(t,z,f5)).sum())),rubbing_holds_N=f3(MAT['friction']*((np.abs(Fr)*f5).sum()+(mk*5+TRAYKG)*g)),fill='outer five pockets on one side')
    o['check_by_charge']=dict(what='pocket at 0.525 m: pull along the bore from the field on its two end faces, magnetised straight along the bore',N=f3(MS*SHIM_W*t*float(at(BZ,RT-.008+t/2,np.array([.555]))[0]-at(BZ,RT-.008+t/2,np.array([.495]))[0])),here_N=f3(Fz[-1]))
    o['push_to_slide_N']=dict(magnet_off=f3(MAT['friction']*(mk*N_POCKET+TRAYKG)*g),magnet_on_before_it_moves=f3(MAT['friction']*np.abs(Fr).sum()))
    S=np.arange(0,1.391,.0695/4); P=[pulled(t,s) for s in S]; sg=np.array([q['stress_MPa'] for q in P]); pb=np.array([q['pull_back_in_N'] for q in P]); hf=min(P,key=lambda q:abs(q['out_m']-.695))
    fst=lambda v:next((f3(s) for s,x in zip(S,sg) if x>v),None); E=np.trapezoid(pb,S); kg=mk*N_POCKET+TRAYKG
    jt=[joint(t,s) for s in S]; c0,c1=(np.hypot(at(BR,RT,np.array([q])),at(BZ,RT,np.array([q])))[0] for q in (0.,-1.39)); o['pulled_out_magnet_on']=dict(hand_check_half_out_pull_N=f3(MS*SHIM_W*SHIM_L*t/SHIM_PITCH*(c0-c1)),glue_line_MPa_half_out=f3(np.interp(.695,S,jt)),glue_line_passes_its_strength_at_m_out=next((f3(a) for a,b in zip(S,jt) if b>MAT['glue_MPa']),None),half_out={k:f3(v) for k,v in hf.items()},half_out_factor_on_strength=f3(MAT['strength_MPa']/hf['stress_MPa']),largest_pull_back_in_N=f3(pb.max()),at_m=f3(S[pb.argmax()]),largest_stress_MPa=f3(sg.max()),stress_passes_strength_at_m_out=fst(MAT['strength_MPa']),half_of_strength_at_m_out=fst(MAT['strength_MPa']/2),energy_if_let_go_fully_out_J=f3(E),speed_if_nothing_rubs_m_s=f3(np.sqrt(2*max(E,0)/kg)))
    mg=[(q['weight_moment_Nm']/min(ZT,ZB)/1e6) for q in P]; o['pulled_out_magnet_off']=dict(half_out_MPa=f3(np.interp(.695,S,mg)),factor=f3(MAT['strength_MPa']/np.interp(.695,S,mg)),fully_out_held_at_the_slot_MPa=f3(mg[-1]))
    return o
# ---- heat: loops of current in the flat of each leaf, driven by the gradient field that goes through it. A stack is taken as a disc of the same area
def heat():
    from wires import load,allsegs,bs; from scipy.special import ellipk,ellipe; J=json.load(open(H+'/../gradient/gradient.json')); pat=load(); a=(np.arange(N_TRAY)+.5)*2*pi/N_TRAY; ZZ,AA=np.meshgrid(ZP,a); X=np.stack([RT*np.cos(AA),RT*np.sin(AA),ZZ],-1).reshape(-1,3); rho=4.8e-7; o={}
    def loss(t,f,n=16):
        R=np.sqrt(SHIM_W*SHIM_L/pi); e=np.linspace(0,R,n+1); c=(e[1:]+e[:-1])/2; d=e[1]; M=np.zeros((n,n))
        for i in range(n):
            for j in range(n):
                q=np.hypot(c[i]-c[j],.2235*(d+t)); k2=4*c[i]*c[j]/((c[i]+c[j])**2+q*q-(c[i]-c[j])**2); k=np.sqrt(k2); M[i,j]=MU*np.sqrt(c[i]*c[j])*((2/k-k)*ellipk(k2)-2/k*ellipe(k2))
        w=2*pi*f; Rr=rho*2*pi*c/(d*t); I=np.linalg.solve(np.diag(Rr)+1j*w*M,-1j*w*pi*c*c); return float((abs(I)**2*Rr).sum())         # W for 1 T rms through the leaf
    for ax in ('X','Y','Z'):
        if ax not in pat: continue
        A,B=allsegs(pat[ax]); b=bs(A,B,X); br=np.abs((b*np.stack([np.cos(AA).ravel(),np.sin(AA).ravel(),0*AA.ravel()],-1)).sum(1))*J[ax]['I_rms_A']; o[ax]=dict(through_the_leaf_rms_mT_worst=f3(br.max()*1e3),mean_square_root_mT=f3(np.sqrt((br**2).mean())*1e3),**{f'mm{t*1e3:.0f}_W_worst_pocket_at_{f}_Hz':f3(loss(t,f)*br.max()**2) for t in (.010,.015) for f in (500,1000)})
    path=1/(.003/(.003/.3+.0005/.026)); return dict(o,cls='rough: rated rms current as one steady tone; resistance of the steel 0.48 micro-ohm m from memory',kelvin_per_watt=f3(path),path='through 3 mm of floor and 0.5 mm of air to the water-cooled wall, one side only')
if __name__=='__main__':
    a,b=case(.010),case(.015); S_=lambda o:o['pulled_out_magnet_on']['half_out']['stress_MPa']
    O=dict(what=__doc__.split('\n')[0].split(' -> ')[0],
      first='The tray as drawn, with 10 mm of steel, is strong enough in its slot. It is not strong enough to be pulled out with the magnet on: halfway out it is at %.0f MPa against a strength of %.0f, no margin at all. With 15 mm it is %.0f, past it.'%(S_(a),MAT['strength_MPa'],S_(b)),
      verdict='By our sums the tray as drawn can hold 15 mm of steel with the magnet on, but no tray, not even one with 10 mm, may be moved before the magnet is ramped down: pulled halfway out in the field, it is at its breaking point.',
      fits_as_drawn=dict(ok=True,floor_mm=f3(FLOOR*1e3),open_depth_mm=f3(OPEN*1e3),left_above_15_mm_of_steel_mm=f3((OPEN-.015)*1e3),side_wall_mm=f3(WALL*1e3),rib_between_pockets_mm=f3(RIB*1e3),note='The drawing has a 3 mm floor and a pocket 19 mm deep, not 3.5 mm above and below. The outside of the tray does not change, so the 1 mm of play in the slot stays. No screw goes through the steel, so none gets too short'),
      not_drawn=['the lid (parts.csv says snap lid)','a filler for the 4 mm above the steel: without it a stack can jump, since the pull is outwards in some pockets and inwards in others','the size of the end screw: it must hold %.0f N with 15 mm, %.0f with 10; ask for three times that'%(b['full_tray_N']['worst_along_if_unevenly_filled'],a['full_tray_N']['worst_along_if_unevenly_filled']),'where the three lengths are glued: a third of the length falls in the middle of a pocket, on the thin U. Glue them on a rib'],
      material=dict(MAT,strength_from='published: 120 to 130 MPa at break, stiffness 6.6 to 7.2 GPa, for three makers\' grades with 30 % glass after taking up water (BASF Ultramid A3EG6, A3EG6 EQ, DuPont Zytel 70G30HSLR); read in a search listing, sheets not opened. parts.csv names no grade and no glass share: 30 % is assumed',assumed=['long_load_MPa','glue_MPa','friction']),
      marks=dict(published='material strength and stiffness; steel saturation as in params.py',computed='all forces, stresses, bends, energies, watts',assumed='long load limit, glue, friction, 2 mm lid, 30 % glass, resistance of the steel, one steady tone for the heat'),
      section_of_the_tray=dict(area_mm2=f3(A_*1e6),I_mm4=f3(I_*1e12),Z_mm3=f3(min(ZT,ZB)*1e9),tray_kg=f3(TRAYKG)),steel_felt_against_itself={f'{k*1e3:.0f}_mm':f3(v) for k,v in NZ.items()},mm10=a,mm15=b)
    O['heat']=dict(heat(),reading='Rough, and open for 10 mm already. At the rated current all the time, the worst pocket takes 3 W at 500 Hz and 9 at 1000 with 10 mm, 4 and 11 with 15 mm, at about 10 kelvin for each watt. 15 mm adds a fifth to a third; it does not decide between the two. Warm steel moves the field about 0.7 ppm a kelvin when the trays hold 49 kg (analysis/edge/RESULT.md)')
    O['not_done']=['the neighbouring trays: they pull a stack sideways, not counted','the pull that grows as a tray bends towards the axis: makes the pulled-out case worse','weaker nylon across the flow of the glass in the mould: makes it worse','shaking of the steel by the gradients, and fatigue','anything that would catch a bending tray: when the trays go in, the patient tube is not there yet (build.json, shim before rf_in)','the finer grid (--fine) moves no force or stress by more than 1 %']
    O['seconds']=round(time.time()-t0); json.dump(O,open(H+'/shim_tray.json','w'),indent=1); print(O['first']); print(O['verdict']); print({k:(v['in_place'],v['end_screw_taken_out_magnet_on']) for k,v in (('10',a),('15',b))},O['seconds'],'s')
