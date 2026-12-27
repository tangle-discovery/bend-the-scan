"""How the two vessels carry the weight between the points where it enters and leaves: helium vessel (wedge keys in, strap lugs out) and vacuum vessel (strap ports in, feet out). -> shell_loads.json
CalculiX S8R shells, half of the vacuum vessel, a quarter of the helium vessel (mirror planes), real thicknesses, no openings for the turrets. Cases: standing at rest, cold; and 4 g downward in transport."""
import json,os,subprocess,sys; import numpy as np; from model import HS,ST
R_=HS+'/../..'; K=json.load(open(HS+'/../cryo/stack.json')); X_=json.load(open(HS+'/../cryo/stack_extra.json')); H=json.load(open(HS+'/../cryo/heat.json'))['supports']; Sx=next(d for d in X_['discrete'] if d['id']=='STRAP'); MS=json.load(open(R_+'/cad/export/mass_summary.json'))
g=9.81; W4=H['weight_kN']*1e3; Wmag=MS['by_group_kg']['magnet']*g; Wtot=(MS['scanner_total_kg']-MS['by_group_kg']['patient'])*g; rs=lambda i,k:ST[i][k]
DR=dict(r_i=.930,r_o=.968,zi=.700,zo=.6023,cheek=.0285,half=.007,pre=20e3,dT=-4.38e3)                 # the support as it was drawn on 23 December
PR=dict(r_i=Sx['r_inner_end'],r_o=Sx['r_outer_end'],zi=Sx['z_inner'],zo=Sx['z_outer'],cheek=Sx['pin']['cheek_inner']+Sx['pin']['cheek_thick']/2,half=Sx['pin']['cheek_thick']/2,pre=H['pretension_warm_kN']*1e3,dT=H['cooldown_tension_change_kN']*1e3)
NEW=dict(seat=(.755,.7667),pad=.008); T1=H['T_static_1g_kN']*1e3
def geo(new): v=PR if new else DR; ch=(v['r_o']**2-v['r_i']**2)**.5; return v['r_i'],v['r_o'],v['zi'],v['zo'],ch,np.arctan2(v['zi']-v['zo'],ch),v['cheek'],v['half']
WORST={}
def T_of(gv,new): v=PR if new else DR; p=v['pre']+v['dT']; return (p+T1,p-T1) if gv==1 else (gv*2*T1+v['pre']/2,v['pre']/2)            # upper, lower strap; at 4 g as in heat.py: the upper four carry it all, half the pretension stays in the lower four
def grid(marks,coarse,fine,lo,hi):
    """nodes lines from lo to hi: every mark is a line; spans flagged fine get small steps"""
    L=sorted({lo,hi,*[m for q in marks for m in q[:2]]}); o=[lo]
    for a,b in zip(L,L[1:]):
        if b-a<1e-9: continue
        f=any(q[0]-1e-9<=a and b<=q[1]+1e-9 and q[2] for q in marks); n=max(1,int(np.ceil((b-a)/(fine if f else coarse)-1e-9))); o+=list(a+(b-a)*np.arange(1,n+1)/n)
    return np.array(o)
def solve(name,ro,ri,ze,th_marks,z_marks,tk_o,tk_i,tk_e,patches,body,press,tag,q=1.,full=False):
    """shell of revolution box, theta -90..90, z 0..ze. patches: (surface 'o', th1,th2,z1,z2, force vector(xyz) on the half model, moment vector or None)"""
    th=grid(th_marks,3./q,.75/q,-90.,90.); zz=grid(z_marks,.024/q,.006/q,0.,ze); zz=np.concatenate([-zz[:0:-1],zz]) if full else zz; rr=np.linspace(ri,ro,int(10*q)+1); N={}; P=[]
    def nd(t,r,z):
        k=(round(t,5),round(r,6),round(z,6))
        if k not in N: a=np.radians(t); P.append((r*np.cos(a),r*np.sin(a),z)); N[k]=len(P)
        return N[k]
    E=[]; sec=[]
    def surf(u,v,f,tk):
        for i in range(len(u)-1):
            for j in range(len(v)-1):
                a,b,c,d=u[i],u[i+1],v[j],v[j+1]; m,n=(a+b)/2,(c+d)/2; E.append([nd(*f(*q_)) for q_ in ((a,c),(b,c),(b,d),(a,d),(m,c),(b,n),(m,d),(a,n))]); sec.append(tk(m,n))
    no=len(E); surf(th,zz,lambda t,z:(t,ro,z),lambda t,z:tk_o(t,abs(z))); n1=len(E); surf(th,rr[::-1],lambda t,r:(t,r,ze),tk_e); (surf(th,rr,lambda t,r:(t,r,-ze),tk_e) if full else None); n2=len(E); surf(th,zz[::-1],lambda t,z:(t,ri,z),tk_i); P=np.array(P); E=np.array(E); r=np.hypot(P[:,0],P[:,1]); thn=np.degrees(np.arctan2(P[:,1],P[:,0]))
    L=['*NODE,NSET=NALL']+[f'{i+1},{x:.8f},{y:.8f},{z:.8f}' for i,(x,y,z) in enumerate(P)]; ts=sorted(set(np.round(sec,6)))
    for k,t in enumerate(ts): L+=[f'*ELEMENT,TYPE=S8R,ELSET=T{k}']+[f'{i+1},'+','.join(map(str,E[i])) for i in range(len(E)) if abs(sec[i]-t)<1e-9]
    ns=lambda nm,m:[f'*NSET,NSET={nm}']+[f'{i+1},' for i in np.where(m)[0]]
    L+=ns('SX',np.abs(P[:,0])<1e-7)+ns('SZ',np.abs(P[:,2])<1e-9); pin=int(np.argmin(np.abs(thn-0)+1e3*np.abs(r-ro)+1e3*np.abs(P[:,2]-ze)))+1; pin2=int(np.argmin(np.abs(thn-0)+1e3*np.abs(r-ro)+1e3*np.abs(P[:,2]+ze)))+1
    L+=['*BOUNDARY','SX,1','SX,5,6',*(['SZ,3','SZ,4,5'] if not full else [f'{pin},3',f'{pin2},2']),f'{pin},2','*MATERIAL,NAME=M','*ELASTIC','205E9,.28' if name=='helium' else '195E9,.28','*DENSITY','8000.']+[x for k,t in enumerate(ts) for x in (f'*SHELL SECTION,ELSET=T{k},MATERIAL=M',f'{t}')]
    F=np.zeros((len(P),3))
    # own weight and anything spread over the vessel, as nodal forces by area
    A=np.zeros(len(P)); 
    for e,t in zip(E,sec): c=P[e-1]; a=np.linalg.norm(np.cross(c[2]-c[0],c[3]-c[1]))/2; A[e[4:]-1]+=a*t/4                        # mid-side nodes carry it: near enough for a spread load
    F[:,1]-=body*(2 if full else 1)*A/A.sum()
    if full: patches=patches+[(s,a,b,-d,-c,np.array(f)*[1,1,-1],None if mo is None else np.array(mo)*[-1,-1,1]) for s,a,b,c,d,f,mo in patches];
    for s,t1,t2,z1,z2,f,mo in patches:
        m=(np.abs(r-(ri if s=='bore' else ro))<1e-7)&(thn>=t1-1e-6)&(thn<=t2+1e-6)&(P[:,2]>=z1-1e-7)&(P[:,2]<=z2+1e-7); assert m.sum()>3,(name,t1,t2,z1,z2); i=np.where(m)[0]
        if s=='rim': e=(np.abs(thn[i]-t1)<1e-6)|(np.abs(thn[i]-t2)<1e-6)|(np.abs(P[i,2]-z1)<1e-7)|(np.abs(P[i,2]-z2)<1e-7); i=i[e]
        c=P[i].mean(0)
        if s=='bore': w=np.maximum(0,-P[i,1])/ri; F[i]+=np.outer(w,0*np.array(f))+(P[i]*[1,1,0]/ri)*(w/(w*-P[i,1]/ri).sum())[:,None]*-f[1]; continue      # a round spigot resting in a round seat: pressure as the cosine from straight down
        F[i]+=np.array(f)/len(i)
        if mo is not None:            # moment as a linear set of forces m x d
            d=P[i]-c; J=sum((np.dot(x,x)*np.eye(3)-np.outer(x,x)) for x in d); w=np.linalg.lstsq(J,np.array(mo),rcond=None)[0]; F[i]+=np.cross(w,d)
    L+=['*STEP','*STATIC']+(['*CLOAD']+[f'{i+1},{k+1},{F[i,k]:.6e}' for i in range(len(P)) for k in range(3) if abs(F[i,k])>1e-9])
    if press: L+=['*DLOAD']+[f'{i+1},P,{press if i<n1 else (press if i<n2 else press)}' for i in range(len(E))]
    L+=['*NODE PRINT,NSET=NALL,TOTALS=ONLY','RF','*NODE FILE,OUTPUT=3D','U','*EL FILE,OUTPUT=3D','S','*END STEP']; fn=HS+f'/work/shell_{tag}'; open(fn+'.inp','w').write('\n'.join(L)); out=subprocess.run(['ccx','-i',fn],capture_output=True,text=True)
    if not os.path.exists(fn+'.frd') or '*ERROR' in out.stdout: raise SystemExit(out.stdout[-1500:])
    t=open(fn+'.frd').read(); rd=lambda s,n:np.array([[float(l[13+12*i:25+12*i]) for i in range(n)] for l in s[:s.index(' -3')].splitlines() if l.startswith(' -1')]); C=rd(t[t.index('    2C'):],3); U=rd(t[t.index(' -4  DISP'):],3); S=rd(t[t.index(' -4  STRESS'):],6)
    vm=np.sqrt(.5*((S[:,0]-S[:,1])**2+(S[:,1]-S[:,2])**2+(S[:,2]-S[:,0])**2)+3*(S[:,3:]**2).sum(1))/1e6
    r_=np.hypot(C[:,0],C[:,1]); t_=np.degrees(np.arctan2(C[:,1],C[:,0])); seen=[]          # the eight worst places, apart from each other
    for i in np.argsort(-vm):
        if all(abs(t_[i]-t_[j])>7 or abs(C[i,2]-C[j,2])>.05 or abs(r_[i]-r_[j])>.05 for j in seen): seen.append(i)
        if len(seen)>7: break
    WORST[tag]=[dict(MPa=round(float(vm[i])),theta_deg=round(float(t_[i]),1),r_mm=round(1e3*r_[i]),z_mm=round(1e3*C[i,2])) for i in seen]
    return C,U,vm,F.sum(0),len(E)
def region(C,vm,ro,th0,dth,z0,dz):
    r=np.hypot(C[:,0],C[:,1]); t=np.degrees(np.arctan2(C[:,1],C[:,0])); m=(abs(r-ro)<.02)&(abs(t-th0)<dth)&(abs(C[:,2]-z0)<dz); return m
def helium(gv,q=1.,new=False,full=False):
    Tu,Tl=T_of(gv,new); r_i,r_o,zi,zo,ch,tilt,cc,hc=geo(new); ro=(rs('HV_SHELL','r_in')+rs('HV_SHELL','r_out'))/2; ri=(rs('HV_BORE','r_in')+rs('HV_BORE','r_out'))/2; ze=(rs('HV_END','z1')+rs('HV_END','z2'))/2; zw=(rs('WEB','z1')+.001,rs('WEB','z2')-.001); hw=np.degrees(.023/ro); ck=[(zi+s*cc-hc,zi+s*cc+hc) for s in(-1,1)]
    tk=lambda t,z:.006 if z<.692 else .006+.012*round((z-.692)/.048*8)/8 if z<.740 else .018; pa=[]
    for a,sg,T in ((45,1,Tu),(-45,-1,Tl)):          # right half: the upper strap leaves its lug upward and round, the lower one downward and round
        a_=np.radians(a); tn=np.array([-np.sin(a_),np.cos(a_),0])*sg; e=tn*np.cos(tilt)-np.array([0,0,1])*np.sin(tilt); f=T*e; arm=np.array([np.cos(a_),np.sin(a_),0])*(r_i-ro)
        for z1,z2 in ck: pa.append(('o',a-hw,a+hw,z1,z2,f/2,np.cross(arm,f/2)))
    # keys push only where they are pressed: the lower ones, shared as the cosine of the angle from straight down
    w=Wmag*gv/2; ks={-90:1.,-45:np.cos(np.pi/4)}; S2=1.+2*np.cos(np.pi/4)**2
    if new: pa.append(('bore',-90.,0.,*NEW['seat'],(0.,-w/2,0.),None)); ks={}
    for a,c in ks.items(): F=w*c/S2; a_=np.radians(a); v=np.array([np.cos(a_),np.sin(a_),0])*F; pa.append(('o',max(-90,a-3),a+3,*zw,(0.,-F/2,0.) if a==-90 else v,None))
    body=(W4-Wmag)*gv/4; C,U,vm,res,ne=solve('helium',ro,ri,ze,[(45-4,45+4,1),(-45-4,-45+4,1),(45-hw,45+hw,1),(-45-hw,-45+hw,1),(-90,-87,0)],[(ck[0][0]-.012,ck[1][1]+.012,1),*[(*c,1) for c in ck],(zw[0],zw[1],1),(.692,.740,1),(*NEW['seat'],1)],tk,lambda t,z:.006 if z<.743 else .012,lambda t,r:.018,pa,body,0.,f'he{gv}',q,full)
    lug=region(C,vm,ro,45,5,zi,.05)|region(C,vm,ro,-45,5,zi,.05); key=region(C,vm,ro,-90,6,sum(zw)/2,.03)|region(C,vm,ro,-45,6,sum(zw)/2,.03); return dict(strap_upper_kN=Tu/1e3,strap_lower_kN=Tl/1e3,largest_key_kN=w/S2/1e3,key_pressure_MPa=w/S2/(np.radians(6)*.905*(zw[1]-zw[0]))/1e6,beside_lugs_vonMises_MPa=float(vm[lug].max()),at_keys_vonMises_MPa=float(vm[key].max()),elsewhere_vonMises_MPa=float(vm[~lug&~key].max()),largest_movement_mm=float(np.linalg.norm(U,axis=1).max()*1e3),unbalanced_load_N=float(res[1]),elements=ne)
def vacuum(gv,q=1.,new=False,full=False):
    Tu,Tl=T_of(gv,new); r_i,r_o,zi,zo,ch,tilt,cc,hc=geo(new); ro=(rs('VV_SHELL','r_in')+rs('VV_SHELL','r_out'))/2; ri=(rs('VV_BORE','r_in')+rs('VV_BORE','r_out'))/2; ze=(rs('VV_END','z1')+rs('VV_END','z2'))/2; cr=(ro**2-r_i**2)**.5; dth=np.degrees(np.arccos(r_i/ro)); zp=zi-(zi-zo)*cr/ch; pa=[]; marks=[]
    ht=np.degrees(.0345/np.sin(np.radians(dth))/ro)*.8; hz=.0345/np.cos(tilt)                        # the 69 mm boss cuts the shell at a flat angle: a long oval, taken as a rectangle
    for a,sg,T in ((45,1,Tu),(-45,-1,Tl)):
        a_=np.radians(a); tn=np.array([-np.sin(a_),np.cos(a_),0])*sg; e=tn*np.cos(tilt)-np.array([0,0,1])*np.sin(tilt); t0=a+sg*dth; pa.append(('o',t0-ht,t0+ht,zp-hz,zp+hz,-T*e,None)); marks+=[(t0-ht-3,t0+ht+3,1),(t0-ht,t0+ht,1)]
    xf=.609*rs('VV_SHELL','r_out'); f1,f2=-np.degrees(np.arccos((xf-.10)/ro)),-np.degrees(np.arccos((xf+.10)/ro)); Zf=min(.38,rs('VV_SHELL','z2')-.47); marks+=[(f1,f2,1)]; pa.append(('rim',f1,f2,Zf-.11,Zf+.11,(0,Wtot*gv/4,0),None))
    # what the vessel carries besides the straps: itself, shield, gradient coil, covers, spread evenly
    body=(Wtot-W4)*gv/4; B=[(45+dth-ht-3,45+dth+ht+3,zp-hz-.02,zp+hz+.02),(-45-dth-ht-3,-45-dth+ht+3,zp-hz-.02,zp+hz+.02),(f1-7,f2+7,Zf-.18,Zf+.18)]; marks+=[(*b[:2],0) for b in B]; zm=[(*b[2:],0) for b in B]; tk=lambda t,z:.008+(NEW['pad'] if new and any(b[0]<t<b[1] and b[2]<z<b[3] for b in B) else 0); C,U,vm,res,ne=solve('vacuum',ro,ri,ze,marks,[(zp-hz-.02,zp+hz+.02,1),(zp-hz,zp+hz,1),(Zf-.11,Zf+.11,0),(Zf-.13,Zf-.09,1),(Zf+.09,Zf+.13,1),*zm],tk,lambda t,z:.003,lambda t,r:.015,pa,body,0.,f'vv{gv}',q,full)
    p=region(C,vm,ro,45+dth,ht+4,zp,hz+.03)|region(C,vm,ro,-45-dth,ht+4,zp,hz+.03); f=region(C,vm,ro,(f1+f2)/2,(f2-f1)/2+3,Zf,.14); return dict(weight_on_feet_kN=Wtot*gv/1e3,per_foot_kN=Wtot*gv/4e3,at_strap_ports_vonMises_MPa=float(vm[p].max()),at_feet_vonMises_MPa=float(vm[f&~p].max()),elsewhere_vonMises_MPa=float(vm[~p&~f].max()),largest_movement_mm=float(np.linalg.norm(U,axis=1).max()*1e3),unbalanced_load_N=float(res[1]),port_z_mm=zp*1e3,elements=ne)
if __name__=='__main__':
    o=dict(what=__doc__.strip(),cls='computed, linear shell; the atmosphere is in vessels.json and is not added here',units='kN, MPa, mm',yields_MPa=dict(cold_316L_4K=431,warm_annealed_plate_minimum=170,note='431 published, 170 from memory of the standard'),
      proposed=dict(why='as drawn the wedge keys press on a bare 6 mm shell 184 mm away from the lugs that hold it up',change=['the former rests at each end in the bore lip of the end plate: a 12 mm wide land, lip 487.8 mm in radius in the 488.0 mm bore of the former; the web keys stay out','strap lugs moved outward along the bore, middle at 748 mm instead of 700, onto the thick lip of the end plate','20 mm strap pins instead of 12, cheeks close to the strap','8 mm doubler plates under the feet and round the strap ports of the vacuum shell'],numbers_mm=dict(lug_middle_z=1e3*PR['zi'],pin_radius_from_axis=1e3*PR['r_i'],seat_z=[1e3*x for x in NEW['seat']],doubler=1e3*NEW['pad'])),cases={},worst_places={})
    for new in (True,False):
        for gv in (1,4):
            for q in (.7,1.):
                for n,f,k in (('helium_vessel',helium,{}),('vacuum_vessel',vacuum,dict(full=True))):
                    r=f(gv,q*(.8 if n[0]=='v' else 1.),new=new,**k); nm=f"{n}, {'proposed' if new else 'as drawn'}, {gv} g"+(', coarse' if q<1 else ''); r['factor_cold_431' if n[0]=='h' else 'factor_warm_170']=(431 if n[0]=='h' else 170)/max(v for a,v in r.items() if a.endswith('MPa') and 'key_p' not in a); o['cases'][nm]=r; o['worst_places'][nm]=WORST[('he' if n[0]=='h' else 'vv')+str(gv)][:5]; print(nm,{k_:round(float(v),2) for k_,v in r.items()},flush=True); json.dump(json.loads(json.dumps(o,default=float)),open(HS+'/shell_loads.json','w'),indent=1)
