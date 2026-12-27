"""CalculiX: axisymmetric cold mass (+z half), CAX8R on a tensor grid, consistent nodal Lorentz loads integrated here (3x3 Gauss).
python ccx_coldmass.py -> ccx_coldmass.json (3 meshes x free/bonded x EM / EM+cooldown)"""
import subprocess,json,re,sys,time; from model import *; from em import field_split
from scipy.interpolate import RectBivariateSpline as RB
W=HS+'/work'; os.makedirs(W,exist_ok=True); CL=coil_list(); CD=dict(CL); FC={}
def bfield(n):
    if n not in FC:
        r1,r2,z1,z2,_=CD[n+'+']; r=np.linspace(r1,r2,23); z=np.linspace(z1,z2,41); R,Z=np.meshgrid(r,z,indexing='ij'); R=np.clip(R,r1+1e-6,r2-1e-6)
        br=0;bz=0
        for k,c in CL: a,b=field_split([c],R,Z,9 if k==n+'+' else 2,6,6); br=br+a; bz=bz+b
        FC[n]=(RB(r,z,br,kx=3,ky=3),RB(r,z,bz,kx=3,ky=3))
    return FC[n]
def grid(v,h):
    v=np.unique(np.round(v,6)); o=[v[0]]
    for a,b in zip(v[:-1],v[1:]): n=max(1,int(np.ceil((b-a)/h-1e-6))); o+=list(np.linspace(a,b,n+1)[1:])
    return np.array(o)
def solve(tag,bonded,h,em=True,cool=False,press=None,rcts=None,keep=True,pre=False,banded=False):
    R=rcts or rects(bonded,banded); gr=grid([x for q in R for x in q[:2]],h); gz=grid([x for q in R for x in q[2:4]],h); M=mats(float(cool),float(pre))
    cr=(gr[1:]+gr[:-1])/2; cz=(gz[1:]+gz[:-1])/2; mat=np.full((len(cr),len(cz)),None,object)
    for r1,r2,z1,z2,m in R: mat[np.ix_((cr>r1)&(cr<r2),(cz>z1)&(cz<z2))]=m
    nid={}; X=[]
    def nd(i,j,k):                                                    # index on doubled grid
        key=(i,j)
        if key not in nid: nid[key]=len(X)+1; X.append((gr[i//2] if i%2==0 else cr[i//2],gz[j//2] if j%2==0 else cz[j//2]))
        return nid[key]
    EL=[];MT=[]
    for i in range(len(cr)):
        for j in range(len(cz)):
            if mat[i,j] is None: continue
            a,b=2*i,2*j; EL.append([nd(a,b,0),nd(a+2,b,0),nd(a+2,b+2,0),nd(a,b+2,0),nd(a+1,b,0),nd(a+2,b+1,0),nd(a+1,b+2,0),nd(a,b+1,0)]); MT.append(mat[i,j])
    X=np.array(X); EL=np.array(EL); MT=np.array(MT); F=np.zeros((len(X),2))
    if em:
        x,w=np.polynomial.legendre.leggauss(3)
        for n in ('M1','M2','M3','S1'):
            e=EL[MT=='wind:'+n]-1; c=CD[n+'+']; J=c[4]/((c[1]-c[0])*(c[3]-c[2])); sr,sz=bfield(n)
            r0,r1_=X[e[:,0],0],X[e[:,1],0]; z0,z1_=X[e[:,0],1],X[e[:,3],1]
            for u,wu in zip(x,w):
                for v,wv in zip(x,w):
                    N=np.array([-(1-u)*(1-v)*(1+u+v)/4,-(1+u)*(1-v)*(1-u+v)/4,-(1+u)*(1+v)*(1-u-v)/4,-(1-u)*(1+v)*(1+u-v)/4,(1-u*u)*(1-v)/2,(1+u)*(1-v*v)/2,(1-u*u)*(1+v)/2,(1-u)*(1-v*v)/2])
                    r=(r0+r1_)/2+(r1_-r0)/2*u; z=(z0+z1_)/2+(z1_-z0)/2*v; dV=2*np.pi*r*(r1_-r0)*(z1_-z0)/4*wu*wv
                    fr_=J*sz.ev(r,z)*dV; fz_=-J*sr.ev(r,z)*dV
                    for k in range(8): np.add.at(F[:,0],e[:,k],N[k]*fr_); np.add.at(F[:,1],e[:,k],N[k]*fz_)
    L=['*NODE,NSET=NALL']+[f'{i+1},{a:.8f},{b:.8f},0.' for i,(a,b) in enumerate(X)]
    names={m:'E'+str(i) for i,m in enumerate(dict.fromkeys(MT))}
    for m,s in names.items(): L+= [f'*ELEMENT,TYPE=CAX8R,ELSET={s}']+[f'{i+1},'+','.join(map(str,EL[i])) for i in np.where(MT==m)[0]]
    mk=lambda m:(m.replace(':','_') if m.replace(':','_') in M else 'wind') if m.startswith('wind') else m
    for m in dict.fromkeys(map(mk,names)):
        p=M[m]; (Er,Et,Ez),(nrt,nrz,ntz)=p['E'],p['nu']; L+=[f'*MATERIAL,NAME={m.upper()}','*ELASTIC,TYPE=ENGINEERING CONSTANTS',f"{Er:.6e},{Ez:.6e},{Et:.6e},{nrz},{nrt:.6f},{ntz*Ez/Et:.6f},{p['G']:.6e},{p['G']:.6e}",f"{p['G']:.6e},0.",'*EXPANSION,TYPE=ORTHO',f"{p['a'][0]:.6e},{p['a'][2]:.6e},{p['a'][1]:.6e},0."]
    for m,s in names.items(): L+=[f'*SOLID SECTION,ELSET={s},MATERIAL={mk(m).upper()}']
    bot=np.where(X[:,1]<1e-9)[0]+1; L+=['*NSET,NSET=BOT']+[str(i) for i in bot]+['*BOUNDARY','BOT,2,2','*INITIAL CONDITIONS,TYPE=TEMPERATURE','NALL,0.','*STEP','*STATIC']
    if cool or pre: L+=['*TEMPERATURE','NALL,1.']
    if em: L+=['*CLOAD']+[f'{i+1},{d+1},{F[i,d]:.6e}' for i in range(len(X)) for d in (0,1) if F[i,d]]
    if press: L+=['*DLOAD']+press(X,EL,MT)
    L+=['*NODE PRINT,NSET=NALL','U','*NODE PRINT,NSET=BOT,TOTALS=ONLY','RF','*EL PRINT,ELSET=EALL','S','*END STEP']
    k=next(i for i,l in enumerate(L) if l.startswith('*MATERIAL')); L[k:k]=['*ELSET,ELSET=EALL']+[s+',' for s in names.values()]
    f=f'{W}/{tag}'; open(f+'.inp','w').write('\n'.join(L)); r=subprocess.run(['ccx','-i',f],capture_output=True,text=True)
    t=open(f+'.dat').read(); sec=re.split(r'\n (?=displacements|stresses|total force|forces)',t)
    U=np.zeros((len(X),2)); S=None
    for s in sec:
        num=[l.split() for l in s.splitlines()[1:] if l.strip()]
        if s.strip().startswith('displacements'):
            for l in num: 
                if int(l[0])<=len(X): U[int(l[0])-1]=[float(l[1]),float(l[2])]
        elif s.strip().startswith('stresses'): S=np.array([[float(q) for q in l] for l in num if len(l)==8])
        elif s.strip().startswith('total force'): RF=[float(q) for q in num[-1]] if num else None
    e=S[:,0].astype(int)-1; o={}
    ec=X[EL[:,:4]-1].mean(1)
    # element means (2x2 points) avoids any ordering question
    Sm=np.zeros((len(EL),6)); np.add.at(Sm,e,S[:,2:8]); Sm/=np.bincount(e,minlength=len(EL))[:,None]      # xx=r yy=z zz=theta xy=rz
    if keep:
        for q in ('.inp','.frd','.dat','.sta','.cvg','.12d'):
            if os.path.exists(f+q) and h<.004: os.remove(f+q)
    return dict(X=X,EL=EL,MT=MT,U=U,S=Sm,C=ec,F=F,RF=RF)
def summary(o):
    X,MT,S,C,U,EL=(o[k] for k in ('X','MT','S','C','U','EL')); q={}
    for n in ('M1','M2','M3','S1'):
        m=MT=='wind:'+n
        if not m.any(): continue
        r1,r2,z1,z2,_=CD[n+'+']; inn=m&(C[:,0]>r1+.004)&(C[:,0]<r2-.004)&(C[:,1]>z1+.004)&(C[:,1]<z2-.004); inn=inn if inn.any() else m; nn=np.unique(EL[m])-1
        A=(X[EL[:,1]-1,0]-X[EL[:,0]-1,0])*(X[EL[:,3]-1,1]-X[EL[:,0]-1,1]); wt=A*C[:,0]
        q[n]=dict(hoop_max=S[inn,2].max()/1e6,hoop_min=S[inn,2].min()/1e6,hoop_mean=np.average(S[m,2],weights=A[m])/1e6,radial_max=S[inn,0].max()/1e6,radial_min=S[inn,0].min()/1e6,axial_min=S[inn,1].min()/1e6,axial_max=S[inn,1].max()/1e6,shear_rz_max=np.abs(S[inn,3]).max()/1e6,
          uz_mean_mm=U[nn,1].mean()*1e3,ur_mean_mm=U[nn,0].mean()*1e3)
    vm=lambda s:np.sqrt(.5*((s[:,0]-s[:,1])**2+(s[:,1]-s[:,2])**2+(s[:,2]-s[:,0])**2)+3*s[:,3]**2)
    def sect(r1,r2,z1,z2,comp):                                        # membrane and bending through a wall
        k=(C[:,0]>r1)&(C[:,0]<r2)&(C[:,1]>z1)&(C[:,1]<z2)&(MT!=None); x=C[k,0] if comp==1 else C[k,1]; s=S[k,comp]; one=np.ptp(x)<1e-6; a=(np.nan,s.mean()) if one else np.polyfit(x-(x.min()+x.max())/2,s,1); t=(r2-r1) if comp==1 else (z2-z1); return dict(membrane_MPa=a[1]/1e6,bending_MPa=None if one else abs(a[0])*t/2/1e6)     # one element through the wall: no bending to report
    p_=lambda i:(ST[i]['r_in'],ST[i]['r_out'],ST[i]['z1'],ST[i]['z2']); tube=p_('F_CENTRE')[:2]; zf=ST['F_CENTRE']['z2']
    q['centre_tube_midgap']=sect(*tube,.10*zf,.21*zf,1); q['centre_tube_near_flange']=sect(*tube,.84*zf,.955*zf,1)
    # radial stress at the coil / bobbin interface (steel row just under the coil), + means it wants to lift
    q['interface_MPa']={}
    for n in ('M1','M2','M3','S1'):
        r1,r2,z1,z2,_=CD[n+'+']; k=(C[:,0]<r1)&(C[:,0]>r1-.0065)&(C[:,1]>z1+.1*(z2-z1))&(C[:,1]<z2-.1*(z2-z1))&(MT=='steel')
        if k.any(): m2=k&(C[:,0]>C[k,0].max()-1e-6); q['interface_MPa'][n]=dict(mean=S[m2,0].mean()/1e6,max=S[m2,0].max()/1e6)
    for n in ('M1','M2','M3','S1'):
        k=MT=='band'+n
        if k.any(): q.setdefault('band_hoop_MPa',{})[n]=S[k,2].mean()/1e6
    st=(MT=='steel')|(MT=='web'); far=np.ones(len(C),bool)
    T_,M3_,M2i,S1_,S1o,Wb=(p_(i) for i in ('F_THRUST','F_M3TUBE','F_M2IN','S1','S1_TUBE','WEB')); corners=[(tube[1],Wb[2]),(tube[1],Wb[3]),(M3_[1],M3_[2]),(tube[0],zf),(tube[1],M2i[3]),(tube[1],M2i[2]),(S1_[0],S1_[3]),(S1o[0],Wb[3]),(S1_[0],S1_[2]),(tube[1],p_('F_M1IN')[2]),(tube[1],p_('F_M1IN')[3])]
    for a,b in corners: far&=np.hypot(C[:,0]-a,C[:,1]-b)>.006
    v=vm(S); 
    # stress through the wall: average and linear part of each component across the thickness, von Mises on both faces, worst section. Stable with mesh; the point maximum beside a sharp corner is not
    wd=np.c_[X[EL[:,1]-1,0]-X[EL[:,0]-1,0],X[EL[:,3]-1,1]-X[EL[:,0]-1,1]]
    for nm,ax,(a,b,c,d) in (('thrust_flange',1,T_),('S1_outer_flange',1,p_('S1_OUTFL')),('S1_tube',0,S1o),('web',1,Wb),('centre_tube',0,(*tube,0,zf)),('M2_flange',1,M2i),('M1_flange',1,p_('F_M1IN')),*((a_,1,p_(b_)) for n_,a_,b_ in (('S1','S1_inner_flange','S1_INFL'),('M1','M1_outer_cheek','F_M1OUT'),('M2','M2_outer_cheek','F_M2OUT'),('M3','M3_keeper','F_M3KEEP')) if n_ in REV)):
        k=st&(C[:,0]>a)&(C[:,0]<b)&(C[:,1]>c)&(C[:,1]<d); w=[]; t=(b-a) if ax==0 else (d-c)
        lo,hi=((c,d) if ax==0 else (a,b)); k&=(C[:,1-ax]>lo+(.005 if lo>0 else 0))&(C[:,1-ax]<hi-.005)              # sections start 5 mm from the end of a wall, clear of the corner
        for u in np.unique(C[k,1-ax].round(7)):
            m=k&(abs(C[:,1-ax]-u)<1e-6); h_=wd[m,ax]; tr=h_.sum(); y=C[m,ax]-(C[m,ax]*h_).sum()/tr
            if t-tr>1.5e-3: continue                                        # the 1 mm clearance strip under a coil may thin a wall; anything more is not a full wall
            I0=(h_*(y*y+h_*h_/12)).sum(); mem=(S[m]*h_[:,None]).sum(0)/h_.sum(); ben=(S[m]*(h_*y)[:,None]).sum(0)/I0*tr/2; w.append(max(vm((mem+ben)[None])[0],vm((mem-ben)[None])[0]))
        q[nm+'_vonMises_MPa']=max(w)/1e6 if w else None; k=st&far&(C[:,0]>a)&(C[:,0]<b)&(C[:,1]>c)&(C[:,1]<d); q.setdefault('local_peak_beside_corners_depends_on_mesh_MPa',{})[nm]=v[k].max()/1e6 if k.any() else None
    k=MT=='tie'; q['tie_bar_axial_MPa']=float(S[k,1].mean()/f_tie/1e6) if k.any() else None; q['elements']=len(EL)
    q['Fz_applied_kN']=o['F'][:,1].sum()/1e3; q['Fz_reaction_kN']=o['RF'][1]/1e3 if o['RF'] else None
    return q
if __name__=='__main__':
    out={}
    for b in (False,True):
        for h in ((.012,.006) if QUICK else (.012,.006,.003)):
            t0=time.time(); o=solve(f'cm_{"b" if b else "f"}_{int(h*1e3)}',b,h); out[f'{"bonded" if b else "free"}_EM_h{int(h*1e3)}']=q=summary(o); print(b,h,q['elements'],round(time.time()-t0,1),flush=True)
        q=summary(solve(f'cmc_{"b" if b else "f"}',b,.006,True,True)); out[f'{"bonded" if b else "free"}_EM_cool_h6']=q
        q=summary(solve(f'cmo_{"b" if b else "f"}',b,.006,False,True)); out[f'{"bonded" if b else "free"}_cool_h6']=q
    for h in ((.006,) if QUICK else (.006,.003)):
        for nm,kw in dict(wound=dict(em=False,cool=False),cold=dict(em=False,cool=True),energised=dict(em=True,cool=True)).items(): out[f'banded_{nm}_h{int(h*1e3)}']=summary(solve('bd',True,h,pre=True,banded=True,**kw))
    json.dump(out,open(HS+'/ccx_coldmass.json','w'),indent=1); 
