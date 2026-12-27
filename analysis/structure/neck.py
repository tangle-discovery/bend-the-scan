"""The two helium necks: the rippled tube (stress, spring, buckling under its own pressure), the two holes in the helium shell with and without a ring, the shield and vacuum shells, what the cold vessel holds, and the vacuum vessel with pressure inside. -> neck.json
python neck.py ripple | holes | fenics (with the FEniCSx python; reads the meshes holes writes) | collect"""
import json,os,subprocess,sys; import numpy as np; from model import HS,ST; pi=np.pi; W=HS+'/work'; PD,PT=.300e6,.429e6      # design and proof-test pressure difference: 3.0 and 4.29 bar inside, vacuum outside when cold, 1 bar higher warm
rd=lambda s,n:np.array([[float(l[13+12*i:25+12*i]) for i in range(n)] for l in s[:s.index(' -3')].splitlines() if l.startswith(' -1')])
def ccx(name,L):
    fn=f'{W}/{name}'; open(fn+'.inp','w').write('\n'.join(L)); o=subprocess.run(['ccx','-i',fn],capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='2'))
    if '*ERROR' in o.stdout or not os.path.exists(fn+'.frd'): raise SystemExit(o.stdout[-1500:])
    t=open(fn+'.frd').read(); C=rd(t[t.index('    2C'):],3); return C,[rd(x,3) for x in t.split(' -4  DISP')[1:]],[rd(x,6) for x in t.split(' -4  STRESS')[1:]]
def vm(S): return np.sqrt(.5*((S[:,0]-S[:,1])**2+(S[:,1]-S[:,2])**2+(S[:,2]-S[:,0])**2)+3*(S[:,3:]**2).sum(1))/1e6
E_,NU=193e9,.3                                                            # warm; at 4 K the steel is 6 % stiffer
def ripple(ri,h,p,t,tag,n=40,m=3):
    """half a wave, mirror planes at crest and root. CalculiX prints forces for its 2 degree wedge, so x 180. returns spring of one wave N/m, stresses for 1 bar and for 1 mm of stretch per wave, metal path / height"""
    z=np.linspace(0,p/2,2*n+1); r=ri+h/2*(1-np.cos(2*pi*z/p)); s=h*pi/p*np.sin(2*pi*z/p); nx,nz=1/np.hypot(1,s),-s/np.hypot(1,s); X=[]; id_={}
    for i in range(2*n+1):
        for j in range(2*m+1):
            if i%2 and j%2: continue
            X.append((r[i]+nx[i]*t*j/2/m,z[i]+nz[i]*t*j/2/m)); id_[i,j]=len(X)
    X=np.array(X); E=[[id_[a] for a in ((2*i,2*j),(2*i+2,2*j),(2*i+2,2*j+2),(2*i,2*j+2),(2*i+1,2*j),(2*i+2,2*j+1),(2*i+1,2*j+2),(2*i,2*j+1))] for i in range(n) for j in range(m)]
    x=X[[a-1 for a in E[0][:4]]]; a_,b_=x[1]-x[0],x[3]-x[0]; flip=a_[0]*b_[1]-a_[1]*b_[0]<0; E=[[e[0],e[3],e[2],e[1],e[7],e[6],e[5],e[4]] if flip else e for e in E]; face='P4' if flip else 'P1'; b=[id_[0,j] for j in range(2*m+1)]; c=[id_[2*n,j] for j in range(2*m+1)]
    H=['*NODE,NSET=NALL']+[f'{i+1},{a:.9f},{q:.9f},0' for i,(a,q) in enumerate(X)]+['*ELEMENT,TYPE=CAX8,ELSET=EA']+[f'{i+1},'+','.join(map(str,e)) for i,e in enumerate(E)]+['*NSET,NSET=B',*[f'{i},' for i in b],'*NSET,NSET=C',*[f'{i},' for i in c],'*MATERIAL,NAME=M','*ELASTIC',f'{E_},{NU}','*SOLID SECTION,ELSET=EA,MATERIAL=M']
    out=['*NODE PRINT,NSET=C,TOTALS=ONLY','RF','*NODE FILE','U','*EL FILE','S','*END STEP']; pr=['*DLOAD']+[f'{1+i*m},{face},1e5' for i in range(n)]
    _,_,S1=ccx(tag+'p',H+['*BOUNDARY','B,2','C,2','*STEP','*STATIC']+pr+out); _,_,S2=ccx(tag+'s',H+['*BOUNDARY','B,2','*STEP','*STATIC','*BOUNDARY','C,2,2,0.0005']+out)
    f=[float(q) for q in open(f'{W}/{tag}s.dat').read().split() if q.replace('.','').replace('-','').replace('+','').replace('E','').isdigit()][-3:]; F=max(map(abs,f))*180; path=np.hypot(np.diff(r),np.diff(z)).sum()/(p/2)
    return dict(spring_N_per_mm_one_wave=F/1.,vonMises_per_bar=vm(S1[-1]).max(),vonMises_per_mm_per_wave=vm(S2[-1]).max(),hoop_per_bar=np.abs(S1[-1][:,2]).max()/1e6,path=path,spring_by_formula_N_per_mm=1.7*(2*ri+h+t)*E_*t**3/h**3/1.5/1e3)
def squirm(segs,Dm):
    """the tube is a column pushed by its own pressure x area (fixed both ends). segs: (length m, bending stiffness N m2). lowest buckling pressure Pa, cubic beam elements"""
    x=[0.]; EI=[]
    for L,e in segs: n=max(4,int(L/.008)); x+=list(x[-1]+L*np.arange(1,n+1)/n); EI+=[e]*n
    N=len(x); K=np.zeros((2*N,)*2); G=np.zeros((2*N,)*2)
    for i,e in enumerate(EI):
        l=x[i+1]-x[i]; q=slice(2*i,2*i+4); K[q,q]+=e/l**3*np.array([[12,6*l,-12,6*l],[6*l,4*l*l,-6*l,2*l*l],[-12,-6*l,12,-6*l],[6*l,2*l*l,-6*l,4*l*l]]); G[q,q]+=1/30/l*np.array([[36,3*l,-36,3*l],[3*l,4*l*l,-3*l,-l*l],[-36,-3*l,36,-3*l],[3*l,-l*l,-3*l,4*l*l]])
    from scipy.linalg import eigh; f=slice(2,2*N-2); w=eigh(G[f,f],K[f,f],eigvals_only=True)[-1]; return 1/w/(pi*Dm**2/4)
def neck(tag,ri,L,waves,h,p,t,pull,side,rip=None):
    """waves: [(start above the vessel, number)]. pull and side: movement on cooling, m"""
    R=rip or ripple(ri,h,p,t,tag); Dm=2*ri+h+t; n=sum(k for _,k in waves); segs=[]; z=0.; EIb=R['spring_N_per_mm_one_wave']*1e3*p*Dm**2/8; EIt=E_*pi*(ri+t/2)**3*t
    for a,k in waves: segs+=[(a-z,EIt)] if a-z>1e-6 else []; segs+=[(k*p,EIb)]; z=a+k*p
    if L-z>1e-6: segs+=[(L-z,EIt)]
    kt=R['spring_N_per_mm_one_wave']/n; pc=squirm(segs,Dm)
    # sideways: S shape over the rippled part; worst extra stretch of one wave = 3 D y /(N (Lb+distance between stretches))
    span=waves[-1][0]+waves[-1][1]*p-waves[0][0]; e=(pull+3*Dm*side/span)*1e3/n; q=e*R['vonMises_per_mm_per_wave']
    return dict(bore_mm=ri*2e3,wall_mm=t*1e3,ripple=dict(high_mm=h*1e3,pitch_mm=p*1e3,starts_mm_above_vessel=[round(a*1e3) for a,_ in waves],number=n),one_wave=R,spring_N_per_mm=kt,pull_on_the_vessel_N=kt*pull*1e3,stress_MPa=dict(at_3bar=3*R['vonMises_per_bar'],at_4p29bar=4.29*R['vonMises_per_bar'],from_cooling=q,together_at_3bar=q+3*R['vonMises_per_bar']),buckles_as_a_column_at_bar=pc/1e5,factor_at_3bar=pc/PD,factor_at_4p29bar=pc/PT)

def ripple_all():
    N=json.load(open(HS+'/../cryo/stack.json')); n=N['necks'][0]; tu=N['turret']; a4=3.0e-3; o={}
    from fits import pull                                     # stretch on cooling, from the shrink figures
    for nm,ri,L,rp,L2,zz in (('neck',n['vent_tube_id']/2,n['length'],n['ripples'],n['length_cold_part'],abs(n['z'])),('cold_head_sleeve',tu['sleeve_id']/2,tu['sleeve_length'],tu['ripples'],.20,abs(tu['z']))):
        a,b=pull(L-L2,L2,ST['HV_SHELL']['r_out']); w=list(zip(rp['starts_above_vessel_m'],rp['number'])); o[nm]=neck('rp_'+nm[:4],ri,L if nm=='neck' else L2,w,rp['high_m'],rp['pitch_m'],4e-4,(a+b)/1e3,zz*a4); o[nm]['stretch_mm']=a+b
        if nm=='neck': f=ripple(ri,rp['high_m'],rp['pitch_m'],4e-4,'rp_f',80,5); o[nm]['finer_mesh']={k:f[k] for k in ('spring_N_per_mm_one_wave','vonMises_per_bar','vonMises_per_mm_per_wave')}; o['neck_as_drawn_before']=neck('rp_old',ri,L,[(.234,10),(.43,8)],.005,.008,4e-4,(a+b)/1e3,zz*a4)
    for k,d in o.items():
        S=d['stress_MPa']['from_cooling']; q=d['ripple']; k1=d['one_wave']['spring_N_per_mm_one_wave']; d['design_rule_buckling_bar']=.34*pi*k1*1e3/(q['number']**2*q['pitch_mm']*1e-3)/1e5; d['coolings_until_a_crack']=(12820/(S-370))**3.4 if S>380 else 1e6; d['plain_tube_hoop_at_4p29bar_MPa']=PT*d['bore_mm']/2/d['wall_mm']/1e6
    return dict(o,notes=['stress from cooling is elastic, above yield it is a strain; it counts only for fatigue','coolings until a crack: rule of the bellows makers (EJMA), from memory; 1000000 means that many or more','design rule for buckling as a column: EJMA, 0.34 pi x spring of one wave / (number squared x pitch), from memory, safety inside','the ring at 50 K is taken as free to move sideways'])
if __name__=='__main__' and sys.argv[1]=='ripple':
    o=ripple_all(); json.dump(json.loads(json.dumps(o,default=float)),open(W+'/neck_ripple.json','w'),indent=1); print(json.dumps(o,default=lambda v:round(float(v),3),indent=1))
# ---------- the two holes in the helium shell. Half model about the plane between the necks; unrolled plane mesh by gmsh, then wrapped
RM,TS,ZE=.915,.006,.755; NECK=(np.radians(10.),-.338,.127); SLEEVE=(np.radians(90.),.100,.1516); PH,HZ,DH=NECK      # angle from the mirror plane, z, hole. The sleeve hole is taken alone: its neighbour is 540 mm away
def flat(ring,h,name,quads=False):
    """second-order quads on the unrolled half shell. ring: outer diameter or None"""
    import gmsh; gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); g=gmsh.model.occ; U=pi*RM; a=g.addRectangle(0,-ZE,0,U,2*ZE); uc=RM*PH; c=g.addDisk(uc,HZ,0,DH/2,DH/2); (ro,_)=g.cut([(2,a)],[(2,c)])
    far=g.addRectangle(0,HZ-.24,0,uc+.24,.48); tools=[(2,far)]
    if ring: tools+=[(2,g.addDisk(uc,HZ,0,ring/2,ring/2))]
    hole=g.addDisk(uc,HZ,0,DH/2,DH/2); tools2,_=g.cut(tools,[(2,hole)]); g.fragment(ro,tools2); g.synchronize()
    gmsh.model.mesh.setSizeCallback(lambda d,t,x,y,z,lc:min(.10 if quads else .045,h*(1+(45 if quads else 22)*max(0.,np.hypot(x-uc,y-HZ)-DH/2))))
    for k,v in (('MeshSizeExtendFromBoundary',0),('MeshSizeFromPoints',0),('MeshSizeFromCurvature',0),('MeshSizeMax',.10 if quads else .045),('Algorithm',8),('RecombineAll',1),('RecombinationAlgorithm',1),('SecondOrderLinear',1),('SubdivisionAlgorithm',1 if quads else 0)): gmsh.option.setNumber('Mesh.'+k,v)
    gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(1); tag,X,_=gmsh.model.mesh.getNodes(); X=X.reshape(-1,3)[:,:2]; pos={int(t):i for i,t in enumerate(tag)}; Q,T=[],[]
    for ty,_,nn in zip(*gmsh.model.mesh.getElements(2)):
        k={3:4,2:3}[ty]; q=np.array([pos[int(n)] for n in nn]).reshape(-1,k); (Q if k==4 else T).extend(q.tolist())
    gmsh.finalize(); used=sorted({n for e in Q+T for n in e}); m={n:i for i,n in enumerate(used)}; X=X[used]; Q=[[m[n] for n in e] for e in Q]; T=[[m[n] for n in e] for e in T]
    ori=lambda e:(X[e[1]][0]-X[e[0]][0])*(X[e[2]][1]-X[e[0]][1])-(X[e[1]][1]-X[e[0]][1])*(X[e[2]][0]-X[e[0]][0])>0; Q=[e if ori(e) else e[::-1] for e in Q]; T=[e if ori(e) else e[::-1] for e in T]; np.savez(W+f'/{name}.npz',X=X,Q=np.array(Q).reshape(-1,4),T=np.array(T).reshape(-1,3)); return X,Q,T
def wrap(u,z,r=RM): return np.array([r*np.sin(u/RM),r*np.cos(u/RM),z]).T            # angle from the plane between the necks
SAX=9.2e6                                                                         # axial stress at 3 bar from the end plates: by hand, outer half of the plate load
def holes(ring,tr,h,tag,p=PD,where=NECK,out=0.,stub=None):
    """tr: thickness of the ring; it stands out of the shell by 'out' and into the vessel by the rest. stub: (wall, height above the shell) of a short collar round the hole, outside"""
    global PH,HZ,DH; PH,HZ,DH=where; X,Q,T=flat(ring,h,tag); mid={}; P=[tuple(x) for x in X]
    def md(a,b):
        k=(min(a,b),max(a,b))
        if k not in mid: P.append(tuple((X[a]+X[b])/2)); mid[k]=len(P)-1
        return mid[k]
    E=[(e,[md(e[i],e[(i+1)%len(e)]) for i in range(len(e))]) for e in list(Q)+list(T)]; P=np.array(P); uc=RM*PH; rc=np.hypot(P[:,0]-uc,P[:,1]-HZ)
    for (a,b),i in mid.items():                                                    # middle nodes back on the hole edge
        if abs(np.hypot(*(X[a]-[uc,HZ]))-DH/2)<1e-7 and abs(np.hypot(*(X[b]-[uc,HZ]))-DH/2)<1e-7: d=P[i]-[uc,HZ]; P[i]=[uc,HZ]+d/np.hypot(*d)*DH/2
    N=wrap(P[:,0],P[:,1]); SE=[]; nS=len(N)
    if stub:                                                                       # collar: hole edge drawn out along the axis of the hole, two elements high
        ax=np.array([np.sin(PH),np.cos(PH),0]); hgt=TS/2+stub[1]; on=lambda i:abs(np.hypot(*(P[i]-[uc,HZ]))-DH/2)<1e-7; N=list(N); up={}
        def at_(i,k):
            if k==0: return i
            if (i,k) not in up: d=N[i]@ax; N.append(N[i]+ax*hgt*k/4); up[i,k]=len(N)-1
            return up[i,k]
        for (a,b),i in mid.items():
            if on(a) and on(b): SE+=[[at_(a,k),at_(b,k),at_(b,k+2),at_(a,k+2),at_(i,k),at_(b,k+1),at_(i,k+2),at_(a,k+1)] for k in (0,2)]
        N=np.array(N)
    L=['*NODE,NSET=NALL']+[f'{i+1},{a:.8f},{b:.8f},{c:.8f}' for i,(a,b,c) in enumerate(N)]; cen=lambda e:np.hypot(*(P[e].mean(0)-[uc,HZ])); sets={}
    for i,(e,m) in enumerate(E): sets.setdefault((len(e),bool(ring and cen(e)<ring/2)),[]).append((i+1,e+m))
    for (k,r),v in sets.items(): L+=[f'*ELEMENT,TYPE={"S8R" if k==4 else "S6"},ELSET=E{k}{int(r)}']+[f'{i},'+','.join(str(n+1) for n in q) for i,q in v]
    if stub: L+=['*ELEMENT,TYPE=S8R,ELSET=ESTUB']+[f'{len(E)+i+1},'+','.join(str(n+1) for n in q) for i,q in enumerate(SE)]
    ns=lambda nm,m:[f'*NSET,NSET={nm}']+[f'{i+1},' for i in np.where(m)[0]]; b0,b1=np.abs(N[:,2]+ZE)<1e-7,np.abs(N[:,2]-ZE)<1e-7; L+=ns('SYM',np.abs(N[:,0])<1e-7)+ns('Z0',b0)+ns('Z1',b1)
    L+=['*MATERIAL,NAME=M','*ELASTIC',f'{E_},{NU}']+[x for (k,r) in sets for x in (f'*SHELL SECTION,ELSET=E{k}{int(r)},MATERIAL=M'+(f',OFFSET={OFFS*((tr-TS)/2-out)/tr:.6f}' if r else ''),f'{tr if r else TS}')]+(['*SHELL SECTION,ELSET=ESTUB,MATERIAL=M',f'{stub[0]}'] if stub else [])
    i1=np.where(b1)[0]; i1=i1[np.argsort(P[i1,0])]; F=np.zeros(len(i1)); tot=SAX*p/PD*TS*pi*RM; u=P[i1,0]
    for j in range(0,len(i1)-2,2): l=u[j+2]-u[j]; F[j]+=l/6; F[j+1]+=4*l/6; F[j+2]+=l/6
    F*=tot/F.sum(); L+=['*BOUNDARY','SYM,1','SYM,5,6','Z0,1,3','Z1,1,2','*STEP','*STATIC','*DLOAD']+[f'{i+1},P,{SGN*p}' for i in range(len(E))]+['*CLOAD']+[f'{n+1},3,{f:.5e}' for n,f in zip(i1,F)]+['*NODE FILE,OUTPUT=3D','U','*EL FILE,OUTPUT=3D','S','*END STEP']
    C,U,S=ccx(tag,L); C,U,S=C,U[-1],S[-1]; v=vm(S); r=np.hypot(C[:,0],C[:,1]); u=RM*np.arctan2(C[:,0],C[:,1]); rh=np.hypot(u-uc,C[:,2]-HZ); far=(np.abs(u-RM*2.4)<.15)&(np.abs(C[:,2])<.15)&(r<RM+.02); sh_=(rh>(ring/2+.001 if ring else DH/2+.001)); i=int(np.argmax(np.where(np.abs(C[:,2])<ZE-.05,v,0)))
    return dict(peak_vonMises_MPa=v[i],at=dict(from_hole_centre_mm=rh[i]*1e3,direction_deg_from_the_bore_line=float(np.degrees(np.arctan2(abs(u[i]-uc),abs(C[i,2]-HZ)))),radius_mm=r[i]*1e3),between_the_necks_MPa=v[(np.abs(u)<.01)&(np.abs(C[:,2]-HZ)<.02)].max(),far_away_MPa=np.median(v[far]),hoop_far_MPa=np.median([S[j,0]*np.cos(u[j]/RM)**2+S[j,1]*np.sin(u[j]/RM)**2-2*S[j,3]*np.sin(u[j]/RM)*np.cos(u[j]/RM) for j in np.where(far)[0]])/1e6,outside_the_ring_MPa=v[sh_&(np.abs(C[:,2])<ZE-.05)].max(),radius_range_mm=[r.min()*1e3,r.max()*1e3],movement_mm=np.linalg.norm(U,axis=1).max()*1e3,elements=len(E))
OFFS,SGN=-1.,-1.

def solid(ring,tr,h,tag):
    """FEniCSx: the same half shell as solid bricks, three nodes a side, two or more through the wall. Peak at the edge of the hole at 3 bar"""
    from mpi4py import MPI; from petsc4py import PETSc; import basix,basix.ufl,ufl; from dolfinx import fem,mesh; from dolfinx.fem.petsc import LinearProblem
    X,Q,T=flat(ring,h,tag,True); assert not len(T); X=np.array(X); uc=RM*PH; cen=np.array([np.hypot(*(X[q].mean(0)-[uc,HZ])) for q in Q]); ri,ro=RM-TS/2,RM+TS/2; lay=[ri,RM,ro]; deep=[ro-tr,(ro-tr+ri)/2]; id_={}; P=[]; H=[]; el=basix.ufl.element('Lagrange','hexahedron',2,shape=(3,)); rp=basix.create_element(basix.ElementFamily.P,basix.CellType.hexahedron,2,basix.LagrangeVariant.gll_warped).points
    for q,c in zip(Q,cen):
        a=(deep if ring and c<ring/2 else [])+lay; x=X[[q[0],q[1],q[3],q[2]]]; w=np.array([(1-rp[:,0])*(1-rp[:,1]),rp[:,0]*(1-rp[:,1]),(1-rp[:,0])*rp[:,1],rp[:,0]*rp[:,1]]).T@x; d=w-[uc,HZ]; l=np.hypot(*d.T); on=l<=DH/2+1e-7; w[on]=np.array([uc,HZ])+d[on]/l[on][:,None]*DH/2
        for r0,r1 in zip(a,a[1:]):
            h_=[]
            for (u_,z_),t_ in zip(w,rp[:,2]):
                r_=r0+(r1-r0)*t_; k=(round(u_,6),round(z_,6),round(r_,6))
                if k not in id_: id_[k]=len(P); P.append(wrap(u_,z_,r_))
                h_.append(id_[k])
            H.append(h_)
    H=np.array(H); H=H[np.argsort(np.array(P)[H].mean(1)[:,2],kind='stable')]
    P=np.array(P); M=mesh.create_mesh(MPI.COMM_WORLD,np.array(H,dtype=np.int64),el,P); V=fem.functionspace(M,('Lagrange',2,(3,))); td=2; M.topology.create_connectivity(2,3); ex=mesh.exterior_facet_indices(M.topology); mp=mesh.compute_midpoints(M,2,ex); r=np.hypot(mp[:,0],mp[:,1]); u=RM*np.arctan2(mp[:,0],mp[:,1]); rh=np.hypot(u-uc,mp[:,2]-HZ)
    end=np.abs(np.abs(mp[:,2])-ZE)<1e-6; sym=np.abs(mp[:,0])<1e-6; out=r>ro-6e-4; hole=np.abs(rh-DH/2)<2e-3; inner=~(end|sym|out|hole); z1=end&(mp[:,2]>0); ft=mesh.meshtags(M,2,np.sort(ex),np.where(inner,1,np.where(z1,2,0))[np.argsort(ex)].astype(np.int32)); ds=ufl.Measure('ds',domain=M,subdomain_data=ft)
    e=lambda v:ufl.sym(ufl.grad(v)); lam,mu=E_*NU/(1+NU)/(1-2*NU),E_/2/(1+NU); sg=lambda v:lam*ufl.tr(e(v))*ufl.Identity(3)+2*mu*e(v); U,v=ufl.TrialFunction(V),ufl.TestFunction(V); n=ufl.FacetNormal(M); bc=[]
    def fix(fac,k): d=fem.locate_dofs_topological(V.sub(k),2,np.sort(fac)); bc.append(fem.dirichletbc(PETSc.ScalarType(0),d,V.sub(k)))
    fix(ex[sym],0); z0=end&(mp[:,2]<0); [fix(ex[z0],k) for k in (0,1,2)]; [fix(ex[z1],k) for k in (0,1)]
    A=fem.assemble_scalar(fem.form(fem.Constant(M,1.)*ds(2))); L=-PD*ufl.dot(n,v)*ds(1)+fem.Constant(M,PETSc.ScalarType(SAX*TS*pi*RM/A))*v[2]*ds(2)
    uh=LinearProblem(ufl.inner(sg(U),e(v))*ufl.dx,L,bcs=bc,petsc_options_prefix='nk',petsc_options={'ksp_type':'preonly','pc_type':'lu','pc_factor_mat_solver_type':'mumps'}).solve()
    s_=sg(uh); dv=s_-ufl.tr(s_)/3*ufl.Identity(3); W0=fem.functionspace(M,('DG',2)); ip=W0.element.interpolation_points; ip=ip() if callable(ip) else ip; q=fem.Function(W0); q.interpolate(fem.Expression(ufl.sqrt(1.5*ufl.inner(dv,dv)),ip)); c=W0.tabulate_dof_coordinates(); a=q.x.array/1e6; u=RM*np.arctan2(c[:,0],c[:,1]); rh=np.hypot(u-uc,c[:,2]-HZ); far=(np.abs(u-RM*2.4)<.15)&(np.abs(c[:,2])<.15); m=rh<DH/2+.02; i=np.where(m)[0][np.argmax(a[m])]
    return dict(peak_at_hole_vonMises_MPa=a[i],at=dict(from_hole_centre_mm=rh[i]*1e3,radius_mm=np.hypot(*c[i,:2])*1e3),far_away_MPa=np.median(a[far]),movement_mm=np.linalg.norm(uh.x.array.reshape(-1,3),axis=1).max()*1e3,bricks=len(H))
PR_=json.load(open(HS+'/../cryo/stack.json')).get('port_rings') or dict(thickness_m=.010,outside_diameter_m=dict(neck=.240,sleeve=.300),collar_m=[.005,.012]); RINGS={k:(v,PR_['thickness_m']) for k,v in PR_['outside_diameter_m'].items()}; COL=tuple(PR_['collar_m'])
def run_holes():
    o={}
    for nm,w in (('neck',NECK),('sleeve',SLEEVE)):
        o[nm]={k:holes(*a,tag=f'ho_{nm}_{i}',where=w,stub=COL if i else None) for i,(k,a) in enumerate((('plain hole',(None,TS,.008)),('with ring, coarse',(*RINGS[nm],.008)),('with ring',(*RINGS[nm],.005))))}
    return o
SOL={'plain hole, coarse':(None,TS,.034,'so_0'),'plain hole':(None,TS,.026,'so_1')}      # with a ring the brick mesh crashed in dolfinx create_mesh (24 December): so the second code checks the plain hole only
def run_solid():
    if len(sys.argv)>2: k=list(SOL)[int(sys.argv[2])]; json.dump(json.loads(json.dumps(solid(*SOL[k]),default=float)),open(f'{W}/{SOL[k][3]}.json','w')); return {}
    for i in range(len(SOL)): subprocess.run([sys.executable,__file__,'fenics',str(i)],check=True)
    return {k:json.load(open(f'{W}/{v[3]}.json')) for k,v in SOL.items()}
def collect():
    rd_=lambda f:json.load(open(f'{W}/{f}.json')); R,Hs,F=rd_('neck_ripple'),rd_('neck_holes'),rd_('neck_solid'); V=json.load(open(HS+'/vessels.json')); PR=json.load(open(HS+'/proof.json'))['result']; H=json.load(open(HS+'/../cryo/heat.json'))['supports']; Y=170.; k=PT/PD
    ls=(2*RM*TS)**.5; area=lambda p,d:p*((RM-TS/2)*(ls+d/2)/(ls*TS)+.5)/1e6; la=(DH/2)/(RM*TS)**.5; lure=PD*RM/TS*2.5*(1+9*pi*(.909*la)**2/20/1)/1e6
    ring={}
    for nm,d in (('neck',.127),('sleeve',.1516)):
        a,b=Hs[nm]['with ring'],Hs[nm]['plain hole']; ring[nm]=dict(hole_mm=d*1e3,ring=dict(outer_diameter_mm=RINGS[nm][0]*1e3,thickness_mm=RINGS[nm][1]*1e3,collar_wall_and_height_mm=[x*1e3 for x in COL],how='welded into the shell on the bench, rim thinned to 6 mm for the butt weld, flush outside, 4 mm into the tank; a short collar outside ends in a thin lip for the 0.4 mm tube'),plain=dict(at_3bar_MPa=b['peak_vonMises_MPa'],at_4p29bar_MPa=k*b['peak_vonMises_MPa']),ring_in=dict(at_3bar_MPa=a['peak_vonMises_MPa'],at_4p29bar_MPa=k*a['peak_vonMises_MPa'],coarse_mesh_at_3bar_MPa=Hs[nm]['with ring, coarse']['peak_vonMises_MPa'],factor_on_170_MPa_at_test=Y/(k*a['peak_vonMises_MPa']),note='' if Y>k*a['peak_vonMises_MPa'] else 'the thin inner skin at the edge of the hole passes yield once, at the first proof test, and is elastic after that (below twice yield). The section as a whole is far below: next line'),average_stress_by_area_rule_MPa=dict(at_3bar=area(PD,d),at_4p29bar=area(PT,d),note='EN 13445-3 pressure-area rule, from memory, no ring counted'))
    a,b=Hs['neck'],F; chk=dict(plain_hole_MPa=dict(calculix_shells=a['plain hole']['peak_vonMises_MPa'],fenicsx_solid=b['plain hole']['peak_at_hole_vonMises_MPa'],hand=lure,hand_note='Lurie formula for one round hole in a tube, from memory, rough at this size'),plain_hole_fenicsx_coarse_MPa=b['plain hole, coarse']['peak_at_hole_vonMises_MPa'],not_checked='the shell with its rings has one code only')
    n,s=R['neck'],R['cold_head_sleeve']; Ae=lambda d:pi/4*((d['bore_mm']+d['ripple']['high_mm']+d['wall_mm'])/1e3)**2; push=lambda bar:bar*1e2*(Ae(n)*(1+np.cos(np.radians(20)))+Ae(s)*np.cos(np.radians(20)))
    rb,tb,Lb=ST['VV_BORE']['r_out']-.0015,ST['VV_BORE']['thickness_radial'],1.67; pb=2.42*195e9/(1-.09)**.75*(tb/2/rb)**2.5/(Lb/2/rb-.45*(tb/2/rb)**.5)/1e5; bh=min(V['helium_hand']['bore_buckling_bar'],V['buckling_ccx_bar']['helium_bore'][-1]['p'])*205/193
    ro,rt,tt=ST['VV_SHELL']['r_out'],.1105,.004; lig=ro*np.radians(20)-2*rt; lv=min(lig/2,(2*ro*.008)**.5); Af=lv*.008+(2*rt*tt)**.5*tt; av=1.013e5*(ro*(lv+rt)/Af+.5)/1e6
    o=dict(what=__doc__.split(' -> neck.json')[0],cls='computed; allowables and design rules from memory',units='MPa, mm, bar, N',pressures_bar=dict(design=3.0,proof_test=4.29),yield_warm_MPa=Y,ripples=R,holes_in_the_helium_shell=ring,checked_by_two_codes=chk,
     shell_between_the_necks_MPa=dict(at_4p29bar=k*Hs['neck']['with ring']['between_the_necks_MPa'],far_from_the_holes=k*Hs['neck']['with ring']['far_away_MPa'],note='the two holes add little to each other'),
     vacuum_shell=dict(holes_mm=2e3*rt,strip_between_mm=lig*1e3,average_stress_MPa=av,allowed_MPa=Y/1.5,cls='hand, pressure-area rule, turret tubes of 4 mm counted'),shield='no pressure: holes need no ring',
     pressure_pushes_the_tank_down_kN=dict(at_1p05bar=push(1.05),at_1p6bar=push(1.6),at_3bar=push(3.),why='the tubes let the pressure out of the top, so nothing pushes up there. The straps carry it: %.1f kN each more in the upper four at 1.05 bar, and the lower four keep %.1f of %.1f kN'%(push(1.05)/8/np.cos(np.radians(45))*1.06,H['lower_strap_cold_at_rest_kN']-push(1.05)/8/np.cos(np.radians(45))*1.06,H['lower_strap_cold_at_rest_kN'])),
     what_the_cold_vessel_holds=dict(steel_yields_at_bar=431/PR['peak_at_test_MPa']*4.29,edge_of_a_hole_yields_at_bar=431/max(Hs[q]['with ring']['peak_vonMises_MPa'] for q in Hs)*3,bore_tube_buckles_if_perfectly_round_at_bar=bh,neck_buckles_at_bar=n['buckles_as_a_column_at_bar']*205/193,answer='cold steel is 2.5 times stronger, but the bore tube fails by buckling, which strength does not help. A real tube goes at a third to a half of the round one. So give the cold vessel no more credit than its design: 3.0 bar'),
     vacuum_vessel_with_pressure_inside=dict(end_plate_yields_at_bar_over_room=1.013*Y/V['vacuum_ccx'][-1]['vonMises_max_MPa'],bore_tube_buckles_if_round_at_bar_over_room=pb,factor_at_0p5bar=pb/.5,push_on_each_end_plate_at_0p5bar_kN=.5e5*pi*(ST['VV_END']['r_out']**2-ST['VV_END']['r_in']**2)/1e3,answer='the 3 mm bore tube is the weak part: it buckles inward, onto the gradient coil. 0.5 bar over the room is the limit, with a factor of %.1f; the relief plate must hold that'%(pb/.5)),
     two_faults='3.0 bar is the limit when two things fail at once. It is the design pressure, the test is 1.43 times higher and the bore tube has a factor 3.3 on buckling there. The case: vacuum lost, first neck blocked, liquid thrown into the pipe. With the sharp turn first drawn in the header it gave 3.04 bar, and that was not accepted. With the swept header now drawn it gives 2.91, with the gas in the pipe held at an assumed 40 K. Held at 60 K it would be 3.29, at 80 K 3.59. So the gas temperature was worked out from the heat in the pipe steel (analysis/quench/pipe_gas.json): for the assumed pipe of 8 m and two bends the peak is 2.27 bar, and 2.78 with four bends, a worse turn, 30 kg more steel and twice the heat transfer all at once. The limit is kept there. It is NOT kept for a long pipe: 3.0 is passed at 18 m with two bends and at 15 m with four; 30 m gives 3.55. That is under the 4.29 of the proof test, and open in faults.md. Rule: at most 10 m and four bends, or a new sum: 2.60 as computed, 2.92 with all those doubts at once (12 m gives 3.04 with them). Bend losses are assumed. Separate case, one fault: an ordinary quench with one neck blocked, twice the heat and gas held at 80 K gives 3.40 bar, over 3.0 and under 4.29. Source: analysis/safety/relief.json for the held temperatures',
     not_done=['weld quality and fatigue','flow noise and vibration of the ripples during a quench','the neck with the ring at 50 K held sideways'])
    json.dump(json.loads(json.dumps(o,default=float)),open(HS+'/neck.json','w'),indent=1); return o
if __name__=='__main__' and sys.argv[1]!='ripple':
    f={'holes':run_holes,'fenics':run_solid,'collect':collect}[sys.argv[1]](); g={'holes':'neck_holes','fenics':'neck_solid'}.get(sys.argv[1])
    if g and f: json.dump(json.loads(json.dumps(f,default=float)),open(f'{W}/{g}.json','w'),indent=1)
    print(json.dumps(f,default=lambda v:round(float(v),3),indent=1))
