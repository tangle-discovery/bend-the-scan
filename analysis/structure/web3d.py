"""Web plate, tie bars and S1 bobbin in 3D: a 15 degree sector with half a window and half a tie bar, mirrored planes on both sides. FEniCSx P2 tetrahedra, checked in CalculiX C3D10 on the same mesh.
Three unit loads (S1 on its outer flange, S1 on its inner flange, M3 on the thrust flange), then every load case by superposition. Joints are taken as closed; the stress across them is compared with the screw clamp. -> web3d.json
usage (FEniCSx python): web3d.py [mesh size mm ...]"""
import gmsh,json,subprocess,sys,time; from model import *; from mpi4py import MPI; import dolfinx,ufl; from dolfinx import fem; from dolfinx.io import gmsh as gio; from petsc4py import PETSc; from dolfinx.fem.petsc import assemble_matrix,assemble_vector as avec,create_vector
pi=np.pi; W=HS+'/work'; g=lambda i:(ST[i]['r_in'],ST[i]['r_out'],ST[i]['z1'],ST[i]['z2']); TB_=TB; aH=np.radians(15.); E,NU_=E_S,.28; MU,LA=E/2/(1+NU_),E*NU_/(1+NU_)/(1-2*NU_)
web,tube,thr,inf,bt,ouf,m3,s1=(g(i) for i in ('WEB','F_CENTRE','F_THRUST','S1_INFL','S1_TUBE','S1_OUTFL','M3','S1')); rh=(thr[1]+inf[0])/2; hole=max(.020,min(.080,(inf[0]-thr[1])/2-.045)); rt,dt=TB['r_centre'],TB['dia']      # window rule copied from cad/layout.py
def build(h):
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); o=gmsh.model.occ
    def ring(r1,r2,z1,z2): s=o.addRectangle(r1,z1,0,r2-r1,z2-z1); o.rotate([(2,s)],0,0,0,1,0,0,pi/2); return [q for q in o.revolve([(2,s)],0,0,0,0,0,1,aH) if q[0]==3]
    parts=[]; w=ring(*web); w,_=o.cut(w,[(3,o.addCylinder(rh,0,web[2]-.01,0,0,web[3]-web[2]+.02,hole))]); parts+=w
    for q in ((tube[0],tube[1],0.,tube[3]),thr,inf,(bt[0],bt[1],inf[3],ouf[3]),ouf,(s1[0],s1[1],inf[3],inf[3]+1e-3)): parts+=ring(*q) if q[3]-q[2]>2e-3 else []
    bar=o.addCylinder(rt*np.cos(aH),rt*np.sin(aH),0,0,0,web[2],dt/2); wedge=ring(rt-.05,rt+.05,-.01,web[2]+.01); bar,_=o.intersect([(3,bar)],wedge); parts+=bar
    o.fragment(parts[:1],parts[1:]); o.synchronize(); vol=[t for _,t in gmsh.model.getEntities(3)]; gmsh.model.addPhysicalGroup(3,vol,1); F={k:[] for k in ('y0','y15','z0','out','inn','m3')}
    # split the seats of the coils: rings printed as points of the face centre are enough, the loaded faces are whole flange faces cut at the coil edges below
    for _,t in gmsh.model.getEntities(2):
        x,y,z=o.getCenterOfMass(2,t); b=gmsh.model.getBoundingBox(2,t); up=len(gmsh.model.getAdjacencies(2,t)[0])==1
        if abs(b[1])<1e-6 and abs(b[4])<1e-6: F['y0'].append(t)
        elif abs(-x*np.sin(aH)+y*np.cos(aH))<1e-7 and abs(b[5]-b[2])>1e-6 and up: F['y15'].append(t)
        elif abs(b[2])<1e-6 and abs(b[5])<1e-6: F['z0'].append(t)
        elif up and abs(b[5]-b[2])<1e-6:
            r=np.hypot(x,y)
            if abs(z-ouf[2])<1e-6 and r>s1[0]: F['out'].append(t)
            if abs(z-inf[3])<1e-6 and r>s1[0]-.02: F['inn'].append(t)
            if abs(z-thr[3])<1e-6: F['m3'].append(t)
    for i,(k,v) in enumerate(F.items()): gmsh.model.addPhysicalGroup(2,v,10+i,name=k)
    f=gmsh.model.mesh.field; f.add('Box',1)
    for k,v in dict(VIn=h,VOut=2*h,XMin=.4,XMax=1.,YMin=-.1,YMax=.4,ZMin=web[2]-.03,ZMax=inf[3]+.02,Thickness=.06).items(): f.setNumber(1,k,v)
    f.setAsBackgroundMesh(1); gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary',0); gmsh.model.mesh.generate(3); d=gio.model_to_mesh(gmsh.model,MPI.COMM_SELF,0,gdim=3)
    gmsh.model.mesh.setOrder(2); t,x,_=gmsh.model.mesh.getNodes(); X={int(i):x[3*k:3*k+3].copy() for k,i in enumerate(t)}; T10=np.vstack([gmsh.model.mesh.getElements(3,v)[2][0].reshape(-1,10) for v in vol]).astype(int)
    S6={k:np.vstack([gmsh.model.mesh.getElements(2,s)[2][0].reshape(-1,6) for s in v]).astype(int) for k,v in F.items()}; gmsh.finalize(); return d,X,T10,S6
def fenics(d):
    ms,ft=d.mesh,d.facet_tags; V=fem.functionspace(ms,('Lagrange',2,(3,))); u,v=ufl.TrialFunction(V),ufl.TestFunction(V); ds=ufl.Measure('ds',ms,subdomain_data=ft); e=ufl.sym; s=lambda w:LA*ufl.div(w)*ufl.Identity(3)+2*MU*e(ufl.grad(w)); n15=ufl.as_vector((-np.sin(aH),np.cos(aH),0.))
    a=ufl.inner(s(u),e(ufl.grad(v)))*ufl.dx+1e4*E*ufl.dot(u,n15)*ufl.dot(v,n15)*ds(11); bcs=[]
    for tag,c in ((10,1),(12,2)): V0,_=V.sub(c).collapse(); z=fem.Function(V0); bcs.append(fem.dirichletbc(z,fem.locate_dofs_topological((V.sub(c),V0),2,ft.find(tag)),V.sub(c)))
    A=assemble_matrix(fem.form(a),bcs=bcs); A.assemble(); K=PETSc.KSP().create(); K.setOperators(A); K.setType('preonly'); K.getPC().setType('lu'); K.getPC().setFactorSolverType('mumps'); D=fem.functionspace(ms,('DG',1,(3,3))); out={}
    for tag,nm,sg in ((13,'out',1.),(14,'inn',-1.),(15,'m3',-1.)):
        area=fem.assemble_scalar(fem.form(1.*ds(tag))); L=fem.form(ufl.dot(v,ufl.as_vector((0,0,sg*1e3/24/area)))*ds(tag)); b=avec(L); b.ghostUpdate(PETSc.InsertMode.ADD,PETSc.ScatterMode.REVERSE); fem.petsc.set_bc(b,bcs); U=fem.Function(V); K.solve(b,U.x.petsc_vec); U.x.scatter_forward()     # 1 kN on the whole ring, 1/24 of it on this sector
        S=fem.Function(D); S.interpolate(fem.Expression(s(U),D.element.interpolation_points)); out[nm]=(S.x.array.reshape(-1,3,3).copy(),area)
    return D.tabulate_dof_coordinates(),out,V.dofmap.index_map.size_global*3
def vm(S): d=S-np.trace(S,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3; return np.sqrt(1.5*(d*d).sum((1,2)))
def pick(P,S):
    """worst von Mises in each part, clear of the sharp corners; stress across the two joints"""
    r=np.hypot(P[:,0],P[:,1]); z=P[:,2]; b=np.hypot(P[:,0]-rt*np.cos(aH),P[:,1]-rt*np.sin(aH)); v=vm(S)/1e6; e=1e-6; q={}
    q['web']=(r>web[0]+.008)&(z>web[2]-e)&(z<web[3]+e)&~((b>dt/2-.004)&(b<dt/2+.005))&~((abs(r-inf[0])<.006)&(z>web[3]-.005))&~((r<thr[1]+.006)); q['window_edge']=(z>web[2]-e)&(z<web[3]+e)&(abs(np.hypot(P[:,0]-rh,P[:,1])-hole)<.004)
    q['bobbin_inner_flange']=(r>inf[0]+.006)&(z>inf[2]+.005)&(z<inf[3]+e)&(r>bt[1]+.005); q['bobbin_tube']=(r<bt[1]+e)&(r>bt[0]-e)&(z>inf[3]+.008)&(z<ouf[2]-.008); q['bobbin_outer_flange']=(r>bt[1]+.006)&(z>ouf[2]-e); q['tie_bar']=(b<dt/2+e)&(z<web[2]-.006)
    o={k+'_vonMises_MPa':float(v[m].max()) for k,m in q.items() if m.any()}
    return o
def joints(P,S,cells):
    """mean and edge stress normal to the seat: bar end on web, bobbin on web"""
    r=np.hypot(P[:,0],P[:,1]); z=P[:,2]; b=np.hypot(P[:,0]-rt*np.cos(aH),P[:,1]-rt*np.sin(aH)); s=S[:,2,2]/1e6; h_=.012
    k=(b<dt/2+1e-6)&(z<web[2]-.010)&(z>web[2]-.030); x=np.c_[np.ones(k.sum()),r[k]-rt]; c=np.linalg.lstsq(x,s[k],rcond=None)[0]; o=dict(tie_bar_mean_MPa=float(c[0]),tie_bar_edge_bending_MPa=float(abs(c[1])*dt/2))
    m=(z>inf[2]+.003)&(z<inf[2]+.008)&(r>inf[0]-1e-6)&(r<inf[1]+1e-6); th=np.degrees(np.arctan2(P[:,1],P[:,0])); c=[]
    for lo in range(0,15,3): j=m&(th>=lo)&(th<lo+3); y=np.linalg.lstsq(np.c_[np.ones(j.sum()),r[j]-(inf[0]+inf[1])/2],s[j],rcond=None)[0]; c.append([float(y[0]),float(y[1]*(inf[1]-inf[0])/2)])
    o['bobbin_seat_by_3deg_slices_mean_and_outer_minus_inner_half_MPa']=c; o['bobbin_seat_most_tensile_edge_MPa']=float(max(a+abs(b_) for a,b_ in c)); return o
def ccx(X,T10,S6,forces):
    ids=sorted(set(T10.ravel())); nn={i:k+1 for k,i in enumerate(ids)}; L=['*NODE,NSET=N']+[f'{nn[i]},{X[i][0]:.9f},{X[i][1]:.9f},{X[i][2]:.9f}' for i in ids]+['*ELEMENT,TYPE=C3D10,ELSET=E']+[f'{k+1},'+','.join(str(nn[i]) for i in (*q[:8],q[9],q[8])) for k,q in enumerate(T10)]     # gmsh and CalculiX order the last two mid-edge nodes differently
    st=lambda k:sorted({int(i) for i in S6[k].ravel()})
    for k in ('y0','y15','z0'): L+=[f'*NSET,NSET={k.upper()}']+[f'{nn[i]},' for i in st(k)]
    L+=['*TRANSFORM,NSET=Y15,TYPE=R',f'{np.cos(aH):.12f},{np.sin(aH):.12f},0,{-np.sin(aH):.12f},{np.cos(aH):.12f},0','*BOUNDARY','Y0,2,2','Y15,2,2','Z0,3,3','*MATERIAL,NAME=M','*ELASTIC',f'{E},{NU_}','*SOLID SECTION,ELSET=E,MATERIAL=M']
    L+=['*STEP','*STATIC','*CLOAD']; f={}
    for k,Fz in forces.items():
        A=[.5*np.linalg.norm(np.cross(X[q[1]]-X[q[0]],X[q[2]]-X[q[0]])) for q in S6[k]]
        for q,a in zip(S6[k],A):
            for i in q[3:]: f[i]=f.get(i,0)+Fz*1e3/24*a/3/sum(A)
    L+=[f'{nn[i]},3,{v:.8e}' for i,v in f.items()]+['*NODE FILE','U','*EL FILE','S','*END STEP']; fn=W+'/web3d'; open(fn+'.inp','w').write('\n'.join(L)); subprocess.run(['ccx','-i',fn],capture_output=True); t=open(fn+'.frd').read(); s=t[t.index(' -4  STRESS'):]; s=s[:s.index(' -3')]; c=t[t.index('    2C'):]; c=c[:c.index(' -3')]
    rd=lambda q,n:np.array([[float(l[13+12*i:25+12*i]) for i in range(n)] for l in q.splitlines() if l.startswith(' -1')]); P,q=rd(c,3),rd(s,6); S=np.zeros((len(P),3,3)); 
    for k,(i,j) in enumerate(((0,0),(1,1),(2,2),(0,1),(1,2),(2,0))): S[:,i,j]=S[:,j,i]=q[:,k]
    return P,S
def cases():
    a=sys.argv; sys.argv=['x','report']; import quench_loads; sys.argv=a; Q=quench_loads.cases(); return {n:Q[k]['F_kN'] for n,k in (('full_field','full_field'),('S1_most_outward','tube_peak'),('S1_reversed','S1_reversed'),('bound_S1_pair_only','bound_S1_pair_only'),('bound_M3_and_S1_full','bound_M3_and_S1_full'))}
if __name__=='__main__':
    o=dict(what=__doc__.strip(),cls='computed, linear elastic, 4 K 316L, no thermal or band stress (those are in quench_loads.json)',units='MPa, kN',meshes=[]); Cs=cases()
    for h in ([float(x)/1e3 for x in sys.argv[1:]] or [.010,.007]):
        t=time.time(); d,X,T10,S6=build(h); P,U,nd=fenics(d); r=dict(h_mm=h*1e3,tets=len(T10),dofs=nd,cases={})
        for n,F in Cs.items():
            f1,f3=F['S1+'],F['M3+']; S=(f1*U['out'][0] if f1>0 else -f1*U['inn'][0])+(-f3*U['m3'][0] if f3<0 else 0)       # M3 pushed outward leaves the thrust flange: it goes to the keeper, not through here
            r['cases'][n]=dict(S1_kN=f1,M3_kN=f3,**pick(P,S),**joints(P,S,None))
        if h==([float(x)/1e3 for x in sys.argv[1:]] or [.010])[0]:
            for n in ('full_field','bound_M3_and_S1_full'):
                F=Cs[n]; fo=({'out':F['S1+']} if F['S1+']>0 else {'inn':F['S1+']}); fo.update({'m3':F['M3+']} if F['M3+']<0 else {}); Pc,Sc=ccx(X,T10,S6,fo); r['cases'][n]['calculix']=dict(pick(Pc,Sc),**{k:v for k,v in joints(Pc,Sc,None).items() if k.startswith('tie')})
        r['seconds']=round(time.time()-t); o['meshes'].append(r); json.dump(json.loads(json.dumps(o,default=float)),open(HS+'/web3d.json','w'),indent=1)
        print(h,len(T10),nd,r['seconds'],'s'); [print('  ',n,{k:(round(v,1) if isinstance(v,float) else v) for k,v in q.items() if 'slices' not in k}) for n,q in r['cases'].items()]; sys.stdout.flush()
