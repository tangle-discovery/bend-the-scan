"""Do the screwed joints of the shield coil open? Web, S1 bobbin and tie bar as separate bodies: they are joined only by their screws and may press on each other but not pull.
FEniCSx P2 tetrahedra, 15 degree sector with mirror planes. The stiffness is factorised once; the flexibility of the joint faces (one pressure unknown per face triangle) then gives the open and closed parts exactly for any clamp and load (non-negative least squares). No friction: what slides here would be held by friction in the machine. -> joint3d.json
usage (FEniCSx python): joint3d.py [mesh size mm, default 8] [radius of the M12 circle in mm, if other than drawn]"""
import gmsh,json,sys,time; from model import *; from mpi4py import MPI; import dolfinx,ufl,basix.ufl; from dolfinx import fem; from petsc4py import PETSc; from dolfinx.fem.petsc import assemble_matrix,assemble_vector as avec; from scipy.optimize import nnls
a_=sys.argv; sys.argv=['x','report']; import quench_loads; sys.argv=a_
pi=np.pi; g=lambda i:(ST[i]['r_in'],ST[i]['r_out'],ST[i]['z1'],ST[i]['z2']); aH=np.radians(15.); NU_=.28; MU,LA=E_S/2/(1+NU_),E_S*NU_/(1+NU_)/(1-2*NU_)
web,tube,thr,inf,bt,ouf,s1=(g(i) for i in ('WEB','F_CENTRE','F_THRUST','S1_INFL','S1_TUBE','S1_OUTFL','S1')); rh=(thr[1]+inf[0])/2; hole=max(.020,min(.080,(inf[0]-thr[1])/2-.045)); rt,dt=TB['r_centre'],TB['dia']; rb=(inf[0]+inf[1])/2 if len(sys.argv)<3 else float(sys.argv[2])/1e3
T12,T20,KN=70.,290.,.20; P12,P20=T12/KN/.012/1e3,T20/KN/.020/1e3                     # N m from cad/layout.py; nut factor 0.20 assumed for greased stainless
As={'12':84.3e-6,'20':245e-6}; PROOF={'12':50.6,'20':147.}                               # ISO 3506 A4-80, 600 MPa x stress area
def build(h):
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); o=gmsh.model.occ; pol=lambda r,a,z:(r*np.cos(np.radians(a)),r*np.sin(np.radians(a)),z); r12,r20=(As['12']/pi)**.5,(As['20']/pi)**.5
    def ring(r1,r2,z1,z2): s=o.addRectangle(r1,z1,0,r2-r1,z2-z1); o.rotate([(2,s)],0,0,0,1,0,0,pi/2); return [q for q in o.revolve([(2,s)],0,0,0,0,0,1,aH) if q[0]==3]
    cyl=lambda r,a,z1,z2,R:(3,o.addCylinder(*pol(r,a,z1),0,0,z2-z1,R)); half=lambda q:o.intersect([q],ring(.7,.95,-.05,.8))[0]
    w=ring(*web); w,_=o.cut(w,[cyl(rh,0,web[2]-.01,web[3]+.01,hole),cyl(rb,5,web[2]-.01,web[3]+.01,.00675),cyl(rb,15,web[2]-.01,web[3]+.01,.00675),cyl(rt,15,web[2]-.01,web[3]+.01,.0105)])
    G_=dict(web=w+ring(tube[0],tube[1],0.,tube[3])+ring(*thr),bob=ring(*inf)+ring(bt[0],bt[1],inf[3],ouf[3])+ring(*ouf),tie=half(cyl(rt,15,0,web[2],dt/2)),s12=[cyl(rb,5,web[2],web[3],r12)]+half(cyl(rb,15,web[2],web[3],r12)),h12=[cyl(rb,5,web[2]-.010,web[2],.009)]+half(cyl(rb,15,web[2]-.010,web[2],.009)),s20=half(cyl(rt,15,web[2],web[3],r20)),h20=half(cyl(rt,15,web[3],web[3]+.012,.015)))
    al=[(q,k) for k,v in G_.items() for q in v]; _,m=o.fragment([al[0][0]],[q for q,_ in al[1:]]); o.synchronize(); own={}
    for (q,k),pieces in zip(al,m):
        for p in pieces:
            if p[0]==3: own.setdefault(p[1],k)
    M=gmsh.model.mesh; f=M.field; f.add('Box',1)
    for k,v in dict(VIn=h,VOut=2.5*h,XMin=.78,XMax=1.,YMin=-.1,YMax=.4,ZMin=web[2]-.012,ZMax=inf[3]+.003,Thickness=.06).items(): f.setNumber(1,k,v)
    f.setAsBackgroundMesh(1); [gmsh.option.setNumber(k,v) for k,v in (('Mesh.MeshSizeExtendFromBoundary',0),('Mesh.MeshSizeFromCurvature',9),('Mesh.MeshSizeMin',h/2.5))]; M.generate(3)
    t,x,_=M.getNodes(); im={int(i):k for k,i in enumerate(t)}; X=x.reshape(-1,3).copy(); C,B=[],[]; nm=list(G_)
    for v,k in own.items(): q=M.getElements(3,v)[2][0].reshape(-1,4); C.append(np.vectorize(im.get)(q)); B+=[nm.index(k)]*len(q)
    gmsh.finalize(); return X,np.vstack(C),np.array(B),nm
def split(X,C,B,nm):
    """double the nodes on the two joint faces, so that bobbin and tie bar are only held by the screws"""
    F={}
    for e,c in enumerate(C):
        for q in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)): F.setdefault(tuple(sorted(int(i) for i in c[list(q)])),[]).append(e)
    J=[]; swap={}
    for k,z,b in (('seat',web[3],'bob'),('bar',web[2],'tie')):
        for t,e in F.items():
            if len(e)==2 and np.abs(X[list(t),2]-z).max()<1e-7 and {nm[B[i]] for i in e}=={'web',b}: J.append((k,t,b))
    X=[tuple(x) for x in X]; C=C.copy()
    for k,t,b in J:
        for i in t:
            if (i,b) not in swap: swap[i,b]=len(X); X.append(X[i])
    bod=dict(bob=('bob','s12','h12'),tie=('tie','s20','h20'))
    for e in range(len(C)):
        for b,ks in bod.items():
            if nm[B[e]] in ks: C[e]=[swap.get((int(i),b),i) for i in C[e]]
    return np.array(X),C,[(k,t,tuple(swap[i,b] for i in t)) for k,t,b in J]
def main(h):
    t0=time.time(); X,C,B,nm=build(h); X,C,J=split(X,C,B,nm); I=lambda n:nm.index(n)
    ms=dolfinx.mesh.create_mesh(MPI.COMM_SELF,C.astype(np.int64),basix.ufl.element('Lagrange','tetrahedron',1,shape=(3,)),X); T=ms.topology
    ct=dolfinx.mesh.meshtags(ms,3,np.arange(len(C),dtype=np.int32),B[T.original_cell_index].astype(np.int32)); g2l=np.empty(len(X),int); g2l[ms.geometry.input_global_indices]=np.arange(len(X))
    for a,b in ((2,3),(2,0),(3,0),(0,2)): T.create_connectivity(a,b)
    GD=ms.geometry.dofmaps[0] if hasattr(ms.geometry,'dofmaps') and not callable(ms.geometry.dofmaps) else ms.geometry.dofmap
    c2v,v2f=T.connectivity(3,0),T.connectivity(0,2); x2v={}
    for c in range(len(C)):
        for v,x in zip(c2v.links(c),GD[c]): x2v[int(x)]=int(v)
    fac=lambda t:next(iter(set.intersection(*[set(map(int,v2f.links(x2v[int(g2l[i])]))) for i in t]))); tags={}
    for n,(k,a,b) in enumerate(J): tags[fac(a)]=100+2*n; tags[fac(b)]=101+2*n           # web side, other side
    ex=dolfinx.mesh.exterior_facet_indices(T).astype(np.int32); mid=dolfinx.mesh.compute_midpoints(ms,2,ex); nrm=dolfinx.cpp.mesh.cell_normals(ms._cpp_object,2,ex)
    for f,p,n in zip(ex,mid,nrm):
        if int(f) in tags: continue
        r=np.hypot(p[0],p[1]); at=lambda z:abs(abs(n[2])-1)<1e-6 and abs(p[2]-z)<1e-7
        k=10 if abs(p[1])<1e-7 else 11 if abs(-p[0]*np.sin(aH)+p[1]*np.cos(aH))<1e-7 else 12 if at(0.) else 13 if at(ouf[2]) and r>s1[0] else 14 if at(inf[3]) and r>s1[0] else 15 if at(thr[3]) and .498<r<thr[1] else 0
        if k: tags[int(f)]=k
    fi=np.array(sorted(tags),dtype=np.int32); ft=dolfinx.mesh.meshtags(ms,2,fi,np.array([tags[i] for i in fi],dtype=np.int32))
    V=fem.functionspace(ms,('Lagrange',2,(3,))); u,v=ufl.TrialFunction(V),ufl.TestFunction(V); ds=ufl.Measure('ds',ms,subdomain_data=ft); dx=ufl.Measure('dx',ms,subdomain_data=ct); ep=lambda w:ufl.sym(ufl.grad(w)); s=lambda e:LA*ufl.tr(e)*ufl.Identity(3)+2*MU*e; n15=ufl.as_vector((-np.sin(aH),np.cos(aH),0.)); up=lambda c:ufl.as_vector((0.,0.,c))
    a=fem.form(ufl.inner(s(ep(u)),ep(v))*dx+1e4*E_S*ufl.dot(u,n15)*ufl.dot(v,n15)*ds(11)); bcs=[]
    for tag,c in ((10,1),(12,2)): V0,_=V.sub(c).collapse(); z=fem.Function(V0); bcs.append(fem.dirichletbc(z,fem.locate_dofs_topological((V.sub(c),V0),2,ft.find(tag)),V.sub(c)))
    A=assemble_matrix(a,bcs=bcs); A.assemble(); K=PETSc.KSP().create(); K.setOperators(A); K.setType('preonly'); K.getPC().setType('lu'); K.getPC().setFactorSolverType('mumps'); nd=V.dofmap.index_map.size_global*3; x_=A.createVecRight(); r_=A.createVecRight()
    def vec(L): b=avec(fem.form(L)); fem.petsc.set_bc(b,bcs); return b.array.copy()
    def sol(b): r_.array[:]=b; K.solve(r_,x_); return x_.array.copy()
    area=lambda t:fem.assemble_scalar(fem.form(fem.Constant(ms,1.)*ds(t)))
    # screws: axial force is the mean of the shank stress; the preload is a shortening put into the shank
    Ls=web[3]-web[2]; mp=ufl.SpatialCoordinate(ms); near=lambda k:ufl.conditional(ufl.lt((mp[0]-rb*np.cos(np.radians(k)))**2+(mp[1]-rb*np.sin(np.radians(k)))**2,.02**2),1.,0.); one=fem.Constant(ms,1.)
    scr={'M12 between bars':(I('s12'),near(5),1.),'M12 beside bar':(I('s12'),near(15),2.),'M20 tie bar':(I('s20'),one,2.)}; names=list(scr); e0=ufl.as_tensor(((0,0,0),(0,0,0),(0,0,-1e-3))); Bm=[]; bp=[]; F0=[]
    for t,c,w in scr.values(): Bm.append(avec(fem.form(c*w/Ls*s(ep(v))[2,2]*dx(t))).array.copy()); bp.append(vec(c*ufl.inner(s(e0),ep(v))*dx(t))); F0.append(-fem.assemble_scalar(fem.form(c*w/Ls*s(e0)[2,2]*dx(t))))
    Bm=np.array(Bm); F0=np.array(F0); N=len(J); seat=np.array([k=='seat' for k,_,_ in J]); tri=lambda t:X[list(t)]; Ar=np.array([np.linalg.norm(np.cross(tri(t)[1]-tri(t)[0],tri(t)[2]-tri(t)[0]))/2 for _,t,_ in J])
    # opening of face pair k is Q[k].u (bobbin sits above the web, bar end below it); a unit pressing force on the pair loads the bodies with the same vector.
    # For P2 triangles the mean over the face is one third of each mid-side node, the corners count nothing
    Vc=V.dofmap; Yv=V.tabulate_dof_coordinates(); T.create_connectivity(3,2); f2c,c2f=T.connectivity(2,3),T.connectivity(3,2); lay=V.dofmap.dof_layout; fdof=[lay.entity_closure_dofs(2,q) for q in range(4)]; Q=np.zeros((N,Yv.shape[0]*3))
    inv={}; [inv.setdefault(t,f) for f,t in tags.items() if t>=100]
    for n,(k,t,_) in enumerate(J):
        c=1. if k=='seat' else -1.
        for tag,sg in ((101+2*n,1.),(100+2*n,-1.)):
            f=inv[tag]; e=int(f2c.links(f)[0]); q=list(c2f.links(e)).index(f); d=np.array(Vc.cell_dofs(e))[fdof[q]]; dv=np.array([np.linalg.norm(tri(t)-Yv[i],axis=1).min() for i in d]); d=d[dv>1e-9]; assert len(d)==3; Q[n,3*d+2]+=sg*c/3
    print('pairs',N,'dofs',nd,round(time.time()-t0),'s',flush=True)
    G=np.empty((N,N)); BG=np.empty((3,N))
    for k in range(N): y=sol(Q[k]); G[:,k]=Q@y; BG[:,k]=Bm@y
    RH={'p0':bp[0],'p1':bp[1],'p2':bp[2],**{n:vec(ufl.dot(v,up(sg*1e3/24/area(t)))*ds(t)) for n,(t,sg) in dict(out=(13,1.),inn=(14,-1.),m3=(15,-1.)).items()}}          # 1 kN on the whole ring is 1/24 kN here
    R={n:sol(b) for n,b in RH.items()}; gR={n:Q@y for n,y in R.items()}; bR={n:Bm@y for n,y in R.items()}; sy=float(np.abs(G-G.T).max()/np.abs(G).max()); print('flexibility',round(time.time()-t0),'s, asymmetry',sy,flush=True)
    P=np.array([X[list(t)].mean(0) for _,t,_ in J]); rr=np.hypot(P[:,0],P[:,1]); th=np.degrees(np.arctan2(P[:,1],P[:,0])); LL=np.linalg.cholesky((G+G.T)/2+1e-9*np.trace(G)/N*np.eye(N))
    def contact(c):
        """c: factor on every right-hand side. Pressing forces f>=0, openings >=0, never both"""
        g0=sum(q*gR[n] for n,q in c.items()); f,_=nnls(LL.T,-np.linalg.solve(LL,g0),maxiter=60*N); return f,g0+G@f,sum(q*bR[n] for n,q in c.items())+BG@f+np.array([c.get(f'p{i}',0) for i in range(3)])*F0
    def preload(t12,t20):
        x=np.ones(3); want=np.array([t12,t12,t20])*1e3
        for _ in range(15): _,_,bo=contact({f'p{i}':x[i] for i in range(3)}); x*=want/bo
        return {f'p{i}':x[i] for i in range(3)},bo
    So=vec(ufl.dot(v,up(1./area(13)))*ds(13)); mv=lambda c,f:sum(w*(So@R[n]) for n,w in c.items())+sol(f@Q)@So          # mean lengthwise movement of the shield coil's outer seat
    fB=lambda c:np.linalg.lstsq(G,-sum(w*gR[n] for n,w in c.items()),rcond=None)[0]                                  # the same with faces that cannot part: the bonded joint of the other models
    res={}; Cs=quench_loads.cases(); D=fem.functionspace(ms,('DG',1,(3,3))); Y=D.tabulate_dof_coordinates(); cb=np.repeat(ct.values,4); ry=np.hypot(Y[:,0],Y[:,1]); far=np.min([np.hypot(Y[:,0]-q*np.cos(np.radians(k)),Y[:,1]-q*np.sin(np.radians(k)))-w for q,k,w in ((rb,5,.013),(rb,15,.013),(rt,15,.021))],0)>0
    for cl,k in (('nominal clamp',1.),('70 % clamp',.7),('half clamp',.5)):
        pc,b0=preload(P12*k,P20*k); f0=contact(pc)[0]; m0=mv(pc,f0)
        for n in ('full_field','tube_peak','S1_reversed','bound_S1_pair_only','bound_M3_and_S1_full'):
            F=Cs[n]['F_kN']; f1,f3=F['S1+'],F['M3+']; c={**pc,('out' if f1>0 else 'inn'):abs(f1),**({'m3':-f3} if f3<0 else {})}; f,gap,bo=contact(c); q=dict(S1_kN=f1,M3_kN=f3,screw_kN={m:round(float(b/1e3),2) for m,b in zip(names,bo)},screw_share_of_proof={m:round(float(b/1e3/PROOF['20' if 'M20' in m else '12']),2) for m,b in zip(names,bo)})
            em_={n_:w for n_,w in c.items() if n_[0]!='p'}; q['S1_seat_moves_outward_um']=round((mv(c,f)-m0)*1e6,1); q['same_if_joints_could_not_part_um']=round(mv(em_,fB(em_))*1e6,1)
            for j,m in (('S1_bobbin_on_web',seat),('tie_bar_end_on_web',~seat)): q[j]=dict(share_of_area_pressed=float(Ar[m&(f>1e-3)].sum()/Ar[m].sum()),pressing_force_whole_ring_kN=float(f[m].sum()*24/1e3),largest_gap_um=float(max(0,gap[m].max())*1e6),peak_pressure_MPa=float((f/Ar)[m].max()/1e6))
            z_=q['S1_bobbin_on_web']; z_['pressed_by_3deg_slice']=[round(float(Ar[seat&(th>=a_)&(th<a_+3)&(f>1e-3)].sum()/Ar[seat&(th>=a_)&(th<a_+3)].sum()),2) for a_ in range(0,15,3)]; z_['largest_gap_inner_edge_um']=float(max(0,gap[seat&(rr<inf[0]+.008)].max())*1e6); z_['largest_gap_outer_edge_um']=float(max(0,gap[seat&(rr>inf[1]-.008)].max())*1e6)
            if cl=='70 % clamp' or n=='full_field':
                U=fem.Function(V); U.x.array[:]=sum(w*R[m] for m,w in c.items())+sol(f@Q); S=fem.Function(D); S.interpolate(fem.Expression(s(ep(U)),D.element.interpolation_points)); S_=S.x.array.reshape(-1,3,3); d_=S_-np.trace(S_,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3; vm=np.sqrt(1.5*(d_*d_).sum((1,2)))/1e6
                for b in ('web','bob','tie'): m=(cb==I(b))&(far if b!='tie' else Y[:,2]<web[2]-.02)&(ry>thr[1]+.008); m&=~((b=='bob')&(abs(ry-bt[1])<.006)); q[b+'_vonMises_MPa_clear_of_screws_and_corners']=float(vm[m].max())
            res[f'{n}, {cl}']=q; print(n,cl,json.dumps(q,default=float),flush=True)
    o=dict(what=__doc__.strip(),cls='computed; clamp from the drawn torque with an assumed nut factor of 0.20',h_mm=h*1e3,M12_circle_radius_mm=rb*1e3,tets=len(C),dofs=nd,face_pairs=N,clamp_kN=dict(M12_nominal=P12,M20_nominal=P20,M12_proof=50.6,M20_proof=147),seconds=round(time.time()-t0),cases=res); json.dump(json.loads(json.dumps(o,default=float)),open(HS+(('/joint3d.json' if len(sys.argv)<3 else f'/joint3d_screws_at_{rb*1e3:.0f}.json') if h<=.0081 else '/work/joint3d_coarse.json'),'w'),indent=1)
if __name__=='__main__': main(float(sys.argv[1])/1e3 if sys.argv[1:] else .008)
