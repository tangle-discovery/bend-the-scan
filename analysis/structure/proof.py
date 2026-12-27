"""Helium vessel with rounded inside corners at 1.43 x design pressure, warm. gmsh mesh; solved in FEniCSx (P2) and CalculiX (CAX6) separately. -> proof.json
usage: proof.py [fillet_mm ...]     run with the FEniCSx python"""
import gmsh,json,subprocess,re,sys; from model import *
from mpi4py import MPI; import dolfinx,ufl; from dolfinx import fem,mesh; from dolfinx.fem.petsc import LinearProblem; from dolfinx.io import gmsh as gio
B,Sh,En=ST['HV_BORE'],ST['HV_SHELL'],ST['HV_END']; a0,a,b,b0,z1,z2=B['r_in'],B['r_out'],Sh['r_in'],Sh['r_out'],En['z1'],En['z2']; PD=3.0e5; PT=1.43*PD; E,NU_=193e9,.3; W=HS+'/work'; os.makedirs(W,exist_ok=True)
HUB=[0.,0.,0.,0.]     # bore tube end ring: extra thickness, length before a 1:4 taper; shell end ring (inwards): extra thickness, length
def build(R,h):
    ah=a+HUB[0]; bh=b-HUB[2]
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); o=gmsh.model.occ; pt=lambda x,y:o.addPoint(x,y,0)
    P=[pt(a0,0),pt(a0,z2),pt(b0,z2),pt(b0,0),pt(b,0)]; L=[o.addLine(P[i],P[i+1]) for i in range(4)]; inn=[]
    if R: s_=[pt(b,z1-HUB[3]-4*HUB[2]),pt(bh,z1-HUB[3])] if HUB[2] else []; p=[pt(bh,z1-R),pt(bh-R,z1),pt(ah+R,z1),pt(ah,z1-R)]+([pt(ah,z1-HUB[1]),pt(a,z1-HUB[1]-4*HUB[0])] if HUB[0] else [])+[pt(a,0)]; c1,c2=pt(bh-R,z1-R),pt(ah+R,z1-R); g=[P[4]]+s_+[p[0]]; pre=[o.addLine(g[i],g[i+1]) for i in range(len(g)-1)]; inn=pre+[o.addCircleArc(p[0],c1,p[1]),o.addLine(p[1],p[2]),o.addCircleArc(p[2],c2,p[3])]+[o.addLine(p[i],p[i+1]) for i in range(3,len(p)-1)]
    else: p=[pt(b,z1),pt(a,z1),pt(a,0)]; inn=[o.addLine(P[4],p[0]),o.addLine(p[0],p[1]),o.addLine(p[1],p[2])]
    end=o.addLine(p[-1],P[0]); s=o.addPlaneSurface([o.addCurveLoop(L+inn+[end])]); o.synchronize(); gmsh.model.addPhysicalGroup(2,[s],1); gmsh.model.addPhysicalGroup(1,inn,2)
    f=gmsh.model.mesh.field; f.add('Distance',1); f.setNumbers(1,'CurvesList',[inn[len(inn)-(3+(2 if HUB[0] else 0))-1],inn[len(inn)-1-(1+(2 if HUB[0] else 0))]] if R else inn[1:2]); f.setNumber(1,'Sampling',400); f.add('Threshold',2)
    for k,v in dict(InField=1,SizeMin=h,SizeMax=.005,DistMin=.004,DistMax=.03).items(): f.setNumber(2,k,v)
    f.setAsBackgroundMesh(2); gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary',0); gmsh.model.mesh.generate(2); d=gio.model_to_mesh(gmsh.model,MPI.COMM_SELF,0,gdim=2)
    gmsh.model.mesh.setOrder(2); t,x,_=gmsh.model.mesh.getNodes(); X={int(i):x[3*k:3*k+2].copy() for k,i in enumerate(t)}; et,_,en=gmsh.model.mesh.getElements(2); EL=np.array(en[0]).reshape(-1,6).astype(int); _,_,ln=gmsh.model.mesh.getElements(1); ed=set()
    for q in inn: ed|={frozenset(map(int,l[:2])) for l in gmsh.model.mesh.getElements(1,q)[2][0].reshape(-1,3)}
    gmsh.finalize(); return d,X,EL,ed
vm=lambda r,t,z,s:np.sqrt(.5*((r-t)**2+(t-z)**2+(z-r)**2)+3*s*s)
def summ(xy,v,R):
    k=v.argmax(); d=min(np.hypot(*(xy[k]-(a,z1))),np.hypot(*(xy[k]-(b,z1)))); f=np.minimum(np.hypot(xy[:,0]-a,xy[:,1]-z1),np.hypot(xy[:,0]-b,xy[:,1]-z1))>.03
    return dict(peak_vonMises_MPa=v[k]/1e6,at=xy[k].round(4).tolist(),peak_away_from_corners_MPa=v[f].max()/1e6,at_away=xy[f][v[f].argmax()].round(4).tolist())
def fenics(d,p,R):
    ms,ft=d.mesh,d.facet_tags; V=fem.functionspace(ms,('Lagrange',2,(2,))); u,v=ufl.TrialFunction(V),ufl.TestFunction(V); r=ufl.SpatialCoordinate(ms)[0]; n=ufl.FacetNormal(ms); mu=E/2/(1+NU_); la=E*NU_/(1+NU_)/(1-2*NU_)
    e=lambda w:[w[0].dx(0),w[0]/r,w[1].dx(1),w[0].dx(1)+w[1].dx(0)]; s=lambda e_:[la*(e_[0]+e_[1]+e_[2])+2*mu*e_[i] for i in range(3)]+[mu*e_[3]]
    ds=ufl.Measure('ds',ms,subdomain_data=ft); A=sum(x*y for x,y in zip(s(e(u)),e(v)))*r*ufl.dx; Lf=-p*ufl.inner(n,v)*r*ds(2)
    bd=fem.locate_dofs_geometrical((V.sub(1),V.sub(1).collapse()[0]),lambda y:np.isclose(y[1],0)); bc=fem.dirichletbc(fem.Function(V.sub(1).collapse()[0]),bd,V.sub(1))
    U=LinearProblem(A,Lf,bcs=[bc],petsc_options_prefix='p_',petsc_options=dict(ksp_type='preonly',pc_type='lu',pc_factor_mat_solver_type='mumps')).solve(); D=fem.functionspace(ms,('DG',1)); S=[]
    for q in s(e(U)): f=fem.Function(D); f.interpolate(fem.Expression(q,D.element.interpolation_points)); S.append(f.x.array.copy())
    return summ(D.tabulate_dof_coordinates()[:,:2],vm(*S),R)
def ccx(X,EL,ed,p,R):
    ids=sorted(set(EL.ravel())); nn={i:k+1 for k,i in enumerate(ids)}; L=['*NODE,NSET=N']+[f'{nn[i]},{X[i][0]:.9f},{X[i][1]:.9f},0' for i in ids]+['*ELEMENT,TYPE=CAX6,ELSET=E']; D=[]
    for k,q in enumerate(EL):
        q=list(q); x=[X[i] for i in q[:3]]
        if (x[1][0]-x[0][0])*(x[2][1]-x[0][1])-(x[2][0]-x[0][0])*(x[1][1]-x[0][1])<0: q=[q[0],q[2],q[1],q[5],q[4],q[3]]
        L.append(f'{k+1},'+','.join(str(nn[i]) for i in q)); D+=[f'{k+1},P{j+1},{p}' for j in range(3) if frozenset((q[j],q[(j+1)%3])) in ed]
    L+=['*NSET,NSET=BOT']+[f'{nn[i]},' for i in ids if X[i][1]<1e-9]+['*BOUNDARY','BOT,2,2','*MATERIAL,NAME=M','*ELASTIC',f'{E},{NU_}','*SOLID SECTION,ELSET=E,MATERIAL=M','*STEP','*STATIC','*DLOAD']+D+['*NODE FILE','U','*EL FILE','S','*END STEP']
    f=W+'/proof'; open(f+'.inp','w').write('\n'.join(L)); subprocess.run(['ccx','-i',f],capture_output=True); t=open(f+'.frd').read(); s=t[t.index(' -4  STRESS'):]; s=s[:s.index(' -3')]; c=t[t.index('    2C'):]; c=c[:c.index(' -3')]
    rd=lambda q,n:np.array([[float(l[13+12*i:25+12*i]) for i in range(n)] for l in q.splitlines() if l.startswith(' -1')]); xyz=rd(c,3); S=rd(s,6); m=abs(xyz[:,2])<1e-9 if False else np.ones(len(xyz),bool)
    r=np.hypot(xyz[:,0],xyz[:,2]); k=abs(np.arctan2(xyz[:,2],xyz[:,0]))<1e-6; k=k if k.any() else m
    v=np.sqrt(.5*((S[:,0]-S[:,1])**2+(S[:,1]-S[:,2])**2+(S[:,2]-S[:,0])**2)+3*(S[:,3:]**2).sum(1)); return summ(np.c_[r,xyz[:,1]],v,R)
LP={q['id']:q for q in SJ['discrete']}['LIP']; RING=[LP[k+'_m'] for k in ('bore','bore_len','shell','shell_len')]; FIL=LP['fillet_m']       # end rings: lips on the end plates, sized in analysis/cryo/stack.py
if __name__=='__main__':
    o=dict(units='MPa, mm, Pa',cls='computed, elastic, axisymmetric; no neck or cold head openings, no welds; warm 316L, yield 170 MPa from memory',design_pressure_difference_Pa=PD,test_pressure_difference_Pa=PT,yield_MPa=170,cases={})
    for nm,R,hub in (('as_was_rounded_only',.010,[0.]*4),('end_rings',FIL,RING)):
        HUB[:]=hub; o['cases'][nm]=[]
        for h in ((.002,.001) if QUICK else (.002,.001,.0005)):
            d,X,EL,ed=build(R,h); q=dict(h_mm=h*1e3,cells=len(EL),fenicsx=fenics(d,PT,R),calculix=ccx(X,EL,ed,PT,R)); o['cases'][nm].append(q); print(nm,h*1e3,len(EL),{k:(round(float(q[k]['peak_vonMises_MPa']),1),q[k]['at']) for k in ('fenicsx','calculix')},flush=True)
    f=o['cases']['end_rings'][-1]; w=max(f[k]['peak_vonMises_MPa'] for k in ('fenicsx','calculix')); g,L,hs,Ls=RING; ro=lambda r,t,l:7960*2*np.pi*r*(t*l+t*4*t/2)
    o['result']=dict(peak_at_test_MPa=w,factor_on_warm_yield=170/w,passes=bool(w<170),was_MPa=max(o['cases']['as_was_rounded_only'][-1][k]['peak_vonMises_MPa'] for k in ('fenicsx','calculix')))
    o['change']=dict(corner_radius_mm=FIL*1e3,bore_tube_lip=dict(outer_radius_mm=1e3*(a+g),full_from_z_mm=1e3*(z1-L),taper_starts_z_mm=1e3*(z1-L-4*g)),shell_lip=dict(inner_radius_mm=1e3*(b-hs),full_from_z_mm=1e3*(z1-Ls),taper_starts_z_mm=1e3*(z1-Ls-4*hs)),former_M3_tube_and_keeper=f'bore opened to radius {1e3*(a+g+.002):.0f} mm from z {1e3*(z1-L-4*g-.002):.0f} mm outwards, both ends',added_mass_kg_each_end=float(ro(a+g/2,g,L)+ro(b-hs/2,hs,Ls)),outside_dimensions='unchanged')
    json.dump(json.loads(json.dumps(o,default=float)),open(HS+'/proof.json','w'),indent=1); print(json.dumps(o['result'],default=float),o['change'])
