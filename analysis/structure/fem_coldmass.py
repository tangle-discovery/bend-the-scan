"""FEniCSx: the same cold mass, own unstructured triangle mesh (gmsh), P2, Lorentz force evaluated straight from the ring formula at quadrature points.
python fem_coldmass.py -> fem_coldmass.json"""
import gmsh,json,time; from mpi4py import MPI; from petsc4py import PETSc; import dolfinx,ufl,basix.ufl; from dolfinx import fem,mesh; from dolfinx.fem.petsc import LinearProblem
from dolfinx.io import gmsh as gio
from model import *; from em import field_split
FC_=ST['F_CENTRE']; CL=coil_list(); CD=dict(CL)
def build(R,h):
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); o=gmsh.model.occ; t=[(2,o.addRectangle(a,c,0,b-a,d-c)) for a,b,c,d,m in R]; o.fragment(t[:1],t[1:]); o.synchronize(); tag={}; dead=[]
    names=list(dict.fromkeys(m for *_,m in R if m))
    for _,s in gmsh.model.getEntities(2):
        x,y,_z=o.getCenterOfMass(2,s); m=None
        for a,b,c,d,n in R:
            if a<x<b and c<y<d: m=n
        if m: tag.setdefault(m,[]).append(s)
        else: dead.append((2,s))
    o.remove(dead,recursive=True); o.synchronize()
    for m,s in tag.items(): gmsh.model.addPhysicalGroup(2,s,names.index(m)+1)
    gmsh.option.setNumber('Mesh.MeshSizeMax',h); gmsh.option.setNumber('Mesh.MeshSizeMin',h/8); gmsh.option.setNumber('Mesh.Algorithm',6); gmsh.model.mesh.generate(2)
    d=gio.model_to_mesh(gmsh.model,MPI.COMM_SELF,0,gdim=2); gmsh.finalize(); return d.mesh,d.cell_tags,names
def solve(R,h,cool,pre,em=True):
    ms,ct,names=build(R,h); M=mats(cool,pre); x=ufl.SpatialCoordinate(ms); r=x[0]; D0=fem.functionspace(ms,('DG',0)); C={(i,j):fem.Function(D0) for i in range(4) for j in range(i,4)}; al=[fem.Function(D0) for _ in range(3)]
    for i,m in enumerate(names):
        c=ct.find(i+1); p=M[(m.replace(':','_') if m.replace(':','_') in M else 'wind') if m.startswith('wind') else m]; (Er,Et,Ez),(a,b,d)=p['E'],p['nu']
        S=np.array([[1/Er,-a/Er,-b/Er],[-a/Er,1/Et,-d/Et],[-b/Er,-d/Et,1/Ez]]); K=np.zeros((4,4)); K[:3,:3]=np.linalg.inv(S); K[3,3]=p['G']
        for k_,f in C.items(): f.x.array[c]=K[k_]
        for q in range(3): al[q].x.array[c]=p['a'][q]
    V=fem.functionspace(ms,('Lagrange',2,(2,))); u,v=ufl.TrialFunction(V),ufl.TestFunction(V)
    e=lambda w:[w[0].dx(0),w[0]/r,w[1].dx(1),w[0].dx(1)+w[1].dx(0)]; g=lambda i,j:C[(min(i,j),max(i,j))]; sg=lambda E:[sum(g(i,j)*E[j] for j in range(4)) for i in range(4)]
    dx=ufl.Measure('dx',ms,metadata={'quadrature_degree':4}); W=2*np.pi*r; a_=sum(s*t for s,t in zip(sg(e(u)),e(v)))*W*dx
    Qe=basix.ufl.quadrature_element('triangle',value_shape=(2,),scheme='default',degree=4); Q=fem.functionspace(ms,Qe); f=fem.Function(Q); pts=Q.tabulate_dof_coordinates()[:,:2]; nq=len(pts)//ct.values.size
    if em:
        for i,m in enumerate(names):
            if not m.startswith('wind:'): continue
            n=m[5:]+'+'; c=CD[n]; J=c[4]/((c[1]-c[0])*(c[3]-c[2])); cells=ct.find(i+1); d=np.array([Q.dofmap.cell_dofs(k) for k in cells]).ravel(); P=pts[d]; br=0;bz=0
            
            for k,cc in CL:
                if k!=n: p,q=field_split([cc],P[:,0],P[:,1],1,6,8)
                else: v3=np.array([field_split([cc],P[:,0],P[:,1],a,b,b2) for a,b,b2 in ((7,5,6),(8,4,5),(9,6,4))]); p,q=np.median(v3,0)   # median of three source grids: a point that lands on a source node is thrown out
                br=br+p; bz=bz+q
            f.x.array[2*d]=J*bz; f.x.array[2*d+1]=-J*br
    th=[al[0],al[1],al[2],0.*r]; L=(f[0]*v[0]+f[1]*v[1])*W*dx+sum(s*t for s,t in zip(sg(th),e(v)))*W*dx
    bd=fem.locate_dofs_geometrical((V.sub(1),V.sub(1).collapse()[0]),lambda y:np.isclose(y[1],0)); bc=fem.dirichletbc(fem.Function(V.sub(1).collapse()[0]),bd,V.sub(1))
    U=LinearProblem(a_,L,bcs=[bc],petsc_options_prefix='s_',petsc_options=dict(ksp_type='preonly',pc_type='lu',pc_factor_mat_solver_type='mumps')).solve()
    E=[p-q for p,q in zip(e(U),th)]; sig=sg(E); S=[]
    for s in sig: q=fem.Function(D0); q.interpolate(fem.Expression(s,D0.element.interpolation_points)); S.append(q.x.array.copy())
    S=np.array(S).T/1e6; cc=mesh.compute_midpoints(ms,2,np.arange(ct.values.size,dtype=np.int32))[:,:2]; ar=fem.assemble_vector(fem.form(ufl.TestFunction(D0)*dx)).array
    o={'cells':int(ct.values.size),'Fz_kN':float(fem.assemble_scalar(fem.form(f[1]*W*dx)))/1e3}; TA=dict((int(k),v) for k,v in zip(ct.indices,ct.values)); tg=np.array([TA[i] for i in range(len(cc))]); xd=V.tabulate_dof_coordinates()[:,:2]; ua=U.x.array.reshape(-1,2)*1e3
    for i,m in enumerate(names):
        if not m.startswith('wind:'): continue
        r1,r2,z1,z2,_=CD[m[5:]+'+']; k=tg==i+1; inn=k&(cc[:,0]>r1+.004)&(cc[:,0]<r2-.004)&(cc[:,1]>z1+.004)&(cc[:,1]<z2-.004); inn=inn if inn.any() else k; nn=(xd[:,0]>=r1-1e-7)&(xd[:,0]<=r2+1e-7)&(xd[:,1]>=z1-1e-7)&(xd[:,1]<=z2+1e-7)
        o[m[5:]]=dict(hoop_max=S[inn,1].max(),hoop_min=S[inn,1].min(),hoop_mean=np.average(S[k,1],weights=ar[k]),radial_min=S[inn,0].min(),radial_max=S[inn,0].max(),axial_min=S[inn,2].min(),axial_max=S[inn,2].max(),shear_rz_max=np.abs(S[inn,3]).max(),ur_mean_mm=ua[nn,0].mean(),uz_mean_mm=ua[nn,1].mean())
        b=(tg==names.index('steel')+1)&(cc[:,0]<r1)&(cc[:,0]>r1-.003)&(cc[:,1]>z1+.1*(z2-z1))&(cc[:,1]<z2-.1*(z2-z1))
        if b.any(): o[m[5:]]['interface_radial_mean']=np.average(S[b,0],weights=ar[b])
    k=(tg==names.index('steel')+1)&(cc[:,0]>FC_['r_in'])&(cc[:,0]<FC_['r_out'])&(cc[:,1]>.10*FC_['z2'])&(cc[:,1]<.21*FC_['z2']); o['centre_tube_midgap_axial_MPa']=np.average(S[k,2],weights=ar[k]); k=tg==names.index('tie')+1; o['tie_bar_axial_MPa']=np.average(S[k,2],weights=ar[k])/f_tie
    return json.loads(json.dumps(o,default=float))
if __name__=='__main__':
    out={}
    for nm,R,c,p,em in (('free_EM',rects(False),0.,0.,True),('banded_cold',rects(True,True),1.,1.,False),('banded_energised',rects(True,True),1.,1.,True)):
        for h in ((.016,.008,.004)[:2 if QUICK else 3] if em else (.008,)):
            t=time.time(); out[f'{nm}_h{int(h*1e3)}']=q=solve(R,h,c,p,em); print(nm,h,q['cells'],round(q['Fz_kN'],1),{n:{a:round(b,3) for a,b in q[n].items() if a in('hoop_max','hoop_mean','radial_min','ur_mean_mm','uz_mean_mm','interface_radial_mean')} for n in ('M3','S1')},round(q['centre_tube_midgap_axial_MPa'],2),round(q['tie_bar_axial_MPa'],2),round(time.time()-t,1),flush=True)
    json.dump(out,open(HS+'/fem_coldmass.json','w'),indent=1)
