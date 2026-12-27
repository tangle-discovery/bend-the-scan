"""Vacuum vessel and helium vessel: code-style hand check, axisymmetric CalculiX stress, shell buckling in CalculiX (S8R, *BUCKLE). -> vessels.json"""
from ccx_coldmass import *
PV=1.013e5; PQ=3.0e5; S316=115e6; Y316=170e6; E_RT=193e9            # quench design pressure (absolute, vacuum outside); allowable for 316L plate (ASME II-D value, from memory)
def sat(ids): return [(ST[i]['r_in'],ST[i]['r_out'],max(0.,ST[i]['z1']),ST[i]['z2'],'steel') for i in ids]
def faces(sel):
    def f(X,EL,MT):
        out=[]
        for n,e in enumerate(EL):
            r0,z0=X[e[0]-1]; r1,z1=X[e[2]-1]
            for test,face,p in sel:
                if test(r0,r1,z0,z1): out.append(f'{n+1},P{face},{p:.5e}')
        return out
    return f
eq=lambda a,b:abs(a-b)<2e-6
g_=lambda i,k:ST[i][k]; RVO,RVI,HH,ZVI,RB=g_('VV_SHELL','r_out'),g_('VV_SHELL','r_in'),g_('VV_SHELL','z2'),g_('VV_END','z1'),g_('VV_BORE','r_in'); tvb,tvs,tve=(g_('VV_BORE','thickness_radial'),g_('VV_SHELL','thickness_radial'),g_('VV_END','thickness_axial'))
RHB,RHI,RHb0,RHo,ZHI,ZH=g_('HV_BORE','r_out'),g_('HV_SHELL','r_in'),g_('HV_BORE','r_in'),g_('HV_SHELL','r_out'),g_('HV_END','z1'),g_('HV_END','z2'); thb,ths,the=RHB-RHb0,RHo-RHI,ZH-ZHI
vv=faces([(lambda a,b,c,d:eq(b,RVO),2,PV),(lambda a,b,c,d:eq(d,HH),3,PV),(lambda a,b,c,d:eq(a,RB),4,PV)])
hv=lambda p:faces([(lambda a,b,c,d:eq(b,RHB) and d<ZHI+1e-6,2,p),(lambda a,b,c,d:eq(a,RHI) and d<ZHI+1e-6,4,p),(lambda a,b,c,d:eq(c,ZHI) and a>RHB-1e-6 and b<RHI+1e-6,1,p)])
def stress(tag,ids,pr,rc):
    o=[]; rm_=(RHB+RHI)/2
    for h in ((.005,.0025) if QUICK else (.005,.0025,.00125)):
        q=solve(tag,False,h,em=False,press=pr,rcts=sat(ids)); S,C=q['S'],q['C']; v=np.sqrt(.5*((S[:,0]-S[:,1])**2+(S[:,1]-S[:,2])**2+(S[:,2]-S[:,0])**2)+3*S[:,3]**2)
        far=np.ones(len(C),bool)
        for a,b in rc: far&=np.hypot(C[:,0]-a,C[:,1]-b)>.012
        # end plate bending at mid span: linear fit through thickness
        E_=ST[ids[-1]]; m=(C[:,1]>E_['z1'])&(abs(C[:,0]-(E_['r_in']+E_['r_out'])/2)<.02); fit=np.polyfit(C[m,1]-(E_['z1']+E_['z2'])/2,S[m,0],1); t=E_['z2']-E_['z1']
        sh=(C[:,1]<.1); o.append(dict(h_mm=h*1e3,elements=len(C),vonMises_max_MPa=v[far].max()/1e6,at=C[far][v[far].argmax()].round(4).tolist(),plate_mid_bending_MPa=abs(fit[0])*t/2/1e6,plate_deflection_mm=np.abs(q['U'][:,1]).max()*1e3,shell_hoop_midplane_MPa=[S[sh&(C[:,0]>rm_),2].mean()/1e6,S[sh&(C[:,0]<rm_),2].mean()/1e6]))
    return o
def buckle(tag,r,t,L,nth,nz,E=E_RT,p=1e5):
    X=[];id_={}
    def nd(i,j):
        i%=2*nth
        if (i,j) not in id_: id_[(i,j)]=len(X)+1; a=np.pi*i/nth; X.append((r*np.cos(a),r*np.sin(a),L*j/2/nz))
        return id_[(i,j)]
    EL=[[nd(*q) for q in ((2*i,2*j),(2*i+2,2*j),(2*i+2,2*j+2),(2*i,2*j+2),(2*i+1,2*j),(2*i+2,2*j+1),(2*i+1,2*j+2),(2*i,2*j+1))] for i in range(nth) for j in range(nz)]
    X=np.array(X); en=np.where((X[:,2]<1e-9)|(X[:,2]>L-1e-9))[0]+1; mid=np.where(abs(X[:,2]-L/2)<L/4/nz+1e-9)[0][0]+1
    D=['*NODE,NSET=N']+[f'{i+1},{a:.8f},{b:.8f},{c:.8f}' for i,(a,b,c) in enumerate(X)]+['*ELEMENT,TYPE=S8R,ELSET=E']+[f'{i+1},'+','.join(map(str,e)) for i,e in enumerate(EL)]+['*NSET,NSET=END']+[f'{i},' for i in en]+['*BOUNDARY','END,1,2',f'{en[0]},3,3','*MATERIAL,NAME=M','*ELASTIC',f'{E},.3','*SHELL SECTION,ELSET=E,MATERIAL=M',f'{t}','*STEP','*BUCKLE','3','*DLOAD',f'E,P,{-p}','*END STEP']
    f=f'{W}/{tag}'; open(f+'.inp','w').write('\n'.join(D)); subprocess.run(['ccx','-i',f],capture_output=True); tx=open(f+'.dat').read(); m=re.findall(r'^\s+\d+\s+([-\d.E+]+)\s*$',tx,re.M); return abs(float(m[0]))*p
def windenburg(D,t,L,E=E_RT,nu=.3): return 2.42*E/(1-nu**2)**.75*(t/D)**2.5/(L/D-.45*np.sqrt(t/D))
if __name__=='__main__':
    o=dict(units='MPa, mm',design_pressures_Pa=dict(vacuum_vessel_external=PV,helium_vessel_internal_abs=PQ))
    b=RVI-RB-tvb; t=tve; o['vacuum_hand']=dict(shell_buckling_bar=windenburg(2*RVO-tvs,tvs,2*ZVI)/1e5,shell_hoop_MPa=PV*RVO/tvs/1e6,plate_edge_MPa=PV*b*b/2/t**2/1e6,plate_mid_MPa=PV*b*b/4/t**2/1e6,bore_hoop_MPa=PV*RB/tvb/1e6,axial_push_per_end_kN=PV*np.pi*(RVO**2-RB**2)/1e3)
    b=RHI-RHB; t=the; o['helium_hand']=dict(bore_buckling_bar=windenburg(RHB+RHb0,thb,2*ZHI)/1e5,shell_hoop_MPa=PQ*RHI/ths/1e6,bore_hoop_MPa=PQ*RHB/thb/1e6,plate_edge_MPa=PQ*b*b/2/t**2/1e6,plate_mid_MPa=PQ*b*b/4/t**2/1e6)
    o['vacuum_ccx']=stress('vv',['VV_BORE','VV_SHELL','VV_END'],vv,[(RB+tvb,ZVI),(RVI,ZVI)]); o['helium_ccx_3bar']=stress('hv',['HV_BORE','HV_SHELL','HV_END'],hv(PQ),[(RHB,ZHI),(RHI,ZHI)])
    N1,N2=(((36,8),),((24,10),)) if QUICK else (((36,8),(60,14),(84,18)),((24,10),(40,16),(60,24)))
    o['buckling_ccx_bar']={'vacuum_shell':[dict(nth=a,nz=c,p=buckle('b1',RVO-tvs/2,tvs,2*ZVI,a,c)/1e5) for a,c in N1],'helium_bore':[dict(nth=a,nz=c,p=buckle('b2',RHB-thb/2,thb,2*ZHI,a,c)/1e5) for a,c in N2]}
    v=o['vacuum_ccx'][-1]; h=o['helium_ccx_3bar'][-1]; bv=o['buckling_ccx_bar']['vacuum_shell'][-1]['p']; bh=o['buckling_ccx_bar']['helium_bore'][-1]['p']
    o['safety']=dict(vacuum_shell_buckling_factor=min(bv,o['vacuum_hand']['shell_buckling_bar'])/1.013,helium_bore_buckling_factor_at_3bar=min(bh,o['helium_hand']['bore_buckling_bar'])/3.,vacuum_yield_factor=170/v['vonMises_max_MPa'],helium_yield_factor_300K_strength=170/h['vonMises_max_MPa'],
      helium_yield_factor_note='leaves out 12 mm round the inside corners, which hid the worst bending in the bore tube; use proof.json for the test case, with rounded corners and end rings',note='yield 170 MPa is annealed 316L/304L plate minimum at room temperature; at 4 K it is about twice that or more. A buckling factor of 3 is the usual minimum for real, out-of-round shells')
    json.dump(json.loads(json.dumps(o,default=float)),open(HS+'/vessels.json','w'),indent=1); print(json.dumps(json.loads(json.dumps(o,default=float),parse_float=lambda x:round(float(x),2))))
