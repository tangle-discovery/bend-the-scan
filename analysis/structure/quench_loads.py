"""Cold mass under the coil currents of a quench with every heater dead (F10): currents taken from res_fail.json at the instants when the forces peak.
quench_loads.py ccx [case ...]   (CalculiX)  |  quench_loads.py fem  (FEniCSx python)  |  quench_loads.py report   -> quench_loads.json"""
import sys,json; from model import *; import model
READ='M2_fail'       # the quench with the largest reversed forces (force_signs.json)
sys.path.insert(0,HS+'/../cryo'); mode=sys.argv[1]; P=HS+'/quench_loads.json'
def cases():
    d=json.load(open(HS+'/../quench/res_fail.json')); N=['M1+','M1-','M2+','M2-','M3+','M3-','S1+','S1-','S0']; t=np.array([h['t'] for h in d['hist']]); I=np.array([h['I'] for h in d['hist']])
    z=np.load(HS+'/../quench/influence_a.npz'); F=I*(I@z['K'].T)/1e3; i2=np.abs(F[:,2]).argmax(); it=np.abs(F[:,0]+F[:,2]+F[:,4]).argmax(); o={}
    for nm,j,hot in (('full_field',0,0),('tube_peak',it,0),('M2_peak',i2,0),('M2_peak_M3_warm',i2,1)): o[nm]=dict(t_s=float(t[j]),ratio={n:float(I[j,k]/I_OP) for k,n in enumerate(N)},F_kN={n:float(F[j,k]) for k,n in enumerate(N) if n[-1]!='-'},T_M3_K=float(d['hist'][j]['Tavg'][4]) if hot else 4.2,hot=hot)
    # forces the other way round: S1 and M2 at their most reversed in the M2 start, and two bounds with whole sections full or empty
    d=json.load(open(HS+f'/../quench/res_{READ}.json')); t=np.array([h['t'] for h in d['hist']]); I=np.array([h['I'] for h in d['hist']]); F=I*(I@z['K'].T)/1e3; Kq=z['K']*I_OP**2/1e3
    for nm,j in (('S1_reversed',F[:,6].argmin()),('M2_reversed',F[:,2].argmax())): o[nm]=dict(quench=READ,t_s=float(t[j]),ratio={n:float(I[j,k]/I_OP) for k,n in enumerate(N)},F_kN={n:float(F[j,k]) for k,n in enumerate(N) if n[-1]!='-'},T_M3_K=4.2,hot=0)
    for nm,on in (('bound_S1_pair_only',('S1',)),('bound_M3_and_S1_full',('S1','M3'))): x=np.array([float(n[:2] in on) for n in N]); f=x*(Kq@x); o[nm]=dict(quench='bound, not reached',t_s=None,ratio=dict(zip(N,x.tolist())),F_kN={n:float(f[k]) for k,n in enumerate(N) if n[-1]!='-'},T_M3_K=4.2,hot=0)
    for c in o.values(): c['reversed']=[n for n,s in (('M1',-1),('M2',-1),('M3',-1),('S1',1)) if c['F_kN'][n+'+']*s<-.5]
    return o
def joint(o):
    """web to S1 bobbin: force per side and the linear stress across the seat, from the first row of the bobbin"""
    C,S,MT,X,EL=o['C'],o['S'],o['MT'],o['X'],o['EL']; a=ST['S1_INFL']; k=(MT=='steel')&(C[:,0]>a['r_in'])&(C[:,0]<a['r_out'])&(C[:,1]>a['z1'])&(C[:,1]<a['z2']); k&=C[:,1]<C[k,1].min()+1e-6
    w=X[EL[k,1]-1,0]-X[EL[k,0]-1,0]; r=C[k,0]; s=S[k,1]; g=np.polyfit(r,s,1,w=w**.5); return dict(force_kN=float((s*w*2*np.pi*r).sum()/1e3),stress_inner_edge_MPa=float(np.polyval(g,a['r_in'])/1e6),stress_outer_edge_MPa=float(np.polyval(g,a['r_out'])/1e6))
def setup(m,c):
    model.REV.clear(); model.REV.update(c['reversed'])
    CL=[(n,(*q[:4],q[4]*c['ratio'][n])) for n,q in coil_list()]; m.CL[:]=CL; m.CD.clear(); m.CD.update(CL)
    if hasattr(m,'FC'): m.FC.clear()
    model.HOT.clear()
    if c['hot']: from props import dl_cu; model.HOT['M3']=float(1-dl_cu(c['T_M3_K'])/dl_cu(4.2))
if __name__=='__main__':
    Cs=cases()
    if mode in('ccx','fem'):
        import importlib; m=importlib.import_module('ccx_coldmass' if mode=='ccx' else 'fem_coldmass'); out={}
        try: out=json.load(open(HS+f'/quench_loads_{mode}.json')) if sys.argv[2:] else {}
        except OSError: pass
        for n,c in Cs.items():
            if sys.argv[2:] and n not in sys.argv[2:]: continue
            setup(m,c)
            for h in ((.006,.003) if mode=='ccx' else (.008,.004)): r_=m.solve('ql',True,h,em=True,cool=True,pre=True,banded=True) if mode=='ccx' else m.solve(rects(True,True),h,1.,1.,True); q=m.summary(r_) if mode=='ccx' else r_; q.update(web_to_S1_bobbin=joint(r_)) if mode=='ccx' else None; out[f'{n}_h{int(h*1e3)}']=q; print(n,h,flush=True)
        json.dump(out,open(HS+f'/quench_loads_{mode}.json','w'),indent=1)
    else:
        A=json.load(open(HS+'/quench_loads_ccx.json')); F=json.load(open(HS+'/quench_loads_fem.json')); em=Em/Et; o=dict(cls='computed; two codes; currents from quench.py',units='MPa, kN, s',wire_yield_MPa_assumed=100,steel_yield_4K_MPa=431,cases={})
        for n,c in Cs.items():
            a,b,c6=A[n+'_h3'],F[n+'_h4'],A[n+'_h6']; w={k:v for k,v in a.items() if k.endswith('vonMises_MPa') and v}
            o['cases'][n]=dict(quench=c.get('quench','fail'),t_s=c['t_s'],T_M3_K=c['T_M3_K'],reversed=c['reversed'],tie_bar_MPa=dict(calculix=a['tie_bar_axial_MPa'],fenicsx=b['tie_bar_axial_MPa']),web_to_S1_bobbin=a.get('web_to_S1_bobbin'),F_kN=c['F_kN'],Fz_sum_kN=dict(calculix=a['Fz_applied_kN'],fenicsx=b['Fz_kN'],inductance_matrix=sum(v for k,v in c['F_kN'].items() if k!='S0')),centre_tube_midgap_MPa=dict(calculix=a['centre_tube_midgap']['membrane_MPa'],fenicsx=b['centre_tube_midgap_axial_MPa']),steel_vonMises_MPa=w,steel_worst_coarser_mesh_MPa=max(v for k,v in c6.items() if k.endswith('vonMises_MPa') and v),steel_factor=431/max(w.values()),
              wire={k:dict(peak_hoop_on_metal_MPa=a[k]['hoop_max']*em,factor=100/(a[k]['hoop_max']*em),fenicsx_peak_MPa=b[k]['hoop_max']*em,coarser_mesh_MPa=c6[k]['hoop_max']*em,contact_mean_MPa=a['interface_MPa'][k]['mean'] if k in a['interface_MPa'] else None,radial_max_MPa=a[k]['radial_max'],shear_MPa=a[k]['shear_rz_max']) for k in ('M1','M2','M3','S1')})
        json.dump(json.loads(json.dumps(o,default=float)),open(P,'w'),indent=1)
        for n,c in o['cases'].items(): print(n,c['t_s'] and round(c['t_s'],2),round(c['T_M3_K']),{k:round(v) for k,v in c['F_kN'].items()},c['Fz_sum_kN'],c['centre_tube_midgap_MPa'],'\n   tie',c['tie_bar_MPa'],'seat',c['web_to_S1_bobbin'],'\n   steel',{k[:-13]:round(v) for k,v in c['steel_vonMises_MPa'].items()},round(c['steel_worst_coarser_mesh_MPa']),round(c['steel_factor'],2),'\n   wire',{k:[round(x,2) for x in v.values()] for k,v in c['wire'].items()})
