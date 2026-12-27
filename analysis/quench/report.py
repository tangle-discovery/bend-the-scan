"""Collects all quench results: hand MIITs, code A cases, code B, vent, 5 gauss line, shunt sizing -> quench.json; adds He_L and a helium trace to res_design/res_fail/res_half."""
from common import *; import json,glob; from scipy.optimize import brentq
g=lambda n:json.load(open(HQ+f'/{n}.json')); have=lambda n:os.path.exists(HQ+f'/{n}.json')
x=np.linspace(4.2,400,4000)
def miits(T,B): m=x<=T; return A_CU*A_P*np.trapezoid(cv_wire(np.minimum(x[m],300))/rho_cu(x[m],B),x[m])/1e6
def T_of(M,B): return brentq(lambda T:miits(T,B)-M,5,399) if miits(399,B)>M else None
hand={'MIITs_to_300K_MA2s_at_2T':miits(300,2.),'MIITs_to_150K_at_2T':miits(150,2.),'time_at_full_current_to_300K_s':miits(300,2.)*1e6/I_OP**2,'mean_temp_if_energy_spread_K':None,'mean_temp_if_only_one_M3_K':None}
H=np.concatenate([[0],np.cumsum(cv_wire(x)[:-1]*np.diff(x))]); vol={n:np.pi*(c[1]**2-c[0]**2)*(c[3]-c[2]) for n,c in COIL}; Lt=load({n:(12,16) for n in NAMES},'a')[1][:9,:9].sum(); E0=.5*Lt*I_OP**2
hand['mean_temp_if_energy_spread_K']=float(np.interp(E0/sum(vol.values()),H,x)); hand['mean_temp_if_only_one_M3_K']=float(np.interp(E0/vol['M3+'],H,x)); hand['decay_time_constant_allowed_for_300K_s']=2*hand['time_at_full_current_to_300K_s']; hand['energy_MJ']=E0/1e6
# 5 gauss line per sample
src=[c for _,c in COIL]+[(r-t/2,r+t/2,a,b,1.) for _,r,a,b,t,_ in RING]; rr=np.linspace(1.2,16,500)
Fr=np.array([field([c],rr,0*rr,4,6)[1] for c in src]).T; Fz=np.array([field([c],0*rr+1e-6,rr,4,6)[1] for c in src]).T
def line5(I,F): b=np.abs(F@I); i=np.where(b>5e-4)[0]; return float(rr[i[-1]]) if len(i) else 0.
def g5(c):
    d=g('res_'+c); ns=len(d['sections']); I=np.array([np.r_[h['I'],h['Iring']] for h in d['hist']]); return [line5(i,Fr) for i in I],[line5(i,Fz) for i in I],d
cu=lambda T:hint('Cu',4.2,T); names=['M3 pair','M1, M2, S0','S1 pair']
inf_=load({n:(12,16) for n in NAMES},'a')[0]; BP={n:float(np.hypot(inf_[n][2][:,:9].sum(1),inf_[n][3][:,:9].sum(1)).max()*I_OP) for n in NAMES}
cases={}; worst=np.zeros(3)
for f in sorted(glob.glob(HQ+'/res_*.json')):
    c=os.path.basename(f)[4:-5]
    if c=='mice': continue
    d=json.load(open(f))
    if d.get('design_key')!=DKEY: print('stale, ignored:',c); continue
    d=d; q={k:d[k] for k in ('start','heaters','strips','trip_s','t_half_s','t_1pct_s','T_hot_K','T_hot_coil','MIITs','V_ground_max','V_layer_max','V_turn_max','I_max_ratio','E_coil_MJ','E_shunt_MJ','E_ring_MJ','E_shunt_sections_MJ','energy_error','pair_force_imbalance_kN','Fz_peak_kN') if k in d}
    q['T_hot_from_MIITs_hand_K']=T_of(d['MIITs'],.757*BP[d['start']]); 
    if len(d['sections'])==3 and not d['heaters'] and 'fine' not in c: worst=np.maximum(worst,d['E_shunt_sections_MJ'])
    if 'fine' not in c: a,b,_=g5(c);  q['five_gauss_radial_m']=dict(start=line5(np.r_[np.full(9,I_OP),np.zeros(len(RING))],Fr),peak=max(a)); q['five_gauss_axial_m']=dict(start=line5(np.r_[np.full(9,I_OP),np.zeros(len(RING))],Fz),peak=max(b))
    cases[c]=q
for c in ('design','fail'):
    d=g('res_'+c); z=np.load(HQ+f'/vent_{c}.npy'); t=np.r_[0,z[:,0]]; bo=np.maximum.accumulate(np.r_[0,z[0,3]-z[:,3]].clip(0))
    for h in d['hist']: h['He_L']=round(float(np.interp(h['t'],t,bo)),2)
    w=np.unique(np.r_[np.linspace(0,len(z)-1,220).astype(int)]); d['helium']=dict(note='runs longer than hist: the coils go on boiling helium after the current has gone',t=z[w,0].round(2).tolist(),He_L=(z[0,3]-z[w,3]).round(1).tolist(),P_bar_abs=(z[w,1]/1e5).round(4).tolist(),mdot_kg_s=z[w,2].round(3).tolist(),Q_kW=(z[w,4]/1e3).round(2).tolist())
    json.dump(d,open(HQ+f'/res_{c}.json','w'))
m=[1.5e6*w/cu(293.) for w in worst]; shunt=dict(sections=names,worst_energy_MJ=worst.tolist(),copper_kg_each=[float(np.ceil(v)) for v in m],temp_K=[float(brentq(lambda T:np.ceil(v)*cu(T)-w*1e6,10,299)) for v,w in zip(m,worst)],min_copper_kg_for_293K=[1e6*w/cu(293.) for w in worst],note='heaters-dead worst case over quench starts in every coil type (M1, M2, M3, S1, S0); 1 ohm resistor bonded to copper plate in helium; helium cooling ignored')
# eddy current load on the radiation shield: hoop stress J B r per ring
Bz_=np.array([field([c],np.array([r[1] for r in RING]),np.array([(r[2]+r[3])/2 for r in RING]),4,6)[1] for _,c in COIL]).T
eddy={}
for c in ('design','fail','S1_design'):
    if not have('res_'+c) or g('res_'+c).get('design_key')!=DKEY: continue
    d=g('res_'+c); I=np.array([h['I'] for h in d['hist']]); Ir=np.array([h['Iring'] for h in d['hist']]); s_=Ir/np.array([r[4]*(r[3]-r[2]) for r in RING])*(I@Bz_.T)*np.array([r[1] for r in RING])/1e6; k_=np.array([r[0] for r in RING])
    eddy[c]={n:dict(hoop_stress_max_MPa=float(s_[:,k_==n].max()),hoop_stress_min_MPa=float(s_[:,k_==n].min()),current_per_ring_max_kA=float(np.abs(Ir[:,k_==n]).max()/1e3),pressure_max_kPa=float(np.abs(s_[:,k_==n]).max()*1e3*RING[list(k_).index(n)][4]/RING[list(k_).index(n)][1])) for n in dict.fromkeys(k_)}
B={os.path.basename(f)[5:-5]:{k:v for k,v in json.load(open(f)).items() if k!='hist'} for f in glob.glob(HQ+'/resB_*.json') if json.load(open(f)).get('design_key')==DKEY}
bench=dict(what='MICE coupling coil, 13.1 MJ, no subdivision, no mandrel. Published figures are simulations by others, not measurements',source='https://www.osti.gov/servlets/purl/1171358',ours={k:g('res_mice')[k] for k in ('E0_MJ','T_hot_K','V_ground_max','V_layer_max')},published=dict(E_MJ=[12.9,13.2],T_hot_K_MIT=135,V_ground_MIT=2114,V_ground_Opera=2800,V_layer_MIT=155)) if have('res_mice') else None
out=dict(units='s, K, V, MJ, m, kN',cls='computed; propagation law published (fit to measurements in potted coils)',design='3 mirror-symmetric sections with 1 ohm + 5 V cold diode shunts; two independent heater circuits',hand=hand,cases=cases,code_B=B,benchmark=bench,shunts=shunt,shield_eddy_loads=eddy,vent=g('vent')['vent_cases'],vent_choice=g('vent')['choice'],heaters='heaters.json')
json.dump(json.loads(json.dumps(out,default=float),parse_float=lambda v:float(f'{float(v):.5g}')),open(HQ+'/quench.json','w'),indent=1)
if __name__=='__main__':
    print(json.dumps(eddy)); print(json.dumps(hand)); print(json.dumps(shunt)); print(json.dumps(bench))
    for c,q in cases.items(): print(c,{k:(round(q[k],3) if isinstance(q[k],float) else q[k]) for k in ('T_hot_K','T_hot_from_MIITs_hand_K','V_ground_max','V_layer_max','t_half_s','I_max_ratio','pair_force_imbalance_kN','five_gauss_radial_m','five_gauss_axial_m') if k in q})
    for c,q in B.items(): print('B',c,round(q['T_hot_K'],1),round(q['t_half_s'],2),round(q['MIITs'],3))
