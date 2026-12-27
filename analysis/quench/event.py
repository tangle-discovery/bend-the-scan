"""The quench as one event for the page -> event.json. Everything resampled from res_design/res_fail and the vent traces; nothing invented.
At most 300 samples, dense early, running past the end of the current so the helium can finish."""
from common import *; import json; import CoolProp.CoolProp as CP
ax=lambda c:float(field([c],np.array([1e-6]),np.array([0.]))[1][0]); CI=dict(COIL)
bz=np.array([ax(c) for _,c in COIL]); bzr=np.array([ax((r-t/2,r+t/2,a,b,1.)) for _,r,a,b,t,_ in RING]); rL=CP.PropsSI('D','P',1.05e5,'Q',0,'He'); rG=CP.PropsSI('D','P',1.013e5,'T',300.,'He')
R=lambda a,n=4:[float(f'{float(v):.{n}g}') for v in a]
def ev(c):
    d=json.load(open(HQ+f'/res_{c}.json')); h=d['hist']; t0=np.array([q['t'] for q in h]); z=np.load(HQ+f'/vent_{c}.npy'); tend=min(z[-1,0],120.)
    t=np.unique(np.r_[0,np.linspace(.02,2,60),np.linspace(2,16,120)[1:],np.geomspace(16,tend,60)[1:]])
    g=lambda k,n=9:np.array([np.interp(t,t0,[q[k][i] for q in h]) for i in range(n)])
    I,Ta,Tm,nf,Ir=g('I'),g('Tavg'),g('Tmax'),g('nf'),g('Iring',len(RING)); off=t>t0[-1]; I[:,off]=0; Ir[:,off]=0
    for i in range(9):
        if NAMES[i]!=d['start']: nf[i,t<t0[0]]=0
    s=d['start']; r1,r2,z1,z2,_=CI[s]; X=lambda q:np.interp(t,*d[q]); xh=np.array(d['Xh_trace'])
    fr=dict(note='distance of the normal front from where it started, m, stopped at the coil edge. along: along the wire, both ways round. across: through the winding',coil=s,along_wire_m=R(np.minimum(X('Xl_trace'),np.pi*(r1+r2)/2)),across_m=R(np.minimum(X('Xt_trace'),np.hypot(r2-r1,z2-z1))),
      heater_front_depth_m={n:R(np.minimum(np.interp(t,d['Xh_t'],xh[:,i]),CI[n][1]-CI[n][0])) for i,n in enumerate(NAMES)} if d['heaters'] else None)
    zt=np.r_[0,z[:,0]]; f=lambda i,a0:np.interp(t,zt,np.r_[a0,z[:,i]]); He=np.maximum.accumulate((z[0,3]-f(3,z[0,3])).clip(0)); m=np.interp(t,zt,np.r_[0,np.cumsum(z[:,2]*np.diff(zt))])
    D=lambda a,n=4:{k_:R(a[i],n) for i,k_ in enumerate(NAMES)}
    return dict(t_s=R(t,5),start_coil=s,heaters_fire_at_s=d['trip_s']+d['t_delay'] if d['trip_s'] else None,current_under_1pct_at_s=float(t0[-1]),I_A=D(I),Tavg_K=D(Ta),Tmax_K=D(Tm),normal_fraction=D(nf,3),front=fr,B0_T=R(bz@I+bzr@Ir,5),
      helium_boiled_L=R(He),vent_kg_s=R(f(2,0)),vessel_bar_abs=R(f(1,1.05e5)/1e5,5),heat_to_helium_kW=R(f(4,0)/1e3),gas_out_kg=R(m),gas_out_m3_at_300K=R(m/rG),
      peak=dict(T_hot_K=d['T_hot_K'],V_ground=d['V_ground_max'],vent_kg_s=float(z[:,2].max()),vessel_bar_abs=float(z[:,1].max()/1e5),gas_m3_at_300K_whole_event=float((z[:,2]*np.diff(zt)).sum()/rG)))
o=ev('design'); o['fail']=ev('fail')
o.update(cls='computed: quench.py (currents, temperatures), vent.py (helium)',caveats=['coil temperatures are adiabatic: they do not fall while helium cools the coils','after current_under_1pct_at_s the currents are set to zero and temperatures held','gas volume is at 300 K; at the pipe mouth it is colder, smaller and heavier','no liquid carry-over in the vent'])
json.dump(json.loads(json.dumps(o,default=float)),open(HQ+'/event.json','w'),separators=(',',':'))
print(len(o['t_s']),o['peak'],o['fail']['peak'],o['heaters_fire_at_s'],o['B0_T'][0],os.path.getsize(HQ+'/event.json'))
