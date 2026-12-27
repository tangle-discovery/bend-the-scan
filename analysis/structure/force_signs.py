"""Signed lengthwise force on every coil through every quench: which way is each one ever pushed? -> force_signs.json
+ is away from the centre for the + side coils. Currents from analysis/quench/res_*.json, mutual force matrix from analysis/quench/common.py."""
import sys,json,glob; from model import HS; sys.path.insert(0,HS+'/../quench'); a_=sys.argv; sys.argv=['x']
from common import *; sys.argv=a_
inf,L,K,_=load({n:(12,16) for n in NAMES},'a'); ORD=['M1+','M2+','M3+','S1+']; full=(np.ones(NC)@K.T)*I_OP**2/1e3
o=dict(what=__doc__.strip(),cls='computed',units='kN, s',normal_kN={n:float(full[NAMES.index(n)]) for n in ORD},cases={},worst={})
for f in sorted(glob.glob(HQ+'/res_*.json')):
    c=os.path.basename(f)[4:-5]; d=json.load(open(f))
    if d.get('design_key')!=DKEY: continue
    I=np.array([h['I'] for h in d['hist']]); t=np.array([h['t'] for h in d['hist']]); F=I*(I@K.T)/1e3; q={}
    for n in ORD:
        i=NAMES.index(n); s=np.sign(full[i]); j=(F[:,i]*s).argmin(); k=(F[:,i]*s).argmax(); q[n]=dict(most_with_normal_kN=float(F[k,i]),most_reversed_kN=float(F[j,i]) if F[j,i]*s<-.5 else 0.,at_s=float(t[j]),share_of_current={m:round(float(I[j,NAMES.index(m)]/I_OP),3) for m in ('M1+','M2+','M3+','S1+','S0')},all_forces_then_kN={m:round(float(F[j,NAMES.index(m)]),1) for m in ORD})
    o['cases'][c]=q
real=[c for c in o['cases'] if not c.startswith(('bare','each'))]      # bare and each_fail are not this machine's wiring
for n in ORD:
    s=np.sign(o['normal_kN'][n]); w=min(real,key=lambda c:o['cases'][c][n]['most_reversed_kN']*s); g=max(real,key=lambda c:o['cases'][c][n]['most_with_normal_kN']*s)
    o['worst'][n]=dict(normal_kN=o['normal_kN'][n],reversed_kN=o['cases'][w][n]['most_reversed_kN'],reversed_case=w,at_s=o['cases'][w][n]['at_s'],with_normal_kN=o['cases'][g][n]['most_with_normal_kN'],with_normal_case=g)
# bounds: any of the three sections at full current or empty
G=[['M3+','M3-'],['M1+','M1-','M2+','M2-','S0'],['S1+','S1-']]; b={n:[0,None] for n in ORD}
for m in range(8):
    x=np.zeros(NC)
    for k in range(3):
        if m>>k&1:
            for n in G[k]: x[NAMES.index(n)]=I_OP
    F=x*(K@x)/1e3
    for n in ORD:
        v=F[NAMES.index(n)]
        if v*np.sign(o['normal_kN'][n])<b[n][0]*np.sign(o['normal_kN'][n]) or b[n][1] is None and v*np.sign(o['normal_kN'][n])<0: b[n]=[float(v),[' '.join(G[k]) for k in range(3) if m>>k&1]]
o['bound_sections_full_or_empty']={n:dict(reversed_kN=v[0],sections_at_full_current=v[1]) for n,v in b.items()}
json.dump(o,open(HS+'/force_signs.json','w'),indent=1)
for n in ORD: print(n,{k:(round(v,1) if isinstance(v,float) else v) for k,v in o['worst'][n].items()},'bound',b[n])
w=o['worst']['M2+']; print(o['cases'][w['reversed_case']]['M2+'])
