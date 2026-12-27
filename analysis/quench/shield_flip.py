"""Do the two shield coils ever pull together? At full current each is pushed outward (321 kN) by the main coils, which beats the 146 kN pull between the pair.
If the main coils lose their current first, only the pull is left, and the tie bars and webs must work in compression. Every moment of every quench we ran -> shield_flip.json"""
import sys,os,json,glob; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..',H+'/../magnet']
import numpy as np; from params import I_OP
P=json.load(open(H+'/../magnet/pairs.json')); out={}
import pairs; n=len(pairs.K); A=np.array([[0 if i==j else pairs.F_field(i,j)/1e3 for j in range(n)] for i in range(n)]); N=pairs.N; k=N.index('S1+'); m=N.index('M3+')
for f in sorted(glob.glob(H+'/res_*.json')):
    if f.endswith('res_mice.json'): continue
    d=json.load(open(f)); h=d['hist']; I=np.array([x['I'][:n] for x in h])/I_OP; t=np.array([x['t'] for x in h]); F=I*(I@A.T); s=F[:,k]; j=int(s.argmin()); q=d['case'] if isinstance(d.get('case'),str) else os.path.basename(f)[4:-5]
    out[os.path.basename(f)[4:-5]]=dict(S1_most_outward_kN=round(float(s.max()),1),S1_least_kN=round(float(s.min()),1),at_s=round(float(t[j]),2),share_of_full_current_then={a:round(float(I[j,N.index(a)]),2) for a in('M1+','M3+','S1+','S0')},M3_range_kN=[round(float(F[:,m].min()),1),round(float(F[:,m].max()),1)])
lo=min(out.items(),key=lambda q:q[1]['S1_least_kN'])
# worst thinkable: main coils empty, shield pair still full
json.dump(dict(what='lengthwise force on one shield coil through each quench, kN; + pushes it out, - pulls the pair together',cls='computed',worst=dict(case=lo[0],**lo[1]),bound=dict(note='main coils and centre coil at zero, shield pair still at full current; cannot be passed without extra current in the shields',S1_kN=round(float(A[k,N.index('S1-')]),1)),cases=out),open(H+'/shield_flip.json','w'),indent=1)
[print(a,b) for a,b in out.items()]
