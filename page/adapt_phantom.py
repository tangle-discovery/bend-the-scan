"""Head: BrainWeb label maps from analysis/imaging. Grid: a 45 cm disc of doped water with walls every 25 mm."""
import json, base64, numpy as np
b=lambda a:base64.b64encode(a.astype('u1').tobytes()).decode()
def load(R):
    d=json.load(open(R+'/analysis/imaging/page_phantom.json')); T=[None]*20
    for k,t in d['tissues'].items(): T[int(k)]=dict(name=t['name'],PD=t['PD'],T1=t['T1_ms'],T2=t['T2_ms'],fat=t['fat'])
    dead=[i for i,t in enumerate(T) if t is None or t['PD']==0]; o={}
    for v in('axial','sagittal'):
        for tag,n in(('',256),('_lo',128)):
            r=d['maps'][str(n)][v]; a=np.repeat(np.array(r[::2]),r[1::2]).reshape(n,n); a[np.isin(a,dead)]=0
            o['head_'+v+tag]=dict(n=n,fov=d['fov_m'],labels=b(a),tissues=T)
    n=240; fov=.48; c=((np.arange(n)+.5)/n-.5)*fov; V,U=np.meshgrid(c,c,indexing='ij'); p=.025
    w=lambda x:np.abs((x+p/2)%p-p/2)<.0021
    a=np.where((np.hypot(U,V)<.225)&~(w(U)|w(V)),13,0)
    for v in('axial','sagittal'):
        o['grid_'+v]=o['grid_'+v+'_lo']=dict(n=n,fov=fov,labels=b(a),tissues=T)
    return o
