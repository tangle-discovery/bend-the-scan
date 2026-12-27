"""Why did we miss other people's evenness by 68, 80 and 110 %? Three suspects, each tested: what the authors' words mean, how far the last printed digit can move the answer,
and our own arithmetic. Two routes: field on 361 points of the sphere, and the sum of harmonics. -> evenness.json, about 20 s"""
import sys,os,json; ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path[:0]=[ROOT+'/analysis']
import numpy as np; import em; from em import field,zonal
E={e['id']:e['value'] for e in json.load(open(ROOT+'/refs/published.json'))['entries']}
def osu(t):
    c=E[f'mag_{t}_coils']; h,w,I=c['wire_radial_mm']*1e-3,c['wire_axial_mm']*1e-3,c['Iop_A']
    return [(k['rc_m']-k['Nr_layers']*h/2,k['rc_m']+k['Nr_layers']*h/2,k['zc_m']-k['Nz_turns_per_layer']*w/2,k['zc_m']+k['Nz_turns_per_layer']*w/2,k['polarity']*I*k['Nr_layers']*k['Nz_turns_per_layer']) for k in c['coils']]
def a7():
    c=E['mag_a7_coils']; c=c['coils'] if isinstance(c,dict) else c; return [(k['r1_m'],k['r2_m'],k['z1_m'],k['z2_m'],k['J_A_m2']*(k['r2_m']-k['r1_m'])*(k['z2_m']-k['z1_m'])) for k in c]
def mit():
    c=E['mag_mit_coils']; P=[]
    for k in c['coils']:
        for q in ((1,) if k['name']=='C1' else (1,-1)): z=sorted((q*k['z1_mm'],q*k['z2_mm'])); P.append((k['r1_mm']*1e-3,k['r2_mm']*1e-3,z[0]*1e-3,z[1]*1e-3,k['sign']*c['I_A']*k['turns']*k['layers']))
    return P
t=np.linspace(0,np.pi,361)
def pack(P,D,nr=10,nz=40):
    B=field(P,D/2*np.sin(t),D/2*np.cos(t),nr,nz)[1]; b0=field(P,0.,0.,nr,nz)[1].item(); s=(B/b0-1)*1e6; return float(np.ptp(s)),float(abs(s).max())
def fixed(P,D,nr,nz):
    """the old way: the same number of sample rings however long the coil is"""
    keep=em.pack_nodes
    def raw(c,a,b): r1,r2,z1,z2,NI=c; x,w=np.polynomial.legendre.leggauss(a); u,v=np.polynomial.legendre.leggauss(b); R,Z=np.meshgrid((r1+r2)/2+(r2-r1)/2*x,(z1+z2)/2+(z2-z1)/2*u,indexing='ij'); return R.ravel(),Z.ravel(),(NI*np.outer(w,v)/4).ravel()
    em.pack_nodes=raw
    try: return pack(P,D,nr,nz)[0]
    finally: em.pack_nodes=keep
def digits(P,D,step,n=60):
    """every printed length wrong by up to half its last digit, at random"""
    rng=np.random.default_rng(1); G=[]
    for k in range(4):                                      # linear in each edge: slopes by a small step
        for i in range(len(P)):
            q=[list(p) for p in P]; h=1e-5; q[i][k]+=h; G.append(s_(q,D)-s_(P,D))
    G=np.array(G)/1e-5; base=s_(P,D); return [round(float(x),2) for x in np.percentile([np.ptp(base+(rng.uniform(-.5,.5,len(G))*step)@G) for _ in range(n)],(5,50,95))]
def s_(P,D): B=field([tuple(p) for p in P],D/2*np.sin(t[::4]),D/2*np.cos(t[::4]))[1]; b=field([tuple(p) for p in P],0.,0.)[1].item(); return (B/b-1)*1e6
if __name__=='__main__':
    out={}
    for n,P,D,pub,step,means in (('1.5 T whole body',osu('osu15'),.45,9.6,1e-10,'largest'),('3 T whole body',osu('osu3'),.45,9.7,1e-10,'largest'),('7 T animal',a7(),.13,10.,1e-6,'pp'),('1.5 T finger',mit(),.02,4.2,1e-5,'pp')):
        pp,dev=pack(P,D); h=np.asarray(zonal(P,20,D/2)).ravel(); u=np.linspace(-1,1,721); Z=sum(h[k]*np.polynomial.legendre.Legendre.basis(k)(u) for k in range(1,len(h)))/h[0]*1e6; ours=dev if means=='largest' else pp
        out[n]=dict(published_ppm=pub,printed_as='peak to peak' if means=='largest' else 'homogeneity' if n[0]=='7' else 'peak to peak',means='largest distance from the centre field' if means=='largest' else 'peak to peak',ours_ppm=round(ours,2),error_pct=round((ours/pub-1)*100,1),peak_to_peak=round(pp,2),largest_from_centre=round(dev,2),second_route_peak_to_peak=round(float(np.ptp(Z)),2),longest_coil_over_radius=round(max((p[3]-p[2])/p[0] for p in P),2),
            fixed_sampling={f'{a}x{b}':round(fixed(P,D,a,b),2) for a,b in((8,16),(8,24),(8,32),(12,64),(12,96))},range_if_last_printed_digit_is_rounded=digits(P,D,step)); print(n,json.dumps(out[n]))
    json.dump(dict(what='published evenness against ours, ppm over the stated sphere',found='The 7 T miss was ours: 24 sample rings on a coil 6.5 radii long. The whole-body misses were a word: the paper heads the row peak to peak, and defines the quantity in its text as the absolute difference from the field at the centre.',
        quotes={'1.5 T and 3 T whole body':'The contours in the field homogeneity plot represent the absolute difference between the z component of the magnetic field and the magnetic field at the center of the DSV, then converted into ppm by dividing by the magnitude of the magnet field at the center of the DSV. (PMC5695883, section 3)','7 T animal':'central magnetic field homogeneity distribution with ±5 ppm contour (PMC12118741, Fig. 1b)'},
        still_open='The whole-body paper also prints 4.8 and 5.5 ppm for the same two designs in its text. We get neither.',magnets=out),open(ROOT+'/validation/evenness.json','w'),indent=1)
