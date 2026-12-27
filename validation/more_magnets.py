"""Field evenness of more magnets we did not design. Data, sources and quotes: more_magnets.json. Result: more_magnets_result.json.
Nothing is adjusted to fit. Where the printed digits limit the answer, every printed size is moved inside its last digit (4000 draws) and the range is given.
A rounded optimum can only get worse, so the printed sizes themselves often sit near the bottom of that range."""
import sys,os,json; os.environ.setdefault('OMP_NUM_THREADS','1')
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path[:0]=[ROOT+'/analysis']
import numpy as np; from em import field,zonal
from scipy.special import eval_legendre as leg; from scipy.optimize import brentq
D=json.load(open(ROOT+'/validation/more_magnets.json')); M={m['id']:m for s in ('magnets','harmonic_coils','textbook') for m in D[s]}
G=42.577478518e6; NM=24; EV=np.arange(0,NM+1,2); rng=np.random.default_rng(1); out={}
r3=lambda v:float('%.4g'%v); rnge=lambda a:[r3(np.min(a)),r3(np.max(a))]
x,w=np.polynomial.legendre.leggauss(40); q,wq=np.polynomial.legendre.leggauss(14); q=(q+1)/2; th=np.linspace(0,np.pi,361)

def mirror(C,s=1): return [k for r1,r2,a,b,n in C for k in ((r1,r2,a,b,n),(r1,r2,-b,-a,s*n))]
def shapes(R,Rr,Rz):
    """Rows: harmonics n=0,2..; columns: points of an ellipsoid's surface, its axis, and its volume (with weights)."""
    f=lambda rho,z: np.array([(np.hypot(rho,z)/R)**n*leg(n,z/np.maximum(np.hypot(rho,z),1e-12)) for n in EV])
    V=f((Rr*q[:,None]*np.sqrt(1-x*x)).ravel(),(Rz*q[:,None]*x).ravel()); W=((wq*q*q)[:,None]*w).ravel(); return f(Rr*np.sin(th),Rz*np.cos(th)),f(0*th,np.linspace(-Rz,Rz,361)),V,W/W.sum()
def even(b,S):
    """b: harmonics in tesla, one row per case. Everything in ppm of the centre field."""
    b=np.atleast_2d(b); e=b/b[:,:1]*1e6; e[:,0]=0; s,a,v=(e@m for m in S[:3]); return dict(pp=np.ptp(s,1),largest=abs(s).max(1),rms_volume=np.sqrt((v*v)@S[3]),axis_pp=np.ptp(a,1))
def draws(p,h,fun,n=4000):
    """Harmonics are straight lines over a rounding step: one slope per size, then random sizes inside the last digit."""
    b0=fun(p); J=np.array([(fun(p+d,1)-fun(p-d,1))/2 for d in np.diag(h)]); return b0,b0+rng.uniform(-1,1,(n,len(p)))@J

# 1. magnets given as id, od, b1, b2, turns for one half
for k in ('head05','micro23','micro19','micro24','mgb2_05'):
    m=M[k]; C=np.array(m['coils_id_od_b1_b2_turns_mm'],float); pub=m['published']; R=pub['sphere_d_m']/2; I=m['I_A']; T=C[:,4]
    mk=lambda p:[(a/2e3,b/2e3,c/1e3,d/1e3,t*I) for (a,b,c,d),t in zip(p.reshape(-1,4),T)]
    har=lambda p,c=0:2*zonal(mk(p),NM,R,*((6,12) if c else (12,24)))[::2]
    p0=C[:,:4].ravel(); h=np.tile([m['digit_mm']['diameter']]*2+[m['digit_mm']['axial']]*2,len(T)); h[p0==0]=0
    b0,bs=draws(p0,h,har); S=shapes(R,R,R); e=even(b0,S); z=even(bs,S)
    P=mirror(mk(p0)); B=field(P,R*np.sin(th),R*np.cos(th),24,40)[1]; c=field(P,0.,0.,24,40)[1].item()
    o=out[k]=dict(name=m['name'],kind=m['kind'],published=pub,B0_T=round(c,5),ours_ppm={n:r3(v[0]) for n,v in e.items()},direct_field_pp_ppm=r3(np.ptp(B)/c*1e6),
        range_inside_last_digit_ppm={n:rnge(v) for n,v in z.items()},median_of_draws_pp_ppm=r3(np.median(z['pp'])),harmonics_ppm={f'Z{n}':r3(v/b0[0]*1e6) for n,v in zip(EV[1:9],b0[1:9])})
    if 'pp_ppm' in pub: o['share_of_draws_within_10pct_of_published']=r3(np.mean(abs(z['pp']/pub['pp_ppm']-1)<.1))
    if k=='head05':
        # the 26 x 20 cm ellipsoid too; and is there one set of sizes, inside the printed digits, that gives all four published numbers?
        S2=shapes(R,pub['dev_radial_d_m']/2,pub['dev_axial_d_m']/2); e2=even(bs,S2); o['ellipsoid_ours_ppm']={n:r3(v[0]) for n,v in even(b0,S2).items()}; o['ellipsoid_range_ppm']={n:rnge(v) for n,v in e2.items()}
        four=np.array([z['pp'],z['rms_volume'],e2['pp'],e2['rms_volume']]).T; want=np.array([pub[n] for n in ('pp_ppm','vrms_ppm','dev_pp_ppm','dev_vrms_ppm')]); i=np.argmin((abs(four/want-1)).max(1)); o['closest_draw_to_all_four_published']=dict(published=want.tolist(),draw=[r3(v) for v in four[i]])
    if k=='micro24':
        S2=[np.array([(np.hypot(a,b)/R)**n*leg(n,b/np.hypot(a,b)) for n in EV]) for a,b in [(np.r_[np.full(200,.005),np.linspace(1e-9,.005,100)],np.r_[np.linspace(0,.005,200),np.full(100,.005)])]]*3+[np.ones(300)/300]; o['cylinder_pp_ppm']=r3(even(b0,S2)['pp'][0])

# 2. the eight-coil magnet was mapped: does the table describe the mapped magnet?
m=M['mgb2_05']; C=[(a/2e3,b/2e3,c/1e3,d/1e3,t) for a,b,c,d,t in m['coils_id_od_b1_b2_turns_mm']]; P=mirror(C); o=out['mgb2_05']['against_the_map']={}
for n,I in (('map_70A',70),('map_10A',10)):
    z=np.array(m[n]['z_mm'])/1e3; B=np.array(m[n]['B_T']); f=field(P,0*z+1e-9,z,8,16)[1]*I; c=B[z==0].item()
    g=lambda F,d:(np.interp(d,z,F)+np.interp(-d,z,F))/2/np.interp(0,z,F)-1
    o[n]=dict(centre_measured_T=c,centre_ours_T=r3(f[z==0].item()),fall_at_60mm_ppm={'measured':round(g(B,.06)*1e6),'ours':round(g(f,.06)*1e6)},fall_at_100mm_ppm={'measured':round(g(B,.1)*1e6),'ours':round(g(f,.1)*1e6)})
T=sorted(P,key=lambda c:c[2]); cur=m['authors_currents_distorted_A']; o['centre_from_the_authors_own_coil_currents_T']={'ours_with_their_table':r3(field([(*c[:4],c[4]*i) for c,i in zip(T,cur)],0.,0.,8,16)[1].item()),'measured':m['measured_centre_distorted_T']}
o['verdict']="The table is not the mapped magnet: the authors' own currents put through the authors' own table miss the authors' own measured centre field. No test of our code."

# 3. hand-wound Lee-Whiting magnet: the winding section is not printed, so thin rings and square packs bracket it
m=M['leewhiting']; R=.11; a=m['radius_mm']/1e3; o=out['leewhiting']=dict(name=m['name'],kind=m['kind'],published=m['published']); S=shapes(R,R,R); o['centre_field_mT_by_their_formula']=r3(m['published']['their_formula_uT_per_A_times_D']/2/a*m['published']['their_formula_units']*m['I_A']/1e3)
for n,sq in (('thin_rings',0),('square_packs',1)):
    N=np.array([t for _,t in m['pairs_z_turns_mm']]); s=sq*np.sqrt(N)*m['wire_mm']/2e3+1e-7
    har=lambda p,c=0:2*zonal([(a+p[2]/1e3-e,a+p[2]/1e3+e,z/1e3-e,z/1e3+e,t*m['I_A']) for z,e,t in zip(p[:2],s,N)],NM,R,6,6)[::2]
    b0,bs=draws(np.array([58.,223.,0.]),np.array([.5,.5,.5]),har); o[n]=dict(B0_mT=r3(b0[0]*1e3),ours_ppm={k:r3(v[0]) for k,v in even(b0,S).items()},range_inside_last_digit_ppm={k:rnge(v) for k,v in even(bs,S).items()})

# 4. shim coils: single harmonics, in Hz per cm^n per ampere
def hz(C,sg,n=8): return zonal(mirror(C,sg),n,.01,8,24)*G
def shim(m,s,h):
    C=np.array(s['coils_a1_a2_b1_b2_turns_mm']); sg=-1 if s['odd'] else 1; T=C[:,4]; f=lambda p,c=0:hz([(*(k/1e3),t) for k,t in zip(p.reshape(-1,4),T)],sg); p0=C[:,:4].ravel()
    H=np.full(p0.size,h); H[-2:]=s.get('digit_of_last_coil_b_mm',h); return draws(p0,H,f)
for k in ('z12','shim13'):
    m=M[k]; o=out[k]=dict(name=m['name'],kind=m['kind'])
    for n,s in m['sets'].items():
        b,bs=shim(m,s,m['digit_mm']); o[n]={f'Z{j}':dict(printed=v,ours=round(float(b[int(j)]),2),range_inside_last_digit=rnge(bs[:,int(j)])) for j,v in s['printed_Hz_per_cm_n_A'].items()}
        if 'measured_n' in s: v=abs(b[s['measured_n']]); o[n]['measured']=dict(measured=round(s['measured_Hz_per_cm_n_A'],1),ours=round(float(v),1),ours_minus_measured_pct=r3((v/s['measured_Hz_per_cm_n_A']-1)*100))
m=M['z1rt']; r1,r2,L,t=m['a1_a2_height_turns_mm']; g=m['distance_mm']; mm=m['measured_300K_Hz_per_cm_A']
out['z1rt']=dict(name=m['name'],kind=m['kind'],printed=m['printed_Hz_per_cm_A'],measured_mean=float(np.mean(mm)),measured_range=[min(mm),max(mm)],ours={n:round(float(hz([(r1/1e3,r2/1e3,a/1e3,(a+L)/1e3,t)],-1)[1]),1) for n,a in (('60 mm is the clear gap',g/2),('60 mm centre to centre',g/2-L/2),('60 mm overall',g/2-L))})

# 5. H835: pancakes stacked from the printed widths and gaps
m=M['h835']; g0=m['groups_centre_outward']
def stack(p,c=0):
    gi,gb,ct=p[:3]; C=[]; z=gb/2; s=1-ct/100
    for g,dd in zip(g0,p[3:]):
        for _ in range(g['dp']):
            for j in (0,1): C.append(((g['id']+dd)/2e3,g['od']/2e3,z*s/1e3,(z+g['width'])*s/1e3,g['turns_per_dp']/2*m['I_A'])); z+=g['width']+(gb if j else gi)
    return 2*zonal(C,NM,.01,16,6)[::2]
p0=np.array([m['gap_inside_mm'],m['gap_between_mm'],m['axial_contraction_pct'],0,0,0]); d=m['digit']; b,bs=draws(p0,np.array([d['gap_mm']]*2+[d['contraction_pct']]+[d['diameter_mm']]*3),stack); Hz=b*G
pr=np.zeros(EV.size); pr[0]=b[0]*G
for j,v in m['published']['Hz_per_cm_n'].items(): pr[int(j)//2]=v
sc=lambda b,R:b*(R/.01)**EV; o=out['h835']=dict(name=m['name'],kind=m['kind'],B0_T=round(float(b[0]),3),published=m['published'],Hz_per_cm_n={f'Z{j}':dict(printed=v,ours=r3(Hz[int(j)//2]),range_inside_last_digit=rnge(bs[:,int(j)//2]*G)) for j,v in m['published']['Hz_per_cm_n'].items()},Z2_without_cooling_shrinkage=r3(stack(p0*[1,1,0,1,1,1])[1]*G))
for n,R in (('3cm',.015),('1cm',.005)): S=shapes(R,R,R); o['pp_'+n+'_ppm']=dict(published=m['published'][f'pp_{n}_ppm'],from_their_printed_harmonics=r3(even(sc(pr,R),S)['pp'][0]),ours=r3(even(sc(b,R),S)['pp'][0]),range_inside_last_digit=rnge(even(sc(bs,R),S)['pp']))

# 6. Garrett: does the field change by exactly 0.2 % and 1 % where he says?
m=M['garrett']; o=out['garrett']=dict(name=m['name'],kind=m['kind'])
for key,e in (('z_0.2pct',.2),('z_1.0pct',1.)):
    d=[];miss=[]
    for a,row in zip(m['alpha'],m[key]):
        z=np.array([[0,v-.5,v,v+.5] for v in row])/1e3
        for b,zz in zip(m['beta'],z):
            f=field([(1.,a,-b,b,1.)],0*zz+1e-9,zz,16,24)[1]; u=(1-f/f[0])*100; d.append((u[2]-e)*1e4)
            if not u[1]-1e-9<=e<=u[3]+1e-9: miss.append([a,b,round(zz[2]*1e3),r3(u[2])])
    d=np.array(d); o[f'{e} % limit']=dict(coils=len(d),agree_inside_last_digit=len(d)-len(miss),misses_alpha_beta_z_ours=miss,difference_ppm=dict(median=r3(np.median(abs(d))),largest=r3(abs(d).max()),mean=r3(d.mean())))

# 7. Kedzia: rings that should have no Z2 and no Z4
m=M['kedzia']; K=np.array(m['rows']); f=lambda d1,d2,n:zonal(mirror([(1.,1.,d1,d1,4.),(1.,1.,d2,d2,4*n)]),6,1.,1,1); bad=[]; dB=[]; rel=[]
for d1,d2,n,B in K:
    b=f(d1,d2,n); J=5e-6*(abs(f(d1+1e-4,d2,n)-f(d1-1e-4,d2,n))+abs(f(d1,d2+1e-4,n)-f(d1,d2-1e-4,n)))/2e-4; dB.append(b[0]*1e7/B-1); rel.append(abs(b[[2,4]])/b[0])
    if np.any(abs(b[[2,4]])>J[[2,4]]*1.01): bad.append([d1,d2,n,r3(b[2]/b[0]),r3(b[4]/b[0])])
d1,d2,n,_=K[-1]; P=mirror([(1.,1.,d1,d1,4.),(1.,1.,d2,d2,4*n)]); c=field(P,0.,0.,1,1)[1].item(); lim=lambda g:brentq(lambda s:abs(g(s)/c-1)*1e6-1,.03,.2)
reach=[]
for u in rng.uniform(-1,1,(300,3))*[5e-6,5e-6,.005]:
    Q=mirror([(1.,1.,d1+u[0],d1+u[0],4.),(1.,1.,d2+u[1],d2+u[1],4*(n+u[2]))]); s=np.linspace(.02,.25,461); c0=field(Q,0.,0.,1,1)[1].item(); reach.append([s[np.argmax(abs(field(Q,*rz,1,1)[1]/c0-1)>1e-6)] for rz in ((0*s+1e-9,s),(s,0*s))])
reach=np.array(reach); ok=np.array([list(k[:3]) not in [x[:3] for x in bad] for k in K.tolist()]); out['kedzia']=dict(name=m['name'],kind=m['kind'],systems=len(K),Z2_and_Z4_zero_inside_last_digit=int(ok.sum()),misses_d1_d2_ratio_Z2_Z4=bad,centre_field_largest_difference_ppm=r3(abs(np.array(dB))[ok].max()*1e6),
    one_ppm_reach_last_system={'published_axis_R':.11,'ours_axis_R':r3(lim(lambda s:field(P,1e-9,s,1,1)[1].item())),'published_radius_R':.13,'ours_radius_R':r3(lim(lambda s:field(P,s,0.,1,1)[1].item())),'axis_range_inside_last_digit':rnge(reach[:,0]),'radius_range_inside_last_digit':rnge(reach[:,1])})
json.dump(out,open(ROOT+'/validation/more_magnets_result.json','w'),indent=1)
for k,v in out.items(): print(k,json.dumps(v),'\n')
