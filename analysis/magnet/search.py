import sys; sys.path[:0]=['analysis','analysis/magnet']
import numpy as np; from multiprocessing import Pool; from nl import WZ,WR,PR,PZ,pp; from scipy.optimize import least_squares; from em import *
# x: N1 N2 N3 N4 Nc | z1 z2 z3 z4 | r1 r2 r3 | I/450
def coils(x,L):
    I=450*x[12]; o=[]
    for k in range(4):
        h=x[k]*WZ/2; ri=x[9+k] if k<3 else .86; ro=ri+L[k]*WR; s=1 if k<3 else -1
        for q in(1,-1): o.append((ri,ro,q*x[5+k]-h,q*x[5+k]+h,s*x[k]*L[k]*I))
    if L[4]: h=x[4]*WZ/2; o.append((.86,.86+L[4]*WR,-h,h,-x[4]*L[4]*I))
    return o
def solve(a):
    L,zm=a
    def res(x):
        c=coils(x,L); b=zonal(c,16,.25,6,10); br,bz=field(c,PR,PZ,3,4); p=b/1.5e-6
        e=lambda k:max(0,x[5+k]+x[k]*WZ/2-zm)*1e4
        g=max(0,.012-(x[7]-x[6]-(x[2]+x[1])*WZ/2))*1e4
        return np.r_[(b[0]-1.5)*1e4,p[2:15:2],np.maximum(0,np.hypot(br,bz)-4.8e-4)*3e5,e(2),e(3),g,(x[12]-1)*20]
    x0=np.r_[310e3/450/L[0],420e3/450/L[1],1090e3/450/L[2],540e3/450/L[3],20,.08,.28,.62,.64,.50,.50,.495,1]
    lo=np.r_[5,5,5,5,1,.02,.12,.3,.3,.49,.49,.49,.8]; hi=np.r_[95,95,120,120,80,.2,.4,.7,.75,.56,.56,.52,1.2]
    r=least_squares(res,x0,x_scale=np.r_[50,50,50,50,20,.05,.05,.05,.05,.03,.03,.03,1],bounds=(lo,hi),max_nfev=70)
    x=r.x;c=coils(x,L);b=zonal(c,16,.25);br,bz=field(c,PR,PZ,3,4)
    IR=sum(2*np.pi*(q[0]+q[1])/2*abs(q[4]) for q in c)/1e6
    return f'{L} zm{zm} N{np.round(x[:5],1)} z{np.round(x[5:9],3)} r{np.round(x[9:12],3)} I{x[12]*450:.0f} ppm{np.round((b/1.5e-6)[2:15:2],1)} pp50 {pp(c,.25):.1f} pp45 {pp(c,.225):.1f} stray {np.hypot(br,bz).max()*1e3:.2f} IR {IR:.1f}'
if __name__=='__main__':
    J=[((a,b,c,d,e),z) for a,b in((12,12),(12,16),(16,16)) for c,d in((36,26),(44,30)) for e in(0,8) for z in(.72,.75)]
    with Pool(6) as p:
        for s in p.imap_unordered(solve,J): print(s,flush=True)
