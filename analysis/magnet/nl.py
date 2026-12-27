import sys; sys.path.insert(0,'analysis')
import numpy as np, itertools; from scipy.optimize import least_squares; from em import *
WZ,WR=2.10e-3,1.50e-3
Rin=[.490,.490,.490,.860]; SG=[1,1,1,-1]
th=np.linspace(0,np.pi/2,31)
t=np.linspace(0,np.pi/2,13); PR,PZ=2.5*np.sin(t),4.0*np.cos(t)
def coils(N,L,z,I):
    o=[]
    for n,l,zc,ri,s in zip(N,L,z,Rin,SG):
        h=n*WZ/2; ro=ri+l*WR
        o+=[(ri,ro,zc-h,zc+h,s*n*l*I),(ri,ro,-zc-h,-zc+h,s*n*l*I)]
    return o
R0=.25
def ev(N,L,z,I):
    c=coils(N,L,z,I); b=zonal(c,16,R0,6,10)
    br,bz=field(c,PR,PZ,3,4); return c,b,np.hypot(br,bz)
def cont(L,x0,wst=1.,zmax=.72):
    # x: N(4), z(4), I
    def res(x):
        c,b,s=ev(x[:4],L,x[4:8],x[8]*450)
        p=b/1.5e-6
        end=max(0,x[6]+x[2]*WZ/2-zmax)*1e4; end2=max(0,x[7]+x[3]*WZ/2-zmax)*1e4
        return np.r_[(b[0]-1.5)*1e4,p[2:15:2],np.maximum(0,s-4.8e-4)*1e6*wst*.3,end,end2,(x[8]-1)*20]
    return least_squares(res,x0,x_scale=np.r_[50,50,50,50,.05,.05,.05,.05,1],bounds=(np.r_[5,5,5,5,.02,.12,.3,.3,.7],np.r_[80,80,120,120,.2,.4,.7,.75,1.3]),max_nfev=60)
def pp(c,R):
    _,B=field(c,R*np.sin(th),R*np.cos(th)); return (B.max()-B.min())/1.5e-6
if __name__=='__main__':
    best=[]
    for l1,l3,l4,zm in itertools.product((12,16,20),(32,40),(24,30),(.72,)):
        L=[l1,l1,l3,l4]
        x0=np.r_[310e3/450/l1,420e3/450/l1,1090e3/450/l3,500e3/450/l4,.08,.28,.62,.66,1]
        r=cont(L,x0,zmax=zm); x=r.x; c,b,s=ev(x[:4],L,x[4:8],x[8]*450)
        print(L,np.round(x,3),'cost %.1f'%r.cost,'ppm',np.round((b/1.5e-6)[2:15:2],1),'pp50 %.1f pp45 %.1f'%(pp(c,.25),pp(c,.225)),'stray mT %.2f'%(s.max()*1e3),flush=True)
