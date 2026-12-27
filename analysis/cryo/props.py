"""Material properties. SI units. NIST fits copied from trc.nist.gov/cryogenics/materials/ (published; seen full text);
copper resistivity: NIST Monograph 177 form (from memory of the published fit, checked against 1.7e-8 at 293 K below)."""
import numpy as np
_p=lambda c,T:10**np.polynomial.polynomial.polyval(np.log10(np.clip(T,4,300)),c)
_K={'316L':[-1.4087,1.3982,.2543,-.6260,.2334,.4256,-.4658,.1650,-.0199],
 'Al 1100-O':[23.39172,-148.5733,422.1917,-653.6664,607.0402,-346.152,118.4276,-22.2781,1.770187],
 'Al 6061-T6':[.07918,1.0957,-.07277,.08084,.02803,-.09464,.04179,-.00571],
 'G10 warp':[-2.64827,8.80228,-24.8998,41.1625,-39.8754,23.1778,-7.95635,1.48806,-.11701],
 'G10 normal':[-4.1236,13.788,-26.068,26.272,-14.663,4.4954,-.6905,.0397]}
_C={'304L':[22.0061,-127.5528,303.647,-381.0098,274.0328,-112.9212,24.7593,-2.239153],
 'Al 6061-T6':[46.6467,-314.292,866.662,-1298.3,1162.27,-637.795,210.351,-38.3094,2.96344],
 'G10':[-2.4083,7.6006,-8.2982,7.3301,-4.2386,1.4294,-.24396,.015236],
 'Cu':[-1.91844,-.15973,8.61013,-18.996,21.9661,-12.7328,3.54322,-.3797]}
_L={'316L':([-2.9554e2,-3.9811e-1,9.2683e-3,-2.0261e-5,1.7127e-8],23,-300.04),'Al':([-4.1277e2,-3.0389e-1,8.7696e-3,-9.9821e-6],18,-415.45),
 'G10 warp':([-2.469e2,2.064e-1,3.072e-3,-3.226e-6],0,0),'G10 normal':([-7.198e2,4.455e-1,7.505e-3,-2.219e-6],0,0)}
def k(m,T): return _p(_K['316L' if m=='304L' else m],np.maximum(T,12) if m=='G10 warp' else T)   # G10 warp fit valid from 12 K: held flat below (conservative)
def cp(m,T): return _p(_C['304L' if m=='316L' else {'Al 1100-O':'Al 6061-T6'}.get(m,m)],T)
def dl(m,T):
    c,Tl,f=_L[m]; return np.where(np.asarray(T)<Tl,f,np.polynomial.polynomial.polyval(T,c))*1e-5
def dl_cu(T):                                    # NIST OFHC expansion coefficient, integrated from 293 K
    x=np.linspace(4,293,2000); a=_p([-17.9081289,67.131914,-118.809316,109.9845997,-53.8696089,13.30247491,-1.30843441],x)*1e-6
    I=np.concatenate([[0],np.cumsum((a[1:]+a[:-1])/2*np.diff(x))]); return np.interp(T,x,I)-I[-1]
def kint(m,a,b,n=2000):
    x=np.linspace(a,b,n); return np.trapezoid(k(m,x),x)
def hint(m,a,b,n=2000):
    x=np.linspace(a,b,n); return np.trapezoid(cp(m,x),x)
def rho_cu(T,B=0.,RRR=100.):
    T=np.asarray(T,float); r0=1.553e-8/RRR; P=(1.171e-17,4.49,3.841e10,1.14,50.,6.428)
    ri=P[0]*T**P[1]/(1+P[0]*P[2]*T**(P[1]-P[3])*np.exp(-(P[4]/T)**P[5])); r=r0+ri+.4531*r0*ri/(r0+ri)
    S=1.553e-8/r; x=np.log10(np.maximum(S*np.abs(B),1e-3)); a=-2.662+.3168*x+.6229*x**2-.1839*x**3+.01827*x**4
    return r*(1+np.where(np.abs(B)*S<1,0,10**a))
_nT=np.array([20,30,40,50,60,80,100,150,200,250,300,500.]); _nC=np.array([24,75,125,170,210,265,300,350,375,390,400,430.])   # NbTi J/kg K, assumed table (literature-typical); NbTi is 1/9 of the pack
def cv_nbti(T,B=0.,sc=False):                    # J/m3K, density 6000
    T=np.asarray(T,float); lo=(49.1*T**3+64*T*np.abs(B)) if sc else (16.24*T**3+928*T)
    return np.where(T<20,np.minimum(lo,24*6000.),np.interp(T,_nT,_nC)*6000)
def cv_wire(T,B=0.,f=(.77778,.11111,.11111)):    # volumetric heat capacity of the pack: Cu, NbTi, glass-epoxy
    return f[0]*8960*cp('Cu',T)+f[1]*cv_nbti(T,B)+f[2]*1600*cp('G10',T)
if __name__=='__main__':
    print('rho_cu 293,77,4 (0 T), 4 (4 T):',rho_cu(293.),rho_cu(77.),rho_cu(4.),rho_cu(4.,4.))
    for m in _K: print(m,'int k 50-300, 4.2-50 W/m',round(kint(m,50,300),1),round(kint(m,4.2,50),2))
    for m in _C: print(m,'enthalpy 4-77, 77-293 kJ/kg',hint(m,4,77)/1e3,hint(m,77,293)/1e3)
    print({m:float(dl(m,4.2)) for m in _L},float(dl_cu(4.2)))
    print('Al1100 k(50)',k('Al 1100-O',50.))
