"""Shared inputs of the two structural codes: rectangles (r1,r2,z1,z2,material) of the +z half of the cold mass, and materials. SI.
Later rectangles overwrite earlier ones. Both codes make their own mesh and evaluate the field themselves."""
import sys,os,json; import numpy as np
HS=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HS+'/..']
from params import *
SJ=json.load(open(HS+'/../cryo/stack.json')); ST={p['id']:p for p in SJ['parts']}; TB={p['id']:p for p in SJ['discrete']}['TIE']; QUICK=bool(os.environ.get('QUICK'))
# orthotropic winding at 4 K, smeared. Cu 125 GPa, NbTi 80, glass-epoxy 12 GPa (assumed, literature-typical). theta: parallel; r,z: metal and insulation in series
fr,fz=WIRE_R/PITCH_R,WIRE_Z/PITCH_Z; Em=.875*125e9+.125*80e9; Ei=12e9; vm=fr*fz
Et=vm*Em+(1-vm)*Ei; Er=1/(fr/Em+(1-fr)/Ei); Ez=1/(fz/Em+(1-fz)/Ei); G=1/(fr*fz/(Em/2.6)+(1-fr*fz)/(Ei/2.6))
ALF=dict(t=-3.18e-3,r=-(fr*3.2e-3+(1-fr)*7.2e-3),z=-(fz*3.2e-3+(1-fz)*7.2e-3))       # total contraction 293->4 K
E_S,NU,A_S=205e9,.28,-3.00e-3                                                          # 316L at 4 K, NIST fit
E_SLIP=(1e4,1e4,100e9)                                                                 # r,theta,z of the 1 mm release layer: carries axial push only
T_TIE=TB['dia']; A_TIE=TB['count']*np.pi*T_TIE**2/4; R_TIE=TB['r_centre']; f_tie=A_TIE/(2*np.pi*R_TIE*T_TIE)
# banded design: contact kept. band name -> radial build; tension at winding; winding tension that survives relaxation (assumed half of 60 MPa)
BAND={n:round(ST['BAND_'+n]['r_out']-ST['BAND_'+n]['r_in'],5) for n in ('S1','M1','M2','M3')}; SIG_BAND={n:ST['BAND_'+n]['wind_tension_MPa']*1e6 for n in BAND}; SIG_WIND=30e6
HOT={}                                                                                  # coil -> fraction of the cooldown shrinkage that warming has given back; filled by quench_loads.py
def mats(cool=1.,pre=0.):
    """thermal strain a is applied as a unit temperature step; cool and pre switch cooldown and winding/band tension on"""
    m=mats0(); 
    for k,v in m.items(): v['a']=tuple(cool*x for x in v['a'])
    if pre: m['wind']['a']=(m['wind']['a'][0],m['wind']['a'][1]-SIG_WIND/Et,m['wind']['a'][2])
    for n,q in HOT.items(): w=mats0()['wind']; m['wind_'+n]=dict(m['wind'],a=tuple(x-q*cool*y for x,y in zip(m['wind']['a'],w['a'])))
    for n in BAND:
        b=mats0()['steel']; e=SIG_BAND[n]/E_S*(1 if pre else 0); m['band'+n]=dict(E=b['E'],nu=b['nu'],G=b['G'],a=(cool*A_S,cool*A_S-e,cool*A_S))
    return m
def mats0():
    iso=lambda E:dict(E=(E,E,E),nu=(NU,NU,NU),G=E/2/(1+NU),a=(A_S,)*3)                 # order r, theta, z ; nu = (r-theta, r-z, theta-z)
    m=dict(steel=iso(E_S),web=iso(.55*E_S),                                             # 25 % holes: stiffness knocked to 0.55 (assumed)
      wind=dict(E=(Er,Et,Ez),nu=(.3*Er/Et,.25,.3),G=G,a=(ALF['r'],ALF['t'],ALF['z'])),
      slip=dict(E=E_SLIP,nu=(0,0,0),G=1e4,a=(0,0,A_S)),tie=dict(E=(1e7,1e7,E_S*f_tie),nu=(0,0,0),G=1e7,a=(A_S,)*3))
    return m
REV=set()                                                                               # coils whose lengthwise force is reversed: they seat on the other cheek, and that cheek joins the model. Filled by quench_loads.py
def rects(bonded,banded=False):
    q=lambda i:(ST[i]['r_in'],ST[i]['r_out'],max(ST[i]['z1'],0.),ST[i]['z2']); R=[]
    for i in ('F_CENTRE',*(x for x in ('F_M1LAND','F_M2LAND') if x in ST),'F_THRUST','F_M3TUBE','F_M2IN','F_M1IN','S1_INFL','S1_TUBE','S1_OUTFL'): R.append((*q(i),'steel'))
    w=q('WEB'); R.append((*w,'web')); R.append((R_TIE-T_TIE/2,R_TIE+T_TIE/2,0.,w[2],'tie'))
    for n,i in (('M1','F_M1OUT'),('M2','F_M2OUT'),('M3','F_M3KEEP')):
        if n in REV: R.append((*q(i),'steel'))
    s=1e-3
    for n,end in (('M1',-1),('M2',-1),('M3',-1),('S1',1)):
        end=-end if n in REV else end
        r1,r2,z1,z2=q(n); 
        lo=r1 if bonded else r1-s; R+=[(lo,r2+s,z1-s,z1,None),(lo,r2+s,z2,z2+s,None),(r2,r2+s,z1,z2,None)]+([] if bonded else [(r1-s,r1,z1,z2,None)])        # 1 mm clearance all round, corners included: a shared corner node silently carried half the load
        R.append((r1,r2,z1-s,z1,'slip') if end<0 else (r1,r2,z2,z2+(s if n!='M3' else ST['F_M3KEEP']['z1']-z2),'slip'))
        R.append((r1,r2,z1,z2,'wind:'+n))
        if banded: R.append((r2,r2+BAND[n],z1,z2,'band'+n))
    return R
if __name__=='__main__': print('E r,theta,z GPa',Er/1e9,Et/1e9,Ez/1e9,'G',G/1e9,ALF,'tie smear',f_tie); [print(r) for r in rects(False)]
