"""The arithmetic behind hand.md: + - * /, square roots, logs, one arctangent. Elliptic integrals only through the
arithmetic-geometric mean, which is repeated averaging. Prints and writes hand.json."""
import sys, os, json; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/..')
from math import pi, sqrt, log, atan; from params import *
m0 = 4e-7*pi; C = coil_list(); o = {}; T = []
for n, (a, b, c, d, NI) in C:
    r, z = (a+b)/2, (c+d)/2; loop = lambda x, r=r, z=z, NI=NI: m0*NI*r*r/2/(r*r+(x-z)**2)**1.5
    T.append((n, NI, r, z, loop(0), m0*NI/(d-c)/2*(d/sqrt(r*r+d*d)-c/sqrt(r*r+c*c)), loop))
o['B0_one_loop_per_coil_T'] = sum(t[4] for t in T); o['B0_thin_solenoids_T'] = sum(t[5] for t in T)
def KE(k2):                                      # complete elliptic integrals by repeated averaging
    a, b, s, p = 1., sqrt(1-k2), k2/2, .5
    for _ in range(6): a, b, c = (a+b)/2, sqrt(a*b), (a-b)/2; p *= 2; s += p*c*c
    return pi/2/a, pi/2/a*(1-s)
def M(r, z, q, y): k2 = 4*r*q/((r+q)**2+(z-y)**2); K, E = KE(k2); k = sqrt(k2); return m0*sqrt(r*q)*((2/k-k)*K-2/k*E)
se = mu = 0
for i, (n, (a, b, c, d, NI)) in enumerate(C):
    r, z = T[i][2:4]; g = .2235*(b-a+d-c); se += .5*NI**2*m0*r*(log(8*r/g)-2)    # self: loop with the mean distance of a rectangle
    for t in T[i+1:]: mu += NI*t[1]*M(r, z, t[2], t[3])
o.update(energy_self_MJ=se/1e6, energy_mutual_MJ=mu/1e6, energy_MJ=(se+mu)/1e6)
i = [t[0] for t in T].index('M3+'); (a, b, c, d, NI) = C[i][1]; w, h = b-a, d-c; J = NI/w/h
o['M3_straight_bar_T'] = m0*J/pi*(h/4*log(1+4*w*w/h/h)+w*atan(h/2/w)); o['M3_curvature_T'] = m0*NI/4/pi/T[i][2]*(log(8*T[i][2]/(.2235*(w+h)))-1)
o['M3_other_coils_on_axis_T'] = sum(t[6](T[i][3]) for j, t in enumerate(T) if j != i); o['M3_peak_T'] = o['M3_straight_bar_T']+o['M3_curvature_T']+o['M3_other_coils_on_axis_T']
r, z = T[i][2:4]; o['M3_1mm_axial_gradient_ppm_at_22p5cm'] = m0*NI*r*r/2*(12*z*z-3*r*r)/(r*r+z*z)**3.5*1e-3*DSV/2/B0*1e6
o['field_of_1mm_shift_as_slope_mT_per_m'] = o['M3_1mm_axial_gradient_ppm_at_22p5cm']*B0*1e-6/(DSV/2)*1e3
json.dump(o, open(H+'/hand.json', 'w'), indent=1)
for t in T: print('| %s | %.0f | %.4f | %+.4f | %+.4f | %+.4f |'%t[:6])
print(json.dumps(o, indent=1))
