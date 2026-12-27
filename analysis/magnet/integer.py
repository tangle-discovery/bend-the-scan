"""Round the continuous optimum to whole turns; re-solve positions and current for each rounding."""
import sys; sys.path[:0]=['analysis','analysis/magnet']
import numpy as np, itertools, json; from multiprocessing import Pool; from scipy.optimize import least_squares
from search import coils; from nl import PR,PZ,pp; from em import *
L=(12,16,36,26,8); R=(.521,.520,.498)
def solve(N):
    X=lambda y: np.r_[N,y[:4],R,y[4]]
    def res(y):
        c=coils(X(y),L); p=zonal(c,14,.25,5,8)/1.5e-6; br,bz=field(c,PR,PZ,2,3)
        return np.r_[(p[0]-1e6)/100,p[2:9:2]*2,p[10],p[12]*.7,np.maximum(0,np.hypot(br,bz)-4.8e-4)*6e5]
    r=least_squares(res,[.094,.309,.649,.601,380/450],x_scale=[.05]*4+[1],max_nfev=15)
    y=np.r_[np.round(r.x[:4],5),r.x[4]]; c=coils(X(y),L); y[4]*=1.5/zonal(c,2,.25)[0]; c=coils(X(y),L)
    br,bz=field(c,PR,PZ,3,4); p=zonal(c,16,.25)/1.5e-6
    return pp(c,.225),pp(c,.25),np.hypot(br,bz).max(),N,y.tolist(),p[2:15:2].round(2).tolist()
if __name__=='__main__':
    J=list(itertools.product((67,68,69,70,71),(74,75,76),(76,77,78),(61,62,63,64),(25,26,27)))
    with Pool(7) as p: o=p.map(solve,J,chunksize=4)
    o=[q for q in o if q[2]<4.98e-4]; o.sort(key=lambda q:q[0]+.3*q[1])
    for q in o[:8]: print(q)
    json.dump(o[0],open('analysis/magnet/integer_best.json','w'))
