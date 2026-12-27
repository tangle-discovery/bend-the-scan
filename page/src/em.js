// Exact ring fields (complete elliptic integrals by arithmetic-geometric mean). Same formulas as analysis/em.py.
const MU0 = 4e-7*Math.PI;
export function ringB(a, r, dz, out) {            // out[0]=Br, out[1]=Bz per ampere
  r = Math.max(Math.abs(r), 1e-9);
  const p=(a+r)*(a+r)+dz*dz, q=(a-r)*(a-r)+dz*dz;
  let x=1, y=Math.sqrt(q/p), c2=1-y*y, sum=c2/2, f=0.5;
  for (let i=0;i<7 && Math.abs(x-y)>1e-13;i++){ const c=(x-y)/2, m=(x+y)/2; y=Math.sqrt(x*y); x=m; f*=2; sum+=f*c*c; }
  const K=Math.PI/2/x, E=K*(1-sum), c=MU0/(2*Math.PI*Math.sqrt(p));
  out[1]=c*(K+(a*a-r*r-dz*dz)/q*E); out[0]=c*dz/r*(-K+(a*a+r*r+dz*dz)/q*E);
}
const GX={2:[[-.5773502691896257,1],[.5773502691896257,1]],3:[[-.7745966692414834,5/9],[0,8/9],[.7745966692414834,5/9]],
 6:[[-.932469514203152,.171324492379170],[-.661209386466265,.360761573048139],[-.238619186083197,.467913934572691],[.238619186083197,.467913934572691],[.661209386466265,.360761573048139],[.932469514203152,.171324492379170]]};
export function nodes(c, nr=3, nz=6){ const o=[]; for(const [x,w] of GX[nr]) for(const [u,v] of GX[nz])
  o.push([(c.r1+c.r2)/2+(c.r2-c.r1)/2*x, (c.z1+c.z2)/2+(c.z2-c.z1)/2*u, c.NI*w*v/4]); return o; }
const t=[0,0];
/** Bz along the magnet axis at (x,y,z) from coil c, shifted by d={x,y,z} metres and tilted by d.t rad about the x axis */
export function coilBz(c, nd, d, x, y, z){
  const zc=(c.z1+c.z2)/2; let X=x-(d?.x||0), Y=y-(d?.y||0), Z=z-(d?.z||0)-zc;
  const s=Math.sin(d?.t||0), k=Math.cos(d?.t||0); const Y2=k*Y+s*Z, Z2=-s*Y+k*Z; const r=Math.hypot(X,Y2);
  let br=0,bz=0; for(const n of nd){ ringB(n[0], r, Z2+zc-n[1], t); br+=n[2]*t[0]; bz+=n[2]*t[1]; }
  return k*bz + s*(r>1e-9? br*Y2/r : 0);
}
export function coilBrz(c, nd, r, z){ let br=0,bz=0; for(const n of nd){ ringB(n[0], r, z-n[1], t); br+=n[2]*t[0]; bz+=n[2]*t[1]; } return [br,bz]; }
