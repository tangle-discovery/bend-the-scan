// The scan: one k-space line per repetition, summed over every spin in the slice.
// S(kx,ky) = sum_j w_j exp(-2 pi i [ kx*gx(r_j) + ky*gy(r_j) + gamma*dB(r_j)*t(kx) ])      then a plain inverse FFT.
export const GAM=42.577478518e6; export const N=128;
const TW={}; const tw=n=>TW[n]||(TW[n]=(()=>{ const c=new Float64Array(n/2),s=new Float64Array(n/2),r=new Uint16Array(n); for(let i=0;i<n/2;i++){c[i]=Math.cos(2*Math.PI*i/n);s[i]=Math.sin(2*Math.PI*i/n);} for(let i=1,j=0;i<n;i++){ let b=n>>1; for(;j&b;b>>=1)j^=b; j^=b; r[i]=j; } return {c,s,r}; })());
export function fft(re,im,n,off,st,inv){ const {c,s,r}=tw(n),sg=inv?1:-1; for(let i=1;i<n;i++){ const j=r[i]; if(i<j){ const a=off+i*st,b=off+j*st; let t=re[a];re[a]=re[b];re[b]=t;t=im[a];im[a]=im[b];im[b]=t; } }
  for(let L=2;L<=n;L<<=1){ const h=L>>1,q=n/L,hs=h*st; for(let k=0;k<h;k++){ const wr=c[k*q],wi=sg*s[k*q]; for(let i=k;i<n;i+=L){ const a=off+i*st,b=a+hs,xr=re[b]*wr-im[b]*wi,xi=re[b]*wi+im[b]*wr; re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi; } } } }
export class Scan {
  constructor(){ this.S=[new Float64Array(N*N),new Float64Array(N*N)]; this.have=new Uint8Array(N); this.noise=0; }
  /** spins: {u,v (true position, m), gu,gv (what the gradients say the position is, m), dB (T), w} ; fov m ; G T/m */
  setup(sp,fov,G){ this.sp=sp; this.fov=fov; this.G=G; const n=sp.w.length; this.dt=1/(GAM*G*fov); this.cr=new Float64Array(n); this.ci=new Float64Array(n);
    this.er=new Float64Array(n); this.ei=new Float64Array(n);
    for(let j=0;j<n;j++){ const p=-2*Math.PI*(sp.gu[j]/fov + GAM*sp.dB[j]*this.dt); const d=sp.r2?Math.exp(-this.dt*sp.r2[j]):1; this.er[j]=d*Math.cos(p); this.ei[j]=d*Math.sin(p); } }
  clear(){ this.S[0].fill(0); this.S[1].fill(0); this.have.fill(0); }
  line(m){ const {sp,fov,er,ei,cr,ci}=this, n=sp.w.length, H=N/2, ky=(m-H)/fov, R=this.S[0], I=this.S[1];
    for(let j=0;j<n;j++){ const p=-2*Math.PI*(ky*sp.gv[j] - H*(sp.gu[j]/fov+GAM*sp.dB[j]*this.dt)); const w=sp.w[j]*(sp.r2?Math.exp(H*this.dt*sp.r2[j]):1); cr[j]=w*Math.cos(p); ci[j]=w*Math.sin(p); }
    for(let q=0;q<N;q++){ let a=0,b=0; for(let j=0;j<n;j++){ const x=cr[j],y=ci[j]; a+=x; b+=y; cr[j]=x*er[j]-y*ei[j]; ci[j]=x*ei[j]+y*er[j]; }
      if(this.noise){ const g=this.noise*Math.sqrt(-2*Math.log(1-Math.random())), h=2*Math.PI*Math.random(); a+=g*Math.cos(h); b+=g*Math.sin(h);} R[m*N+q]=a; I[m*N+q]=b; }
    this.have[m]=1; }
  /** zero-filled 2x magnitude image, M x M, row 0 = most negative v */
  image(M=256){ const re=this.re||(this.re=new Float64Array(M*M)), im=this.im||(this.im=new Float64Array(M*M)), H=N/2; re.fill(0);im.fill(0);
    for(let m=0;m<N;m++) if(this.have[m]) for(let q=0;q<N;q++){ const r=((m-H+M)%M)*M+((q-H+M)%M); re[r]=this.S[0][m*N+q]; im[r]=this.S[1][m*N+q]; }
    for(let i=0;i<M;i++) if(i<H||i>=M-H) fft(re,im,M,i*M,1,true); for(let i=0;i<M;i++) fft(re,im,M,i,M,true);
    const o=new Float32Array(M*M); for(let v=0;v<M;v++) for(let u=0;u<M;u++){ const s=((v+M/2)%M)*M+((u+M/2)%M); o[v*M+u]=Math.hypot(re[s],im[s])/(N*N); } return o; }
}
/** where each true pixel was put by the curved gradients, and the local area factor (Jacobian) that restores brightness */
export function unwarpMap(M,fov,map){ const X=new Float32Array(M*M),Y=new Float32Array(M*M),J=new Float32Array(M*M); for(let v=0;v<M;v++)for(let u=0;u<M;u++){ const p=map((u-M/2)/M*fov,(v-M/2)/M*fov),k=v*M+u; X[k]=p[0]/fov*M+M/2; Y[k]=p[1]/fov*M+M/2; }
  for(let v=1;v<M-1;v++)for(let u=1;u<M-1;u++){ const k=v*M+u; J[k]=Math.abs((X[k+1]-X[k-1])*(Y[k+M]-Y[k-M])-(X[k+M]-X[k-M])*(Y[k+1]-Y[k-1]))/4; } return {M,X,Y,J}; }
export function unwarp(img,{M,X,Y,J}){ const o=new Float32Array(M*M); for(let q=0;q<M*M;q++){ const x=X[q],y=Y[q],i=Math.floor(x),j=Math.floor(y),a=x-i,b=y-j; if(i<0||j<0||i>M-2||j>M-2)continue; const k=j*M+i; o[q]=((img[k]*(1-a)+img[k+1]*a)*(1-b)+(img[k+M]*(1-a)+img[k+M+1]*a)*b)*J[q]; } return o; }
