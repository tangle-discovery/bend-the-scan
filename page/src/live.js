// The whole scan in one animation frame. The same signal equation as scan.js, summed by a type-1 non-uniform FFT:
// spread every spin on a 2x fine grid with a compact kernel, FFT, divide by the kernel's own transform. Then an ordinary inverse FFT makes the picture.
import { fft, N, GAM } from './scan.js';
const M=2*N, W=5, B=2.30*W;
const psi=z=>{ const a=1-(2*z/W)**2; return a<=0?0:Math.exp(B*(Math.sqrt(a)-1)); };
const hat=new Float64Array(N); for(let k=0;k<N;k++){ let s=0; const n=400; for(let i=0;i<n;i++){ const z=((i+.5)/n-.5)*W; s+=psi(z)*Math.cos(2*Math.PI*(k-N/2)*z/M)*W/n; } hat[k]=s; }
const TAB=2048, tab=new Float64Array(TAB+2); for(let i=0;i<=TAB+1;i++) tab[i]=psi(i/TAB*W/2);
export class Live {
  constructor(){ this.a=new Float64Array(M*M); this.b=new Float64Array(M*M); this.kr=new Float64Array(N*N); this.ki=new Float64Array(N*N); this.wx=new Float64Array(W); this.wy=new Float64Array(W); this.img=new Float32Array(M*M); }
  /** gu,gv: apparent positions (m); dB: field error (T); w weights. Signals beyond the field of view along the readout are cut by the receiver's filter. */
  kspace(gu,gv,dB,w,fov,G){ const {a,b,wx,wy}=this; a.fill(0); b.fill(0); const n=w.length,s=M/fov;
    for(let j=0;j<n;j++){ const U=gu[j]+dB[j]/G; if(U<-fov/2||U>=fov/2)continue; const x=U*s+M,y=gv[j]*s+M, i0=Math.ceil(x-W/2),k0=Math.ceil(y-W/2);
      for(let q=0;q<W;q++){ let z=Math.abs(x-i0-q)*2/W*TAB,i=z|0; wx[q]=i>TAB?0:tab[i]+(tab[i+1]-tab[i])*(z-i); z=Math.abs(y-k0-q)*2/W*TAB; i=z|0; wy[q]=i>TAB?0:(tab[i]+(tab[i+1]-tab[i])*(z-i))*w[j]; }
      for(let q=0;q<W;q++){ const r=((k0+q)%M)*M,c=wy[q]; for(let p=0;p<W;p++) a[r+(i0+p)%M]+=c*wx[p]; } }
    for(let r=0;r<M;r++) fft(a,b,M,r*M,1,false); for(let c=0;c<M;c++) if(c<N/2||c>=M-N/2) fft(a,b,M,c,M,false);
    for(let l=0;l<N;l++)for(let i=0;i<N;i++){ const q=((l-N/2+M)%M)*M+(i-N/2+M)%M,h=hat[l]*hat[i]; this.kr[l*N+i]=a[q]/h; this.ki[l*N+i]=b[q]/h; } return this; }
  addNoise(s){ if(!s)return; for(let i=0;i<N*N;i++){ const g=s*Math.sqrt(-2*Math.log(1-Math.random())),h=6.283185*Math.random(); this.kr[i]+=g*Math.cos(h); this.ki[i]+=g*Math.sin(h);} }
  image(){ const {a,b,img}=this; a.fill(0); b.fill(0); for(let l=0;l<N;l++)for(let i=0;i<N;i++){ const q=((l-N/2+M)%M)*M+(i-N/2+M)%M; a[q]=this.kr[l*N+i]; b[q]=this.ki[l*N+i]; }
    for(let r=0;r<M;r++) if(r<N/2||r>=M-N/2) fft(a,b,M,r*M,1,true); for(let c=0;c<M;c++) fft(a,b,M,c,M,true);
    for(let v=0;v<M;v++)for(let u=0;u<M;u++){ const q=((v+N)%M)*M+(u+N)%M; img[v*M+u]=Math.sqrt(a[q]*a[q]+b[q]*b[q])/(N*N); } return img; }
}
export { GAM };
