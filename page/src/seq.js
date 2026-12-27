// Spin-echo timing built from the gradient set's own limits. ms and mT/m.
export function spinEcho(G,fov,N,lim,contrast){
  const gam=42.577478518, T=N/(gam*G*1e3*fov)*1e3;           // ADC ms: N/(gamma G FOV)
  const sr=lim.slew, r=g=>Math.max(.2,Math.abs(g)/sr);        // mT/m over T/m/s = ms
  const gs=2/(gam*1e3)/0.005*1e3;                             // 2 kHz pulse, 5 mm slice
  const te=Math.max(contrast==='T2'?90:15, T+8), trr=contrast==='T2'?4000:500;
  const rf=3, t0=.6, c90=t0+rf/2, c180=c90+te/2, echo=c90+te, rr=r(G), rs=r(gs);
  const pre=1.4, aPre=(G*(T+rr)/2)/pre, aPh=(N/2)/(gam*fov*1.2);
  const Gx=[[0,0],[c90+rf/2+.2,0],[c90+rf/2+.2+rr,aPre],[c90+rf/2+.2+pre,aPre],[c90+rf/2+.2+pre+rr,0],[echo-T/2-rr,0],[echo-T/2,G],[echo+T/2,G],[echo+T/2+rr,0]];
  const a=c90+rf/2+.2, Gy=[[0,0],[a,0],[a+.2,1],[a+1.2,1],[a+1.4,0]];
  const Gz=[[0,0],[c90-rf/2-rs>0?c90-rf/2-rs:0,0],[c90-rf/2,gs],[c90+rf/2,gs],[c90+rf/2+2*rs,-gs],[c90+rf/2+rs+rf/2,-gs],[c90+rf/2+2*rs+rf/2,0],[c180-rf/2-rs,0],[c180-rf/2,gs],[c180+rf/2,gs],[c180+rf/2+rs,0]];
  const end=echo+T/2+rr+1; for(const g of[Gx,Gy,Gz]) g.push([end,0]);
  const rms=w=>{ let a=0; for(let i=0;i<400;i++)a+=at(w,end*(i+.5)/400)**2; return Math.sqrt(a/400); };
  return {rms:[rms(Gx),rms(Gz)],T,te,tr:trr,end,c90,c180,echo,rf,Gx,Gy,Gz,phMax:aPh,adc:[echo-T/2,echo+T/2],bwpp:1e3/T};
}
export function at(w,t){ for(let i=1;i<w.length;i++) if(t<=w[i][0]){ const [a,b]=w[i-1],[c,d]=w[i]; return c===a?d:b+(d-b)*(t-a)/(c-a);} return 0; }
export function rfAt(s,t){ const f=(c,a)=>{const x=(t-c)/(s.rf/2); return Math.abs(x)>1?0:a*(x?Math.sin(3*Math.PI*x)/(3*Math.PI*x):1)*(.54+.46*Math.cos(Math.PI*x));}; return f(s.c90,.5)+f(s.c180,1); }
/** cumulative k (cycles/m) with the 180 flipping its sign; returns {kx,ky (fraction of max line), tOff ms} */
export function kAt(s,t){ let kx=0,ky=0,toff=0; const n=160,h=t/n,g=42.577478518; for(let i=0;i<n;i++){ const x=(i+.5)*h; if(x<s.c90)continue; const f=x>s.c180&&x-h<=s.c180; if(f){kx=-kx;ky=-ky;toff=-toff;} kx+=g*at(s.Gx,x)*h; ky+=at(s.Gy,x)*h/1.2; toff+=h; } return {kx,ky,toff}; }
