// The scanner's voice. Gradient waveform -> resonators fitted to the computed response of the tube (analysis/gradient/sound.json) -> your speaker.
/** one period of pressure (Pa) by the recurrence in analysis/gradient/sound.json; run twice so the loop starts in its steady state */
export function synth(D,k,fs,o={}){ const w=D.sequences[k],n=o.n||Math.round(w.period_ms*1e-3*fs),y=new Float64Array(n); for(const a of['X','Y','Z']){ const b=w['g'+a.toLowerCase()]; if(!b)continue; const sc=a==='Y'?(o.gy??w.gy_loop??1):1,P=w.period_ms,g=new Float64Array(n+1); for(let i=0,j=1,pt=-1;i<=n;i++){ const t=(i/fs*1e3)%P; if(t<pt)j=1; pt=t; while(j<b.length-1&&b[j][0]<t)j++; const p=b[j-1],q=b[j]; g[i]=sc*(q[0]===p[0]?q[1]:p[1]+(q[1]-p[1])*Math.max(0,Math.min(1,(t-p[0])/(q[0]-p[0])))); }
    for(const [f,z,A,ph] of D.axes[a].resonators){ if(f>fs*.48&&!o.all)continue; const lr=-2*Math.PI*f*z,li=2*Math.PI*f*Math.sqrt(1-z*z),e=Math.exp(lr/fs),er=e*Math.cos(li/fs),ei=e*Math.sin(li/fs),d=lr*lr+li*li,nr=er-1,Dr=(nr*lr+ei*li)/d,Di=(ei*lr-nr*li)/d,c=A*Math.cos(ph),s=-A*Math.sin(ph); let u=0,v=0; for(let m=o.once?1:0;m<2;m++)for(let i=0;i<n;i++){ const x=(g[i+1]-g[i])*fs/1000,nu=er*u-ei*v+Dr*x,nv=er*v+ei*u+Di*x; u=nu;v=nv; if(m)y[i]+=c*u+s*v; } } } return y; }
export class Sound {
  constructor(D){ this.D=D.sound; this.on=false; this.view='sagittal'; this.kind=this.kinds()[0]?.[0]; this.roaring=false; }
  kinds(){ const n={['spin_echo_'+(this.view||'sagittal')]:'This scan',fast_gradient_echo:'A fast scan',epi:'The fastest scan'}; return this.D?Object.keys(n).filter(k=>this.D.sequences[k]).map(k=>[k,n[k]]):[]; }
  /** the scan on screen has its own waveforms in each view */
  setView(v){ const own=/^spin_echo_/.test(this.kind); this.view=v; if(own)this.kind='spin_echo_'+v; }
  level(){ const w=this.D?.sequences[this.kind]; return w?Math.round(w.level.LAeq_dBA):null; }
  band(){ return Math.round(this.D?.band.two_sigma_dB||20); }
  ctx(){ this.c=this.c||new (window.AudioContext||window.webkitAudioContext)(); this.c.resume(); return this.c; }
  tick(){}
  render(k){ return synth(this.D,k,this.c.sampleRate); }
  play(k){ this.stopSrc(); const c=this.ctx(),y=this.render(k); let m=1e-12; for(const q of y)m=Math.max(m,Math.abs(q)); const b=c.createBuffer(1,y.length,c.sampleRate); b.copyToChannel(Float32Array.from(y,q=>q/m*.5),0); this.src=c.createBufferSource(); this.src.buffer=b; this.src.loop=true; this.g=c.createGain(); const ref=Math.max(...this.kinds().map(k=>this.D.sequences[k[0]].level.LAeq_dBA)); this.g.gain.setValueAtTime(0,c.currentTime); this.g.gain.linearRampToValueAtTime(Math.max(.12,10**((this.D.sequences[k].level.LAeq_dBA-ref)/40)),c.currentTime+.05); this.src.connect(this.g).connect(c.destination); this.src.start(); }
  toggle(k){ if(!this.D)return false; this.on=!this.on; this.on?this.play(k):this.stopSrc(); return this.on; }
  stopSrc(){ try{this.src?.stop();}catch{} this.src=null; }
  /** vent roar: plain filtered noise. Only its loudness is from the computed flow. */
  roar(on){ this.roaring=on; if(on&&!this.v){ const c=this.ctx(),b=c.createBuffer(1,c.sampleRate*2,c.sampleRate),d=b.getChannelData(0); let q=0; for(let i=0;i<d.length;i++){q=.93*q+.07*(Math.random()*2-1);d[i]=q*3;} const s=c.createBufferSource();s.buffer=b;s.loop=true;const f=c.createBiquadFilter();f.type='bandpass';f.frequency.value=420;f.Q.value=.35;this.v=c.createGain();this.v.gain.value=0;s.connect(f).connect(this.v).connect(c.destination);s.start();this.vf=f; } if(!on&&this.v)this.v.gain.value=0; return on; }
  vent(r){ if(this.roaring&&this.v){ this.v.gain.setTargetAtTime(Math.min(.8,r*.8),this.c.currentTime,.12); this.vf.frequency.setTargetAtTime(260+700*r,this.c.currentTime,.2); } }
  stop(){ this.on=false; this.stopSrc(); this.roar(false); }
}
