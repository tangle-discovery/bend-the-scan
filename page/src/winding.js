/* One real coil, close enough to see how it is wound, at its true place. Metres.
   FROM THE FILES (through D, so remixes work): coil radii and ends, turns and layers, wire pitch; bare wire, copper ratio, wire length and
   pieces (part card, cad/winding_sheet.py rule); steel pocket and keeper outlines, 1 mm glass liner, two heater foils, band build (D.model); step and climb (winding sheet);
   55 filaments, a published catalogue wire of this class (refs/published.json nbti_wic_wst), their size computed from copper ratio and wire size.
   DRAWN BY EYE: where the coil is cut open and how wide each step is, colours, resin and its puddles, the round 1.0 mm core in its groove, scratches, the uneven turns,
   where round the ring the top layer steps, the bends of the lead, the opened joint's size and place: here it sits on the cheek, not in the joint block.
   STEPS AND CLIMBS follow cad/winding_sheet.py: all turns of a layer step in one place (the old rule, 15 degrees further per turn, would put two wires in one slot), the climb comes
   just after, and each layer steps some 25 degrees behind the one under it. Pass D.winding = cad/export/winding_sheet.json to take the lengths from the file; else its rule is worked out here. */
import * as THREE from 'three';
const PI=Math.PI, RAD=PI/180, FIL=55;

// ---- shaders
const COMMON=`
precision highp float; precision highp int;
float h1(float p){ p=fract(p*.1031); p*=p+33.33; p*=p+p; return fract(p); }
float h2(vec2 p){ vec3 q=fract(vec3(p.xyx)*.1031); q+=dot(q,q.yzx+33.33); return fract((q.x+q.y)*q.z); }
float no(vec2 p){ vec2 i=floor(p),f=fract(p); f=f*f*(3.-2.*f); return mix(mix(h2(i),h2(i+vec2(1,0)),f.x),mix(h2(i+vec2(0,1)),h2(i+vec2(1,1)),f.x),f.y); }
uniform float uC[16]; uniform float uJ,uJw;  // cut angles; where the second layer steps sideways, and over what angle
float jog(float t,float a){ return smoothstep(a+uJw,a,t); }`;
// a tiny studio, computed: one long lamp that draws a bright bar across all the wires, and soft cards.
const nrm=a=>{ const l=Math.hypot(...a); return a.map(x=>x/l); }, crs=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]], v3=a=>'vec3('+a.map(x=>x.toFixed(4)).join(',')+')';
const lamp=(L,A,w,h,c)=>{ L=nrm(L); const V=nrm(crs(A,L)),U=crs(L,V); return `c+=${v3(c)}*box(d,${v3(L)},${v3(V)},${v3(U)},vec2(${w.toFixed(3)},${h.toFixed(3)}),r);`; };
const LIGHT=`
uniform float uFoc,uAp; uniform vec3 uK,uKV,uKU;
float box(vec3 d,vec3 L,vec3 V,vec3 U,vec2 s,float r){ float k=dot(d,L); vec2 p=abs(vec2(dot(d,V),dot(d,U))/max(k,.02))-s; float w=.04+r*1.1; vec2 q=smoothstep(vec2(w),vec2(-w),p); return q.x*q.y*smoothstep(.0,.25,k); }
vec3 key(vec3 d,float r){ float u=d.y*.5+.5; vec3 c=mix(vec3(.016,.020,.030),vec3(.060,.078,.110),u*u);
  c+=vec3(4.3,3.85,3.3)*box(d,uK,uKV,uKU,vec2(1.1,.10),r)+vec3(.16,.16,.17)*box(d,uK,uKV,uKU,vec2(1.3,.55),min(r,.5)+.3);
  ${lamp([.80,.34,.50],[0,1,0],.30,.75,[1.45,1.2,.98])}
  return c; }
vec3 env(vec3 d,float r){ vec3 c=key(d,r); ${lamp([.74,-.36,-.56],[0,1,0],.62,.40,[1.4,1.29,1.17])} ${lamp([-.42,-.40,.82],[0,1,0],1.0,.34,[.42,.41,.43])} ${lamp([-.62,.22,-.75],[0,1,0],.8,.10,[.40,.62,1.05])} ${lamp([-.88,.12,.30],[0,1,0],.7,.5,[.42,.38,.36])}
  return c; }
vec3 irr(vec3 n,float sh){ return vec3(.060,.072,.095)+vec3(.045,.055,.075)*n.y+vec3(.98,.90,.78)*(.72*sh*max(dot(n,vec3(-.4,.84,.366)),0.))+vec3(.36,.31,.26)*max(dot(n,vec3(.78,.34,.52)),0.)+vec3(.10,.10,.11)*max(n.z,0.); }
float blur(float px){ float d=gl_FragCoord.w>0.?1./gl_FragCoord.w:1.; float b=uAp*max(abs(d-uFoc)-uFoc*.05,0.)/max(uFoc,.001); return sqrt(px*px+b*b); }  // out of focus
vec3 metal(vec3 n,vec3 v,vec3 t,vec3 col,float r,float an,float ao,float sh){ vec3 b=cross(n,t)*an; vec3 c=vec3(0.);
  c+=env(reflect(-v,n),r)*.50; c+=(key(reflect(-v,normalize(n+b)),r)+key(reflect(-v,normalize(n-b)),r))*.30;
  float f=pow(1.-max(dot(n,v),0.),5.); return c*mix(col,vec3(1.),f*.6)*ao*mix(.35,1.,sh)+col*irr(n,sh)*.26*ao; }
vec3 coat(vec3 n,vec3 v,float r){ float f=.045+.955*pow(1.-max(dot(n,v),0.),5.); vec3 d=reflect(-v,n); return (env(d,r)+vec3(14.,12.6,10.8)*box(d,uK,uKV,uKU,vec2(.75,.045),r*.6))*f; }
vec3 weave(vec2 p,float px,out vec2 tilt){ vec2 q=p/.55,i=floor(q),f=fract(q)-.5; float o=mod(i.x+i.y,2.); float w=1.-smoothstep(.12,.45,px/.55); vec2 g=o>.5?f:f.yx; // plain weave: over, under
  float hgt=cos(g.x*3.14)*sqrt(max(0.,1.-3.2*g.y*g.y)); vec2 t=vec2(sin(g.x*3.14)*.5,g.y*1.5); tilt=(o>.5?t:t.yx)*w*.36; float s=no(vec2(g.y*22.,(i.x+i.y*7.)*3.+g.x)); return vec3(mix(.82,.45+.6*hgt+.14*s*w,w)); }
vec3 aces(vec3 c){ return clamp((c*(2.51*c+.03))/(c*(2.43*c+.59)+.14),0.,1.); }
vec3 ink(vec3 c){ c*=.92; float p=max(c.r,max(c.g,c.b))+1e-4; return mix(aces(c),c/p*aces(vec3(p)).x,.45); }
varying vec3 vP,vN,vT;`;
const OUT=`gl_FragColor=vec4(ink(c),1.);
#include <colorspace_fragment>`;
const FRAME=`vec3 up=vec3(cos(th),sin(th),0.), rt=vec3(sin(th),-cos(th),0.);`;
const PUT=`vec4 w=modelMatrix*vec4(P,1.); vP=w.xyz; vN=normalize(mat3(modelMatrix)*N); vT=normalize(mat3(modelMatrix)*T); gl_Position=projectionMatrix*viewMatrix*w;`;

// every exposed wire: a flat ribbon; round corners are per pixel and fade before they shimmer
const WIRE_V=COMMON+`
attribute vec4 iA,iB,iC; uniform vec4 uP; // pitch z, pitch r, bare z, bare r
varying vec3 vP,vN,vT; varying vec4 vQ,vB; flat varying vec3 vI;
void main(){ float th=mix(uC[int(iA.z)],uC[int(iA.w)],position.z); ${FRAME}
  float r=iA.x,z=iA.y,ty=iC.x,E=iC.y,S=iC.z; bool side=iC.w>.5; float p=side?uP.y:uP.x;
  float s=th*r*1000.;
  if(ty>.5&&ty<1.5) z+=S*uP.x*jog(th,E);
  if(ty>1.5&&ty<2.5){ float k=clamp((S-th)/(S-E),0.,1.); r-=uP.y*(1.-k*k*(3.-2.*k)); }
  if(ty>2.5&&ty<3.5){ float k=jog(th,S); z-=uP.x*k; r-=.0003*k; }
  if(ty>3.5&&ty<4.5){ float k=smoothstep(E-uJw,E,th); z-=uP.x*k; r-=.0003*k; }
  if(!side){ float sd=iB.y; r+=.00002*(no(vec2(s*.02,sd*91.))-.5); z+=.00003*(no(vec2(s*.013,sd*57.))-.5); if(sd>.965) r+=.00016*smoothstep(.35,.8,no(vec2(s*.018,sd*400.)))*smoothstep(.0,.03,th-uC[int(iA.w)]); }
  float far=smoothstep(.7,1.5,distance(cameraPosition,(modelMatrix*vec4(up*r,1.)).xyz)),a=position.x*p*(1.+.08*far),d=position.y*(side?.00013:.00026)*(1.-far); vec3 N,B,P;
  if(side){ N=vec3(0,0,1); B=up; P=up*(r+a)+vec3(0,0,z-d); } else { N=up; B=vec3(0,0,1); P=up*(r-d)+vec3(0,0,z+a); }
  vec3 T=rt; if(ty>.5&&ty<1.5) T=normalize(rt*r-vec3(0,0,S*uP.x*(jog(th+.002,E)-jog(th-.002,E))/.004)); vB=vec4(normalize(mat3(modelMatrix)*B),side?(r+a)*1000.:z*1000.); vQ=vec4(position.x,s,(uC[int(iA.z)]-th)*r*1000.,(th-uC[int(iA.w)])*r*1000.); vI=iB.xyz; ${PUT} }`;
const WIRE_F=COMMON+LIGHT+`
uniform vec4 uP; varying vec4 vQ,vB; flat varying vec3 vI;
float film(vec2 p,float d){ float e=7.+15.*no(p*.13)+5.*no(p*.5)-d; vec2 i=floor(p/24.),q=fract(p/24.)*24.-12.-(vec2(h2(i),h2(i+3.))-.5)*9.; float h=h2(i+9.); float drop=h<.4?(1.2+h*8.-length(q*vec2(1.,.62))+(no(p*.45)-.5)*1.6):-1.; return max(e,drop); }
void main(){ bool side=vI.x>9.5; float kind=side?vI.x-10.:vI.x; float pit=(side?uP.y:uP.x)*1e3, half_=(side?uP.w:uP.z)*500.; float x=vQ.x*pit,a=abs(x),px=blur(max(fwidth(x),1e-4));
  vec3 v=normalize(cameraPosition-vP),n0=normalize(vN),b=normalize(vB.xyz),t=normalize(vT); float fade=1.-smoothstep(.11,.40,px/pit*(side?1.35:1.));
  float rc=.30,q=clamp((a-(half_-rc))/rc,0.,1.); float m=mix(half_*2./pit-.06,1.-smoothstep(half_-px*.7,half_+px*.7,a),fade); q*=q; q=(q*.90+a/half_*.085)*fade*sign(x);
  float s1=smoothstep(.10,.025,px),s2=smoothstep(.35,.08,px),run=(no(vec2((vB.w+(side?0.:x))*.8,vQ.y*.0015))-.5)*smoothstep(1.4,.6,px)*smoothstep(.1,.5,px); float sd=vI.y*517.;
  float l1=no(vec2(x*46.+sd,vQ.y*.05))-.5,l2=no(vec2(x*13.+sd*3.,vQ.y*.02+sd))-.5; float tl=l1*.20*s1+l2*.16*s2+(h1(sd)-.5)*.07*fade+run*.08;
  vec3 n=normalize(n0*sqrt(max(.05,1.-q*q))+b*(q+tl)+t*(no(vec2(vQ.y*.35,sd))-.5)*.03*fade);
  float H=vI.z,d=vQ.z; float ao=mix(.30,1.,smoothstep(-.3,H*.8+1.,d)),sh=mix(.12,1.,smoothstep(H*.35,H*.75+.8,d)); if(side){ ao=1.; sh=1.; }
  ao*=mix(1.,mix(1.,.45,smoothstep(half_-.35,half_,a)),fade);
  float tone=(h1(sd+3.)-.5)*fade; vec3 c;
  vec2 p=vec2(vB.w+(side?0.:x),vQ.y);
  float wet=1.,g1=0.,g2=0.,f_=smoothstep(.22,.06,px); if(!side){ float e=film(p,d),w=clamp(e/1.5,0.,1.); wet=w*w*(3.-2.*w); vec2 X=dFdx(p),Y=dFdy(p); float D=X.x*Y.y-X.y*Y.x,k=w*(1.-w)*3.2*f_/(abs(D)>1e-9?D:1e9); float wx=dFdx(e),wy=dFdy(e); g2=clamp((wx*Y.y-wy*X.y)*k,-.7,.7); g1=clamp((wx*Y.x-wy*X.x)*k,-.7,.7); }
  if(kind<.5){ vec3 cu=mix(vec3(.80,.275,.125),vec3(.86,.345,.175),h1(sd+9.)); cu*=1.+tone*.34; cu=mix(cu,vec3(.60,.20,.095),smoothstep(.55,.95,no(vec2(vQ.y*.03+sd,x*.4)))*.25*fade); cu*=(1.+l2*.10*s2)*(1.+run*.7);
    c=metal(n,v,t,cu,.05+.15*(1.-s1),.17,ao,sh); }
  else if(kind<1.5){ vec2 tw; vec3 w=weave(vec2(x,vQ.y),px,tw); c=vec3(.50,.54,.32)*w*irr(normalize(n0+b*tw.x+t*tw.y),sh)*ao*1.2; m=1.; wet=max(wet,.6); }
  else c=metal(n,v,t,vec3(.60,.61,.62)*(1.+tone*.2),.14,.16,ao,sh);
  vec3 am=vec3(.52,.235,.045); vec3 gap=am*irr(n0,sh)*ao*.55; c=mix(gap,c,m);
  c*=mix(vec3(1.),vec3(.92,.60,.27),wet*(side?.3:.55));  // light goes through the resin twice
  vec3 nc=normalize(n0-(b*g2-t*g1)*.6+b*q*.22+(b*(no(p*.33)-.5)+t*(no(p*.29+9.)-.5))*.055);
  c+=coat(nc,v,.02+.03*(1.-wet))*mix((1.-m)*ao,(.35+.65*ao)*mix(.35,1.,sh),wet);
  ${OUT} }`;

// the cut face: wire ends drawn per pixel, sharp down to one filament
const CAP_V=COMMON+`
attribute vec4 aG,aK; varying vec3 vP,vN,vT; varying vec4 vG,vK; varying vec3 vL;
void main(){ float th=uC[int(aK.x)]; ${FRAME} vec3 P=up*position.x+vec3(0,0,position.y)+rt*position.z,N=rt*aK.y,T=vec3(0,0,1); vG=aG; vK=aK; vL=vec3(position.x,position.y,jog(th,uJ)); ${PUT} }`;
const CAP_F=COMMON+LIGHT+`
uniform vec4 uP,uG; uniform float uFil,uTop; varying vec4 vG,vK; varying vec3 vL;
void main(){ vec3 v=normalize(cameraPosition-vP),n0=normalize(vN),z=normalize(vT),u=cross(z,n0)*vK.y; float band=vK.z; vec2 pit=vG.zw*1e3; vec2 g=vec2(vL.y-vG.y,vL.x-vG.x)*1e3/pit; float L=floor(g.y)+1.;
  if(band<.5&&L==uTop-1.) g.x-=vL.z; float S=floor(g.x)+1.; vec2 e=(fract(g)-.5)*pit; float px=blur(max(length(fwidth(vL.xy))*710.,1e-5)); vec2 id=vec2(S,L+band*50.);
  bool gl=band<.5&&L==uTop-1.&&(S>uG.x-.5||S<.5);
  float f1=1.-smoothstep(.10,.40,px/pit.y); vec2 hs=band>.5?pit*.5-vec2(.05,.05):uP.zw*500.; float rc=band>.5?.12:.24; e-=(vec2(h2(id),h2(id+7.))-.5)*.05*f1;
  vec2 q=abs(e)-hs+rc; float D=length(max(q,0.))+min(max(q.x,q.y),0.)-rc; float m=mix(4.*hs.x*hs.y/(pit.x*pit.y),1.-smoothstep(-px*.6,px*.6,D),f1);
  float sc=smoothstep(.09,.02,px); vec2 rp=vec2(vL.y,vL.x)*1e3; rp=mat2(.94,.34,-.34,.94)*rp; float l=(no(vec2(rp.x*.7,rp.y*34.))-.5)*sc+(no(vec2(rp.y*.4,rp.x*14.))-.5)*.5*smoothstep(.25,.06,px);
  vec2 tl=(vec2(h2(id+3.),h2(id+11.))-.5)*.05*f1; vec3 n=normalize(n0+z*(tl.x+l*.03)+u*(tl.y+l*.06)); n=normalize(n+(z*e.x/hs.x+u*e.y/hs.y)*smoothstep(-.13,0.,D)*.35*f1);
  float dn=smoothstep(0.,14.,(uG.z-vL.x)*1e3); float ao=mix(1.,.62,dn),sh=.8; vec3 c;
  vec3 cu=mix(vec3(.84,.31,.15),vec3(.89,.385,.20),h2(id+5.))*(1.+(h2(id+2.)-.5)*.22*f1)*(1.+l*.16);
  if(band>.5) c=metal(n,v,z,vec3(.62,.63,.64)*(1.+(h2(id)-.5)*.2),.16,.05,ao,sh);
  else { float ds=length(e-vec2(0.,-.12)),R=.5; float gro=e.y<-.12?abs(e.x)-R-.035:ds-R-.035; float f2=1.-smoothstep(.07,.30,px);
    vec3 col=cu; float ro=.16; float mg=mix(.33,1.-smoothstep(-px,px,gro),f2); col=mix(col,vec3(.60,.61,.62),mg);
    float ms=mix(.29,1.-smoothstep(-px,px,ds-R),f2); col=mix(col,vec3(.82,.36,.215),ms);
    vec2 h=(e-vec2(0.,-.12)); float A=uFil*1.27; float an=.5+h2(id+21.)*1.; h=mat2(cos(an),sin(an),-sin(an),cos(an))*h; // 55 = five hexagon rings without their six corners
    vec2 ax=vec2(h.x-h.y*.57735,h.y*1.1547)/A; vec2 fl=floor(ax),fr=ax-fl; float bd=9.; vec2 bo=vec2(0.); for(int i=0;i<4;i++){ vec2 o=vec2(float(i-(i/2)*2),float(i/2)); vec2 w=fl+o; vec2 k=vec2((w.x+w.y*.5)*A,w.y*.8660*A)-h; float dd=length(k); if(dd<bd){bd=dd;bo=w;} }
    float hx=max(abs(bo.x),max(abs(bo.y),abs(bo.x+bo.y))); bool in_=hx<4.5&&!(hx>3.5&&(bo.x==0.||bo.y==0.||bo.x+bo.y==0.)); float f3=1.-smoothstep(.03,.14,px); float cor=1.-smoothstep(-px,px,ds-.43);
    float mf=mix(.46*cor,in_?1.-smoothstep(-px*.7,px*.7,bd-uFil*.5):0.,f3); col=mix(col,vec3(.235,.25,.29),mf); ro=mix(ro,.24,mf);
    float dk=(1.-smoothstep(0.,.022+px,abs(ds-R)))*.4+(1.-smoothstep(0.,.02+px,abs(gro)))*.35; col*=1.-dk*f2*f2;
    n=normalize(n+(z*(h2(bo+id)-.5)+u*(h2(bo+id*3.)-.5))*.12*mf*f3);
    c=metal(n,v,u,col,ro,.06,ao,sh); }
  if(gl){ float la=.75+.25*sin(e.y*38.)*(1.-smoothstep(.03,.12,px)); c=vec3(.60,.64,.42)*la*irr(n0,sh)*ao*1.2; m=1.-smoothstep(-px,px,abs(e.y)-pit.y*.5+.02); }
  vec3 rs=vec3(.95,.40,.055)*(irr(n0,sh)*1.1+.07)*ao; c=mix(rs,c,m);
  c+=coat(normalize(n0+(z*(no(rp*.21)-.5)+u*(no(rp*.19+5.)-.5))*.09),v,.04)*mix(1.1,.4,m);
  ${OUT} }`;

const SOL_V=COMMON+`
attribute vec3 aN; attribute vec4 aC,aU; varying vec3 vP,vN,vT; varying vec4 vU; varying vec3 vL;
void main(){ vec3 P,N,T; vU=aU; float th;
  if(aC.x<-.5){ P=position; N=aN; T=vec3(aC.y,aC.z,aC.w); th=atan(P.y,P.x); vU.w=9e3+aU.w; }
  else { th=mix(uC[int(aC.x)],uC[int(aC.y)],position.z); ${FRAME} P=up*position.x+vec3(0,0,position.y); N=up*aN.x+vec3(0,0,aN.y)+rt*aN.z; T=abs(aN.z)>.5?vec3(0,0,1):rt; vU.y=th*position.x*1000.; vU.w=(uC[int(aC.z)]-th)*position.x*1000.; }
  vL=vec3(length(P.xy),th,P.z); ${PUT} }`;
const SOL_F=COMMON+LIGHT+`
varying vec4 vU; varying vec3 vL; uniform vec4 uPath[10]; uniform vec4 uP,uG;
void main(){ float k=vU.x; vec2 p=vec2(vU.z,vU.y); float px=blur(max(max(fwidth(p.x),fwidth(p.y)),1e-4));
#ifdef SLOT
  if(vL.x>uPath[0].z-.0008&&vL.z<uPath[0].y+.004){ vec2 s=vec2(vL.y*.562,vL.z); for(int i=1;i<9;i++){ vec2 a=uPath[i].xy,b=uPath[i+1].xy-a; float t=clamp(dot(s-a,b)/dot(b,b),0.,1.); if(length(s-a-b*t)<.003) discard; } }
#endif
  vec3 v=normalize(cameraPosition-vP),n0=normalize(vN),t=normalize(vT),b=cross(n0,t),c; float ao=1.,sh=1.; float d=vU.w;
  if(d<8e3&&uG.z>vL.x){ float H=(uG.z-vL.x)*1e3; ao=mix(.28,1.,smoothstep(-.5,H*.7+2.,d)); sh=mix(.1,1.,smoothstep(H*.3,H*.8+1.,d)); }
  if(k<1.5){ float s1=smoothstep(.12,.03,px),s2=smoothstep(.7,.15,px); float l=(no(vec2(p.x*22.,p.y*.012))-.5)*.16*s1+(no(vec2(p.x*5.,p.y*.006+9.))-.5)*.09*s2; vec3 n=normalize(n0+b*l); // turned on a lathe
    c=metal(n,v,t,vec3(.42,.44,.475)*(1.+l*.7),.10+.1*(1.-s1),.20,ao,sh)*.85; }
  else if(k<2.5){ vec2 tw; vec3 w=weave(p,px,tw); vec3 n=normalize(n0+b*tw.x+t*tw.y); c=vec3(.42,.355,.15)*mix(vec3(.62),w,.45)*irr(n,sh)*ao*.80; if(d>8e3) ao*=mix(.30,1.,smoothstep(1.,9.,abs(d-9e3))),c*=ao; c+=coat(normalize(n0+(b*tw.x+t*tw.y)*.12+(b*(no(p*.2)-.5)+t*(no(p*.17)-.5))*.06),v,.08)*ao*.5; }
  else if(k<3.5){ float w=no(vec2(p.x*9.,p.y*.4)); c=vec3(.50,.52,.27)*(.7+.35*w*smoothstep(.3,.05,px))*irr(n0,sh)*ao; c+=coat(n0,v,.12)*ao; }
  else if(k<4.5){ float x=abs(p.x),f=smoothstep(10.+px,10.-px,x); vec3 n=normalize(n0+(b*(no(p*vec2(.25,.05))-.5)+t*(no(p*vec2(.12,.09)+7.)-.5))*.12); // steel foil 20 mm wide between amber films
    vec3 fo=metal(n,v,t,vec3(.60,.60,.60),.09,.05,ao,sh); vec3 un=vec3(.42,.20,.07)*irr(n0,sh)*ao; c=mix(un,fo*1.1,f)*vec3(1.,.56,.17); c*=1.-.5*smoothstep(.35+px,.0,abs(x-10.)); c+=coat(n,v,.03)*ao; }
  else if(k<5.5){ float s1=smoothstep(.12,.03,px); float l=(no(vec2(p.x*14.,p.y*.3))-.5)*s1,x=abs(vU.w-9e3); vec3 cu=vec3(.82,.30,.14)*(1.+l*.14); float ro=.09; // the block: a little tarnish, and solder that ran over the lip
    if(k>5.1){ l*=.3; cu*=mix(vec3(.55,.42,.40),vec3(1.06),smoothstep(.25,.7,no(vec2(p.x*.3,p.y*.16))*.7+no(vec2(p.x*1.1,p.y*.8))*.3)); float so=smoothstep(.0,.25,no(vec2(p.y*.55,p.x*.4))*2.6-max(x-5.,0.)*.9-1.45)*step(.5,n0.y)*step(5.17,k); cu=mix(cu,vec3(.55,.56,.60),so); ro=mix(.13,.07,so); }
    c=metal(normalize(n0+b*l*.12),v,t,cu,ro,.12,1.,1.); }
  else if(k<6.5){ vec2 g=vec2(p.x+no(p*3.)*.5,p.y+no(p*3.+8.)*.5); vec2 ci=floor(g*1.7); float gr=h2(ci); vec3 n=normalize(n0+(b*(gr-.5)+t*(h2(ci+5.)-.5))*.022+(b*(no(p*.5)-.5)+t*(no(p*.45+4.)-.5))*.05); c=metal(n,v,t,vec3(.50,.515,.56)*(.90+.14*gr+.08*(no(p*9.)-.5)),.09,.0,1.,1.); }
  else if(k<7.5){ float l=(no(vec2(p.x*9.,p.y*.3))-.5); float o=vU.w-9e3; c=metal(normalize(n0+b*l*.12),v,t,vec3(.56,.555,.58)*(1.+(h1(floor(p.x+.5))-.5)*.3),.05,.10,mix(.35,1.,o)*mix(.55,1.,smoothstep(-.6,.5,n0.y)),1.)*1.15; }
  else if(k<8.5){ float x=fract(p.x/2.)-.5,f=1.-smoothstep(.1,.5,px/2.),q=smoothstep(.36,.5,abs(x))*sign(x)*f; float id=floor(p.x/2.); float l=(no(vec2(p.x*30.,p.y*.03))-.5)*smoothstep(.1,.03,px); // the steel band, 2 mm wire
    vec3 n=normalize(n0+b*(q*.9+l*.18+(h1(id)-.5)*.06*f)); float m=1.-smoothstep(.44,.49,abs(x))*f; c=metal(n,v,t,vec3(.54,.555,.575)*(1.+(h1(id+3.)-.5)*.16*f),.15,.18,ao*mix(.55,1.,m),sh); c=mix(vec3(.30,.14,.03)*irr(n0,sh),c,mix(.92,m,f)); c*=vec3(.97,.92,.84); c+=coat(normalize(n0+b*q*.3+(b*(no(p*.11)-.5)+t*(no(p*.05)-.5))*.07),v,.04)*.9; }
  else { c=vec3(.42,.17,.03)*irr(n0,sh)*ao+coat(n0,v,.03); }
  ${OUT} }`;

// resin at the foot of each step
const RES_V=COMMON+`
attribute vec4 aC; varying vec3 vP,vN,vT; varying vec4 vR;
void main(){ float zz=position.y*1000.,h=aC.z*1e3; float hh=min(h*.9,1.3+2.2*no(vec2(zz*.10,aC.x*9.))+.4*no(vec2(zz*.6,aC.x))), ww=1.8+4.0*no(vec2(zz*.08+5.,aC.x*7.))+.7*no(vec2(zz*.5,aC.x+3.)); float t=position.z,q=1.-t;
  float X=ww*pow(t,1.7),Y=hh*pow(q,1.7)+.012; float th=uC[int(aC.x)]-X*.001/aC.y; ${FRAME} float dx=ww*1.7*pow(max(t,.02),.7),dy=hh*1.7*pow(max(q,.02),.7); vec2 nn=normalize(vec2(dy,dx));
  vec3 P=up*(aC.y+Y*.001)+vec3(0,0,position.y),N=normalize(up*nn.y+rt*nn.x),T=vec3(0,0,1); vR=vec4(X/ww,2.*X*Y/(X+Y+.01),0.,zz); ${PUT} }`;
const RES_F=COMMON+LIGHT+`
varying vec4 vR; void main(){ vec3 v=normalize(cameraPosition-vP),n=normalize(vN),z=normalize(vT); n=normalize(n+z*(no(vec2(vR.w*.8,vR.x*2.))-.5)*.16);
  float a=(1.-exp(-vR.y*1.9))*.88; vec3 c=vec3(.90,.33,.035)*(irr(n,.75)*.8+.06)*a; vec3 s=coat(n,v,.02); s+=vec3(1.,.55,.15)*env(refract(-v,n,.66),.5)*.16*a; float e=smoothstep(1.,.93,vR.x);
  gl_FragColor=vec4(ink(c+s*vec3(.62,.56,.46)*e),min(1.,a+dot(s,vec3(.18))*e));
#include <colorspace_fragment>
 }`;

// ---- the coil
export function buildWinding(D,opt={}){
  const name=opt.coil||(D.coils.filter(c=>/^M\d*\+$/.test(c.name)).sort((a,b)=>b.z2-a.z2)[0]||D.coils[0]).name, C=D.coils.find(c=>c.name===name);
  const [pz,pr]=D.pitch, NT=Math.round((C.z2-C.z1)/pz), NL=Math.round((C.r2-C.r1)/pr), G=.001, r1=C.r1,r2=C.r2,z1=C.z1,z2=C.z2;
  const card=D.partInfo?.['coil_'+name.replace('+','p').replace('-','m')]||{rows:[]}, row=k=>(card.rows.find(q=>q[0]===k)||[])[1]||'';
  const mm=/([\d.]+) x ([\d.]+) mm bare/.exec(row('Material')), bz=mm?mm[1]/1e3:pz-1e-4, br=mm?mm[2]/1e3:pr-1e-4, ratio=+(/Cu:SC ([\d.]+)/.exec(row('Material'))||[0,7])[1];
  const dFil=Math.sqrt(4*bz*br/(1+ratio)/FIL/PI);  // 90 micrometres for the reference wire
  const part=id=>D.model?.parts?.find(p=>p.id===id), polys=p=>p?(p.revolves||[p.revolve]):[];
  const near=(id,z)=>polys(part(id)).find(P=>P&&Math.min(...P.map(q=>q[1]))<z&&Math.max(...P.map(q=>q[1]))>z);
  const former=near('former_main',(z1+z2)/2), kp=near('keeper_p',z2+.02);
  const rB=former?Math.min(...former.map(q=>q[0])):r1-.016, zEnd=former?Math.max(...former.map(q=>q[1])):z2+.035, ok=(x,y)=>isFinite(x)?x:y, rFl=ok(Math.max(...(former||[]).filter(q=>Math.abs(q[1]-(z1-G))<2e-3).map(q=>q[0])),r2+.01);
  const zWeb=ok(Math.max(...(former||[]).filter(q=>q[1]<z1-.004&&q[0]>r1).map(q=>q[1])),z1-.046), zK=kp?Math.min(...kp.map(q=>q[1])):z2+.005, rK=kp?Math.max(...kp.map(q=>q[0])):rFl;
  const bd=polys(part('coil_bands')).find(P=>P&&P[0][1]<(z1+z2)/2&&P[2][1]>(z1+z2)/2&&P[0][0]>r2-1e-6&&P[0][0]<r2+.02), b1=bd?Math.min(...bd.map(q=>q[0])):r2+.00075, b2=bd?Math.max(...bd.map(q=>q[0])):b1+.003;
  const foils=polys(part('q_heaters')).filter(P=>P&&P[0][1]>z1&&P[2][1]<z2&&P[0][0]>r2-1e-3&&P[0][0]<r2+.01).map(P=>(P[0][1]+P[2][1])/2);
  // wire pieces: the rule in cad/winding_sheet.py, up to 3 km each, always an even number of layers
  const pieces=[]; for(let k=0;k<NL;){ let m=0,L=0; for(;;){ let d=0; for(const j of[0,1]) d+=2*PI*(r1+(k+m+j+.5)*pr)*NT/1e3; if(k+m+2>NL||L+d>3&&m)break; L+=d; m+=2; } if(!m)m=NL-k; k+=m; pieces.push(k); }
  // steps in the opened coil: the top four layers one by one, then piece by piece
  const tops=[...new Set([NL,NL-1,NL-2,NL-3,...pieces.slice(-4)])].filter(k=>k>0).sort((a,b)=>b-a);
  const blocks=tops.map((hi,i)=>({hi,lo:tops[i+1]||0}));
  const JS=D.winding?.coils?.[name.replace(/[+-]$/,'')]?.jogs||{}, JOG=(JS.length_mm||100)/1e3, CLIMB=(JS.climb_mm||100)/1e3, FREE=.012,
    back=(JS.step_back_per_layer_deg||Math.ceil((JOG+CLIMB+FREE)/(r1+pr/2)/RAD))*RAD, wide=blocks.map((b,i)=>i===0?JOG+CLIMB+.070:i<4?.034:i===4?.042:.027), R=(r1+r2)/2+.02, aR=62*RAD;  // drawn by eye
  const nB=blocks.length, cut=[], sum=wide.reduce((a,b)=>a+b,0), aLin=aR+.105/R, aBare=aLin-.040/R;
  // cut angles: 0 right end, 1 the same plus a full turn, 2 left of the window, 3 keeper, 4 band, 5 glass cloth, 6 foil, 7.. blocks top down, 14 liner end
  const fin=new Float32Array(16); let a=aLin; for(let i=nB-1;i>=0;i--){ fin[7+i]=a; a+=wide[i]/R; } fin[6]=a; fin[5]=a+.030/R; fin[4]=fin[5]+.014/R; fin[3]=fin[4]+.11/R; fin[14]=aBare; fin[2]=fin[3]+4*RAD; fin[0]=aR; fin[1]=aR+2*PI;
  const jogW=JOG/r2, fr=FREE/r2, cl=CLIMB/r2, Etop=fin[7]+fr, Stop=Etop+cl, jogA=Stop+fr;  // going right on the top layer: step, short clear length, climb, cut
  const uC={value:fin.slice()}, U={uC,uJ:{value:jogA-back},uJw:{value:jogW},uK:{value:new THREE.Vector3()},uKV:{value:new THREE.Vector3()},uKU:{value:new THREE.Vector3()},uFoc:{value:.4},uAp:{value:0},uP:{value:new THREE.Vector4(pz,pr,bz,br)},uFil:{value:dFil*1e3},uTop:{value:NL},
    uG:{value:new THREE.Vector4(NT,0,b2,0)},uPath:{value:[]}};
  const V=(th,r,z)=>[r*Math.cos(th),r*Math.sin(th),z], group=new THREE.Group(); group.name='winding';
  const mat=(v,f,o={})=>new THREE.ShaderMaterial({vertexShader:v,fragmentShader:f,uniforms:U,side:THREE.DoubleSide,...o}), add=(g,m,o)=>{ const x=o||new THREE.Mesh(g,m); x.frustumCulled=false; x.raycast=()=>{}; group.add(x); return x; };

  // wires
  const wires=(list,seg)=>{ const g=new THREE.InstancedBufferGeometry(),p=[],ix=[],X=[[-.5,1],[-.39,0],[.39,0],[.5,1]]; for(let k=0;k<=seg;k++) for(const [x,d] of X) p.push(x,d,k/seg); for(let k=0;k<seg;k++) for(let j=0;j<3;j++){ const q=k*4+j; ix.push(q,q+1,q+4,q+4,q+1,q+5); }
    g.setAttribute('position',new THREE.Float32BufferAttribute(p,3)); g.setIndex(ix); for(const [n,o] of[['iA',0],['iB',4],['iC',8]]){ const f=new Float32Array(list.length*4); list.forEach((q,i)=>{ for(let j=0;j<4;j++) f[i*4+j]=q[o+j]; }); g.setAttribute(n,new THREE.InstancedBufferAttribute(f,4)); } g.instanceCount=list.length; add(g,wm); };
  const wm=mat(WIRE_V,WIRE_F); let sd=.137; const rnd=()=>(sd=(sd*997.13+.377)%1), rTop=k=>r1+k*pr, zs=n=>z1+(n-.5)*pz, list=[], f=pr-br;
  blocks.forEach((b,i)=>{ const hi=i?6+i:5, H=((i?rTop(blocks[i-1].hi):b2)-rTop(b.hi))*1e3; for(let n=1;n<=NT;n++){ if(i===0&&n===1||i===1&&n===NT) continue; const st=i<2&&NL-b.hi===i; list.push([rTop(b.hi)-f/2,zs(n),hi,7+i,0,rnd(),Math.min(H,16),0,st?1:0,jogA-i*back,i?1:-1,0]); } });
  const slip1=(k,n,hi,lo)=>list.push([rTop(k)-f/2-.00006,zs(n),hi,lo,1,.5,2,0,0,0,0,0]); slip1(NL,NT,5,7); if(nB>1&&NL-blocks[1].hi===1){ slip1(NL-1,NT,7,8); slip1(NL-1,1,7,8); }   // glass in the slots a wire has left
  list.push([rTop(NL)-f/2,zs(NT),5,7,0,.3,5,0,2,Etop,Stop,0]);  // the wire that climbs into the top layer
  wires(list,26);
  const side=[]; for(let k=NL-1;k>0;k-=2){ const S=((Stop-(NL-1-k)*back-aR+.3)%(2*PI)+2*PI)%(2*PI)+aR-.3, E=S-cl, zf=z2-(pz-bz)/2;  // pairs of layers: one wire climbs, one steps aside, one steps in
    const at=k=>7+Math.max(0,blocks.findIndex(b=>k<=b.hi&&k>b.lo)), q=(r,c,ty,S)=>side.push([r-pr/2,zf,3,c,10,rnd(),0,0,ty,ty===4?E-fr:E,S,1]); q(rTop(k+1),at(k+1),3,S+fr); q(rTop(k),at(k),4,S); q(rTop(k+1),E>fin[at(k+1)]?at(k+1):at(k),2,S); }
  wires(side,72);

  // cut faces
  { const p=[],gA=[],kA=[],ix=[]; const rect=(ra,rb,za,zb,ci,sgn,band,g)=>{ const v=p.length/3; for(const [r,z] of[[ra,za],[rb,za],[rb,zb],[ra,zb]]){ p.push(r,z,0); gA.push(...g); kA.push(ci,sgn,band,0); } ix.push(v,v+1,v+2,v,v+2,v+3); };
    blocks.forEach((b,i)=>rect(rTop(b.lo),rTop(b.hi)-f/2,z1,z2,7+i,1,0,[r1,z1,pz,pr])); rect(b1,b2,z1,z2,4,1,1,[b1,z1,.002,.001]); rect(r1,r2,z1,z2,1,-1,0,[r1,z1,pz,pr]); rect(b1,b2,z1,z2,1,-1,1,[b1,z1,.002,.001]);
    var capG=new THREE.BufferGeometry(); capG.setAttribute('position',new THREE.Float32BufferAttribute(p,3)); capG.setAttribute('aG',new THREE.Float32BufferAttribute(gA,4)); capG.setAttribute('aK',new THREE.Float32BufferAttribute(kA,4)); capG.setIndex(ix); }

  // solids
  const sp=[],sn=[],sc=[],su=[],si=[]; const vert=(p,n,c,u)=>{ sp.push(p[0],p[1],p[2]); sn.push(n[0],n[1],n[2]); sc.push(c[0],c[1],c[2],c[3]); su.push(u[0],u[1],u[2],u[3]); return sp.length/3-1; };
  const round=(P,r=.0012,n=4)=>{ const o=[],N=P.length; for(let i=0;i<N;i++){ const [a,b,c]=[P[(i+N-1)%N],P[i],P[(i+1)%N]]; const e=[a[0]-b[0],a[1]-b[1]],g=[c[0]-b[0],c[1]-b[1]],le=Math.hypot(...e),lg=Math.hypot(...g),q=Math.min(r,le*.4,lg*.4); const A=[b[0]+e[0]/le*q,b[1]+e[1]/le*q],B=[b[0]+g[0]/lg*q,b[1]+g[1]/lg*q]; for(let k=0;k<=n;k++){ const t=k/n; o.push([0,1].map(j=>(1-t)**2*A[j]+2*t*(1-t)*b[j]+t*t*B[j])); } } return o; };
  const area=P=>P.reduce((s,a,i)=>{const b=P[(i+1)%P.length];return s+a[0]*b[1]-b[0]*a[1];},0);
  const sweep=(P,kind,A,B,seg,sh=A,{r=.0012,capA=0,capB=0,off=0,cap=kind}={})=>{ if(area(P)<0)P=P.slice().reverse(); P=r?round(P,r):P; const N=P.length; let L=0; const nm=P.map((b,i)=>{ const a=P[(i+N-1)%N],c=P[(i+1)%N]; const e=[c[0]-a[0],c[1]-a[1]],l=Math.hypot(...e)||1; return [e[1]/l,-e[0]/l]; });
    for(let i=0;i<N;i++){ const a=P[i],b=P[(i+1)%N],l=Math.hypot(b[0]-a[0],b[1]-a[1]); if(l<1e-7)continue; const fl=[(b[1]-a[1])/l,-(b[0]-a[0])/l], na=l>.0016||!r?fl:nm[i],nb=l>.0016||!r?fl:nm[(i+1)%N]; let v=0; const lat=Math.abs(b[1]-a[1])>Math.abs(b[0]-a[0]);
        for(let k=0;k<=seg;k++){ const x=vert([a[0],a[1],k/seg],[na[0],na[1],0],[A,B,sh,0],[kind,0,(lat?a[1]-off:a[0])*1e3,0]); vert([b[0],b[1],k/seg],[nb[0],nb[1],0],[A,B,sh,0],[kind,0,(lat?b[1]-off:b[0])*1e3,0]); if(k)si.push(x-2,x-1,x,x,x-1,x+1); } L+=l; }
    const tri=THREE.ShapeUtils.triangulateShape(P.map(q=>new THREE.Vector2(...q)),[]); for(const [on,u,s] of[[capA,0,-1],[capB,1,1]]) if(on){ const v0=sp.length/3; for(const q of P) vert([q[0],q[1],u],[0,0,s],[A,B,A,0],[cap,0,q[0]*1e3,0]); for(const t of tri) si.push(v0+t[0],v0+t[1],v0+t[2]); } };
  const box=(a,b,c,d)=>[[a,c],[b,c],[b,d],[a,d]];
  const fm=[[rB,zWeb],[rFl,zWeb],[rFl,z1-G],[r1-G,z1-G],[r1-G,zEnd],[rB,zEnd]]; sweep(fm,1,2,0,90,7+nB-1,{r:.0016}); sweep(fm,1,1,2,100,1,{r:.0016}); const nSlot=si.length;
  sweep(box(r1-G+1e-5,rK,zK,zEnd),1,1,3,90,1,{r:.0016,capB:1});  // keeper ring
  sweep(box(r1-1e-4,r2,z2+G,zK),3,1,3,60,1,{r:0,capB:1}); sweep(box(r1-1e-4,r2,z2,z2+G),2,1,3,60,1,{r:0,capB:1,cap:3});  // wedges and outer liner cheek
  sweep(box(r1-G+1e-5,r1,z1-G+1e-5,z2),2,3,14,90,7+nB-1,{r:0,capB:1,cap:3}); sweep(box(r1-1e-5,r2,z1-G+1e-5,z1),2,2,14,90,14,{r:0,capB:1,cap:3});  // liner floor and inner cheek
  blocks.forEach((b,i)=>sweep(box(rTop(b.lo)-1e-5,rTop(b.hi)-f/2-3.2e-4,z2-.0011,z2-.00028),3,3,7+i,90,3,{r:0}));  // glass wedges, seen wherever a wire has left the outer slot
  sweep(box(b1,b2,z1,z2),8,2,4,30,2,{r:0,off:z1}); sweep(box(b1,b2,z1,z2),8,1,2,100,1,{r:0,off:z1});  // the band
  sweep(box(b1-.0005,b1-2e-5,z1,z2),2,2,5,40,4,{r:0,capB:1,cap:3}); for(const z of foils) sweep(box(r2+1e-5,b1-.0005,z-.0125,z+.0125),4,2,6,40,5,{r:0,capB:1,cap:9,off:z});  // cloth, foils
  // a frame lying on the cheek: s to the right, y up, z
  const zc=(zWeb+z1-G)/2, aL=jogA+jogW+.013/r2, W=(s,y,z)=>V(aL-s/rFl,rFl+y,z), D3=(s,v)=>{ const t=aL-s/rFl,c=Math.cos(t),q=Math.sin(t); return [c*v[1]+q*v[0],q*v[1]-c*v[0],v[2]]; };
  const tube=(pts,ring,kind,{id=0,cap=0,sh=1}={})=>{ // pts [s,y,z]; ring [across, up, normal]
    const M=sp.length/3,n=pts.length,m=ring.length; let len=0;
    for(let k=0;k<n;k++){ const p=pts[k],a=pts[k?k-1:0],b=pts[k<n-1?k+1:k]; let x=b[0]-a[0],y=b[1]-a[1],z=b[2]-a[2]; const l=Math.hypot(x,y,z)||1; x/=l; y/=l; z/=l; if(k)len+=l/2; const h=Math.hypot(x,z)||1,t=aL-p[0]/rFl,c=Math.cos(t),q=Math.sin(t),r=rFl+p[1];
      for(const g of ring){ const ox=(-z*g[0]-x*y*g[1])/h,oy=h*g[1],oz=(x*g[0]-z*y*g[1])/h,nx=(-z*g[2]-x*y*g[3])/h,ny=h*g[3],nz=(x*g[2]-z*y*g[3])/h;
        sp.push(c*(r+oy)+q*ox,q*(r+oy)-c*ox,p[2]+oz); sn.push(c*ny+q*nx,q*ny-c*nx,nz); sc.push(-1,c*y+q*x,q*y-c*x,z); su.push(kind,len*1e3,id||g[0]*1e3+g[1]*700,id?sh:g[0]*1e3); } }
    if(cap){ const p=pts[n-1],q=pts[n-2],T=nrm([0,1,2].map(j=>p[j]-q[j])),v0=sp.length/3; for(let j=0;j<m;j++){ const o=(M+(n-1)*m+j)*3; vert(sp.slice(o,o+3),D3(p[0],T),[-1,...D3(p[0],[0,0,1])],[kind,j*.2,j*.13,0]); if(j>1)si.push(v0,v0+j-1,v0+j); } }
    for(let k=0;k<n-1;k++) for(let j=0;j<m;j++){ const a=M+k*m,j2=(j+1)%m; si.push(a+j,a+j2,a+m+j,a+m+j,a+j2,a+m+j2); } };
  const rr=(w,h,r,n=3)=>{ const o=[]; for(const [x,y,a0] of[[w/2-r,h/2-r,0],[-w/2+r,h/2-r,90],[-w/2+r,-h/2+r,180],[w/2-r,-h/2+r,270]]) for(let i=0;i<=n;i++){ const t=(a0+90*i/n)*RAD; o.push([x+r*Math.cos(t),y+r*Math.sin(t),Math.cos(t),Math.sin(t)]); } return o; };
  const disc=(r,n=10)=>Array.from({length:n},(_,i)=>{ const t=i/n*2*PI; return [r*Math.cos(t),r*Math.sin(t),Math.cos(t),Math.sin(t)]; });
  const yW=rTop(NL)-f/2-br/2-rFl, cat=(P,n)=>new THREE.CatmullRomCurve3(P.map(p=>new THREE.Vector3(...p)),false,'centripetal').getSpacedPoints(n).map(p=>[p.x,p.y,p.z]);
  const z0=zs(1), J0=.156, yJ=.0088, zj=zc-.001;  // joint: start of the copper block, height of the wires, middle
  const lead=cat([[-.10,yW,z0],[-.05,yW,z0],[-.016,yW,z0],[-.004,yW,z0-.0012],[.0055,yW+.0003,z0-.0062],[.0115,yW+.0015,z0-.0128],[.018,yW+.0055,z0-.0195],[.028,.0010,zj+.0026],[.045,.0045,zj+.0020],[.100,.0055,zj+.0016],[J0-.016,yJ,zj+.00115],[J0,yJ,zj+.00115]],70); tube(lead,rr(bz,br,.0003),5,{cap:1});
  const pa=cat([[-.004,0,z0-.0008],[.0055,0,z0-.0062],[.0115,0,z0-.0128],[.018,0,z0-.0195],[.028,0,zj+.0026],[.034,0,zj+.0022]],8); U.uPath.value=[new THREE.Vector4(0,z1-G,rFl+yW-br/2,0),...pa.map(p=>new THREE.Vector4((aL-p[0]/rFl)*.562,p[2],0,0))]; while(U.uPath.value.length<10)U.uPath.value.push(U.uPath.value.at(-1).clone());
  { const y0=yW-br/2-.0009; tube(cat([[-.0015,0,z0-.0018],...pa.slice(1)],24),[[-.003,y0,-1,0],[-.003,.0004,-1,0],[-.003,.0004,0,1],[-.002,.0004,0,1],[-.002,.0004,1,0],[-.002,y0+.0008,1,0],[-.002,y0+.0008,0,1],[.002,y0+.0008,0,1],[.002,y0+.0008,-1,0],[.002,.0004,-1,0],[.002,.0004,0,1],[.003,.0004,0,1],[.003,.0004,1,0],[.003,y0,1,0]],3); }
  const other=cat([[J0-.086,yJ-.002,zWeb+.002],[J0-.066,yJ-.001,zWeb+.0035],[J0-.046,yJ,zj-.0085],[J0-.030,yJ,zj-.0040],[J0-.016,yJ,zj-.00115],[J0,yJ,zj-.00115]],40); tube(other,rr(bz,br,.0003),5,{cap:1});
  // the opened joint: glass pad, copper block, solder, two wires stripped to 55 filaments each
  const slab=(s0,s1,y0,y1,za,zb,kind,q=.0006)=>{ const P=round([[za,y0],[zb,y0],[zb,y1],[za,y1]],q,3),pp=P.map((b,i)=>{ const a=P[(i+P.length-1)%P.length],c=P[(i+1)%P.length],l=Math.hypot(c[0]-a[0],c[1]-a[1])||1; return [b[0]-(za+zb)/2,b[1],(c[1]-a[1])/l,-(c[0]-a[0])/l]; }); prism(s0,s1,pp,(za+zb)/2,kind); };
  const prism=(s0,s1,pp,zm,kind,cap2=1)=>{ const n=12,pts=[]; for(let k=0;k<=n;k++)pts.push([s0+(s1-s0)*k/n,0,zm]); tube(pts,pp,kind,{}); const tri=THREE.ShapeUtils.triangulateShape(pp.map(q=>new THREE.Vector2(q[0],q[1])),[]); for(const [s,g] of[[s0,-1],[s1,1]]){ const v0=sp.length/3; for(const q of pp) vert(W(s,q[1],zm+q[0]),D3(s,[g,0,0]),[-1,...D3(s,[0,0,1])],[kind,q[0]*1e3,q[1]*1e3,q[0]*1e3]); for(const t of tri) si.push(v0+t[0],v0+t[1],v0+t[2]); } };
  const s0=J0+.014,s1=s0+.052,yb=.0016,yt=.0102,gr=.0056,hw=.0092; slab(J0-.010,s1+.007,.0001,yb,zj-.0135,zj+.0135,2,.0002);
  { const pp=[]; const cy=yt+.0004; const push=(x,y,a,b)=>pp.push([x,y,a,b]); push(-hw,yb,-1,0); for(let i=0;i<=3;i++){ const t=i/3*PI/2; push(-hw+.0006-.0006*Math.cos(t),yt-.0006+.0006*Math.sin(t),-Math.cos(t),Math.sin(t)); } const a0=Math.asin(.0004/gr)+.03; push(-gr-.0004,yt,0,1); for(let i=0;i<=22;i++){ const t=PI+a0+(PI-2*a0)*i/22; push(gr*Math.cos(t),cy+gr*Math.sin(t),-Math.cos(t),-Math.sin(t)); } push(gr+.0004,yt,0,1); for(let i=3;i>=0;i--){ const t=i/3*PI/2; push(hw-.0006+.0006*Math.cos(t),yt-.0006+.0006*Math.sin(t),Math.cos(t),Math.sin(t)); } push(hw,yb,1,0); push(hw-.0001,yb-.0001,0,-1); push(-hw+.0001,yb-.0001,0,-1);
    prism(s0,s1-.006,pp.reverse(),zj,5.2); slab(s1-.006,s1,yb,yt,zj-hw,zj+hw,5.15); }
  { const lvl=yt-.0024, yF=lvl+.0001; // filaments: loosened, twisted together, down into the solder
    const hex=[]; for(let i=-4;i<=4;i++)for(let j=-4;j<=4;j++){ const h=Math.max(Math.abs(i),Math.abs(j),Math.abs(i+j)); if(h<5&&!(h===4&&(i===0||j===0||i+j===0))) hex.push([(i+j/2)*dFil*1.27,j*.866*dFil*1.27]); }
    const ring5=disc(dFil/2,6),core=.0005,ss=x=>x*x*(3-2*x),cl=x=>Math.max(0,Math.min(1,x)); const zW=[.00115,-.00115];
    for(const w of[0,1]){ tube([[J0-.0002,yJ-.00012,zj+zW[w]],[J0+.0022,yJ-.00012,zj+zW[w]],[J0+.0042,yJ-.00013,zj+zW[w]*.99]],disc(core,14),5,{cap:1});
      hex.forEach(([x,y],i)=>{ const q=i+w*FIL, R0=.00090*Math.sqrt((q*.618034*7%110+.5)/110), A0=q*2.39996, j1=rnd()-.5,j2=rnd()-.5,j3=rnd(); const pts=[],free=w===0&&i===FIL-9; for(let k=0;k<=30;k++){ const u=k/30, s=J0+.0040+u*(s1-.0075-J0-.0040), e=ss(cl((u-.02)/.42)), tw=A0+(s-J0)*190, open=Math.sin(PI*cl(u/.46));
          const ax=zj+zW[w]*(1-e)+x*(1-e)+e*R0*Math.cos(tw)*1.25+open*(j1*.0011+x*.8+(free?.0016:0)), ay=yJ-.00012+(yF-yJ)*ss(cl((u-.08)/.36))+y*(1-e)+e*R0*Math.sin(tw)*.62+open*(j2*.0009+y*.8+(free?.0014:0))-.0011*ss(cl((u-.70)/.28)); pts.push([s,ay,ax+.00006*Math.sin(u*40*j3)*open]); }
        tube(pts,ring5,7,{id:q+1,sh:free?1.3:Math.hypot(x,y)/(dFil*4.6)}); }); }
    const NX=40,NZ=26,M=sp.length/3,sh=(s,z)=>{ const u=(s-J0-.004)/(s1-.0075-J0-.004), wd=.00118, ed=gr-Math.abs(z)-.0001, bun=Math.max(0,1-(Math.abs(z)/(wd+.0011))**2)*(1-ss(cl((u-.70)/.2))); return lvl+.0011*Math.exp(-ed/.0006)+.00034*bun*bun+.0011*Math.exp(-(s-s0)/.0007)*-.5+.0008*Math.exp(-(s1-.006-s)/.0006); };
    for(let i=0;i<=NX;i++)for(let j=0;j<=NZ;j++){ const s=s0+.0003+(s1-.006-s0-.0003)*i/NX,q=j/NZ*2-1,z=q*(gr-.00012)*Math.min(1,1.25-.25*Math.abs(q)),h=1e-5,y=sh(s,z),n=[-(sh(s+h,z)-y)/h,1,-(sh(s,z+h*(z>0?-1:1))-y)/(h*(z>0?-1:1))],l=Math.hypot(...n); const v=vert(W(s,y,zj+z),D3(s,n.map(x=>x/l)),[-1,...D3(s,[1,0,0])],[6,s*1e3,z*1e3,0]); if(i&&j)si.push(v,v-1,v-NZ-1,v-1,v-NZ-2,v-NZ-1); }
    const v0=sp.length/3; for(let j=0;j<=16;j++){ const t=PI+PI*j/16; vert(W(s0+.0003,Math.min(yt+.0004+gr*Math.sin(t),lvl-.0002),zj+gr*Math.cos(t)),D3(s0,[-1,.3,0]),[-1,...D3(s0,[0,0,1])],[6,j,j*.6,0]); if(j>1)si.push(v0,v0+j-1,v0+j); } }
  { const g=new THREE.BufferGeometry(); g.setAttribute('position',new THREE.Float32BufferAttribute(sp,3)); g.setAttribute('aN',new THREE.Float32BufferAttribute(sn,3)); g.setAttribute('aC',new THREE.Float32BufferAttribute(sc,4)); g.setAttribute('aU',new THREE.Float32BufferAttribute(su,4)); g.setIndex(si); g.addGroup(0,nSlot,1); g.addGroup(nSlot,si.length-nSlot,0); add(g,[mat(SOL_V,SOL_F),mat(SOL_V,SOL_F,{defines:{SLOT:1}})]).renderOrder=1; }  // only the cheek needs discard
  add(capG,mat(CAP_V,CAP_F));

  // resin menisci
  { const p=[],c=[],ix=[],NZ=130,NQ=6; const strip=(ci,r,h)=>{ for(let i=0;i<=NZ;i++)for(let j=0;j<=NQ;j++){ p.push(0,z1+(z2-z1)*i/NZ,j/NQ); c.push(ci,r,h,0); const v=p.length/3-1; if(i&&j)ix.push(v,v-1,v-NQ-1,v-1,v-NQ-2,v-NQ-1); } };
    blocks.forEach((b,i)=>{ if(i)strip(6+i,rTop(b.hi)-f/2,rTop(blocks[i-1].hi)-rTop(b.hi)); }); strip(7+nB-1,r1,rTop(blocks[nB-1].hi)-r1); strip(4,b1-2e-5,b2-b1);
    const g=new THREE.BufferGeometry(); g.setAttribute('position',new THREE.Float32BufferAttribute(p,3)); g.setAttribute('aC',new THREE.Float32BufferAttribute(c,4)); g.setIndex(ix); add(g,mat(RES_V,RES_F,{transparent:true,depthWrite:false})).renderOrder=5; }

  // where to stand. Long lenses: never nearer than about 7 cm
  const at=(slot,ds,r,z)=>V(fin[slot]-ds/r,r,z), from=(t,dir,d)=>{ const l=Math.hypot(...dir); return t.map((x,i)=>x+dir[i]/l*d); }, zm=(z1+z2)/2, km=2*PI*NT*NL*(r1+r2)/2/1e3, n0=x=>Math.round(x).toLocaleString('en'), f1=x=>x.toFixed(1);
  const jb=part('joints')?.mesh; let far=''; if(jb){ const o=jb.offset||[0,0,0],s=[].concat(jb.scale,jb.scale,jb.scale),b=atob(jb.pos),q=new Int16Array(new Uint8Array([...b].map(x=>x.charCodeAt(0))).buffer),lo=[9,9,9],hi=[-9,-9,-9]; q.forEach((x,i)=>{ const j=i%3,y=x*s[j]+o[j]; lo[j]=Math.min(lo[j],y); hi[j]=Math.max(hi[j],y); }); const m=W((s0+s1)/2,0,zj); far=n0(Math.hypot(...[0,1,2].map(j=>(lo[j]+hi[j])/2-m[j]))*100); }
  const S=(id,target,dir,d,fovHint,head,sub,tall)=>({id,pos:from(target,dir,d),target,fovHint,head,sub,tall:tall?{pos:from(tall[0],tall[1],tall[2]),target:tall[0],fovHint:tall[3]}:{pos:from(target,dir,d),target,fovHint:fovHint*1.5}});
  const tT=at(7,-.02,r2-.03,zm), tL=at(8,.022,r2-.008,zm+.005), tJ=[...V(jogA+jogW*.5,r2,zm+.01)], tC=V(Stop-cl*.62,r2-.004,z2-.002), iR=Math.min(5,nB-1),tR=at(6+iR,-.0015,rTop(blocks[iR].hi)+.0035,zm+.03), tO=W(s0+.004,.007,zj), tF=W(J0+.0082,yJ-.0006,zj+.0004);
  const slip=D.slip_um&&NT===77&&NL===36?Math.round(D.slip_um):0; // worked out for the reference coil only (analysis/edge/cold_magnet.json)
  const stops=[
    S('turns',tT,[.62,.66,.92],1.05,23,'Not a hoop. A wire.',`${n0(NT*NL)} turns of one thin wire, ${f1(km)} kilometres of it in this ring alone.`,[tT,[.62,.72,.90],1.75,30]),
    S('layers',tL,[.80,.60,.70],.44,23,`${NL} layers deep`,`Each layer is ${NT} turns side by side. Here they are cut back in steps, so you can count.`),
    S('crossover',tJ,[.92,.385,.15],.55,11,'The step sideways',`Once each time round, every turn moves over by one wire, ${f1(pz*1e3)} mm. It takes ${n0(JOG*1e3)} mm to do it.`),
    S('climb',tC,[.46,.40,.80],.30,9.5,'The climb',`At the edge the wire rises ${f1(pr*1e3)} mm to start the next layer. A thin glass wedge carries it for ${n0(CLIMB*1e3)} mm.`),
    S('resin',tR,[.80,.46,.42],.11,10.5,'No wire may move',`Resin fills every gap${slip?`. A loose wire that jumps ${slip} thousandths of a millimetre heats itself past its limit`:', so every wire is held by its neighbours'}.`),
    S('joint',tO,[.22,.80,.55],.20,17,'Two wires become one',`The copper is etched away and the bare threads are cast together in solder.${far?` The real one sits ${far} cm away, in a quieter field.`:''}`,[W(s0+.012,.006,zj),[-.80,.62,.10],.20,23]),
    S('filament',tF,[-.62,.62,.48],.075,6.5,'One thread',`${n0(dFil*1e6)} thousandths of a millimetre, about a hair. ${FIL} of these carry ${n0(D.Iop||0)} amperes, with no loss.`,[W(J0+.0085,.0075,zj+.0003),[-.62,.76,.16],.075,8])];

  const light=t=>{ const K=U.uK.value.set(-.52+.10*Math.sin(t*.23),.74,-.36+.05*Math.cos(t*.19)).normalize(); U.uKU.value.set(-K.y,K.x,0).normalize(); U.uKV.value.crossVectors(U.uKU.value,K); }; light(0);
  // focus: the stop in view, else the coil's face
  const fo=new THREE.Vector3(),fd=new THREE.Vector3(),fw=new THREE.Vector3(); group.children[0].onBeforeRender=(r,s,cam)=>{ group.worldToLocal(fo.setFromMatrixPosition(cam.matrixWorld)); cam.getWorldDirection(fd); const A=fd.x*fd.x+fd.y*fd.y,B=fo.x*fd.x+fo.y*fd.y,q=B*B-A*(fo.x*fo.x+fo.y*fo.y-r2*r2); let f=q>0&&A>1e-6?(-B-Math.sqrt(q))/A:fo.length()*.5,m=.012; for(const k of stops){ fw.set(...k.target).sub(fo); const t=fw.dot(fd),e=fw.addScaledVector(fd,-t).length(); if(e<m&&t>0){ m=e; f=t; } } U.uFoc.value=Math.max(.03,f); U.uAp.value=.5; };
  let peel=1; const setPeel=x=>{ peel=Math.max(0,Math.min(1,x)); const c=uC.value; for(let i=3;i<=14;i++){ const lead_=i===3?0:i<=6?.05*(i-3):Math.min(.4,.05*(i-3)),q=Math.max(0,Math.min(1,(peel-lead_*.8)/(1-lead_*.8))),e=q*q*(3-2*q); c[i]=fin[0]+(fin[i]-fin[0])*e; } };
  setPeel(1);
  return { group, stops, setPeel, coil:name, update(dt,time){ light(time||0); }, dispose(){ group.traverse(o=>{ if(o.geometry){ o.geometry.dispose(); [].concat(o.material).forEach(m=>m.dispose()); } }); group.clear(); } };
}
