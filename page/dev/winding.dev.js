import * as THREE from 'three'; import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js'; import D from '../src/data.json'; import { buildWinding } from '../src/winding.js';
const cv=document.getElementById('gl'),R=new THREE.WebGLRenderer({canvas:cv,antialias:true,alpha:true}); R.toneMapping=THREE.NoToneMapping; const sc=new THREE.Scene(),cam=new THREE.PerspectiveCamera(30,1,.05,60),ctl=new OrbitControls(cam,cv);
if(window.REMIX) window.REMIX(D);
const t0=performance.now(),W=buildWinding(D); const ms=performance.now()-t0; sc.add(W.group); let k=0, own=0;
const size=()=>{ R.setPixelRatio(window.DPR||1); R.setSize(innerWidth,innerHeight,false); cam.aspect=innerWidth/innerHeight; cam.updateProjectionMatrix(); };
window.go=(i,o={})=>{ k=i; const s0=W.stops[i],s={...s0,...(innerWidth<innerHeight?s0.tall:{}),...o}; cam.fov=s.fovHint; cam.position.set(...s.pos); ctl.target.set(...s.target); if(o.peel!=null)W.setPeel(o.peel); size(); own=1; ctl.update(); own=0; R.render(sc,cam); document.getElementById('t').innerHTML='<b>'+s.head+'</b>'+s.sub; return s.id; };
window.frame=()=>{ const g=R.getContext(),u=new Uint8Array(4),t=performance.now(); R.render(sc,cam); g.readPixels(0,0,1,1,g.RGBA,g.UNSIGNED_BYTE,u); return Math.round(performance.now()-t); }; // px() one whole frame, ms
window.info=()=>({ms:Math.round(ms),tris:R.info.render.triangles,calls:R.info.render.calls,stops:W.stops.map(s=>s.id)}); window.W=W; window.cam=cam;
addEventListener('keydown',e=>{ if(e.key==='ArrowRight')go((k+1)%W.stops.length); if(e.key==='ArrowLeft')go((k+W.stops.length-1)%W.stops.length); }); ctl.addEventListener('change',()=>{ if(!own) R.render(sc,cam); }); if(!location.hash) go(0);
