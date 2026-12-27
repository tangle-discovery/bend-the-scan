// Everything shrinks: cool the machine and see which of its fits let go. Every fit is a row of analysis/structure/fits.json (D.cold).
import { M,$,el,say,tools,btn,st,go,f1 } from './main.js'; import { D } from './physics.js';
const tall=()=>innerWidth<=innerHeight, DRAW=12, LET=/^(magnet)$/, STILL=/^(vac_|strap_ports|turret|burst|quench_pipe|bolts_(turret|burst|neck)|neck_(vac|top)|feet|pads|coldhead|ch_plate|vac_valve)/, WARMSIDE=/^(neck_he|neck_sh|ch_sleeve|straps|strap_rods|shield_ties|leads|instr)$/;
// told one by one; what it was, what happens, what we changed
const TOLD=[
 ['cold head sleeve',c=>['The sleeve goes first.',`A steel tube ${f1(.4,1)} mm thin, one end on the cold vessel, one on the warm shell. The cold end moves in ${f1(c.vessel_mm,1)} mm. At about <b>${c.sleeve_C.toString().replace('-','−')} °C</b> it is stretched past what steel gives back. The change: folds, like a bellows.`]],
 ['helium necks, both',c=>['Then the necks.',`The two pipes that let helium out in an emergency yield at about <b>${c.neck_C.toString().replace('-','−')} °C</b>, long before there is any helium. We knew they had to be bellows. We had drawn plain tubes.`]],
 ['shield on its hangers',()=>['The shield goes slack.','A 246 kg aluminium shield hangs on eight glass ties. Cold, it pulls its own ends closer and the ties go <b>a quarter of a millimetre loose</b>. It would rattle. The change: less slant, and the two effects cancel.']],
 ['shield end plates, M5 screws',()=>['Screws forget their grip.','Aluminium shrinks more than the steel screw through it. The screw loses <b>41 % of its clamp</b>. The change: a spring under every head. Not a washer of Invar, which hardly shrinks: it is magnetic.']],
 ['shield bobbin on the web',()=>['One opens when it is on.','Warm it is tight, cold it is tight. At full field the shield ring pulls outward with 33 tonnes and its seat opens <b>0.13 mm</b>. The change: the screws move 13 mm inward, closer to the pull. It still opens 0.05.']]];
export function cold(){ const c=D.cold, F=c.rows; let T=293,run=0,sel=-1,told=-1,moved=[]; const bad=F.map((r,i)=>r[5]).map(x=>x), nCold=F.filter(r=>r[5]==='cold').length;
  M.stage('load'); M.ghost.visible=false; M.person.visible=false; M.slice.visible=false; M.setCut(-.62,1.05);
  for(const [id,e] of M.parts) if(/^(he_|shield_|sh_|neck_|ch_|coldhead|turret|burst|bolts_|joints|pswitch|bus_plates|q_sinks|qprot|lead_socket)/.test(id)&&!/^(shield_b)/.test(id)) for(const o of e.objs)o.visible=true;
  const seen=new Map(); for(const [id,e] of M.parts) seen.set(id,e.objs[0]?.visible);
  for(const id of['vac_shell'])M.opacity(M.parts.get(id),.10); for(const id of['shield_shell','he_shell'])M.opacity(M.parts.get(id),.22);
  const view=()=>{ M.fov=tall()?33:30; M.shift=tall()?0:.13; M.size(); M.fly(tall()?[3.6,1.9,3.8]:[4.6,2.2,4.6],[0,tall()?.22:.60,0]); };
  const at=(k,x)=>{ const a=c.T; let i=a.findIndex(t=>t>=x); if(i<1)i=1; const u=(x-a[i-1])/(a[i]-a[i-1]); return c[k][i-1]+u*(c[k][i]-c[k][i-1]); };
  const pose=()=>{ const s=1-DRAW*at('steel',T),al=s-(at('alu',T)-at('steel',T)); /* the shield follows the vessel, their small difference at true size, or it would be drawn through it */ for(const [id,e] of M.parts){ if(STILL.test(id)||WARMSIDE.test(id)||!(e.p.group==='magnet'||e.coil||/^(he_|shield_|mli_|sh_)/.test(id)))continue; const k=/^(shield_|sh_|mli_shield)/.test(id)?al:s; for(const o of e.objs)o.scale.setScalar(k); } };
  const gone=r=>r[5]==='cold'&&T<=(r[6]??5);
  const glow=ids=>{ for(const id of moved)M.parts.get(id)?.mesh.material.emissive?.setRGB(0,0,0); moved=ids.filter(id=>M.parts.has(id)&&!M.parts.get(id).coil); };
  const box=el(`<div id="fits" role="listbox" aria-label="${F.length} fits">${F.map((r,i)=>`<i data-i="${i}"></i>`).join('')}</div>`); $('#app').append(box); const dots=[...box.children];
  const paint=()=>{ dots.forEach((d,i)=>{ d.className=(gone(F[i])?'cold':T<=5&&F[i][5]&&F[i][5]!=='cold'?'other':'')+(i===sel?' on':''); }); };
  const C=t=>`${f1(t-273.15,0).replace('-','−')} °C`;
  const talk=()=>{ if(T>=292){ say('Everything shrinks.',`This machine works at 269 below zero. We drew it at that size and forgot the way there. An AI reader told us to check each of its ${F.length} fits warm and cold. Pull the slider.`); return; }
    const n=F.filter(gone).length; if(T<=5){ say(`${['None','One','Two','Three','Four','Five','Six','Seven','Eight','Nine'][nCold]||nCold} of ${F.length} let go.`,`The cold part is ${f1(c.steel[0]*c.len_mm,1)} mm shorter now, its wall ${f1(c.steel[0]*c.r_mm,1)} mm further in. The warm shell outside stays.${c.changed?' All of them are drawn differently now.':''} Paler dots failed for other reasons. <b>Slide over them.</b>`); }
    else say(C(T)+'.',`The cold part is <b>${f1(at('steel',T)*c.len_mm,1)} mm shorter</b>, its wall <b>${f1(at('steel',T)*c.r_mm,1)} mm</b> further in. Drawn ${DRAW} times larger.${n?` ${n===1?'One fit has':n+' fits have'} let go.`:''}`); };
  const ids=()=>[...new Set(F.filter(gone).flatMap(r=>r[4]))].filter(id=>!STILL.test(id)&&!/^(he_shell|vac_shell|shield_shell|shield_bore)$/.test(id));
  const set=t=>{ T=t; sl.value=293-T; sel=-1; pose(); paint(); glow(ids()); talk(); if(T<=5&&!run)end(); };
  const slide=el(`<label class="slide">Colder <input type="range" min="0" max="289" step="1" value="0" aria-label="Cool the machine"></label>`),sl=slide.querySelector('input'); sl.oninput=()=>{ run=0; told=-1; set(293-(+sl.value)); };
  const start=()=>tools(slide,btn('Back',()=>go('hold','floor')),btn('Cool it',()=>{ told=-1; run=1; if(T<=5)T=293; },'go'));
  const end=()=>tools(slide,btn('Warm it up',()=>{ told=-1; set(293); start(); view(); }),btn('Which ones?',()=>tale(0),'go'));
  const pick=(i,quiet)=>{ if(!quiet)for(const [id,e] of M.parts)if(/^(turret|neck_vac)/.test(id))M.opacity(e,1); sel=i; const r=F[i]; paint(); glow(r[4]); if(!quiet) say(r[0][0].toUpperCase()+r[0].slice(1)+'.',[['Warm',r[1]],['Cold',r[2]],['At full field',r[3]]].filter(x=>x[1]).map(x=>`<b>${x[0]}:</b> ${x[1]}`).join('. ')+'.'); };
  const tale=k=>{ told=k; run=0; if(T>5){T=4;sl.value=289;pose();} const q=TOLD[k],i=F.findIndex(r=>r[0]===q[0]); if(i>=0)pick(i,true); say(...q[1](c)); for(const [id,e] of M.parts) if(/^(turret|neck_vac)/.test(id))M.opacity(e,k<2?.14:1); const p=[[[1.5,2.0,2.3],[.1,1.02,0]],[[1.9,2.3,2.4],[-.1,1.15,0]],[[2.2,.9,2.0],[.55,.35,.75]],[[1.9,1.0,2.4],[.3,.5,.8]],[[2.6,1.5,1.5],[.3,.5,.45]]][k].map((v,j,a)=>k>2&&tall()?[v[0],v[1]+.28,v[2]]:v); if(p)M.fly(tall()?p[0].map((x,j)=>p[1][j]+(x-p[1][j])*1.35):p[0],p[1]); tools(btn('Back',()=>k?tale(k-1):(set(4),view())),k<TOLD.length-1?btn('Next',()=>tale(k+1),'go'):btn('Closer',()=>go('hold','wire'),'go')); };
  const over=e=>{ let b=-1,bd=30; dots.forEach((d,i)=>{ const q=d.getBoundingClientRect(),m=Math.hypot(e.clientX-(q.left+q.right)/2,e.clientY-(q.top+q.bottom)/2); if(m<bd){bd=m;b=i;} }); if(b>=0&&b!==sel){ run=0; pick(b); } };
  box.onpointerdown=e=>{ box.setPointerCapture(e.pointerId); over(e); }; box.onpointermove=e=>{ if(e.pointerType==='mouse'||e.buttons)over(e); };
  view(); set(293); start(); if(!tall())M.ctl.update?.();
  st.cold=(t,k)=>{ if(k!=null)tale(k); else set(t); };
  st.tick=(dt,now)=>{ if(run){ T=Math.max(4,T-dt*46); if(T<=4)run=0; set(T); } const k=.5+.5*Math.sin(now/1000*3.4); for(const id of moved)M.parts.get(id).mesh.material.emissive?.setRGB(.42+.40*k,.10+.08*k,.03); };
  st.leave=()=>{ box.remove(); glow([]); for(const e of M.parts.values())for(const o of e.objs)o.scale.setScalar(1); for(const [id,e] of M.parts)if(/^(vac_shell|shield_shell|he_shell|turret|neck_vac)/.test(id))M.opacity(e,1); M.fov=30; M.shift=0; }; }
