// What people learned the hard way, told where it matters. One line at a time, never a list. Rows come from frontier.jsonl.
import { $, el, f1 } from './main.js'; import { D } from './physics.js';
const KIND={craft:'What hands know',settled:'Long known',disputed:'Still argued about',lost:'Not in the books we opened',open:'We searched, and found no answer'};
const esc=s=>String(s??'').replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
export function hush(){ $('#known')?.remove(); }
/** show the line that belongs to this moment, if we have one */
export function tell(moment,delay=1600){ hush(); const r=(D.known||[]).find(r=>r.moment===moment); if(!r)return; const b=el(`<button id="known"><i>${KIND[r.kind]}${D.remix&&/metre/.test(r.line||'')?' · in the 1.5 T machine':''}</i><span>${esc(r.line||r.claim)}</span></button>`); b.style.animationDelay=delay+'ms'; b.onclick=()=>open(r); $('#tools').prepend(b); }
const cite=s=>s?`<blockquote>${esc(s.quote)}</blockquote>${s.translation?`<p class="soft">${esc(s.translation)}</p>`:''}<p class="soft"><a href="${esc(s.url)}" target="_blank" rel="noopener">${esc(s.title)}</a>${s.page?', '+esc(s.page):''}</p>`:'';
function open(r){ hush(); const c=$('#card'), m=r.model||{}; c.hidden=false; c.scrollTop=0; c.classList.add('story');
  c.innerHTML=`<button aria-label="Close">×</button><i class="kind">${KIND[r.kind]}</i><h3>${esc(r.claim)}</h3><p>${esc(r.how_found)}</p>${r.sides?r.sides.map(s=>`<h4>${esc(s.view||s.name||s.side)}</h4><p>${esc(s.case||s.claim||s.argument)}</p>${typeof s.source==='string'?cite(r.source):cite(s.source)}${cite(s.also)}`).join(''):''}<h4>Why</h4><p>${esc(r.physics)}</p>${r.would_settle?`<h4>What would settle it</h4><p>${esc(r.would_settle)}</p>`:''}<h4>${D.remix?'The 1.5 T machine this one was made from':'Our machine'} ${esc({agrees:'agrees',disagrees:'disagrees','cannot say':'cannot say'}[m.says]||'cannot say')}</h4><p>${esc(m.number||m.reason||'')}</p>${r.sides?'':cite(r.source)+cite(r.also)}<p class="soft">${esc(r.who)}, ${esc(r.when)}</p>`;
  $('button',c).onclick=()=>{c.hidden=true;c.classList.remove('story');}; }
