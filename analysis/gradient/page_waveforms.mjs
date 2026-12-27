// The page's own spin echo, both views, at its default gradient: page/src/seq.js called as page/src/physics.js calls it. Prints JSON.
import fs from 'fs'; import { spinEcho } from '../../page/src/seq.js';
const R=f=>fs.readFileSync(new URL('../../page/src/'+f,import.meta.url),'utf8'), ph=R('physics.js');
// read from where the page gets them, not from the built page: the page itself waits for the sound
const fov=JSON.parse(R('../../analysis/imaging/page_phantom.json')).fov_m, slew=+R('../build.py').match(/D\['lim'\]=dict\(slew=([\d.]+)/)[1];
const G=+ph.match(/export const S=\{[^}]*?\bG:([\d.]+)/)[1], contrast=ph.match(/export const S=\{[^}]*?contrast:'(\w+)'/)[1], N=+R('scan.js').match(/\bN\s*=\s*(\d+)/)[1], o={};
for(const v of['sagittal','axial']){ const s=spinEcho(G,fov,N,{slew},contrast); o[v]={G,fov,N,contrast,slew,TR:s.tr,TE:s.te,end:s.end,read:s.Gx,phase:s.Gy.map(([t,g])=>[t,g*s.phMax]),slice:s.Gz}; }
console.log(JSON.stringify(o));
