"""Where the load goes. Three chains, part by part with the ids of cad/export/page_model.json: the pull on an end coil, the push on a shield coil (both close on themselves inside the magnet and never reach the floor), and the weight, from the end coil to the floor, standing still and at 4 g in transport. -> load_path.json
Run after stack.py, heat.py, quench_loads.py, joint3d.py and shell_loads.py."""
import json,os; from model import *; pi=np.pi; g=9.81; R=HS+'/../..'
J=lambda f:json.load(open(R+'/'+f)); Q=J('analysis/structure/quench_loads.json')['cases']['full_field']; JT=J('analysis/structure/joint3d_screws_at_862.json'); j0=J('analysis/structure/joint3d.json')['cases']['full_field, nominal clamp']; j_=JT['cases']['full_field, nominal clamp']; SH=J('analysis/structure/shell_loads.json')['cases']; H=J('analysis/cryo/heat.json')['supports']; SX=next(d for d in J('analysis/cryo/stack.json')['discrete'] if d['id']=='STRAP'); PIN=SX['pin']; MS=J('cad/export/mass_summary.json'); MK=J('cad/export/mass.json')
ids={p['id'] for p in J('cad/export/page_model.json')['parts']}|set(MK)
Y4,Y3=431.,170.; G=lambda i:(ST[i]['r_in'],ST[i]['r_out'],ST[i]['z1'],ST[i]['z2']); m3,s1,tube,web=(G(i) for i in ('M3','S1','F_CENTRE','WEB')); F=Q['F_kN']; ring=lambda q:pi*(q[1]**2-q[0]**2); v={k[:-13]:x for k,x in Q['steel_vonMises_MPa'].items()}
r=lambda x,n=1:None if x is None or x!=x else round(float(x),n)
num=lambda v:None if v is None or v!=v else v
def step(parts,does,kN,MPa,basis,limit=None,why_limit=None,**k):
    d=dict(parts=parts if isinstance(parts,list) else [parts],does=does,kN=r(kN),MPa=r(MPa,2 if MPa is not None and abs(MPa)<10 else 0),stress_is=basis)
    if limit: d.update(limit_MPa=limit,limit_is=why_limit,factor=r(limit/abs(MPa),1))
    d.update(k); return d
C4='316L yield at 4 K, published'; f3,f2,f1,fs=abs(F['M3+']),abs(F['M2+']),abs(F['M1+']),F['S1+']; At=ring(tube)
end=dict(what='the pull on one end coil at full field',total_kN=r(f3),tonnes_force=r(f3/g,0),steps=[
 step('coil_M3p','the other coils pull it toward the middle of the magnet; it leans on its inner cheek',f3,f3/ring(m3)/1e3,'force over the side of the coil'),
 step('former_main','thrust flange, 45 mm thick: turns the push inward to the centre tube',f3,v['thrust_flange'],'computed, through the wall, cooldown and bands included',Y4,C4),
 step('former_main','centre tube between the web and coil M2, squeezed lengthwise',f3,f3/At/1e3,'force over the section',Y4,C4),
 step('former_main','centre tube between M2 and M1: M2 leans on its own cheek and adds its pull',f3+f2,(f3+f2)/At/1e3,'force over the section',Y4,C4,adds='coil_M2p'),
 step('former_main','centre tube at the middle of the magnet, M1 added',f3+f2+f1,(f3+f2+f1)/At/1e3,'force over the section; with cooldown and bands the two codes give %.0f and %.0f MPa'%(abs(Q['centre_tube_midgap_MPa']['calculix']),abs(Q['centre_tube_midgap_MPa']['fenicsx'])),Y4,C4,adds='coil_M1p'),
 step(['former_main','coil_M1m','coil_M2m','coil_M3m'],'the same push comes from the other end. The two cancel here; nothing is left over for the floor',f3+f2+f1,None,'equal and opposite')])
sc=j_['screw_kN']; sh=dict(what='the push on one shield coil at full field',total_kN=r(fs),tonnes_force=r(fs/g,0),steps=[
 step('coil_S1p','the main coils push it away from the middle; the twin pulls it back with 146 kN and the centre coil with 67; %.0f are left'%fs,fs,fs/ring(s1)/1e3,'force over the side of the coil'),
 step('s1_bobbin_p','outer flange, 25 mm',fs,v['S1_outer_flange'],'computed, through the wall, cooldown and bands included',Y4,C4),
 step('s1_bobbin_p','bobbin tube, stretched',fs,v['S1_tube'],'computed, through the wall, cooldown and bands included',Y4,C4),
 step('bolts_s1','36 screws on a circle of 862 mm pull the bobbin to the web; the three nearest to each tie bar carry most',fs,sc['M12 beside bar']/.0843,'the most loaded screw, %.0f kN, clamp included'%sc['M12 beside bar'],600,'proof stress of A4-80',per_screw_kN=sc,as_drawn_before_MPa=r(j0['screw_kN']['M12 beside bar']/.0843,0)),
 step('web_p','the web bends between the screws and the bars',fs,j_['web_vonMises_MPa_clear_of_screws_and_corners'],'computed with joints free to part, clamp included; still rising with a finer mesh',Y4,C4,as_drawn_before_MPa=r(j0['web_vonMises_MPa_clear_of_screws_and_corners'],0)),
 step('bolts_tie','12 screws',fs,sc['M20 tie bar']/.245,'%.0f kN each, clamp included'%sc['M20 tie bar'],600,'proof stress of A4-80'),
 step('tie_bars','12 bars, stretched',fs,fs/A_TIE/1e3,'force over the section; the two codes give %.0f and %.0f MPa'%(Q['tie_bar_MPa']['calculix'],Q['tie_bar_MPa']['fenicsx']),Y4,C4),
 step(['bolts_tie','web_m','bolts_s1','s1_bobbin_m','coil_S1m'],'the twin pulls just as hard at the other end. Closed; nothing reaches the floor',fs,None,'equal and opposite')])
Wm=MS['by_group_kg']['magnet']*g/1e3; Wc=H['weight_kN']; Wt=(MS['scanner_total_kg']-MS['by_group_kg']['patient'])*g/1e3; T1=H['pretension_cold_kN']+H['T_static_1g_kN']; T4=H['T_max_kN']; A=H['area_each_mm2']
d=PIN['dia']; ri_,t_=d/2,A*1e-6/2/PIN['strap_width']; x=(ri_+t_)/ri_; KL=(x*x+1)/(x+1); arm=PIN['cheek_inner']+PIN['cheek_thick']/2-PIN['strap_width']/4; pinM=lambda T,dd=d,a=arm:T*1e3/2*a/(pi*dd**3/32)/1e6; old=lambda T:pinM(T,.012,.0285-.0075)
seat=lambda W:(W/2*1e3*(E_S/2/(1-.28**2))*(1/.4878-1/.4880)/(pi*.0117))**.5/1e6
rad=H['length_m']; ro=ST['HV_SHELL']['r_out']; e_=SX['r_inner_end']-ro; b_,d_,a_=PIN['cheek_thick'],.046,.008*.7071
def weld(T): s=T*1e3/(2*2*(b_+d_)*a_); m=T*1e3/2*e_/((b_*d_+d_*d_/3)*a_); return (s*s+m*m)**.5/1e6
sh_=lambda n,gv,k,w='proposed':(SH.get(f'{n}, {w}, {gv} g') or SH.get(f'{n}, {w}, {gv} g, coarse') or {k:float('nan')})[k]
def weight(gv):
    T=T1 if gv==1 else T4; S=[
     step('coil_M3p','one end coil, %.0f kg, rests in its pocket'%MK['coil_M3p']['mass_kg'],MK['coil_M3p']['mass_kg']*g*gv/1e3,MK['coil_M3p']['mass_kg']*g*gv/(2*m3[0]*(m3[3]-m3[2]))/1e6,'weight over the shadow of the coil'),
     step('former_main','carries every coil, web, bar and bobbin, %.1f t, like a beam on its two ends'%(MS['by_group_kg']['magnet']/1e3),Wm*gv,seat(Wm*gv),'pressure where the former ends rest in the end plate lips, by hand (two round surfaces 0.2 mm apart)',Y4,C4),
     step(['he_end_p','he_end_m','he_shell'],'end plates and the thick shell lips lead it out to the lugs; vessel and helium add their own weight',Wc*gv,max(sh_('helium_vessel',gv,k) for k in ('beside_lugs_vonMises_MPa','elsewhere_vonMises_MPa')),'computed, shell model, beside the lugs',Y4,C4,as_drawn_before_MPa=r(max(sh_('helium_vessel',gv,k,'as drawn') for k in ('beside_lugs_vonMises_MPa','at_keys_vonMises_MPa')),0)),
     step('he_lugs','eight lugs; the welds of the four upper ones carry the weight',T,weld(T),'per lug: shear and bending in the 8 mm fillet welds, by hand',224,'EN 1993-1-8 weld in 316L, warm'),
     step('he_lugs','the 20 mm pin in the lug bends between its cheeks',T,pinM(T),'per pin, by hand, supported at mid cheek',1030,'Inconel 718, aged, warm yield, from memory',with_the_12_mm_pin_drawn_before_MPa=r(old(T),0)),
     step('straps','glass-epoxy loops, the only bridge from 4 K to room temperature',T,T*1e3/A*KL,'per strap: tension times %.2f for the bend round the pin, by hand'%KL,1100,'S-glass and epoxy, assumed'),
     step('strap_rods','M20 rods of Inconel through the wall of the vacuum vessel',T,T*1e3/272,'per rod, over the thread',1030,'Inconel 718, aged, warm yield, from memory'),
     step(['strap_washers','strap_ports'],'the rod nuts press a washer on the step in the port',T,T*1e3/(pi/4*(40**2-22**2)),'per port, pressure under a 40 mm washer',Y3,'304L yield, warm, from memory'),
     step('vac_shell','from the ports down the wall to the feet',Wc*gv,max(sh_('vacuum_vessel',gv,k) for k in ('at_strap_ports_vonMises_MPa','at_feet_vonMises_MPa','elsewhere_vonMises_MPa')),'computed, shell model with 8 mm doubler plates. The atmosphere adds about 12 MPa in the shell, by hand; the factor counts it',Y3-12.5,'304L yield 170, warm, from memory, less 12 for the atmosphere',as_drawn_before_MPa=r(max(sh_('vacuum_vessel',gv,k,'as drawn') for k in ('at_strap_ports_vonMises_MPa','at_feet_vonMises_MPa','elsewhere_vonMises_MPa')),0)),
     step('feet','four boxes of 12 mm plate; the vessel, shield, gradient and radio coils have joined the load',Wt*gv,Wt*gv*1e3/4/(2*(.20+.22)*.012-4*.012**2)/1e6,'per foot: a quarter of the load over its walls',Y3,'304L yield, warm, from memory',per_foot_kN=r(Wt*gv/4))]
    if gv==1: p=Wt/4/(.24*.26); S+=[step('pads','four pads, 240 x 260 mm',Wt,p/1e3,'per pad',kPa=r(p,0),per_pad_kN=r(Wt/4)),step('floor','concrete',Wt,p/1e3,'under each pad',13.3,'design strength of C20/25 concrete, EN 1992, from memory',kPa=r(p,0))]
    else: S+=[step('floor','not reached: on the lorry the feet stand in a transport frame, which is not drawn. It must hold this load through four feet',Wt*gv,None,'',per_foot_kN=r(Wt*gv/4))]
    return S
W=dict(what='the weight, from the end coil to the floor',standing_cold_1g=weight(1),transport_4g_down=weight(4),note='supports as changed on 24 December (shell_loads.json): keys out, former ends in the end plate lips, lugs beside the end plates, 20 mm pins, doubler plates. The numbers of the old drawing are kept beside them. 4 g is assumed, one direction at a time. Load shared evenly by the four feet, assumed. No fatigue check. Not counted here: the helium pressure pushes the tank down with %.1f kN more at 1.05 bar, because the three tubes let it out at the top (neck.json)'%J('analysis/structure/neck.json')['pressure_pushes_the_tank_down_kN']['at_1p05bar'])
o=dict(what=__doc__.split(' Run after')[0].strip(),cls='computed; hand where it says so',units='kN, MPa, kPa',checked_twice='forces: coil_forces and the inductance matrix agree on the sum to 0.1 %; centre tube and tie bars: two codes',end_coil=end,shield_coil=sh,weight=W); miss=set()
for c in (end['steps'],sh['steps'],W['standing_cold_1g'],W['transport_4g_down']):
    for s in c: miss|={p for p in s['parts'] if p not in ids}
o['parts_not_in_the_CAD_yet']=sorted(miss); json.dump(o,open(HS+'/load_path.json','w'),indent=1)
for n,c in (('END COIL',end['steps']),('SHIELD COIL',sh['steps']),('WEIGHT 1 g',W['standing_cold_1g']),('WEIGHT 4 g',W['transport_4g_down'])): print(n); [print('  %-28s %8s kN %8s MPa  x%-6s %s'%('+'.join(s['parts'])[:28],s['kN'],s['MPa'],s.get('factor','-'),{k:x for k,x in s.items() if k in('as_drawn_before_MPa','with_the_12_mm_pin_drawn_before_MPa','kPa','per_foot_kN')} or '')) for s in c]
print('not in CAD:',miss)
