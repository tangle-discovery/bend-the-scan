"""Part cards, build schedule and quench histories for the page, all read from result files."""
import json, csv, os, sys
def fill(D,R):
    J=lambda f:json.load(open(R+'/'+f)); X=lambda f:os.path.exists(R+'/'+f); pi=D['partInfo']; mg=J('analysis/magnet/magnet.json')
    for p in D['model']['parts']+D['model'].get('external_parts',[]):
        pi[p['id']]=dict(name=p['name'],why=p.get('why',''),build_step=p.get('build_step'),rows=[['Material',p['material']]] if p.get('material') else [])
    D['model'].pop('external_parts',None)
    if X('parts.csv'):
        for r in csv.DictReader(open(R+'/parts.csv')):
            i=pi.setdefault(r['id'],dict(rows=[])); i['name']=r['name']; i['why']=r['why']; m=float(r['mass_kg'] or 0); n=r['count']
            i['mass']=(f'{m:,.0f} kg' if m>=10 else f'{m:.1f} kg') if m else ''
            i['rows']=[[a,b] for a,b in (('How many',n),('Material',r['material']),('Made by',r['process']),('Mass',i['mass']),('Buy',r['supplier_part'])) if b]
    for n,v in mg['coils'].items():
        i=pi.setdefault('coil_'+n.replace('+','p').replace('-','m'),dict(rows=[])); c=next(c for c in D['coils'] if c['name']==n)
        i['rows']=i.get('rows',[])+[['Turns',f"{round(abs(c['NI'])/mg['I_op_A']):,}"],['Current',f"{mg['I_op_A']:.1f} A, {'with' if c['NI']>0 else 'against'} the main field"],['Peak field',f"{v['Bpk']:.2f} T, computed"],
            ['Quenches at',f"{v['Tcs_K']:.1f} K; runs at 4.2 K"],['Pushes along the bore',f"{v['Fz_kN']:+,.0f} kN" if abs(v['Fz_kN'])>.5 else 'balanced'],['Wire',f"{v['wire_km']:.1f} km"]]
    if X('build.json'):
        b=J('build.json'); S=b['steps'] if isinstance(b,dict) else b
        D['build']=dict(hours_per_day=b.get('hours_per_day',24) if isinstance(b,dict) else 24,steps=[dict(id=s['id'],name=s['name'],desc=s.get('desc',''),check=s.get('check',''),hours=s['hours'],start=s.get('start_h',s.get('start',0)),critical=bool(s.get('critical')),parts=s.get('parts',[]),**{'class':s.get('class','')}) for s in S])
    names=[c['name'] for c in D['coils']]; cases={}
    import numpy as np
    for lab,f in (('Protected: heaters fire','design'),('Heaters fail','fail')):
        if not X(f'analysis/quench/res_{f}.json'): continue
        h=J(f'analysis/quench/res_{f}.json')['hist']; h=[q for q in h if q['t']<=(14 if f=='design' else 24)]; h=h[::max(1,len(h)//150)]
        r=lambda k,i,d:[round(q[k][i],d) for q in h]
        c=dict(t=[round(q['t'],3) for q in h],I={n:r('I',i,1) for i,n in enumerate(names)},T={n:r('Tavg',i,1) for i,n in enumerate(names)},Th={n:r('Tmax',i,1) for i,n in enumerate(names)})
        c['B0']=[round(D['B0']*sum(mg_b[n]*q['I'][i]/mg['I_op_A'] for i,n in enumerate(names)),4) for q in h] if (mg_b:=share(D)) else []
        cases[lab]=c
    if X('analysis/quench/event.json'):
        E=J('analysis/quench/event.json'); cases={}; vf=J('analysis/quench/vent.json'); vj=vf['vent_cases']; dn=round(1e3*vf['choice']['vent_id_m']); V={k+'_DN150':vj[f'{k}_DN{dn}'] for k in('design','fail')}  # the pipe that is drawn
        for lab,e in (('Protected: heaters fire',E),('Heaters fail',E['fail'])):
            n=sum(t<=e['current_under_1pct_at_s']+6 for t in e['t_s']); q=lambda k,d=4:[round(v,d) for v in e[k][:n]]
            cases[lab]=dict(t=q('t_s',3),B0=q('B0_T'),He=q('helium_boiled_L',1),flow=q('vent_kg_s'),P=q('vessel_bar_abs',3),flowMax=e['peak']['vent_kg_s'],HeTot=V['design_DN150' if e is E else 'fail_DN150']['boiled_L'],worst=None if e is E else max((c['T_hot_K'],k) for k,c in J('analysis/quench/quench.json')['cases'].items() if k.endswith('_fail') or k=='fail')[0],heat=e['heaters_fire_at_s'],t1=e['current_under_1pct_at_s'],**{a:{c:[round(v,1) for v in w[:n]] for c,w in e[b].items()} for a,b in (('I','I_A'),('T','Tavg_K'),('Th','Tmax_K'))})
    if cases: D['quench']=dict(next(iter(cases.values())),cases=cases)
    pr=J('analysis/magnet/pairs.json')['on']; hd=J('analysis/magnet/hold.json')['coils']; ms=J('cad/export/mass_summary.json') if X('cad/export/mass_summary.json') else None; g_=9.80665; fm=next(p for p in D['model']['parts'] if p['id']=='former_main'); mid=[q[0] for P in ([fm['revolve']] if fm.get('revolve') else fm['revolves']) for q in P]
    st=json.load(open(R+'/analysis/cryo/stack.json')); ct=next((c for c in st.get('cylinders',st.get('parts',[])) if 'entre tube' in c.get('name','')),None)
    if X('analysis/structure/fits.json'):
        sys.path.insert(0,R+'/analysis/cryo'); import props; fj=J('analysis/structure/fits.json'); T_=[4,20,40,60,80,100,120,140,160,180,200,220,240,250,260,265,270,275,280,285,293]
        con=lambda m:[max(0,-float(props.dl(m,t))) for t in T_]; s3,al=con('316L'),con('Al'); tot=s3[0]; r_he=918.
        # a plain tube fixed at both ends gives way at 0.1 % stretch (fits.json); stretch grows with the shrinking of the steel
        def T_at(full): 
            f=1e-3/full*tot; k=next(i for i in range(len(T_)) if s3[i]<=f); u=(s3[k-1]-f)/(s3[k-1]-s3[k]); return T_[k-1]+u*(T_[k]-T_[k-1])
        ts,tn=T_at(8.9e-3),T_at(7.1e-3); m_he=next(p for p in D['model']['parts'] if p['id']=='he_end_p'); cold={'screws of plates, joint block, switch and lead socket':None,'shield end plates, M5 screws':None,'glass strip in the slit of the shield bore tube':None,'shield on its hangers':None,'helium necks, both':tn,'cold head sleeve':ts,'shield chimneys to neck and sleeve rings':None,}  # the cold head on its ring failed too, but its row says the cold neither helps nor hurts
        assert set(cold)<={r['id'] for r in fj['rows']},'fits.json: names moved'
        D['cold']=dict(changed=not set(cold)&set(fj['still_open_in_the_drawing']),T=T_,steel=[round(x,7) for x in s3],alu=[round(x,7) for x in al],r_mm=r_he,len_mm=2e3*max(z for q in m_he['revolve'] for z in q[1:2]),vessel_mm=r_he*tot,sleeve_C=round(ts-273.15),neck_C=round(tn-273.15),rows=[[r['id'].replace('(drawn until 24 December)','').strip(),r.get('warm') or '',r.get('cold') or '',r.get('energised') or '',r['parts'],'cold' if r['id'] in cold else 'other' if r['id'] in fj['failed_as_first_drawn'] else '',cold.get(r['id'])] for r in fj['rows']])
    if X('analysis/edge/cold_magnet.json'): D['slip_um']=J('analysis/edge/cold_magnet.json')['slip']['M3']['slip_um_wire_alone']
    lp=J('analysis/structure/load_path.json')['end_coil']['steps'] if X('analysis/structure/load_path.json') else None      # a remix does not rerun the 3D joint study behind it
    D['load']=dict(mid_factor=lp and lp[4]['factor'],least_factor=lp and min(q['factor'] for q in lp if q.get('factor')),mid_t=lp and lp[4]['kN']/9.80665,M3_t=abs(hd['M3+']['pull_t']),S1_t=abs(hd['S1+']['pull_t']),S1_twin_t=abs(pr['S1+']['from_shield_twin_kN'])/g_,tube_mm=(ct['r_out']-ct['r_in'])*1e3 if ct else None,cold_t=J('analysis/cryo/heat.json')['supports']['weight_kN']/g_,total_t=(ms['magnet_with_helium_kg']+ms['gradient_assembly_kg']+ms['by_group_kg']['rf'])/1e3 if ms else light_total(st['totals']))
    if X('analysis/safety/room_air.json') and X('analysis/safety/relief.json') and X('analysis/safety/pull.json'):
        ra=J('analysis/safety/room_air.json'); rl=J('analysis/safety/relief.json'); pu=J('analysis/safety/pull.json'); r3=lambda v:[float('%.3g'%x) for x in v]; al=J('analysis/safety/alarm.json') if X('analysis/safety/alarm.json') else {}
        ca={n:dict({q:r3(ra['cases'][n]['trace'][q][:81:2]) for q in ('t_s','ceiling','standing_mouth','lying_on_table','crawling')},door=ra['cases'][n]['push_on_door_kN'],mouth=ra['cases'][n]['seconds_to_pct']['standing_mouth']) for n in ('leak_5_pct','leak_20_pct','vent_blocked_all_into_room')}
        VR=J('analysis/quench/vent.json')['choice'].get('pipe_rule'); VR=VR if VR and 'longest_m' in VR else None; cl=rl['vent_closed_no_second_path']['quench']; ch=rl['second_path_chosen']; tr2=ch['cases']['quench'].get('trace')
        D['off']=dict(pull=[[float(k.split()[0]),v['oxygen_bottle_times_own_weight']] for k,v in pu['along_bore'].items()],bottle=pu['things']['oxygen_bottle'],face_z=pu.get('face_m',.85),face_v=pu['oxygen_bottle']['speed_at_face_from_2_m_m_s'],slides=pu['oxygen_bottle']['slides_on_floor_at_m'],own=pu['oxygen_bottle']['pulls_its_own_weight_at_m'],
            rule=[VR['longest_m'],VR['most_bends']] if VR else None,room=ra['room'],heights=ra['heights_m'],cases=ca,marks=rl['marks_bar_abs'],to=cl['seconds_to'],peak=cl['P_peak_bar_abs'],closed=[r3(cl['trace']['t_s'][:51]),r3(cl['trace']['bar_abs'][:51])],second=dict(opens=ch['opens_bar_abs'],peak=ch['cases']['quench']['P_peak_bar_abs'],worst=ch['worst_bar_abs'],neck=ch['neck_id_m'],trace=[r3(tr2['t_s'][:51]),r3(tr2['bar_abs'][:51])] if tr2 else None),alarm=dict(levels_pct=al['levels_pct'],secs=al['seconds_to_alarm'],bang=al['quench_horn']['disc_opens_at_s'],horn=al['quench_horn']['at_s'],heights=[s['height_m'] for s in al['sensors']]))
    if X('remix_reference.json'): D['remix']=J('design.json')['name']      # made by remix.py: studies done only for the reference are left out (edge) or say whose they are (known)
    if X('analysis/edge/shim_limit.json') and 'remix' not in D:
        el=J('analysis/edge/shim_limit.json'); r3=lambda v:[float('%.3g'%x) for x in v]; ex=el['example']
        D['edge']=dict(tmax=el['settings']['base']['geometry']['tmax'],unit={k:round(v,3) for k,v in ex['unit_errors'].items() if k[:3] in('dx_','dy_','dz_','tx_')},
            steps=[dict(sigma_mm=s['sigma_mm'],ppm_before=s['ppm_before'],ppm_after=s['ppm_after'],kg=s['kg'],full=s['full'],mm=[r3(q) for q in s['mm']],before=r3(s['before']),after=r3(s['after'])) for s in ex['steps']],
            set={n:dict(sigma=s['sigma_mm'],**{'pass':r3(s['fraction_under_10ppm'])},s50=s['s50_mm']['value'],lo=s['s50_mm']['low95'],hi=s['s50_mm']['high95'],ratio=(s['s50_mm'].get('ratio_to_base') or dict(value=1))['value']) for n,s in el['settings'].items()},
            rounds={n:[[c['corrections'],c['s50_mm'],c['low95'],c['high95']] for c in v['as assumed: 0.5 mm, 1%']['by_corrections'] if c['corrections']<=5] for n,v in el.get('rounds',{}).items() if 'as assumed: 0.5 mm, 1%' in v},
            fix=(lambda at:[r for r in (['as drawn, corrected once',at(el['rounds']['base']['as assumed: 0.5 mm, 1%'],1)],['as drawn, corrected twice',at(el['rounds']['base']['as assumed: 0.5 mm, 1%'],2)],['15 mm of steel, corrected twice',at(el['builder']['15 mm deep'],2)]) if r[1] is not None])(lambda v,c:next((round(32*q['share'][v['sigma_mm'].index(1.0)]) for q in v['by_corrections'] if q['corrections']==c),None)) if '15 mm deep' in el.get('builder',{}) else None,
            last=J('analysis/edge/page_text.json')['last'] if X('analysis/edge/page_text.json') else ['Endless room did not save it.','(text waits for the checks)'])
    if X('analysis/edge/lift_loop.json') and X('analysis/edge/lift_tram.json') and 'remix' not in D:
        lt=J('analysis/edge/lift_tram.json'); ll=J('analysis/edge/lift_loop.json'); lo=ll['loop']['three_pairs']
        tm=J('analysis/edge/lift_time.json') if X('analysis/edge/lift_time.json') else None; lag=lambda q: (lambda k,v:float(np.interp(.632*q['left_in_the_end'],v,k)))([float(a) for a in q['left_after_s']],list(q['left_after_s'].values()))
        D['lift']=dict(time=(lambda c:dict(half=c['half_way_s'],after5=c['left_after_5_s'],lag=c['lag_s'],lag_loop=lag(tm['with_three_pair_loop']['mid'])))(tm['seams']['cases']['bore tube and end plates let no current round, outer shell like solid metal']) if tm else None,beside=[[r['distance_m'],abs(r['own_with_coils_nT']+r['earth_with_coils_nT'])] for r in lt['table']['shielded, beside']],ours=lt['uniform_field_that_survives']['shielded'],nT_per_Hz=1/42.577478518e-3,curve=[p for p in ll['curve']['points'] if p[0]<76],loop=dict(left=lo['left_at_centre'],one=ll['loop']['one_pair_spread_wide']['left_at_centre'],turns=lo['turns_in_all'],off_A=abs(lo['five_mm_off']['all_rings_5_mm_larger']['ramp_current_without_switch_A'])))
    if X('analysis/edge/hurried.json') and 'remix' not in D: q=J('analysis/edge/hurried.json'); D['hurry']={k:q[k] for k in('fov_mm','rows','png')}
    D['Iop']=mg['I_op_A']; D['energy']=mg['energy_MJ']; D['wire_km']=mg['wire_km']; D['mass']=J('analysis/cryo/heat.json')['supports']['weight_kN']*1e3/9.81
    if X('analysis/gradient/sound.json'): D['sound']=page_sound(J('analysis/gradient/sound.json'))
    if X('frontier.jsonl') and X('frontier/page.json'):
        rows={r['id']:r for r in map(json.loads,filter(str.strip,open(R+'/frontier.jsonl')))}
        D['known']=[dict(rows[p['id']],**p) for p in J('frontier/page.json')]
    D.setdefault('text',{})
    d=R+'/page/text'
    if os.path.isdir(d):
        for f in os.listdir(d): D['text'][f.split('.')[0]]=fmt(open(d+'/'+f).read(),J,D)
def share(D):
    import em; b={c['name']:em.zonal([(c['r1'],c['r2'],c['z1'],c['z2'],c['NI'])],2,.2)[0] for c in D['coils']}; s=sum(b.values()); return {k:v/s for k,v in b.items()}

def five(d):
    n=lambda v:'' if v is None else ' / '.join(n(x) for x in v) if isinstance(v,list) else f'{v:.3g}' if isinstance(v,(int,float)) else str(v)
    o=''
    for q in d['questions']:
        rows=''.join(f"<tr><td>{r['quantity']}</td><td>{n(r['ours'])} {r['unit']}</td><td>"+(f"<a href=\"{r['url']}\" target=\"_blank\" rel=\"noopener\">{n(r['theirs'])}</a> {r['their_machine']}" if r['theirs'] is not None else 'none published')+f"</td><td class=\"{dict(worse='miss',better='hit').get(r['verdict'],'')}\">{r['verdict'] if r['theirs'] is not None else ''}</td></tr>" for r in q['rows'])
        o+=f"<h3>{q['q']}</h3><p>{q['answer']}</p><p class=\"soft\"><b>Weak spot.</b> {q['weak_spot']}</p><details><summary>The numbers</summary><div class=\"scroll\"><table><tr><th>What</th><th>Ours</th><th>Theirs</th><th></th></tr>{rows}</table></div></details>"
    return o

def light_total(t):
    """Tonnes on the floor without the solid model (a quick remix): cryostat sums and 0.125 kg of helium per litre, plus 5 % for fittings; gradient tube at 2.11 kg per litre; 65 kg of
    radio coil. The 5 % and the 2.11 are what the reference solid model weighs. That model gives the real number when it has been run."""
    import math; from params import R_GX,R_SZ,L_GRAD
    return ((t['cold_mass_kg']+t['shield50_kg']+t['vacuum_vessel_kg']+.125*t['helium_liquid_L'])*1.053+2107*math.pi*((R_SZ+.008)**2-(R_GX-.01)**2)*L_GRAD+65)/1e3

def page_sound(s): return s.get('page',s)

def fmt(s,J,D):
    """Every number in the page text comes from a result file: {{expression:format}}."""
    import re
    e=dict(g=J('analysis/gradient/gradient.json'),h=J('analysis/cryo/heat.json'),m=J('analysis/magnet/magnet.json'),t=J('tolerances/mc.json'),rf=J('analysis/rf/rf.json'),abs=abs); e['ns']=e['g']['nerve_stimulation']
    b=J('build.json'); e['b']=dict(steps=len(b['steps']),totals=b['totals'])
    pm=J('tolerances/per_mm.json'); e['pm']=pm['coils']
    rows=[]
    for r in J('validation/validation.json')['rows']:
        q=r['quantity']; k=r['magnet']
        ms=r['reference_kind'].startswith('MEASURED')
        if ms or ('1.5 T whole' in k and (q in('central field','stored energy','peak field bundle 3','5 gauss axial') or q.startswith('evenness'))) or ('7 T' in k and (q.startswith('peak to peak') or q=='inductance')):
            x=r['error_pct']; rows.append(f"<tr><td>{k}: {q}, {r['unit']}{' <b>(measured)</b>' if ms else ''}</td><td>{r['published']:.4g}</td><td>{r['ours']:.4g}</td><td class={'hit' if abs(x)<5 else 'miss'}>{x:+.1f}%</td></tr>")
    mo=J('validation/more_magnets_result.json'); ga=mo['garrett']; hm=mo['head05']; z=mo['z12']; A=[ga['0.2 % limit'],ga['1.0 % limit']]; nn=sum(a['coils'] for a in A); ok=sum(a['agree_inside_last_digit'] for a in A)
    rows.append(f"<tr><td>615 coils computed in 1969: where along the axis the field has changed by 0.2% and by 1%, to the last printed digit</td><td>{nn}</td><td>{ok} agree</td><td class={'hit' if ok==nn else 'miss'}>{'all' if ok==nn else nn-ok}{'' if ok==nn else ' miss'}</td></tr>")
    for t,p,o in (('Small shim coil, Z1, Hz/cm per ampere <b>(measured)</b>',z['Z1']['measured']['measured'],z['Z1']['measured']['ours']),('0.5 T head magnet: evenness 26 cm, peak to peak, ppm',hm['published']['pp_ppm'],hm['ours_ppm']['pp'])): x=100*(o/p-1); rows.append(f"<tr><td>{t}</td><td>{p:.4g}</td><td>{o:.4g}</td><td class={'hit' if abs(x)<5 else 'miss'}>{x:+.1f}%</td></tr>")
    e['vt']=''.join(rows)
    e['ra']=J('analysis/safety/room_air.json'); e['rl']=J('analysis/safety/relief.json')
    e['qq']=J('analysis/quench/quench.json'); e['max']=max; e['ev']=J('validation/evenness.json')['magnets']; e['sw']=J('tolerances/sweep.json')['sweep']; e['five']=five(J('analysis/five.json'))
    def r(m):
        x=m.group(1); i=x.rfind(':'); f=x[i+1:] if i>0 and re.fullmatch(r'[,.0-9a-z]+',x[i+1:]) else ''; return format(eval(x[:i] if f else x,{},e),f)
    return re.sub(r'\{\{(.+?)\}\}',r,s)
