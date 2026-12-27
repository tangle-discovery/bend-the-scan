"""Compares recomputed headline numbers with the committed ones. Three kinds of check: nothing drifted; no result breaks a design rule; the README prints what the files hold.
python check.py REPO COPY      python check.py --selftest REPO  (wrecks a copy on purpose; every wreck must be caught)"""
import json,sys,os,re,glob
M='analysis/magnet/magnet.json'; Q='analysis/quench/'
DRIFT=[(M,'*',.01),('tolerances/mc.json','builds.*.second_fit',.02),('tolerances/mc.json','builds.*.kg',.02),('tolerances/mc.json','as_built_ppm_pp_5_50_95.*',.01),
   ('validation/validation.json','rows.*.ours',.01),('validation/wire.json','*',.02),('analysis/cryo/heat.json','*',.02),('analysis/rf/rf.json','*',.03),('analysis/gradient/pns.json','*',.02),('analysis/gradient/gradient.json','*',.02),
   ('analysis/structure/vessels.json','*',.03),('analysis/structure/ccx_coldmass.json','*',.05),(Q+'res_design.json','*',.03),(Q+'res_fail.json','T_hot_K',.03),(Q+'res_M1_fail.json','T_hot_K',.03),(Q+'vent.json','vent_cases.*.P_peak_bar_abs',.03),('analysis/structure/load_path.json','*',.03),('analysis/structure/fits.json','*at_4K',.01),(Q+'event.json','B0_T.*',.03),('analysis/safety/relief.json','second_path_chosen.cases.*.P_peak_bar_abs',.03),('analysis/five.json','questions.*.rows.*.ours*',.03),
   ('analysis/magnet/pairs.json','*',.01),('analysis/magnet/hold.json','*',.01),(Q+'shield_flip.json','worst.S1_least_kN',.05),('validation/evenness.json','*',.01),
   ('validation/more_magnets_result.json','*agree_inside_last_digit',0),('validation/more_magnets_result.json','*ours_ppm.pp',.01),('validation/more_magnets_result.json','z12.*.measured.ours',.001)]
# (what, file, path, lowest, highest, why)
RULES=[('wire current share',M,'*I_over_Ic*',0,.8,'wire data sheet practice'),('protected hot spot K',Q+'res_design.json','T_hot_K',0,150,'epoxy and copper'),('heaters-dead hot spot K, worst start',Q+'quench.json','cases.*fail.T_hot_K',0,300,'usual limit for potted coils; 284 K leaves almost nothing'),('tank pressure in a quench, bar',Q+'event.json','peak.vessel_bar_abs',1,3,'helium vessel design pressure'),
   ('shimmed ppm, 45 cm','tolerances/mc.json','builds.median.second_fit',0,10,'design target'),('least factor on the weight path at 4 g','analysis/structure/load_path.json','weight.transport_4g_down.*.factor',1.1,1e9,'nothing on the way to the floor may yield'),('least factor on the pull, steel','analysis/structure/load_path.json','end_coil.steps.*.factor',1.5,1e9,'yield'),('the same with liquid in the pipe, bar','analysis/safety/relief.json','second_path_chosen.worst_bar_abs',1,3,'helium vessel design pressure; pipe at most 10 m'),('one neck shut and the vacuum lost, bar','analysis/quench/vent.json','vent_cases.loss_of_vacuum_6kW_m2_first_blocked.P_peak_bar_abs',1,3,'helium vessel design pressure'),('5 gauss along, m',M,'5G_axial_m',1,4.5,'site'),('shield coils on each other, kN (minus: together)','analysis/magnet/pairs.json','on.S1+.from_shield_twin_kN',-1e3,-1,'same current, same way: they pull together'),('of 615 coils of 1969, agreeing to the last digit','validation/more_magnets_result.json','*agree_inside_last_digit',615,615,'Garrett, ORNL-4281'),('scan sound dB(A)','analysis/gradient/sound.json','sequences.*.level.LAeq_dBA',40,125,'sanity')]
README=[(r'shimmed field.*?([\d.]+) ppm','tolerances/mc.json','builds.median.second_fit',.02),(r'wire margin is thin:\*\* ([\d.]+) K','analysis/five.json','questions.1.rows.5.ours',.05),(r'local gradient is off by up to (\d+)','analysis/five.json','questions.2.rows.0.ours.*',.05)]
import functools,copy
raw=functools.lru_cache(None)(lambda p:json.load(open(p)))
PATCH={}  # self-test only: a wrecked file, held in memory
load=lambda R,f:PATCH[f] if R=='wreck' and f in PATCH else raw(os.path.join(HOME if R=='wreck' else R,f))
HOME='.'
text=lambda R,f:PATCH[f] if R=='wreck' and f in PATCH else open(os.path.join(HOME if R=='wreck' else R,f)).read() if os.path.exists(os.path.join(HOME if R=='wreck' else R,f)) else ''
def flat(o,p=''):
    if isinstance(o,dict): return {k2:v for k in o for k2,v in flat(o[k],f'{p}{k}.').items()}
    if isinstance(o,list): return {k2:v for i,x in enumerate(o) for k2,v in flat(x,f'{p}{i}.').items()}
    return {p[:-1]:o} if isinstance(o,(int,float)) and not isinstance(o,bool) else {}
rx=lambda q:re.compile('.*' if q=='*' else re.escape(q).replace(r'\*','.*') if q.startswith('*') else re.escape(q).replace(r'\*',r'[^.]*'))
pick=lambda d,q:{k:v for k,v in d.items() if rx(q).fullmatch(k)}
def bools(o,p=''):
    if isinstance(o,dict):
        for k,v in o.items(): yield from ([(p+k,v)] if isinstance(v,bool) else bools(v,p+k+'.'))
    elif isinstance(o,list):
        for i,v in enumerate(o): yield from bools(v,f'{p}{i}.')
def compare(A,B,say=print):
    bad=n=0
    for f,q,tol in DRIFT:
        if PATCH and f not in PATCH: continue
        try: a,b=flat(load(A,f)),flat(load(B,f))
        except FileNotFoundError as e: say('MISSING',f); bad+=1; continue
        # timings differ by nature; He_L is added to the history later, by report.py
        a={k:v for k,v in pick(a,q).items() if not k.endswith(('wall_s','seconds')) and 'imbalance' not in k and not k.endswith('.He_L')}; big=max(map(abs,a.values()),default=0); d=[(k,v,b.get(k)) for k,v in a.items() if k not in b or abs(v-b[k])>tol*max(abs(v),1e-6*big)]
        if not a: say('MISSING',f,q); bad+=1
        n+=len(a); bad+=len(d); say(f"{'same ' if not d else 'DRIFT'} {f} {q} ({len(a)} numbers, within {tol:.0%})"); [say('      ',*x) for x in d[:6]]
    say(f'{n} numbers compared, {bad} drifted'); return bad
def rules(R,say=print):
    bad=0
    for what,f,q,lo,hi,why in RULES:
        if PATCH and f not in PATCH: continue
        v=pick(flat(load(R,f)),q); worst=[x for x in v.items() if not lo<=x[1]<=hi]
        if not v or worst: bad+=1; say('BREAKS',what,worst or 'not found',f'allowed {lo} to {hi} ({why})')
        else: say(f'keeps  {what}: {max(v.values()):.4g} (allowed {lo} to {hi}, {why})')
    H=HOME if R=='wreck' else R
    for f in (os.path.relpath(p,H) for p in glob.glob(H+'/analysis/**/*.json',recursive=True) if 'page_' not in p and '/res_' not in p and (not PATCH or os.path.relpath(p,H) in PATCH)):
        for k,v in bools(load(R,f)):
            if v is False and re.search(r'(^|[._])(ok|inside|fits_nerve_limit)$',k): bad+=1; say('BREAKS',f,k,'is false')
    t=text(R,'README.md')
    for r,f,q,tol in README:
        m=re.search(r,t,re.S); v=list(pick(flat(load(R,f)),q).values()); x=float(re.search(r'[\d.]+\d',m.group(1) or m.group(0)).group()) if m else None
        if x is None or not any(abs(x-y)<=tol*y+.05 for y in v): bad+=1; say('README says',x,'but',f,q,'holds',v[:4])
    s=text(R,'page/index.html')
    if not 5e5<len(s)<7e6 or 'Drag a coil' not in s: bad+=1; say('BREAKS page/index.html is missing, empty or over 7 MB')
    # a true number with a false reason: currents running the same way pull together, so no file a reader opens may say otherwise
    for f in ('parts.csv','build.json','cad/export/page_model.json','analysis/cryo/stack.json','page/index.html','README.md','decisions.jsonl'):
        m=re.search(r'shield coils push(es)? each other|push each other (apart|outward)',text(R,f))
        if m and (not PATCH or f in PATCH): bad+=1; say('FALSE REASON in',f,':',m.group(0))
    say(f'{bad} rules broken'); return bad
def selftest(R):
    global HOME; HOME=R; quiet=lambda *a:None; missed=0
    def put(o,path,v):
        k=path.split('.')
        while True:                                            # some keys have a dot inside, like '1.5'
            n=1 if isinstance(o,list) else next(n for n in range(1,len(k)+1) if '.'.join(k[:n]) in o); x='.'.join(k[:n]); x=int(x) if isinstance(o,list) else x; k=k[n:]
            if not k: o[x]=v; return
            o=o[x]
    W=[(f,next(iter(pick(flat(load(R,f)),q))),9e9) for f,q,_ in DRIFT]+[(f,next(iter(pick(flat(load(R,f)),q))),9e9) for _,f,q,*_ in RULES]+[('analysis/imaging/verify.json','whole_sequence.ok',False),('page/index.html',None,''),('README.md',None,'nothing'),('parts.csv',None,'The two shield coils push each other apart')]
    PATCH.clear()
    if rules(R,quiet)+compare(R,R,quiet): print('SELF-TEST VOID: the machine as committed does not pass'); return 1
    for f,path,v in W:
        PATCH.clear()
        if path is None: PATCH[f]=v
        else: o=copy.deepcopy(load(R,f)); put(o,path,v); PATCH[f]=o
        try: caught=rules('wreck',quiet)+compare(R,'wreck',quiet)
        except (KeyError,TypeError,ValueError) as e: caught=0; print('CRASH',f,path,repr(e))
        if not caught: missed+=1; print('NOT CAUGHT',f,path)
    print(f'self-test: {len(W)} wrecks, {missed} not caught'); return missed
if __name__=='__main__':
    if sys.argv[1]=='--selftest': sys.exit(bool(selftest(sys.argv[2])))
    sys.exit(bool(compare(*sys.argv[1:3])+rules(sys.argv[2])))
