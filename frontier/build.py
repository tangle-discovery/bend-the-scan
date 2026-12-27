"""Joins the rows in frontier/*.jsonl into frontier.jsonl. With --check, fetches every full-text source again and looks for the quote in it."""
import json,glob,os,re,sys,subprocess,tempfile
H=os.path.dirname(os.path.abspath(__file__)); rows=[json.loads(l) for f in sorted(glob.glob(H+'/*.jsonl')) for l in open(f) if l.strip()]
need=('id','kind','claim','who','when','how_found','physics','model','source'); ids=[r['id'] for r in rows]; assert len(set(ids))==len(ids),'same id twice'
for r in rows: assert all(r.get(k) for k in need),(r['id'],[k for k in need if not r.get(k)]); assert r['kind'] in('craft','settled','disputed','lost','open')
open(H+'/../frontier.jsonl','w').write(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in rows)); print(len(rows),'rows')
if '--check' in sys.argv:
    sq=lambda s:re.sub(r'[^\w]+','',s.replace('\u00ad','')).lower()
    def verdict(q,t):  # scans garble a letter here and there: ask that nine in ten of all 12-letter runs are present
        if q in t: return 'FOUND   '
        g=[q[i:i+12] in t for i in range(len(q)-11)]; r=sum(g)/max(1,len(g)); return f'{r:4.0%} ok ' if r>.9 else f'{r:4.0%} NO '
    def pdf(f):
        try: import fitz; return ' '.join(p.get_text() for p in fitz.open(f))
        except ImportError: import pypdf; return ' '.join(p.extract_text() or '' for p in pypdf.PdfReader(f).pages)
    def get(u):
        with tempfile.TemporaryDirectory() as t:
            f=t+'/x'; c=subprocess.run(['curl','-sSL','-m','150','-A','Mozilla/5.0','-o',f,'-w','%{http_code}',u],capture_output=True,text=True).stdout
            if not os.path.exists(f): return c,''
            if 'archive.org/details/' in u: return get(re.sub(r'details/([^/?]+).*',r'stream/\1/\1_djvu.txt',u))  # the scanned text, not the viewer
            b=open(f,'rb').read(); 
            if b[:4]==b'%PDF':
                try: return c,pdf(f)
                except Exception as e: return f'{c} (cut-off PDF: {type(e).__name__})',''
            return c,re.sub('<[^>]+>','',b.decode('utf8','replace'))
    def again(s):  # some archives answer a burst with a waiting page: ask once more, slowly
        c,t=get(s['url'])
        if ' NO ' in verdict(sq(s['quote']),sq(t)): import time; time.sleep(4); c,t=get(s['url'])
        return c,t
    from concurrent.futures import ThreadPoolExecutor
    S=[(r['id'],s) for r in rows for s in [r['source']]+[x.get(k) for x in r.get('sides',[]) for k in('source','also')] if isinstance(s,dict)]
    for (i,s),(c,t) in zip(S,ThreadPoolExecutor(4).map(lambda x:again(x[1]),S)): print('BY EYE  ' if s.get('quote_checked')=='read from page image' and ' NO ' in verdict(sq(s['quote']),sq(t)) else verdict(sq(s['quote']),sq(t)),i,c,len(t),s['url'][:70])  # BY EYE: the scan has no usable text; somebody read the page
