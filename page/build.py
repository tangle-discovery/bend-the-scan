"""Collect computed results into one JSON, bundle with esbuild, write page/index.html (one file, no network)."""
import json,sys,base64,subprocess,os,csv
import numpy as np
P=os.path.dirname(os.path.abspath(__file__)); R=os.path.dirname(P); sys.path.insert(0,R+'/analysis'); os.chdir(R)
from params import *; import em
J=lambda f:json.load(open(f)); X=os.path.exists; D={}
D['coils']=[dict(name=n,r1=c[0],r2=c[1],z1=c[2],z2=c[3],NI=c[4]) for n,c in coil_list()]; D['pitch']=[PITCH_Z,PITCH_R]
if X('cad/export/page_model.json'): D['model']=J('cad/export/page_model.json')
else:
    col={'300K':'#dfe5e4','50K':'#b9c7cc','4K':'#9fb3bd'}; pr=[]
    for q in J('analysis/cryo/stack.json')['parts']:
        if 'r_in' not in q or 'coil' in q['id'].lower(): continue
        a,b,c,d=q['r_in'],q['r_out'],q['z1'],q['z2']; y=[[[a,c],[b,c],[b,d],[a,d]]]
        if q.get('mirror'): y.append([[a,-d],[b,-d],[b,-c],[a,-c]])
        pr.append(dict(id=q['id'],name=q['name'],group='cryostat',color=col.get(q.get('stage'),'#b9c2c4'),revolves=y,explode=[0,0,0],material=q['material']))
    D['model']=dict(parts=pr)
D['partInfo']={}; D['vessel']=dict(r1=R_BORE_WARM,r2=R_VES_OUT,L=L_VES); D['B0']=B0
G='analysis/gradient/'
D['patterns']=J(G+'patterns.json') if X(G+'patterns.json') else {}
b64=lambda a:base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()
if X(G+'fields.npz'):
    f=np.load(G+'fields.npz'); ax=f['ax']; g=np.meshgrid(ax,ax,ax,indexing='ij'); gm=dict(n=len(ax),h=float(ax[1]-ax[0]),o=float(ax[0]),scale={}); m=len(ax)//2
    for k,i in(('GX',0),('GY',1),('GZ',2)):
        F=f[k]; hi=[m]*3; lo=[m]*3; hi[i]+=1; lo[i]-=1; s=(F[tuple(hi)]-F[tuple(lo)])/(ax[m+1]-ax[m-1]); d=np.nan_to_num(F/s-g[i]); d=np.clip(d,-.15,.15); q=np.abs(d).max()/32000; gm[k]=b64(np.round(d/q).astype('<i2')); gm['scale'][k]=float(q)
    D['gradmap']=gm
else: D['gradmap']=dict(n=2,h=.6,o=-.3,scale=dict(GX=0,GY=0,GZ=0),**{k:b64(np.zeros(8,'<i2')) for k in('GX','GY','GZ')})
D['lim']=dict(slew=150)
pp=J('analysis/magnet/perturb_page.json'); D['states']={k:[round(x,4) for x in (v if isinstance(v,list) else v['c'])] for k,v in pp['states'].items()}; L=int(len(D['states']['nominal'])**.5)-1; D['states'].update(L=L,r0=pp['r0_m'])
if X('analysis/imaging/page_phantom.json') and X('page/adapt_phantom.py'):
    sys.path.insert(0,P); import adapt_phantom; D['phantoms']=adapt_phantom.load(R); q=J('analysis/imaging/page_phantom.json'); D['fatT']=q['fat_shift_T']; D['noise']=[q['noise']['sigma_k'],q['Gr_T_m']*1e3]
else:
    n=128; ph={}; t=[None,dict(PD=.7,T1=800,T2=80),dict(PD=.1,T1=400,T2=10),dict(PD=1,T1=3500,T2=1500),dict(PD=.8,T1=1100,T2=95)]
    for v in('sagittal','axial'):
        c=(np.arange(n)+.5)/n-.5; V,U=np.meshgrid(c,c,indexing='ij'); l=np.zeros((n,n),'u1'); e=(U/.36)**2+(V/.42)**2; l[e<1]=1; l[e<.85]=2; l[e<.75]=4; l[(U/.08)**2+((V-.05)/.15)**2<1]=3
        ph['head_'+v]=dict(n=n,fov=.28,labels=b64(l),tissues=t)
        g=np.zeros((n,n),'u1'); r=np.hypot(U,V)<.44; i,j=np.indices((n,n)); g[r&~(((i%12)<2)|((j%12)<2))]=1; ph['grid_'+v]=dict(n=n,fov=.40,labels=b64(g),tissues=t)
    D['phantoms']=ph
for extra in('extra_data.py',):
    if X('page/'+extra): sys.path.insert(0,P); import extra_data; extra_data.fill(D,R)
json.dump(D,open('page/src/data.json','w'),separators=(',',':'))
import tempfile; TMP=os.path.join(tempfile.mkdtemp(),'page.js'); env=dict(os.environ); subprocess.run(['node_modules/.bin/esbuild','src/main.js','--bundle','--minify','--format=iife','--loader:.css=empty','--outfile='+TMP,'--log-level=warning'],cwd=P,check=True)
js=open(TMP).read().replace('</script','<\\/script'); css=open('page/src/style.css').read().replace('FONT',b64(np.fromfile(P+'/node_modules/@fontsource-variable/archivo/files/archivo-latin-wdth-normal.woff2','u1')))
h=open('page/src/index.html').read().replace('/*CSS*/',css).replace('/*JS*/',js); 
HJ='renders/hero.json'; hero=''                                                 # the page opens on the render, but only for the machine the render shows
if X('renders/page_opening.png') and X(HJ) and (lambda a,b:len(a)==len(b) and np.allclose(a,b,atol=1e-6))([c for _,q in coil_list() for c in q],J(HJ)['coils']):
    import io; from PIL import Image; im=Image.open('renders/page_opening.png').convert('RGB'); w=min(1920,im.width); f=io.BytesIO(); im.resize((w,round(im.height*w/im.width)),Image.LANCZOS).save(f,'JPEG',quality=84,optimize=True,progressive=True)
    hero='<div id="hero"><img alt="An MRI scanner in a dark hall, one quarter of it cut away: steel vessel, foil, copper coils, gradient windings, and a person on the table" src="data:image/jpeg;base64,'+base64.b64encode(f.getvalue()).decode()+'"><div><h1>A scanner, cut open.</h1><p>A render of the machine we drew. Move one coil a millimetre, and the scan bends.</p><button class="go">Move one</button></div></div>'
h=h.replace('<!--HERO-->',hero); open('page/index.html','w').write(h); print('page/index.html %.2f MB'%(len(h)/1e6),{k:round(len(json.dumps(v))/1e3) for k,v in D.items()})
