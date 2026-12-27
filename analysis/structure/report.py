"""Hand numbers beside CalculiX and FEniCSx -> structure.json, and coil_shift.json for the tolerance study."""
from model import *; from em import field
C=json.load(open(HS+'/ccx_coldmass.json')); F=json.load(open(HS+'/fem_coldmass.json')); V=json.load(open(HS+'/vessels.json')); MG=json.load(open(HS+'/../magnet/magnet.json'))['coils']; pi=np.pi; hc='3' if 'free_EM_h3' in C else '6'; hf='4' if 'free_EM_h4' in F else '8'     # finest meshes run
p=lambda i:(ST[i]['r_in'],ST[i]['r_out'],ST[i]['z1'],ST[i]['z2']); tb=p('F_CENTRE'); m3=p('M3'); s1=p('S1'); A_t=pi*(tb[1]**2-tb[0]**2); tf=ST['F_THRUST']['thickness_axial']; ts=ST['S1_OUTFL']['thickness_axial']; r3=(m3[0]+m3[1])/2; rs=(s1[0]+s1[1])/2; rs0=(ST['S0']['r_in']+ST['S0']['r_out'])/2; as0=(ST['S0']['r_out']-ST['S0']['r_in'])*(ST['S0']['z2']-ST['S0']['z1']); b0=p('BAND_S0'); ab0=(b0[1]-b0[0])*(b0[3]-b0[2]); as1=(s1[1]-s1[0])*(s1[3]-s1[2]); ns=p('S1_OUTFL'); st_=p('S1_TUBE'); inf=p('S1_INFL'); bs=p('BAND_S1'); Fz={n:MG[n+'+']['Fz_kN'] for n in ('M1','M2','M3','S1')}
h=dict(M3_hoop_mean_MPa=MG['M3+']['hoop_mean_MPa'],S1_hoop_mean_MPa=MG['S1+']['hoop_mean_MPa'],S0_hoop_mean_MPa=MG['S0']['hoop_mean_MPa'],S1_free_growth_mm=MG['S1+']['hoop_mean_MPa']*1e6/Et*rs*1e3,
  M3_face_pressure_MPa=-Fz['M3']*1e3/(pi*(m3[1]**2-m3[0]**2))/1e6,centre_tube_MPa=(Fz['M1']+Fz['M2']+Fz['M3'])*1e3/A_t/1e6,tie_bar_MPa=Fz['S1']*1e3/A_TIE/1e6,
  thrust_flange_bending_MPa=6*(-Fz['M3']*1e3/(2*pi*r3))*(r3-(tb[0]+tb[1])/2)/tf**2/1e6,S1_flange_bending_MPa=6*(Fz['S1']*1e3/(2*pi*rs))*(rs-s1[0])/ts**2/1e6,
  S1_radial_flange_note='cantilever, arm %.0f mm'%(1e3*(rs-s1[0])),S1_shift_mm=Fz['S1']*1e3*TB['z2']/(E_S*A_TIE)*1e3,M3_shift_mm=(Fz['M1']+Fz['M2']+Fz['M3'])*1e3*tb[3]/(E_S*A_t)*1e3,
  S1_bobbin_share_of_hoop=float(1-(Et*as1)/(Et*as1+E_S*((st_[1]-st_[0])*(st_[3]-st_[2])+(ns[1]-ns[0])*(ns[3]-ns[2]+inf[3]-inf[2])+(bs[1]-bs[0])*(bs[3]-bs[2])))),S0_free_lift_mm=MG['S0']['hoop_mean_MPa']*1e6/Et*rs0*1e3,S0_band_preload_kN=ST['BAND_S0']['wind_tension_MPa']*1e6*ab0/1e3,S0_EM_hoop_kN=MG['S0']['hoop_mean_MPa']*1e6*as0/1e3)
def tri(name,hv,ck,fk,u): 
    c,f=C,F
    for k in ck: c=c[k]
    for k in fk: f=f[k]
    return dict(quantity=name,hand=hv,calculix=c,fenicsx=f,unit=u,gap_percent=100*(f/c-1))
rows=[tri('M3 mean hoop, coil free',h['M3_hoop_mean_MPa'],('free_EM_h'+hc,'M3','hoop_mean'),('free_EM_h'+hf,'M3','hoop_mean'),'MPa'),tri('S1 mean hoop, coil free',h['S1_hoop_mean_MPa'],('free_EM_h'+hc,'S1','hoop_mean'),('free_EM_h'+hf,'S1','hoop_mean'),'MPa'),
 tri('S1 peak hoop, coil free',None,('free_EM_h'+hc,'S1','hoop_max'),('free_EM_h'+hf,'S1','hoop_max'),'MPa'),tri('M3 peak hoop, coil free',None,('free_EM_h'+hc,'M3','hoop_max'),('free_EM_h'+hf,'M3','hoop_max'),'MPa'),
 tri('S1 radial growth, coil free',h['S1_free_growth_mm'],('free_EM_h'+hc,'S1','ur_mean_mm'),('free_EM_h'+hf,'S1','ur_mean_mm'),'mm'),
 tri('S1 peak hoop, banded, cold, energised',None,('banded_energised_h'+hc,'S1','hoop_max'),('banded_energised_h'+hf,'S1','hoop_max'),'MPa'),tri('M3 peak hoop, banded, cold, energised',None,('banded_energised_h'+hc,'M3','hoop_max'),('banded_energised_h'+hf,'M3','hoop_max'),'MPa'),
 tri('S1 contact on bobbin, energised (minus = pressed)',None,('banded_energised_h'+hc,'interface_MPa','S1','mean'),('banded_energised_h'+hf,'S1','interface_radial_mean'),'MPa'),tri('M3 contact on former, energised',None,('banded_energised_h'+hc,'interface_MPa','M3','mean'),('banded_energised_h'+hf,'M3','interface_radial_mean'),'MPa'),
 tri('centre tube axial, energised',h['centre_tube_MPa'],('free_EM_h'+hc,'centre_tube_midgap','membrane_MPa'),('free_EM_h'+hf,'centre_tube_midgap_axial_MPa'),'MPa'),tri('tie bar axial',h['tie_bar_MPa'],('free_EM_h'+hc,'tie_bar_axial_MPa'),('free_EM_h'+hf,'tie_bar_axial_MPa'),'MPa')]
con={n:dict(calculix={k[-2:] if k[-3]!='h' else k[-3:]:C[k][n]['hoop_max'] for k in C if k.startswith('free_EM_h')},fenicsx={k.split('_')[-1]:F[k][n]['hoop_max'] for k in F if k.startswith('free')}) for n in ('M3','S1')}
Ym=100e6; e=C['banded_energised_h'+hc]; fr=C['free_EM_h'+hc]; em=Em/Et
sf={'wire_yield_MPa_assumed_minimum':100}
for n in ('M1','M2','M3','S1'): sf[n]=dict(peak_hoop_on_metal_MPa=e[n]['hoop_max']*em,factor_on_wire_yield=100/(e[n]['hoop_max']*em),if_coil_ran_loose=100/(fr[n]['hoop_max']*em))
cd=C['banded_cold_h'+hc]; ws=max((q[k],w,k[:-13]) for w,q in (('cold, no current',cd),('cold, full current',e)) for k in q if k.endswith('vonMises_MPa') and q[k])
sf['steel']=dict(worst_vonMises_MPa=ws[0],worst_when=ws[1],worst_where=ws[2],yield_316L_4K_MPa=431,factor=431/ws[0],cls='published yield, refs steel_yield; stress is the average plus linear part through each wall, worst section, which settles with mesh; the point value beside sharp corners does not and is kept apart in ccx_coldmass.json')
sh={n:dict(dr_mm=e[n]['ur_mean_mm']-C['banded_cold_h'+hc][n]['ur_mean_mm'],dz_mm_plus_side=e[n]['uz_mean_mm']-C['banded_cold_h'+hc][n]['uz_mean_mm']) for n in ('M1','M2','M3','S1')}
# The ring model spreads the 12 tie bars evenly and glues the joints. With single bars and a bobbin seat that can lift (joint3d.py) the S1 seat moves further out. Only for the design joint3d.py was run for.
RING_SEAT_UM=81.                                                         # lengthwise forces only, S1 outer seat, ccx_coldmass.py 6 mm mesh, 24 December
jf=lambda f:json.load(open(HS+'/'+f))['cases']['full_field, nominal clamp']; S1j=None
try:
    a,b=jf('joint3d_screws_at_862.json'),jf('joint3d.json')
    if abs(a['S1_kN']-abs(SJ['loads']['S1']['Fz_N'])/1e3)<3: z0=sh['S1']['dz_mm_plus_side']; S1j=dict(ring_model_mm=z0,screws_at_875_as_drawn_before_mm=z0+(b['S1_seat_moves_outward_um']-RING_SEAT_UM)/1e3,screws_at_862_mm=z0+(a['S1_seat_moves_outward_um']-RING_SEAT_UM)/1e3,used='screws_at_862_mm',web_beside_bars_MPa=a['web_vonMises_MPa_clear_of_screws_and_corners'],why='the bobbin seat lifts beside the bars and the web sags between them; two-body contact model, joint3d.py'); sh['S1']['dz_mm_plus_side']=S1j['screws_at_862_mm']
except (OSError,KeyError): pass
if S1j and S1j['web_beside_bars_MPa']>ws[0]: sf['steel'].update(worst_vonMises_MPa=S1j['web_beside_bars_MPa'],worst_when='cold, full current, screws clamped',worst_where='web beside the tie bars (joint3d_screws_at_862.json; still rising with a finer mesh)',factor=431/S1j['web_beside_bars_MPa'],worst_in_ring_model_MPa=ws[0])
json.dump(dict(S1_lengthwise=S1j,what='mean movement of each coil from cold to full current with tension bands fitted; -z side is the mirror image; repeatable, so machine the bobbins to allow for it',before_bands={n:dict(dr_mm=fr[n]['ur_mean_mm'],dz_mm_plus_side=fr[n]['uz_mean_mm']) for n in sh},with_bands=sh,cold_contact_MPa=C['banded_cold_h'+hc]['interface_MPa'],energised_contact_MPa=e['interface_MPa'],source='analysis/structure/ccx_coldmass.json, fem_coldmass.json',cls='computed; winding tension left after relaxation 30 MPa assumed'),open(HS+'/coil_shift.json','w'),indent=1)
o=dict(units='MPa, mm, kN',cls='computed; winding moduli, winding tension and wire yield assumed',hand=h,three_ways=rows,mesh_convergence_peak_hoop=con,safety=sf,coil_shift=sh,vessels=V['safety'])
json.dump(json.loads(json.dumps(o,default=float)),open(HS+'/structure.json','w'),indent=1)
if __name__=='__main__':
    for r in rows: print(r['quantity'],'|',*(None if r[k] is None else round(r[k],3) for k in ('hand','calculix','fenicsx','gap_percent')))
    print(json.dumps(con)); print(json.dumps(sf)); print(sh); print({k:(round(v,2) if not isinstance(v,str) else v) for k,v in h.items()})
