"""parts.csv from the same records that make the CAD. Run machine.py first (it writes export/mass.json)."""
import csv, json, os
import layout as L
SHI = 'https://shicryogenics.com/?p=76'
# real products; status says whether the link was opened by us ('opened'), found only as a search extract ('search extract'), or not checked ('unverified')
OP, SE, NO = 'opened: ', 'search result, page not opened: ', 'not chosen: no matching product found; order to this specification'
BUY = {
 'coldhead': ('Sumitomo (SHI) RDE-418D4', SHI, OP+'1.8 W at 4.2 K with 42 W at 50 K, 50 Hz'),
 'mli_he': ('Beyond Gravity COOLCAT 2 NW, 10 layer blanket', 'https://www.beyondgravity.com/de/node/146', SE+'10 perforated double-aluminised foils with non-woven spacer; the brochure calls COOLCAT 2 superseded, ask for its successor'),
 'bolts_keeper': ('ISO 10642 M10x25 A4-80', '', 'standard part: the ISO number is the order'), 'bolts_tie': ('ISO 4762 M20x60 A4-80', '', 'standard part: the ISO number is the order'),
 'bolts_s1': ('ISO 4762 M12x30 A4-80', '', 'standard part: the ISO number is the order'), 'bolts_turret': ('ISO 4762 M10x30 A4-70', '', 'standard part: the ISO number is the order'), 'bolts_neck': ('ISO 4762 M8x30 A4-70', '', 'standard part: the ISO number is the order'), 'bolts_burst': ('ISO 4762 M12x40 A4-80', '', 'standard part: the ISO number is the order'), 'bolts_sinks': ('ISO 4762 M8x60 A4-80', '', 'standard part: the ISO number is the order'),
 'burst': ('BS&B LSR low-pressure reverse-buckling disc, DN125, with holder; set pressure from analysis/safety/relief.json', 'https://bsbsystems.com/en/News-Events/articles/Low-Pressure-Rupture-Disks', SE+'range reaches DN150 and 0.14 bar(g); burst tolerance in cold helium must be confirmed by the maker'),
 'vac_valve': ('Edwards PV50MKS, C31515000: DN50 ISO-KF right-angle bellows valve, stainless, FKM, manual', 'https://global.my.edwardsvacuum.com/en/Catalog/Valves/Angle-Valve-ISO-KF/PVMK-ISO-KF---Rt-Angle-Isolation-Valve/PVMK-ISO-KF---Manual/p/C31515000', SE+'part number and seal as listed'),
 'bc_caps': ('Kyocera AVX 100E series, 110 pF nearest value, non-magnetic termination, trimmed +/-10 % on test; needs 1.5 kV peak', 'https://www.kyocera-avx.com/products/rfmicrowave/capacitors/100e-series/', SE+'1 to 5100 pF, extended voltage to 7200 V, non-magnetic option; rating of the 110 pF part not read'),
 'instr': ('Accu-Glass 19C-K40, 110220: 19-pin feedthrough on NW40 KF', 'https://www.accuglassproducts.com/mil-c-26482/iso-kf-lf-feedthroughs/19c-k40', SE+'500 V, 5 A; the 900 V heater leads need their own feedthrough'),
 'pads': ('nitrile-cork sandwich pad, 240 x 260 x 45 mm, 2 t each, vertical resonance above 10 Hz', '', NO),
 'shim_iron': ('Arnold Magnetic Technologies Arnon 4, 0.102 mm, slit to 60 mm', 'https://www.arnoldmagnetics.com/materials/arnon-electrical-steel/', OP+'0.004 in (0.102 mm), 5 to 432 mm wide. Saturation: the maker says 3 % silicon takes about 6 % off iron, so 2.02 T from 2.15; no Arnon 4 data sheet is public'),
 'qprot': ('silicon rectifier disc diode, 50 mm, 1 kA, 2 kV class, selected cold: opens at 3 to 9 V at 4.2 K', 'https://inis.iaea.org/records/0nbs6-cdc66', NO+'. The link is a measurement of such diodes at 4.2 K (search result, about 9 V to open)'),
 'pswitch': ('NbTi / Cu-30Ni wire for switches, wound in house', '', 'made to order; no matching stock part found'),
}
BUY['mli_shield'] = BUY['mli_he']
WIRE_BUY = ('NbTi wire-in-channel, MRI grade (Bruker, Luvata, Supercon make this class)', 'https://www.bruker.com/en/products-and-solutions/superconductors.html', 'opened: maker page; 2.00 x 1.40 mm is drawn to order. Specification: Cu:SC and size in the material column, critical current in analysis/magnet/magnet.json, pieces in the process column')
OFF = [  # not in the CAD: they stand in the equipment room, belong to the building or are consumed. (id, name, count, material, process, part, link, status, kg, why, note)
 ('x_compressor', 'Helium compressor for the cold head', 1, 'bought unit, water cooled', 'bought', 'Sumitomo (SHI) F-70 (or E-77)', SHI, OP+'the maker lists E-77, F-70, FA-50 and EC-77 for the RDE-418D4; the F-50 named here before is no longer on that list', 120, 'Feeds the cold head with helium gas; stands in the equipment room', 'assumed mass'),
 ('x_heleads', 'HTS current leads', 0, 'none', '-', '', '', 'left out', 0, 'Left out on purpose: the leads are pulled out after ramping, so no lead heat remains. HTS leads would be needed in a dry magnet', ''),
 ('x_gradamp', 'Gradient amplifier cabinet, 3 axes, 2 kV, about 650 A at 40 mT/m', 1, 'bought unit', 'bought', 'Prodrive NG1850-XP', 'https://prodrive-technologies.com/products/power-conversion/amplifiers-generators/gradient-amplifiers/ng1850-xp', SE+'three axes, 1980 V, 900 A peak, 400 A rms. The link was dead on 27 December 2026', 600, 'Drives the gradient coils', 'assumed mass'),
 ('x_rfamp', 'RF power amplifier, 63.87 MHz', 1, 'bought unit', 'bought', 'Prodrive NGRF1500', 'https://prodrive-technologies.com/products/power-conversion/amplifiers-generators/rf-amplifiers/ngrf1500', SE+'20 kW peak, 10 % duty, 8 ms, 63.87 +/-1 MHz. The hardest pulse in rf.json needs 16.6 kW at the coil, so 0.8 dB is left for the cables. The link was dead on 27 December 2026', 300, 'Drives the birdcage', 'assumed mass'),
 ('x_chiller', 'Water chiller', 1, 'bought unit', 'bought', '60 kW at 15 C water, 60 l/min, +/-0.5 K: 17.5 kW gradient coil, the rest amplifiers and compressor (assumed)', '', NO, 700, 'Cools gradient coil, amplifiers and compressor', 'assumed mass'),
 ('x_heatersupply', 'Quench heater supplies, circuits A and B', 2, 'capacitor bank 900 V, 15 mF, 6.1 kJ each', 'bought parts, built up', 'Nichicon LNX2W153MSEK, 15 mF 450 V: 4 per bank, two in series and two in parallel', 'https://www.digikey.com/en/products/detail/nichicon/LNX2W153MSEK/2549294', SE+'15 000 uF, 450 V, screw terminals. At 900 V they work at their full rating: three in series would be kinder', 40, 'Fire the quench heaters; each has its own detector and battery hold-up (analysis/quench/heaters.json)', 'assumed mass'),
 ('x_supply', 'Magnet power supply, 400 A or more, 10 V', 1, 'bought unit', 'bought', 'Oxford Instruments MercuryiPS, seven or more 60 A modules in parallel', 'https://nanoscience.oxinst.com/accessories/mercuryips', SE+'60 to 600 A at 10 V in 60 A modules', 80, 'Charges the magnet at every ramp: training, bare map and each shim round. Not needed once the magnet is persistent', 'assumed mass'),
 ('x_helium', 'Liquid helium, the bath', 1, 'He, 4.6 grade', 'bought', 'liquid helium 4.6, in 500 L dewars', '', 'commodity: any industrial gas supplier; no part number', None, 'The bath that keeps the coils at 4.2 K; stays for the life of the magnet', 'from analysis/cryo/stack.json'),
 ('x_heliumcool', 'Liquid helium, cooling down', 1, 'He, 4.6 grade', 'bought', 'liquid helium 4.6, about %(HE).0f L boiled off between 77 K and 4.2 K', '', 'commodity: any industrial gas supplier; no part number', 0, 'Boils away while the cold mass goes from nitrogen to helium temperature; caught and sold back where there is a recovery line', 'computed: analysis/cryo/heat.json'),
 ('x_nitrogen', 'Liquid nitrogen, cooling down', 1, 'N2, 4.0 grade', 'bought', 'liquid nitrogen 4.0, about %(LN).0f L', '', 'commodity: any industrial gas supplier; no part number', 0, 'Takes the cold mass from 293 K to 77 K, so that helium only does the last step', 'computed: analysis/cryo/heat.json'),
 ('x_rxhead', 'Receive coil, head and neck, 16 channels', 1, 'bought unit', 'bought', 'Siemens Head/Neck 16 MR Coil Set 1.5T, 10837355', 'https://accessgudid.nlm.nih.gov/devices/04056869015538', OP+'FDA device record. It fits its maker\'s plug and coil code: for this scanner the interface must be built or a coil ordered to match', 6, 'Listens from close to the head; the birdcage in the bore only transmits well', 'assumed mass'),
 ('x_rxbody', 'Receive coil, flexible body array, 16 channels', 1, 'bought unit', 'bought', 'NeoCoil 1.5T 16-channel flex coil, large', 'https://accessgudid.nlm.nih.gov/devices/00856181003442', OP+'FDA device record, made for one maker\'s scanner: same interface work as the head coil', 4, 'Laid on the body for everything below the neck', 'assumed mass'),
 ('x_console', 'Console: spectrometer, 2 transmit and 16 receive channels, sequence computer', 1, 'bought unit', 'bought', 'Resonint Kahu, 16 receive channel version', 'https://resonint-kahu.readthedocs-hosted.com/en/latest/hardware/kahu.html', SE+'2 transmit, 4 or 16 receive channels; use at 64 MHz to be confirmed. Open alternative MaRCoS (https://arxiv.org/abs/2203.11314, opened) is shown from 50 to 360 mT only', 40, 'Plays the sequences and records the echoes', 'assumed mass'),
 ('x_room', 'Radio-frequency shielded room with door, window, filters and quench pipe waveguide', 1, 'copper or galvanised steel panels', 'bought, installed by the maker', 'ETS-Lindgren Medical Series 81', 'https://www.ets-lindgren.com/solutions/healthcare/mri-shielding/', SE+'100 dB at 128 MHz tested on one installation; layout made to order', 3000, 'Keeps radio stations out of the picture. The 5 gauss line and a ceiling near 3 m set its size', 'assumed mass')]
def cooldown():
    c = json.load(open(os.path.join(L.ROOT, 'analysis/cryo/heat.json')))['cooldown']; return dict(LN=round(c['LN2_L'], -1), HE=round(c['LHe_cool_from_77K_L'], -1))
EXTRA = {'o2_monitor': ''}
PUB = [
 ('Siemens MAGNETOM Aera 1.5 T, whole system in operation', 4800, 'https://www.siemens-healthineers.com/en-us/magnetic-resonance-imaging/1-5t-mri-scanner/magnetom-aera', 'opened'),
 ('Siemens gradient coil used at Iseult, 1.59 m long, 64/81 cm', 900, 'https://link.springer.com/article/10.1007/s10334-023-01063-5', 'opened'),
 ('Dunlee 1.5 T standard bore magnet, full of helium', 3000, 'https://www.philips.com/c-dam/dunlee/downloads/dunlee_true_zero_boil_off_magnets_standard_bore.pdf', 'search extract, not opened')]
def rows():
    A, D = L.build(); m = json.load(open(os.path.join(L.HERE, 'export/mass.json'))); R = []
    for p in A:
        i = p.info; b = WIRE_BUY if p.id.startswith('coil_') and p.info.get('external') else BUY.get(p.id, ('', '', ''))
        R.append(dict(id=p.id, name=p.name, group=p.group, count=p.count, material=i.get('mat', ''), process=i.get('proc', ''), supplier_part=b[0], link=b[1], link_status=b[2], mass_kg=round(m[p.id]['mass_kg'], 2),
                      locates_by=i.get('locate', ''), joint=i.get('fix', ''), access=i.get('access', ''), goes_in=i.get('insert', ''), clearance_mm='' if i.get('clear_mm') is None else round(i['clear_mm'], 2), build_step=p.step, why=i.get('why', '')))
    import winding_sheet as W
    ws = W.sheet()
    for r in R:
        if r['id'].startswith('coil_') and r['id'][5:].rstrip('pm') in ws['coils']:
            c = ws['coils'][r['id'][5:].rstrip('pm')]; r['process'] += '; %.2f km in %d piece%s (%s km), %d ends out, no joints inside the winding' % (c['wire_km_each'], len(c['pieces']), 's' if len(c['pieces']) > 1 else '', ' + '.join('%.2f' % q['km'] for q in c['pieces']), c['ends_out_each'])
        if r['id'] == 'joints': r['process'] += '; %d joints: %d wire pieces and the switch in one series loop' % (ws['joints'], ws['pieces'])
        if r['id'] == 'joints': r['link'] = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6776530/'; r['link_status'] = 'opened: NbTi joints in Pb-Bi solder carried over 200 A below 1.43 T at 4.2 K (test current limit); not a supplier'
    he = (D.stack.get('totals') or {}).get('helium_liquid_L', 2092)*.125
    cd = cooldown()
    for (id_, n, c, ma, pr, su, li, st, kg, why, note) in OFF:
        su = su % cd if '%(' in su else su
        R.append(dict(id=id_, name=n, group='off the machine', count=c, material=ma, process=pr, supplier_part=su, link=li, link_status=st, mass_kg=round(he if kg is None else kg, 1), locates_by='', joint='', access='', goes_in='', clearance_mm='', build_step='', why=why + (' (%s)' % note if note else '')))
    # the safety engineer's rows (analysis/safety/parts_rows.csv): what is drawn takes its maker from there, the rest stands in the room
    try: SR = list(csv.DictReader(open(os.path.join(L.ROOT, 'analysis/safety/parts_rows.csv'))))
    except FileNotFoundError: SR = []
    by = {r['id']: r for r in R}; by['vac_valve_'] = by.get('vac_relief')
    for q in SR:
        t = by.get({'vac_valve': 'vac_relief'}.get(q['id'], q['id'])); own = (q['supplier_part'], q['link'], q['link_status'])
        if t is not None:
            if q['action'] == 'new' or q['id'] in ('burst', 'vac_valve'): t['supplier_part'], t['link'], t['link_status'] = own
            if t['group'] == 'off the machine': t['process'] += '; '+q['process']; t['why'] += '. '+q['why']
        elif q['action'] == 'new':
            R.append(dict(id=q['id'], name=q['name'], group='off the machine', count=int(q['count']), material=q['material'], process=q['process'], supplier_part=own[0], link=own[1], link_status=own[2]+EXTRA.get(q['id'], ''), mass_kg=0, locates_by='', joint='', access='', goes_in='', clearance_mm='', build_step='', why=q['why']+' (no mass known, counted as 0)'))
    return R, he
if __name__ == '__main__':
    R, he = rows()
    with open(os.path.join(L.ROOT, 'parts.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, R[0].keys()); w.writeheader(); w.writerows(R)
    on = [r for r in R if r['group'] != 'off the machine']; g = {}
    for r in on: g[r['group']] = g.get(r['group'], 0)+r['mass_kg']
    mag = g['magnet']+g['cryostat']+sum(r['mass_kg'] for r in on if r['id'] in ('coldhead', 'neck_top', 'neck_top2', 'burst', 'burst2', 'feet'))+he
    tot = sum(g.values())+he
    J = dict(by_group_kg={k: round(v) for k, v in g.items()}, helium_kg=round(he), magnet_with_helium_kg=round(mag), scanner_total_kg=round(tot), gradient_assembly_kg=round(g['gradient']), published=[dict(what=a, kg=b, link=c, link_status=d) for a, b, c, d in PUB],
             ratio_to_aera=round(tot/4800, 2), class_='computed: CAD volume x density; bought units as listed')
    json.dump(J, open(os.path.join(L.HERE, 'export/mass_summary.json'), 'w'), indent=1); print(json.dumps(J, indent=1))
