"""One shared layout for all modules. Millimetres, degrees. x right, y up, z along the bore, +z = patient end ("p"), -z = service end ("m").
Angles run from +x towards +y, seen from the patient end. Floor at y = FLOOR. Every number here comes from the computed design (cad/layout.py, dense/OLD.txt)."""
import math
FLOOR = -1060.0
# ---- shells, from room air to 4 K (r = radius, z = half length)
VAC = dict(bore_ri=450, bore_ro=453, shell_ri=977, shell_ro=985, end_zi=835, end_zo=850)            # vacuum vessel, 304L; room air outside, vacuum inside
MLI_S = dict(bore=(456, 465), shell=(935, 954), end=(806, 825))                                     # 30 to 40 foils round the shield, between shield and vessel
SHIELD = dict(bore_ri=466, bore_ro=469, shell_ri=927, shell_ro=933, end_zi=799, end_zo=804)         # 50 K, aluminium 1100
MLI_H = dict(bore=(470, 473), shell=(919, 926), end=(793.5, 798))                                   # 10 to 20 foils round the helium vessel
HE = dict(bore_ri=474, bore_ro=480, shell_ri=912, shell_ro=918, end_zi=775, end_zo=793)             # 4.2 K, 316L, holds the liquid
FORMER = dict(ri=482, tube_ri=502, zend=766.7)
WEB = dict(zi=508.7, zo=523.7, ri=519, ro=905, window_r=80, window_pcd=703, window_a0=0, window_n=12)  # two web plates at +z and -z; windows at 0, 30, ... degrees
TIE = dict(r=828, a0=15, n=12, rad=18, z=508.7)                                                     # 12 tie bars between the webs at 15, 45, ... degrees
COILS = {  # name: r1, r2, z1, z2, turns per layer, layers        (wire 2.10 x 1.50 mm pitch: copper channel with NbTi insert, in epoxy)
 'M1p': (521, 539, 20.8, 167.8, 70, 12), 'M1m': (521, 539, -167.8, -20.8, 70, 12), 'M2p': (520, 544, 231.4, 388.9, 75, 16), 'M2m': (520, 544, -388.9, -231.4, 75, 16),
 'M3p': (498, 552, 570.0, 731.7, 77, 36), 'M3m': (498, 552, -731.7, -570.0, 77, 36), 'S1p': (860, 899, 538.7, 668.9, 62, 26), 'S1m': (860, 899, -668.9, -538.7, 62, 26), 'S0': (860, 872, -28.3, 28.3, 27, 8)}
BAND = {'M1': 3, 'M2': 3, 'M3': 5, 'S1': 6, 'S0': 5}                                                # steel wire band outside each coil, 0.75 mm above r2
# ---- turrets on top. axis goes out from the bore axis at angle a, at the given z
TURRET = dict(coldhead=dict(a=70, z=100, tube_r=130, foot_r=154, foot=1007, top=1325), neck1=dict(a=90, z=-337.7, tube_r=110.5, foot_r=134.5, foot=995, top=1518), neck2=dict(a=110, z=-337.7, tube_r=110.5, foot_r=134.5, foot=995, top=1518))   # distances from the bore axis
NECK_HE = dict(ri=62.5, t=0.4)                                                                      # helium neck tubes inside neck1 and neck2, bellows; header flange at 'top'
QUENCH = dict(n1=[(0, 1669, -465), (0, 1669, -898), (0, 1821, -1050), (0, 1890, -1050)], n2=[(-570.8, 1568.3, -465), (-570.8, 1568.3, -898), (-622.8, 1711.1, -1050), (-646, 1776, -1050)], ro=77, disc_z=-495, flange_ro=122.5)   # DN150 pipe after the burst disc
STRAP_A = (45, 135, 225, 315); STRAP = dict(cold=(941.6, 750.8), warm=(687.4, 658.2))               # 8 racetrack straps, see OLD.txt straps / he_lugs / strap_ports
FEET = dict(x=600, w=200, d=220, top=-756, pad_t=45)                                                # two weldments left and right, z = 0
# ---- warm bore
GRAD = dict(ri=338, ro=439, half=700, windings={'X primary': 345, 'Y primary': 352, 'Z primary': 359, 'X shield': 418, 'Y shield': 425, 'Z shield': 432}, shim_r=388.5)
SHIM = dict(n=24, a0=0, step=15, slot=(58, 22), half=695, pockets=15)                               # 24 trays in slots at r 388.5, long side tangential
RF = dict(shield_ri=330, shield_ro=333.5, shield_half=560, liner_ri=300, liner_ro=309.5, liner_half=740, rung_r=311, rungs=16, ring_z=250)   # birdcage on the outside of the liner
BORE_FLARE = dict(z0=740, z1=930, r0=300, r1=440)                                                   # covers: funnel from the bore to the front cover
# ---- patient side
TABLE = dict(bridge_y=-245, top_y=-213, top_w=370, top_t=36, z0=1110, z1=3410, rail_x=120, rail_y=-238, base_z=(1310, 3010), base_w=600, column_z=2230)
COVER = dict(front_z=(860, 1127), rear_z=(-1127, -860), r=1070, hood_top=1890)                      # outer skin; glass-reinforced polyester 5 mm
WALL = dict(z=-2300)                                                                                # radio-frequency shielded wall behind the service end, with the filter panel
# ---- who owns the joint: the FIRST named builder models flange, bolts and gasket, the second leaves the hole
JOINTS = {'turret foot weld on vessel shell': ('coldhead', 'vessel'), 'neck foot welds on vessel shell': ('vents', 'vessel'), 'strap ports through vessel shell': ('supports', 'vessel'), 'neck rings on helium shell': ('vents', 'helium'), 'cold head ring on helium shell': ('coldhead', 'helium'),
 'holes in the 50 K shield for turret and necks (r 150)': ('shields', 'coldhead, vents'), 'gradient mounts at z = +-650, 45 135 225 315 deg': ('gradient', 'vessel'), 'bore liner brackets on the vessel end at z = 850': ('rf', 'vessel'), 'bridge in the liner': ('table', 'rf'), 'cover brackets on the vessel': ('covers', 'vessel'),
 'cables from the machine to the wall': ('services', 'gradient, rf, coldhead'), 'quench pipe beyond y = 1890': ('services', 'vents')}
# ---- the quarter that is cut away: angles taken out, layer by layer. A part may name another layer.
CUT = dict(cover=(112, 226), vac=(125, 213), mli_s=(127, 212), shield=(128.5, 211), mli_h=(130.5, 209.5), he=(132, 208.5), bands=(134, 206), coil=(139, 201), former=(141, 199), he_bore=(144, 196), shield_bore=(146.5, 193.5), vac_bore=(149, 191), grad_shield=(152, 188), grad=(158, 182), rf=(161, 179), none=None)
MATS = 'steel_rolled steel_turned steel_ground steel_cast weld alu_sheet alu_milled foil net copper_bar copper_wind copper_braid copper_tape brass bronze resin g10 sglass kapton solder iron_shim bolt bolt_black zinc nickel indium rubber pvc_black pvc_red pvc_blue pvc_green cable_grey braided_hose paint_white paint_grey paint_dark paint_yellow paint_red paint_blue plastic_white plastic_black glass ceramic vinyl foam label screen led_white led_blue led_green wood concrete resin_dark pvc_yellow plywood water'.split()
def pol(r, a, z=0.): return (r*math.cos(math.radians(a)), r*math.sin(math.radians(a)), z)
