"""Single source of truth for the machine. Lengths in metres, currents in amperes. Every script imports this."""
import json as _j, os as _o
_D = _j.load(open(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), '..', 'design.json')))   # what remix.py rewrites
# ---- wire (rectangular wire-in-channel, insulated pitch) ----
PITCH_Z, PITCH_R = 2.10e-3, 1.50e-3        # insulated, axial x radial, incl. epoxy share
WIRE_Z, WIRE_R = 2.00e-3, 1.40e-3          # bare metal
CU_SC = 7.0                                # copper : superconductor
JC_5T_42 = 1950e6                          # A/m2 at 5 T, 4.2 K: scaled so Ic(4 T) matches the guaranteed minimum of catalogue NbTi wire-in-channel (refs/published.json)
T_OP = 4.2
I_OP = _D['I_OP']                         # A, set so b0 = B0 exactly
# ---- coils: name, turns per layer, layers, centre z, inner radius, sense ----
COILS = [tuple(c) for c in _D['COILS']]     # from design.json; each also mirrored to -z
CENTRE = tuple(_D['CENTRE'])
B0 = _D['B0']; DSV = _D['DSV']                       # imaging sphere diameter
# ---- cryostat radii (inner bore outwards) and half lengths ----
R_BORE_WARM = 0.450                        # vacuum vessel bore, inner surface
R_VES_OUT = 0.985; L_VES = 1.70            # vacuum vessel outer surface radius, overall length
# ---- gradient and RF ----
R_PATIENT = 0.300; R_RF = 0.310; R_RFSHIELD = 0.330
R_GX, R_GY, R_GZ = 0.345, 0.352, 0.359     # primary winding mean radii
R_SX, R_SY, R_SZ = 0.418, 0.425, 0.432     # shield winding mean radii
L_GRAD = 1.40
# ---- passive shim: 24 trays x 15 pockets of steel leaves between the gradient primary and shield windings ----
N_TRAY, N_POCKET = 24, 15; R_SHIM = (R_GZ+R_SX)/2      # tray centre radius 0.3885 m
SHIM_W, SHIM_L, SHIM_PITCH = 0.050, 0.060, 0.075     # leaf width round the bore, length along it, pocket pitch (58 mm wide tray)
SHIM_TMAX, SHIM_LEAF = 10e-3, 0.102e-3               # pocket depth for steel (22 mm high tray), leaf thickness: Arnon 4, 0.004 inch (parts.csv shim_iron)
SHIM_MS, SHIM_RHO = 2.02, 7650.                      # T and kg/m3, 3 % silicon steel: 6 % below iron as the maker says, iron 2.15 assumed; no data sheet for this grade
GAMMA = 42.577478518e6                     # Hz/T (CODATA)

for _k, _v in _D.get('override', {}).items():
    assert _k in globals(), 'design.json overrides unknown name ' + _k
    globals()[_k] = _v
if 'R_SHIM' not in _D.get('override', {}): R_SHIM = (R_GZ+R_SX)/2     # follows the gradient radii when a remix moves them

def coil_list(I=None, z_shift=None, r_shift=None):
    """[(name,(r1,r2,z1,z2,NI))]; 9 coils. z_shift / r_shift: dict name->m for error studies."""
    I = I_OP if I is None else I; out = []; zs = z_shift or {}; rs = r_shift or {}
    for n,N,L,z,ri,s in COILS+[CENTRE]:
        for q,tag in ((1,'+'),(-1,'-')) if z else ((1,''),):
            nm = n+tag; zc = q*z+zs.get(nm,0); ra = ri+rs.get(nm,0); h = N*PITCH_Z/2
            out.append((nm,(ra,ra+L*PITCH_R,zc-h,zc+h,s*N*L*I)))
    return out
