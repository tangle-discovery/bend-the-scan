"""One winding sheet per coil: wire pieces, joints, crossovers, lead exits. -> export/winding_sheet.json, imported by parts.py and build_steps.py"""
import json, math, os
import layout as L
PIECE_KM = 3.0        # assumed longest piece the wire mill delivers on one spool; published requirement is at least 1 km (Parizh 2017, PMC5472374)
REF = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5472374/'
JOG, CLIMB, FREE = .100, .100, .012   # m along the wire: sideways step, climb to the next layer, clear length between them. Assumed; the bend strains below say they are gentle
def jogs(P, N, Y, ri):
    """Where the turns of a layer step sideways, and what the layer changes cost. Checked slot by slot in check_layer()."""
    r = ri+.5*P.PITCH_R; d = math.degrees; back = math.ceil(d((JOG+CLIMB+FREE)/r)); lost = (Y-1)*back/360
    bend = lambda off, L, w: 6*off/L**2*w/2                       # largest curvature of a smooth S-shaped step, times half the wire width
    return dict(length_mm=JOG*1e3, climb_mm=CLIMB*1e3, at='one place per layer', drift_allowed_deg=round(d((P.PITCH_Z-P.WIRE_Z)/(P.PITCH_Z/JOG)/r), 2), step_back_per_layer_deg=back, steps_before_two_layers_share_a_place=round(360/math.gcd(360, back)),
                why='the wire that climbs still fills the end slot of the next layer for the length of the wedge, so that layer must step out of the slot before it comes round to the wedge',
                buildup_at_step_mm=0.0, buildup_why='flat wire lies on flat wire: a sideways step changes neither thickness. The climb rises exactly one layer, over a wedge in the slot it leaves',
                strain_step=round(bend(P.PITCH_Z, JOG, P.WIRE_Z), 5), strain_climb=round(bend(P.PITCH_R, CLIMB, P.WIRE_R), 5), turns_lost_to_wedges=round(lost, 2), share_of_turns=round(lost/(N*Y), 6), slots_checked=check_layer(P, N, r, back))
def check_layer(P, N, r, back):
    """Lays two layers wire by wire on 2 mm of arc and looks for two wires in one place, then shows that the old rule (15 degrees more per turn) fails. Lengths in m along the wire and across it."""
    import numpy as np
    C = 2*math.pi*r; ds = .002; smooth = lambda t: np.clip(t, 0, 1)**2*(3-2*np.clip(t, 0, 1)); w, p = P.WIRE_Z, P.PITCH_Z
    def rows(spread):                      # place across the layer of every turn, against distance round the coil
        s = np.arange(0, C, ds); Z = []
        for k in range(N-1): x = (k*spread*C/360) % C; Z.append(k*p+p*smooth((s-x)/JOG) if x+JOG <= C else k*p+p*smooth((s-x)/JOG)*(s >= x))
        return np.array(Z)
    def worst(Z): slope = math.cos(math.atan(1.5*p/JOG)); return float((np.diff(Z, axis=0).min()*slope-w)*1e3)     # least metal-to-metal gap between neighbours, mm
    good, old = worst(rows(0.)), worst(rows(15.)); assert good > 0 and old < 0
    # second layer: its first turn must have left the end slot before the climbing wire comes round. All in m before the step of the layer below
    end_of_step = back/360*C-JOG; assert end_of_step >= CLIMB, 'the next layer steps too late'
    return dict(least_gap_same_place_mm=round(good, 3), least_gap_15_degrees_per_turn_mm=round(old, 2), next_layer_clears_wedge_by_mm=round((end_of_step-CLIMB)*1e3, 1))
def sheet(P=None, piece=PIECE_KM):
    P = P or L.params_copy(); out = {}; n_p = 0
    for n, N, Y, z, ri, s in P.COILS+[P.CENTRE]:
        per = [2*math.pi*(ri+(k+.5)*P.PITCH_R)*N/1e3 for k in range(Y)]; left, pcs, k = sum(per), [], 0
        while k < Y:                                  # pieces end on even layer counts, so every end comes out at the same cheek
            m = 0
            while k+m+2 <= Y and sum(per[k:k+m+2]) <= piece: m += 2
            if m == 0: raise ValueError('piece length %.1f km is too short for two layers of %s' % (piece, n))
            pcs.append(dict(layers=[k+1, k+m], km=round(sum(per[k:k+m]), 3))); k += m
        c = 2 if z else 1; n_p += c*len(pcs)
        out[n] = dict(coils=c, turns_per_layer=N, layers=Y, wire_km_each=round(sum(per), 3), pieces=pcs, ends_out_each=2*len(pcs), joints_inside_winding=0, jogs=jogs(P, N, Y, ri))
    j = n_p+1
    return dict(coils=out, piece_limit_km=piece, piece_limit_class='assumed; published minimum 1 km: '+REF, pieces=n_p, joints=j,
                joint_rule='all coils and the switch in one series loop: joints = pieces + 1 switch', resistance_ohm=j*1e-11, resistance_class='assumed 1e-11 ohm per joint (upper limit asked for in refs drift_supply)',
                layer_wind='each turn is a flat circle, then steps sideways by one pitch over %.0f mm. All turns of a layer step at the same place: with %.1f mm wire on a %.1f mm pitch a turn may step at most %.1f degrees away from its neighbour before the two want the same slot. At the cheek the wire climbs one layer over %.0f mm on a cut glass-epoxy wedge, just ahead of the step. The step of the next layer lies %.0f to %.0f degrees back (see jogs), so that its first turn is out of the slot before the wedge comes round again' % (JOG*1e3, P.WIRE_Z*1e3, P.PITCH_Z*1e3, max(v['jogs']['drift_allowed_deg'] for v in out.values()), CLIMB*1e3, min(v['jogs']['step_back_per_layer_deg'] for v in out.values()), max(v['jogs']['step_back_per_layer_deg'] for v in out.values())),
                lead_exit='every layer count is even, so both ends of every piece leave at the inner cheek, through a 12 x 6 mm lined slot in the cheek at the top of the magnet, then run in the bus trough')
if __name__ == '__main__':
    J = sheet(); J['if_pieces_were'] = {str(k): dict(pieces=sheet(piece=k)['pieces'], joints=sheet(piece=k)['joints']) for k in (1.0, 2.0, 5.0, 10.0)}
    json.dump(J, open(os.path.join(L.HERE, 'export/winding_sheet.json'), 'w'), indent=1); print(J['pieces'], J['joints'], J['if_pieces_were'], {k: [p['km'] for p in v['pieces']] for k, v in J['coils'].items()})
