"""Contour-resolution study, then gather the independent checks into gradient.json."""
import json, os, numpy as np
from build import *; import analyse as an
des = np.load(os.path.join(H, 'design.npz')); r = build_ = None; out = []
c = CFG['X']; p, s = Sheet('X', c['a'], LP, len(des['X_cp']), 0), Sheet('X', c['b'], LS, len(des['X_cs']), 0)
for tol, ng in ((1.2e-3, 351), (3e-4, 701), (5e-5, 1001)):
    sg = wires.segs(contours(p, des['X_cp'], des['X_D'], 0., tol, ng)+contours(s, des['X_cs'], des['X_D'], 0., tol, ng)); S = an.sphere(RD); e = an.grad_axis(sg, 'X'); b = wires.bs(*sg, S)[:, 2]
    out.append(dict(chord_tol_mm=tol*1e3, segments=len(sg[0]), eta_uT_m_A=round(e*1e6, 4), nonlinearity_45cm_pct=round(float(100*np.abs(b/e-S[:, 0]).max()/RD), 3)))
f = os.path.join(H, 'gradient.json'); g = json.load(open(f)); L = lambda n: json.load(open(os.path.join(H, n))); F = L('fem2.json') if os.path.exists(os.path.join(H, 'fem2.json')) else {}; g['segment_convergence_X'] = out
g['second_method_fem'] = {A: dict(eta_uT_m_A=F[A]['eta_uT_m_A'], L_uH=F[A]['L_uH'], eta_gap_pct=100*(F[A]['eta_uT_m_A']/g[A]['eta_uT_m_A']-1), L_gap_pct=100*(F[A]['L_uH']/g[A]['L_uH']-1), convergence=F[A]['convergence']) for A in 'XYZ' if A in F}
P_ = L('pns.json'); g['nerve_stimulation'] = {A: {k: P_[A][k] for k in ('dBdt_at_hardware_slew', 'hardware_slew')} | {q: {k: P_[A][q][k] for k in ('usable_slew_normal', 'usable_slew_first_level', 'over_first_level')} for q in ('0_to_40', 'minus40_to_40')} for A in ('X', 'Y', 'Z', 'XYZ')}
g['acoustic'] = L('acoustic.json')['headline'] | {'sequences_dBA': {k: v['nominal'] for k, v in L('acoustic.json')['sequences_dBA_one_shot_per_50ms'].items()}}
json.dump(g, open(f, 'w'), indent=1); print(json.dumps(out), {A: (round(v['eta_gap_pct'], 3), round(v['L_gap_pct'], 2)) for A, v in g['second_method_fem'].items()})
