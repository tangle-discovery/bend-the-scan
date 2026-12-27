"""Shim iron per pocket, from asbuilt.npz (median and 95th percentile builds). Writes shim_iron.csv."""
import numpy as np, os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/../analysis'); from params import N_TRAY, N_POCKET, SHIM_PITCH, SHIM_LEAF; LF = SHIM_LEAF*1e3; Z = np.load(H+'/asbuilt.npz')
with open(H+'/shim_iron.csv', 'w') as f:
    f.write('tray,angle_deg,pocket,z_mm,median_leaves,median_mm,median_g,p95_leaves,p95_mm,p95_g\n')
    for i in range(N_TRAY):
        for j in range(N_POCKET):
            a, b = Z['median_thickness_mm'][i, j], Z['p95_thickness_mm'][i, j]; f.write(f"{i+1},{(i+.5)*360/N_TRAY},{j+1},{(j-(N_POCKET-1)/2)*SHIM_PITCH*1e3:.0f},{round(a/LF)},{a:.2f},{Z['median_iron_g'][i, j]:.1f},{round(b/LF)},{b:.2f},{Z['p95_iron_g'][i, j]:.1f}\n")
for k in ('median', 'p95'): g = Z[k+'_iron_g']; print(k, 'total kg %.2f'%(g.sum()/1e3), 'heaviest pocket g %.0f'%g.max(), 'heaviest tray kg %.2f'%(g.sum(1).max()/1e3), 'thickest mm %.1f'%Z[k+'_thickness_mm'].max())
