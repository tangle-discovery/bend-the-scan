"""Pictures for the page's 'hurried scan': the same slice as lost_feature.py with 1, 2, 4, 8 and 16 times fewer lines measured, nothing filled in, and where the five
small islands lie. Numbers (noise widths, what is needed) are read from lost_feature.json; this file only makes the pictures. -> hurried.json    Run: python hurried.py"""
import base64, io, json, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); os.chdir(H)
src = open("lost_feature.py").read(); src = src[:src.index("from scipy.integrate import quad")]                    # its set-up only: head, slice, islands, k-space, masks
G = {"__file__": os.path.join(H, "lost_feature.py"), "__name__": "setup"}; exec(compile(src, "lost_feature.py", "exec"), G)
from PIL import Image
J = json.load(open("lost_feature.json")); N, K0, ax, lab, C, p, sgK = (G[k] for k in ("N", "K0", "ax", "lab", "C", "p", "sgK")); sg = sgK*J["white_matter_snr"]/40
rng = np.random.default_rng(3); noise = (rng.normal(size=K0.shape)+1j*rng.normal(size=K0.shape))*sg; I = {}
for R in (1, 2, 4, 8, 16):
    m = G["mask"](R); K = np.where(m[:, None], K0+noise, 0); w = np.where(m, 1., 0.); im = np.abs(G["scan"].picture(K)); I[R] = im
top = np.quantile(I[1], .995); pics = {}
for R, im in I.items():
    im = im*np.quantile(I[1], .98)/np.quantile(im, .98); a = np.clip((im/top)**.85*255, 0, 255).astype(np.uint8); b = io.BytesIO(); Image.fromarray(a).convert("P", palette=Image.ADAPTIVE, colors=32).save(b, "PNG", optimize=True); pics[R] = base64.b64encode(b.getvalue()).decode(); print(R, len(pics[R])//1000, "kB", im.shape)
rows = []
for (a, t, i), r in zip(C, J["rows"]):
    x, y = [float(ax[k][q].mean()) for k, q in enumerate(np.nonzero(lab == i))]; assert a == r["area_mm2"]
    rows.append(dict(x_mm=x*1e3, y_mm=y*1e3, across_mm=r["across_mm"], need=r["need_dprime_place_unknown"], known={R: r[f"head_array_R{R}"]["known"] for R in I}, texture={R: r[f"head_array_R{R}"]["texture"] for R in I}, lines={R: r[f"head_array_R{R}"]["lines"] for R in I}))
# the marks must sit on the islands: grey is darker than the white round it, at this row and column of the picture
for r in rows:
    c, q = (int(round(N/2+r[k]*N/(p["fov"]*1e3))) for k in ("x_mm", "y_mm")); w = I[1][q-5:q+6, c-5:c+6]; o = np.hypot(*np.mgrid[-5:6, -5:6]); assert w[o < max(.8, r["across_mm"]/2.2)].mean() < .97*np.median(w[(o > r["across_mm"]/2+1.5)]), ("mark misses its island", r["across_mm"])
json.dump(dict(cls="computed; pictures by hurried.py, numbers from lost_feature.json", white_matter_snr=40, white_matter_snr_cls="assumed, a close-fitting head array", fov_mm=p["fov"]*1e3, n=int(N), made="every R-th line and the full centre, noise added, unmeasured lines left at zero", rows=rows, png=pics), open("hurried.json", "w"))
for r in rows: print(r["across_mm"], round(r["x_mm"]), round(r["y_mm"]), r["need"], r["known"], r["texture"])
