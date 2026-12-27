"""Our own sums on three old experiments with a head in an alternating coil, from the coil data the authors printed.
Sources: Peterson and Kennelly, N. Y. Med. J. 56 (1892) 729-732; Thompson, Proc. R. Soc. B 82 (1910) 396-398; Dunlap, Science 33 (1911) 68-71.
What Thompson and Dunlap report is SEEN LIGHT. A 2022 scanner study (PMC7615249) puts its origin most likely in the retina of the eye.
It is not the twitching of body nerves that the scanner's switching limit guards against, and nothing here tests that limit.
Peak dB/dt at the coil centre and the electric field round a loop of 8 cm radius (about the eyes), E = r/2 dB/dt. Dunlap used one coil, moved and fed three ways.
Assumed: 0.70 copper fill to get the outside of the 1892 coil from its printed 70 kg; round coils; sine current. Run: python nerve_1892.py"""
import json, os, numpy as np
MU, H = 4e-7*np.pi, os.path.dirname(os.path.abspath(__file__))
def solenoid(ni, L, ri, ro=None):                              # field at the centre, thick winding summed over 200 shells
    r = np.linspace(ri, ro or ri, 200); return float(np.mean(MU*ni/np.sqrt(L**2+4*r**2)))
ri, L = .125, .30; ro = np.sqrt(ri**2+70/8900/.70/L/np.pi)
rows = [("Peterson and Kennelly 1892", 140, 1.85*2000, L, ri, ro, "no effect whatever"),
        ("Thompson 1910", 50, 5760, 8*.0254, 4.5*.0254, None, "faint flicker, every person tried"),
        ("Dunlap 1911, 60 Hz, 200 A", 60, 5400, 8*.0254, 4.9*.0254, None, "some saw it, some did not"),
        ("Dunlap 1911, 60 Hz, 440 A", 60, 440*27, 8*.0254, 4.9*.0254, None, "seen by those who had missed it"),
        ("Dunlap 1911, 25 Hz, 480 A", 25, 480*27, 8*.0254, 4.9*.0254, None, "intensely disagreeable")]
o = []
for n, f, ni, L_, a, b, s in rows:
    B = np.sqrt(2)*solenoid(ni, L_, a, b); d = 2*np.pi*f*B
    o.append(dict(who=n, hz=f, B_peak_mT=round(B*1e3, 1), dBdt_peak_T_s=round(d, 1), E_eye_V_m=round(.04*d, 2), felt=s))
    print("%-28s %4d Hz  B %5.1f mT  dB/dt %5.1f T/s  E %.2f V/m  %s" % (n, f, B*1e3, d, .04*d, s))
t = solenoid(5760, 8*.0254, 4.5*.0254)*1e4; print("Thompson printed about 1000 gauss rms; his own turns, amperes and sizes give %.0f, endless-coil limit %.0f" % (t, MU*5760/(8*.0254)*1e4))
json.dump(dict(cls="computed (nerve_1892.py)", what_was_felt="light seen, most likely made in the retina; not nerve twitching, and no test of the scanner limit", rows=o, thompson_gauss_rms=dict(printed=1000, from_his_coil=round(t), endless_coil=round(MU*5760/(8*.0254)*1e4))), open(os.path.join(H, "nerve_1892.json"), "w"), indent=1)
