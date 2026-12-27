# Published numbers used by this machine

Generated together with `published.json` (same entries; coil tables are fully numeric there). `seen`: **full text** = opened by us; **abstract** / **snippet** = only that much was visible, treat as weaker. A tick means the quote was string-matched against the downloaded document.

## 1. Validation data for the field solver

`check_by_literature_engineer` values come from a separate elliptic-integral code (not the team solver), run on the tables exactly as printed. They show which published numbers are reproducible and which are not.

### `mag_osu15_coils` 1.5 T whole-body actively shielded magnet: full coil table (8 bundles)

- **Value:** {"Iop_A": 251, "wire_radial_mm": 1.19, "wire_axial_mm": 1.81, "coils": [{"polarity": 1, "rc_m": 0.4978416045, "zc_m": 0.0828822977, "Nr_layers": 20, "Nz_turns_per_layer": 50, "Bmax_T": 2.0455, "Iop_over_Ic": 0.407, "length_km": 3.13}, {"polarity": 1, "rc_m": 0.4967041066, "zc_m": 0.2751876475, "Nr_layers": 21, "Nz_turns_per_layer": 66, "Bmax_T": 2.1404, "Iop_over_Ic": 0.427, "length_km": 4.32}, {"polarity": 1, "rc_m": 0.4933852656, "zc_m": 0.6305514912, "Nr_layers": 24, "Nz_turns_per_layer": 161, "Bmax_T": 2.6869, "Iop_over_Ic": 0.562, "length_km": 12.0} … (complete in published.json) m, turns, A
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), Table 3
- **Seen:** full text ✓
- **Quote:** "The wire is a 1.19 mm × 1.81 mm rectangle including the insulation. ... Iop = 251 A and Top = 10 K. The total length of superconducting wire is 59 km, and the inductance is 72.2 H. When operated at full current, the magnet has 2.3 MJ of stored energy."
- **Note:** Orientation is not stated outright: 1.81 mm axial / 1.19 mm radial follows because it reproduces both the 1.55 m length and B0. Coil 5 rc is printed identically to coil 1. check_by_literature_engineer: B0 = 1.49951 T (nominal 1.5). HIT.

### `mag_osu15_results` 1.5 T magnet: reported results

- **Value:** {"B0_T": 1.5, "ppm_table5_45cm": 9.6, "ppm_text_maxdev_45cm": 4.8, "r5G_m": 2.86, "z5G_m": 2.72, "L_H": 72.2, "E_MJ": 2.28, "hoop_max_MPa": 33.3, "hoop_max_where": "shield bundle", "Bpeak_T": 2.68, "Jop_A_mm2": 116.23, "length_m": 1.55, "OD_m": 1.94} mixed
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), Table 5 and section 3.3
- **Seen:** full text ✓
- **Quote:** "Peak-to-peak non-uniformity at 45 cm DSV (ppm) | 9.6 | 9.7 | ... Radial 5 G footprint (m) | 2.86 | 2.50 | 2.88 | 3.00 | ... Axial 5 G footprint (m) | 2.72 | 4.00 | 3.45 | 5.00 | ... Maximum hoop stress (MPa) | 33.30 | 67.80 | ... the maximum deviation for the 1.5 T design is 4.8 ppm"
- **Note:** check_by_literature_engineer on the printed table: field on the 45 cm sphere deviates from centre by at most 9.6 ppm, but peak-to-peak is 16.2 ppm, so the paper's "peak-to-peak 9.6" matches a max deviation, not a peak-to-peak. 5 G: 2.95 m radial, 2.90 m axial, against 2.86 and 2.72 published (3% and 7% high). Report these as misses, do not tune them away.

### `mag_osu3_coils` 3.0 T whole-body actively shielded magnet: full coil table

- **Value:** {"Iop_A": 252.5, "wire_radial_mm": 1.19, "wire_axial_mm": 1.81, "coils": [{"polarity": 1, "rc_m": 0.5013415842, "zc_m": 0.0810808345, "Nr_layers": 35, "Nz_turns_per_layer": 54, "Bmax_T": 3.6936, "Iop_over_Ic": 0.628, "length_km": 5.95}, {"polarity": 1, "rc_m": 0.5067904825, "zc_m": 0.280840358, "Nr_layers": 33, "Nz_turns_per_layer": 92, "Bmax_T": 3.6283, "Iop_over_Ic": 0.608, "length_km": 9.67}, {"polarity": 1, "rc_m": 0.4952308503, "zc_m": 0.6847963476, "Nr_layers": 34, "Nz_turns_per_layer": 247, "Bmax_T": 3.7978, "Iop_over_Ic": 0.663, "length_km": 26.1 … (complete in published.json) m, turns, A
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), Table 4
- **Seen:** full text ✓
- **Quote:** "Iop = 252.5 Amps and Top = 10 K. The total length of superconducting wire is 125.8 km, and the inductance is 276.1 H. When operated at full current, the magnet has a stored energy of 8.8 MJ."
- **Note:** check_by_literature_engineer: B0 = 3.00004 T. HIT.

### `mag_osu3_results` 3.0 T magnet: reported results

- **Value:** {"B0_T": 3.0, "ppm_table5_45cm": 9.7, "ppm_text_maxdev_45cm": 5.5, "r5G_m": 2.88, "z5G_m": 3.45, "L_H": 276.1, "E_MJ": 8.8, "hoop_max_MPa": 67.8, "hoop_max_where": "bundle 3", "Bpeak_T": 3.79, "length_m": 1.81, "OD_m": 2.01} mixed
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), Table 5 and section 3.4
- **Seen:** full text ✓
- **Quote:** "Stored energy (MJ) | 2.28 | 2.00–4.00 | 8.80 | 10.00–15.00 | ... The maximum ppm for the 3.0 T design the value is 5.5 ppm. ... The maximum hoop stress for 3.0 T design occurs in bundle 3."
- **Note:** check_by_literature_engineer: max deviation 9.55 ppm on the 45 cm sphere (17.4 peak-to-peak); 5 G at 3.13 m midplane, 3.75 m axial, i.e. 9% beyond the published values. MISS on stray field.

### `mag_osu_shim_need` Field error of an as-built whole-body magnet before shimming

- **Value:** ~1000 ppm over imaging volume
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), section 1.1
- **Seen:** full text ✓
- **Quote:** "Shim coils are an essential part of a MRI system and are needed to correct main field inhomogeneities of ~1000 ppm related to inaccuracies in the coil positions due to manufacturing tolerances."

### `mag_nbti_guideline` Guideline for 1.5 T NbTi whole-body magnets (cited there from its ref 23)

- **Value:** {"helium_l": 1700, "length_m": [1.25, 1.7], "ID_m": 0.95, "OD_m": [1.9, 2.1], "r5G_m": 2.5, "z5G_m": 4.0, "E_MJ": [2, 4], "J_A_mm2_max": 250, "amp_length_kA_km_max": 25} mixed
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), Table 5, 1.5 T NbTi guideline column
- **Seen:** full text ✓
- **Quote:** "Amount of helium (l) | 5 | 1700 | 5 | <3000 | ... Length (m) | 1.55 | 1.25–1.70 | 1.81 | 1.6–1.80 | ... Amp-length (kA km) | 14.80 | <25.00 | 31.80 | <60.00 |"

### `mag_a7_coils` 7 T actively shielded NbTi magnet, BUILT AND MEASURED: full coil table (9 coils)

- **Value:** [{"z1_m": -0.6048, "z2_m": 0.6048, "r1_m": 0.185, "r2_m": 0.217488, "J_A_m2": 75471781.0}, {"z1_m": -0.60416, "z2_m": 0.60416, "r1_m": 0.2302, "r2_m": 0.247752, "J_A_m2": 150760820.0}, {"z1_m": 0.010253, "z2_m": 0.098777, "r1_m": 0.263113, "r2_m": 0.274575, "J_A_m2": 150314780.0}, {"z1_m": -0.098777, "z2_m": -0.010253, "r1_m": 0.263113, "r2_m": 0.274575, "J_A_m2": 150314780.0}, {"z1_m": 0.17602, "z2_m": 0.372316, "r1_m": 0.261139, "r2_m": 0.279689, "J_A_m2": 150032730.0}, {"z1_m": -0.372316, "z2_m": -0.17602, "r1_m": 0.261139, "r2_m": 0.279689, "J_A_m2": … (complete in published.json) m, A/m2
- **Source:** [Ultrahigh-field animal MRI system with advanced technological update (npj Imaging 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12118741/), Table 1
- **Seen:** full text ✓
- **Quote:** "–0.604800 | 0.604800 | 0.185000 | 0.217488 | 7.5471781 ×107 | ... –0.099840 | 0.099840 | 0.654950 | 0.665582 | –1.4808738 × 108 |"
- **Note:** check_by_literature_engineer: B0 = 7.00025 T. HIT. The two inner coils are nested full-length solenoids.

### `mag_a7_design` 7 T magnet: design results

- **Value:** {"B0_T": 7, "I_A": 170.032, "ppm_130mm": 10, "z5G_m": 2.95, "r5G_m": 1.85, "L_H": 211.3609, "E_MJ": 3.5006} mixed
- **Source:** [Ultrahigh-field animal MRI system with advanced technological update (npj Imaging 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12118741/), Table 2
- **Seen:** full text ✓
- **Quote:** "Operating current | 170.0320 A | ... 5 Gauss range | Axial: <±2.95 m, Radial: <±1.85 m | ... Inductance | 211.3609 H | ... Magnetic energy | 3.5006 MJ |"
- **Note:** 0.5*L*I^2 of these gives 3.055 MJ, not 3.5006 MJ: the paper is internally inconsistent by 13%; compute the energy from the coil table before choosing a side. check_by_literature_engineer: 5 G at 2.92 m axial and 1.85 m greatest radial extent (1.37 m at midplane, paper says "less than 1.4 m"): HIT on all three. Homogeneity on the 130 mm sphere: 21 ppm peak-to-peak, 14 ppm maximum deviation, against 10 ppm published: MISS. Settled later: that check sampled the long inner coils too coarsely. Converged, the field code gives 10.6 ppm (validation/README.md).

### `mag_a7_measured` 7 T magnet: MEASURED homogeneity before and after shimming, field and drift

- **Value:** {"B_T": 7.02, "drift_ppm_per_h": 0.0494, "bare_ppm_pp_130mm": 96.32, "after_sc_shims_ppm": 24.02, "after_passive_ppm": 7.66, "after_100mm": 2.54, "after_80mm": 1.57, "after_50mm": 0.8} ppm peak-to-peak on 130 mm sphere unless named
- **Source:** [Ultrahigh-field animal MRI system with advanced technological update (npj Imaging 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12118741/), Magnet measurement and shimming
- **Seen:** full text ✓
- **Quote:** "resulting in a peak-peak homogeneity of 96.32 ppm ... was improved to be 24.02 ppm ... was further improved to be 7.66 ppm ... 2.54 ppm over a 100 mm spherical surface, 1.57 ppm for 80 mm and 0.80 ppm for 50 mm"

### `mag_a7_shim_iron` Passive shim iron used there

- **Value:** {"piece_mm": [24.95, 24.95], "thick_mm": [0.3, 0.05], "Msat_T": [2.24, 0.85]} mm, T
- **Source:** [Ultrahigh-field animal MRI system with advanced technological update (npj Imaging 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12118741/), Magnet measurement and shimming
- **Seen:** full text ✓
- **Quote:** "iron pieces with a thickness of 0.3 mm and saturation magnetization of 2.24 T"

### `mag_mit_coils` 1.5 T / 90 mm actively shielded magnet: coil table (upper half; C1 crosses the midplane; C4, C5, C7 mirror C2, C3, C6)

- **Value:** {"I_A": 108, "coils": [{"name": "C1", "r1_mm": 58.6, "r2_mm": 69.04, "z1_mm": -13, "z2_mm": 13, "turns": 26, "layers": 12, "sign": 1}, {"name": "C2", "r1_mm": 70, "r2_mm": 94.36, "z1_mm": 26.75, "z2_mm": 49.75, "turns": 23, "layers": 28, "sign": 1}, {"name": "C3", "r1_mm": 70, "r2_mm": 94.36, "z1_mm": 51, "z2_mm": 100, "turns": 49, "layers": 28, "sign": 1}, {"name": "C6", "r1_mm": 126, "r2_mm": 139.92, "z1_mm": 46, "z2_mm": 94, "turns": 48, "layers": 16, "sign": -1}]} mm
- **Source:** [A Tabletop Persistent-Mode, Liquid-Helium-Free, 1.5-T/90-mm MgB2 "Finger" MRI Magnet (MIT)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5813820/), Table II
- **Seen:** full text ✓
- **Quote:** "C1 | 58.60 | 69.04 | −13.00 | 13.00 | 26 | 12 | 0.13 | ... C6 | 126.00 | 139.92 | 46.00 | 94.00 | 48 | 16 | 0.65 |"
- **Note:** Shield sign is not in the table; negative follows from the text. check_by_literature_engineer: B0 = 1.50041 T and 4.20 ppm peak-to-peak on the 2 cm sphere, against 1.5 and 4.2 published. HIT.

### `mag_mit_results` 1.5 T / 90 mm magnet: reported results per coil

- **Value:** {"ppm_pp_2cm": 4.2, "ppm_vrms_2cm": 0.8, "L_H": 1.15, "E_kJ": 6.71, "r5G_m": 0.4, "Bmax_T": {"C1": 1.61, "C2": 1.81, "C3": 1.88, "C6": 1.45}, "axial_force_kN": {"C1": 0, "C2": 14.0, "C3": -33.1, "C6": 6.2}, "hoop_MPa": {"C1": 11.9, "C2": 16.0, "C3": 16.6, "C6": 22.6}} mixed
- **Source:** [A Tabletop Persistent-Mode, Liquid-Helium-Free, 1.5-T/90-mm MgB2 "Finger" MRI Magnet (MIT)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5813820/), Tables III and IV
- **Seen:** full text ✓
- **Quote:** "C2 | 1.81 | 39.9 | 52.1 | 14.0 | 16.0 | ... C3 | 1.88 | 41.1 | 53.8 | −33.1 | 16.6 | ... C6 | 1.45 | 34.3 | 44.2 | 6.2 | 22.6 | ... Stored Energy | [kJ] | 6.71 | 3.86 |"
- **Note:** The only one of the three designs with axial force AND hoop stress for every coil: use it to check the force and stress code.

### `grad_devos_measured` Gradient coil efficiency, MEASURED against simulated, three hand-built coils

- **Value:** [{"axis": "z", "n": 16, "d_mm": 140, "l_m": 0.38, "turns_per_quadrant": 15, "a_mm": 135, "eta_sim": 0.52, "eta_meas": 0.59, "R_ohm": 0.37, "L_uH": 180}, {"axis": "x", "n": 30, "d_mm": 155, "l_m": 0.42, "turns_per_quadrant": 12, "a_mm": 139, "eta_sim": 0.81, "eta_meas": 0.95, "R_ohm": 0.41, "L_uH": 227}, {"axis": "y", "n": 30, "d_mm": 155, "l_m": 0.43, "turns_per_quadrant": 12, "a_mm": 137, "eta_sim": 0.82, "eta_meas": 1.02, "R_ohm": 0.4, "L_uH": 224}] mT/m/A
- **Source:** [Gradient Coil Design and Realization for a Halbach-Based MRI System](https://arxiv.org/pdf/1912.08500), Table I, p. 6
- **Seen:** full text ✓
- **Quote:** "0.52               0.59          0.37     180      329 ... 0.81               0.95          0.41     227      165 ... 0.82               1.02          0.40     224      162"
- **Note:** Main field is transverse (Bx), 1.5 mm wire, apodisation h = 0.05. Winding is reproducible: run the MIT-licensed tool in grad_devos_tool with these parameters. check_by_literature_engineer, Biot-Savart on the regenerated wires, fit over +/-30 mm: z 0.617, x 0.833, y 0.858. Against measurement: +5%, -12%, -16%. The authors' own simulation missed by -12%, -15%, -20%.

### `grad_devos_tool` Code that generates those winding paths

- **Value:** LUMC-LowFieldMRI/GradientDesignTool (MIT licence) 
- **Source:** [GradientDesignTool on GitHub](https://github.com/LUMC-LowFieldMRI/GradientDesignTool), gradientCalculationV2_1.py
- **Seen:** full text
- **Quote:** "def halbachXgradient(linearLength = 140, coilRad = 135, coilLength = 350,numWires = 10, numHighOrders = 10,"
- **Note:** In the tool "X" is along the bore (paper z). Needs np.int patched to int on current numpy. Contours give loops only: lead wires and turn-to-turn links are not modelled.

### `grad_ge_head` Actively shielded 42 cm head gradient coil: measured vs predicted efficiency

- **Value:** {"predicted": [0.129, 0.14, 0.148], "measured": [0.127, 0.134, 0.146], "diff_pct": [-1.1, -4.0, -1.0]} mT/m/A (x, y, z)
- **Source:** [Preliminary Evaluation of a High Performance Gradient Coil for 3T Head Specialty Scanner (ISMRM 2013)](https://cds.ismrm.org/protected/13MProceedings/PDFfiles/2708.PDF), Table 2
- **Seen:** full text ✓
- **Quote:** "Measured     0.127    0.134    0.146"
- **Note:** Shows what a factory-built coil achieves (1-4%). Winding geometry not published.

### `grad_mri4all` MRI4ALL open-source gradient coils: measured vs CoilGen simulation

- **Value:** {"measured": {"Gx": 0.39, "Gy": 0.88, "Gz": 0.85}, "simulated": {"Gx": 0.35, "Gy": 0.92, "Gz": 0.86}} mT/m/A
- **Source:** [MRI4ALL Hackathon: Under a Week Build of Open-Source Gradient Coils (ISMRM 2024, 4080)](https://archive.ismrm.org/2024/4080.html), search-engine extract; the open abstract page has no numbers
- **Seen:** snippet
- **Search-engine wording, not a quote from the source:** "Gx: 0.39, Gy: 0.88, Gz: 0.85 mT/m/A"

### `mag_wasa` WASA superconducting solenoid geometry and field

- **Value:** {"ri_mm": 267.8, "ro_mm": 288.8, "winding_length_mm": 465, "Bc_max_T": 1.3} mm, T
- **Source:** [The WASA Detector Facility at CELSIUS](https://arxiv.org/pdf/0803.2657), Table 3
- **Seen:** full text ✓
- **Quote:** "Inner/outer radius [mm]                               267.8 / 288.8"
- **Note:** Mapped with Hall probes, calculation fitted to +/-1%. Turns, current and the iron yoke are not given, so NOT usable as a solver check.

## 2. Published scanner specifications

### `spec_artist_homog` GE SIGNA Artist 1.5 T homogeneity, V-RMS

- **Value:** {"cm_DSV": [10, 20, 30, 40, 45, 48, 50], "typical": [0.007, 0.035, 0.1, 0.33, 0.88, 1.75, 2.8], "guaranteed": [0.02, 0.06, 0.15, 0.43, 1.0, 2.0, 3.3]} ppm V-RMS (24 points on 32 planes, linear terms zeroed)
- **Source:** [SIGNA Artist data sheet (GE HealthCare)](https://landing1.gehealthcare.com/rs/005-SHS-767/images/Artist_Datasheet.pdf), p. 3
- **Seen:** full text ✓
- **Quote:** "45 cm DSV               0.88             1.0 ... 48 cm DSV                1.75              2.0 ... 50 cm DSV                2.8               3.3"
- **Note:** V-RMS, not peak-to-peak. Do not compare directly with a peak-to-peak figure.

### `spec_artist_magnet` GE SIGNA Artist magnet

- **Value:** {"length_cm": 179, "WxLxH_m": [2.09, 1.79, 2.33], "mass_with_cryogens_kg": 3300, "fringe_5G_m": [4.0, 2.5], "fringe_1G_m": [5.8, 3.2], "drift_ppm_h": "<0.1", "boil_off": "zero", "bore_clear_cm": 70} fringe is axial x radial
- **Source:** [SIGNA Artist data sheet (GE HealthCare)](https://landing1.gehealthcare.com/rs/005-SHS-767/images/Artist_Datasheet.pdf), p. 3
- **Seen:** full text ✓
- **Quote:** "Magnet weight with cryogens    7,275 lbs (3,300 kg) ... 5 Gauss = 4.0 m x 2.5 m ... 1 Gauss = 5.8 m x 3.2 m ... Magnet Length               179 cm"

### `spec_artist_grad` GE SIGNA Artist gradients

- **Value:** {"G_mT_m": 44, "SR_T_m_s": 200, "FOV_cm": 55} 
- **Source:** [SIGNA Artist data sheet (GE HealthCare)](https://landing1.gehealthcare.com/rs/005-SHS-767/images/Artist_Datasheet.pdf), p. 4
- **Seen:** full text ✓
- **Quote:** "Peak amplitude             44 mT/m ... Slew-rate                 200 T/m/s"

### `spec_artist_distortion` GE SIGNA Artist mean absolute distortion error (Magphan phantom)

- **Value:** 0.63 %
- **Source:** [SIGNA Artist data sheet (GE HealthCare)](https://landing1.gehealthcare.com/rs/005-SHS-767/images/Artist_Datasheet.pdf), p. 3
- **Seen:** full text ✓
- **Quote:** "Mean absolute distortion error      0.63%"

### `spec_sola` Siemens MAGNETOM Sola 1.5 T

- **Value:** {"bore_cm": 70, "length_cm": 157, "weight_in_operation_t": 4.2, "XQ": [45, 200], "XJ": [33, 125], "XQ_power_MVA": 2.03, "XJ_power_MVA": 1.25, "helium": "zero boil-off"} [mT/m, T/m/s] per axis
- **Source:** [MAGNETOM Sola brochure (Siemens Healthineers, 2018)](https://marketing.webassets.siemens-healthineers.com/1800000005806899/dbfc3478e999/mr_magnetom_sola_brochure_2018_1800000005806899.pdf), p. 30 technical specifications
- **Seen:** full text ✓
- **Quote:** "System length                                157 cm cover to cover ... System weight (in operation)                      4.2 tons ... XQ gradients 45/200 simultaneously ... XJ gradients 33/125 simultaneously"
- **Note:** Siemens publishes no ppm or 5 G figure in the brochures opened.

### `spec_altea` Siemens MAGNETOM Altea 1.5 T

- **Value:** {"bore_cm": 70, "length_cm": 157, "FOV_cm": [50, 50, 50], "XJ": [33, 125]} 
- **Source:** [MAGNETOM Altea brochure](https://marketing.webassets.siemens-healthineers.com/8047befd06247d04/d5eec2c64839/MR_MAGNETOM-Altea_Brochure_USA_Final.pdf), text
- **Seen:** full text ✓
- **Quote:** "with a 157 cm system length (cover to cover), plus a patient-friendly, ... XJ: 33mT/m max. amplitude with a maximum slew rate of 125T/m/s"

### `spec_typical_15` Typical commercial 1.5 T whole-body magnets

- **Value:** {"length_with_cryostat_cm": [125, 170], "patient_bore_cm": [60, 70], "warm_bore_cm": [82, 93], "OD_cm": [180, 210], "uniformity": "10 ppm p-p in ellipsoid 30-45 cm axial x 45-55 cm radial, fully shimmed", "fringe_5G_m": [4, 2.5]} 
- **Source:** [Conductors for commercial MRI magnets beyond NbTi: requirements and challenges (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5472374/), Table 1
- **Seen:** full text ✓
- **Quote:** "125 to 170 cm | 150 to 180 cm | ... 82 to 93 cm | ... 4 m × 2.5 m | 5 m × 3 m |"
- **Note:** Their rule: cryostat is 20 cm longer than the coils and 20 cm larger in diameter.

### `spec_typical_energy` Whole-body 1.5 T stored energy, stress, coils

- **Value:** {"energy_MJ": [2, 3], "hoop_MPa": [50, 100], "compressive_MPa": 20, "min_coils": 8} 
- **Source:** [Conductors for commercial MRI magnets beyond NbTi: requirements and challenges (Supercond. Sci. Technol. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5472374/), sections 2-4
- **Seen:** full text ✓
- **Quote:** "Emagnet is on the order 2 to 3 MJ ... Typical tensile stresses–such as hoop stress - are 50 to 100 MPa. Compression stresses of 20 MPa are not unusual. ... actively-shielded superconducting MRI magnets must have at least 8 coils"

### `spec_helium` Helium volume of bath-cooled NbTi MRI magnets

- **Value:** {"conventional_l": [1500, 2000], "zero_boil_off_min_l": 500, "cold_head_life_years": [4, 5]} litres
- **Source:** [Superconducting magnet designs and MRI accessibility: a review](https://arxiv.org/pdf/2205.08918), p. 9-10
- **Seen:** full text ✓
- **Quote:** "contain approximately 1500-2000 liters of liquid Helium ... the magnet still requires 500 or more liters of liquid Helium ... average cold head lifespan is 4-5"

### `spec_noise_15` Acoustic noise measured in a 1.5 T imager during EPI fMRI

- **Value:** {"peak_dB": 123, "spectral_max_dB_SPL": 115, "at_kHz": 1.0} dB re 20 uPa
- **Source:** [Acoustic noise during functional magnetic resonance imaging (J. Acoust. Soc. Am. 2000)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2270941/), abstract
- **Seen:** abstract ✓
- **Quote:** "Peak noise levels were 123 and 138 dB re 20 μPa in a 1.5-tesla (T) and a 3-T imager, respectively. ... prominent maximum at 1 kHz for the 1.5-T imager (115 dB SPL)"
- **Note:** An older imager. No data sheet opened gives a noise figure.

### `spec_industry_lecture` Industry lecture: how MRI magnets are designed

- **Value:** {"ampere_turns_per_tesla": 3000000.0, "J_A_mm2": 200, "sections": [4, 8], "length_to_diameter": [1.3, 1.6], "shield_field_fraction": 0.3333333333333333, "axial_force_3T_kN": 3000, "shield_hoop_3T_MPa": 100, "L_3T_H": 100, "I_3T_A": 400, "shield_T_K": [40, 60], "first_stage_W": 50, "second_stage_W": 1.5} 
- **Source:** [Magnets: Design, Manufacturing, Installation, Present & Future Technology (ISMRM 2017, 7979)](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html), full page
- **Seen:** full text ✓
- **Quote:** "For each tesla of central field one needs approximately 10 000 turns at a current of 300 amperes ... Typical current densities in an MRI magnet are of the order of 200 A/mm2. ... 4-8 field generating sections, with a length to diameter ratio of 1.3-1.6. ... The axial force in the midplane of a 3T magnet is of the order of 3000 kN"
- **Note:** Force and stress scale with B squared: about 750 kN and 25 MPa at 1.5 T for the same shape and current-carrying section (our scaling, not theirs).

## 3. NbTi conductor

### `nbti_wic_wst` Commercial MRI NbTi wire-in-channel grades: size, Cu:SC, minimum Ic at 4.2 K, n

- **Value:** [{"grade": "NO.1(W)", "w_mm": 2.553, "t_mm": 1.765, "filaments": 55, "twist_mm": 75, "Cu_SC": 7.7, "RRR_min": 200, "Ic_min_A_at_T": {"2": 2000, "3": 1550, "4": 1210}, "n_min": "30 at 3 T"}, {"grade": "NO.2(W)", "w_mm": 2.553, "t_mm": 1.765, "filaments": 55, "twist_mm": 75, "Cu_SC": 10.5, "RRR_min": 200, "Ic_min_A_at_T": {"2": 1490, "3": 1210, "4": 950}, "n_min": "30 at 3 T"}, {"grade": "NO.3(W)", "w_mm": 2.24, "t_mm": 1.425, "filaments": 55, "twist_mm": 37, "Cu_SC": 6, "RRR_min": 100, "Ic_min_A_at_T": {"4": 1000}, "n_min": "35 at 4 T"}, {"grade": "NO.4(W … (complete in published.json) A, mm (insulated size)
- **Source:** [Western Superconducting Technologies product presentation (FCC Week, March 2015)](https://indico.cern.ch/event/340703/contributions/802232/attachments/668814/919331/WST_INTRO_2015-3_for_FCC_WEEK.pdf), slide 28
- **Seen:** full text ✓
- **Quote:** "2.553*1.765  2.553*1.765  2.24*1.425 2.24*1.425 2.24*1.425 2.24*1.425 1.815*1.29  2.90*1.56 ... >1210A(4T)   > 950 (4T)    >1000     >875      >780      >600      >900      >875"
- **Note:** Checked by eye on the slide image. Table heads give the INSULATED size; bare size and insulation thickness are not given. For grades 3-8 the 4 T label is inferred from the table row. No Ic above 4 T for these grades: extrapolate with nbti_bottura_fit and say so.

### `nbti_mono_wst` Commercial NbTi monolith grades

- **Value:** [{"grade": "NO.1(M)", "size_mm": "d0.73", "filaments": 3366, "Cu_SC": 1.6, "Ic_min_A": 100, "at": "9 T"}, {"grade": "NO.2(M)", "size_mm": "1.28x0.83", "filaments": 630, "Cu_SC": 1.3, "Ic_min_A": 630, "at": "7 T"}, {"grade": "NO.3(M)", "size_mm": "1.8x1.2", "filaments": 36, "Cu_SC": 4, "Ic_min_A": 525, "at": "7 T"}, {"grade": "NO.4(M)", "size_mm": "1.0x0.6", "filaments": 630, "Cu_SC": 1.3, "Ic_min_A": 750, "at": "5 T"}, {"grade": "NO.5(M)", "size_mm": "d1.067", "filaments": 54, "Cu_SC": 2.5, "Ic_min_A": 550, "at": "6 T"}, {"grade": "NO.6(M)", "size_mm": " … (complete in published.json) A at 4.2 K
- **Source:** [Western Superconducting Technologies product presentation (FCC Week, March 2015)](https://indico.cern.ch/event/340703/contributions/802232/attachments/668814/919331/WST_INTRO_2015-3_for_FCC_WEEK.pdf), slide 27
- **Seen:** full text ✓
- **Quote:** ">100        >630         >525       >750        >550        >450"

### `nbti_bottura_fit` NbTi Jc(B,T) fit: Jc/Jc(5 T,4.2 K) = (C0/B) b^alpha (1-b)^beta (1-t^1.7)^gamma, b=B/Bc2(T), t=T/Tc0, Bc2=Bc20(1-t^1.7)

- **Value:** {"LHC_strand": {"Bc20_T": 14.5, "Tc0_K": 9.2, "C0_T": 27.04, "alpha": 0.57, "beta": 0.9, "gamma": 2.32}, "Spencer": {"Bc20_T": 14.5, "Tc0_K": 9.2, "C0_T": 23.8, "alpha": 0.57, "beta": 0.9, "gamma": 1.9}, "Somerkoski": {"Bc20_T": 14.2, "Tc0_K": 8.5, "C0_T": 28.6, "alpha": 0.76, "beta": 0.85, "gamma": 1.76}, "Taylor": {"Bc20_T": 14.4, "Tc0_K": 8.9, "C0_T": 28.5, "alpha": 0.64, "beta": 0.75, "gamma": 2.3}, "Morgan": {"Bc20_T": 14.4, "Tc0_K": 9.2, "C0_T": 37.7, "alpha": 0.89, "beta": 1.1, "gamma": 2.09}, "Hudson": {"Bc20_T": 14.25, "Tc0_K": 9.35, "C0_T": 28. … (complete in published.json) dimensionless Jc; C0 in T
- **Source:** [A Practical Fit for the Critical Surface of NbTi (IEEE Trans. Appl. Supercond. 10, 2000)](https://botturl.web.cern.ch/Lu/papers/IEEETAS10_1054-1057_2000.pdf), Table II (p. 1056) and section IV (p. 1057)
- **Seen:** full text
- **Quote:** "The fit parameters are C0 = 27.04 T, α = 0.57, β = 0.9 and γ = 2.32. The standard deviation of the fit is approximately 5 %."
- **Note:** Read from the page image (the PDF text layer is bad OCR). Local error up to 11% at low field, 1-5% at high field. Scale with a measured Ic of the chosen wire.

### `nbti_eic_measured` MEASURED Ic(B) and n of a Bruker NbTi strand, 1.065 mm, Cu:non-Cu 1.59

- **Value:** {"sample": "113776AA-1", "Ic_A": {"7.5": 469, "7": 577, "6.5": 688, "6": 796, "5.5": 907}, "n": {"7.5": 26, "7": 30, "6.5": 34, "6": 38, "5.5": 38}, "RRR": 209, "other_billet_114010AA_1_Ic_5T_A": 958} A at 4.2 K, 0.1 uV/cm
- **Source:** [Characterization of NbTi wires for the electron-ion collider project](https://arxiv.org/pdf/2506.05004), Table 2, p. 6
- **Seen:** full text ✓
- **Quote:** "113776AA-1  209  469  26  577  30  688  34  796  38  907  38  >1000"
- **Note:** Use to test the Bottura fit: hardware we did not choose. No self-field correction.

### `nbti_req_mri` What an MRI conductor must do (1.5 T whole body)

- **Value:** {"Ic_A_at_3T": ">500", "Jc_eng_A_mm2_at_3T": ">250", "n": ">25", "yield_MPa": ">100", "length_km": [20, 30], "piece_min_km": 1, "tolerance_um": 10, "insulation_BDV_V": 500} 
- **Source:** [Conductors for commercial MRI magnets beyond NbTi (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5472374/), Table 4
- **Seen:** full text ✓
- **Quote:** ">500 Amp at 3 tesla and operating temperature ... >250 Amp/mm2 at 3 tesla and operating temperature. ... >25 guaranteed over 100% length ... 20–30 km per magnet ... Less than ±10 micron"

### `nbti_yield` NbTi/Cu strand: copper-yield knee and strength

- **Value:** {"knee_MPa": 250, "quasilinear_modulus_GPa": 33, "UTS_GPa": 1.0, "T_K": 77} 
- **Source:** [Characterization of NbTi wires for the electron-ion collider project](https://arxiv.org/pdf/2506.05004), section 3.4
- **Seen:** full text ✓
- **Quote:** "seen to have a slope change at about 250 MPa. ... ultimate tensile strength are about 1.0 GPa."
- **Note:** Cu:SC 1.6. A 7:1 to 10:1 wire-in-channel is mostly copper and will yield much lower; an industry lecture calls about 100 MPa "close to the yield stress of a superconducting wire" (spec_industry_lecture source).

## 4. Material properties

Integrals labelled computed were integrated here from the quoted NIST fit coefficients.

### `k_304` 304 stainless conductivity fit

- **Value:** {"form": "log10 k = sum c_i (log10 T)^i, W/(m K)", "c": [-1.4087, 1.3982, 0.2543, -0.626, 0.2334, 0.4256, -0.4658, 0.165, -0.0199], "computed_integral_W_m": {"4.2-50": 139.8, "4.2-77": 326, "50-300": 2891, "4.2-300": 3031}} W/(m K)
- **Source:** [NIST cryogenic materials: 304 stainless](https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm), table
- **Seen:** full text ✓
- **Quote:** "-1.4087 | ... 1.3982 | ... 0.2543 | ... -0.6260 |"
- **Note:** Fit error 2%.

### `k_g10` G-10CR conductivity fits

- **Value:** {"form": "log10 k = sum c_i (log10 T)^i, W/(m K)", "warp": [-2.64827, 8.80228, -24.8998, 41.1625, -39.8754, 23.1778, -7.95635, 1.48806, -0.11701], "normal": [-4.1236, 13.788, -26.068, 26.272, -14.663, 4.4954, -0.6905, 0.0397, 0], "computed_integral_warp_W_m": {"4.2-50": 10.0, "4.2-77": 19.4, "50-300": 152.6, "4.2-300": 162.6}, "computed_integral_normal_W_m": {"4.2-50": 8.0, "4.2-77": 15.0, "50-300": 103.7, "4.2-300": 111.7}} W/(m K)
- **Source:** [NIST cryogenic materials: G-10 CR](https://trc.nist.gov/cryogenics/materials/G-10%20CR%20Fiberglass%20Epoxy/G10CRFiberglassEpoxy_rev.htm), table
- **Seen:** full text ✓
- **Quote:** "-4.1236 | ... -2.64827 | ... 13.788 | ... 8.80228 |"
- **Note:** Fit error 5%. Valid above 10 K (normal) and 12 K (warp): the 4.2-12 K part of the integrals is extrapolated but small.

### `k_6061` 6061-T6 conductivity fit

- **Value:** {"form": "log10 k = sum c_i (log10 T)^i, W/(m K)", "c": [0.07918, 1.0957, -0.07277, 0.08084, 0.02803, -0.09464, 0.04179, -0.00571, 0], "computed_integral_W_m": {"4.2-50": 1661, "50-300": 30663}} W/(m K)
- **Source:** [NIST cryogenic materials: 6061-T6](https://trc.nist.gov/cryogenics/materials/6061%20Aluminum/6061_T6Aluminum_rev.htm), table
- **Seen:** full text ✓
- **Quote:** "0.07918 | ... 1.0957 | ... -0.07277 |"

### `k_ti64` Ti-6Al-4V conductivity fit, 20-300 K only

- **Value:** {"form": "log10 k = sum c_i (log10 T)^i, W/(m K)", "c": [-5107.8774, 19240.422, -30789.064, 27134.756, -14226.379, 4438.2154, -763.07767, 55.796592], "computed_integral_W_m": {"50-300": 1294, "77-300": 1212}} W/(m K)
- **Source:** [NIST cryogenic materials: Ti 6Al 4V](https://trc.nist.gov/cryogenics/materials/Ti6Al4V/Ti6Al4V_rev.htm), table
- **Seen:** full text ✓
- **Quote:** "-5107.8774 | ... 19240.422 | ... -30789.064 |"
- **Note:** Below 20 K use k_int_duthil.

### `k_cu` OFHC copper conductivity, RRR 50 and 100

- **Value:** {"form": "log10 k = (a+cT^.5+eT+gT^1.5+iT^2)/(1+bT^.5+dT+fT^1.5+hT^2)", "RRR50": [1.8743, -0.41538, -0.6018, 0.13294, 0.26426, -0.0219, -0.051276, 0.0014871, 0.003723], "RRR100": [2.2154, -0.47461, -0.88068, 0.13871, 0.29505, -0.02043, -0.04831, 0.001281, 0.003207], "computed_integral_RRR100_W_m": {"4.2-50": 81155, "50-300": 113044}} W/(m K)
- **Source:** [NIST cryogenic materials: OFHC copper](https://trc.nist.gov/cryogenics/materials/OFHC%20Copper/OFHC_Copper_rev1.htm), table, coefficients a..i
- **Seen:** full text ✓
- **Quote:** "1.8743 | ... 2.2154 | ... -0.41538 | ... -0.47461 |"

### `k_int_duthil` Conductivity integrals from 1 K (subtract two rows to get a range)

- **Value:** {"T_K": [4, 20, 40, 50, 60, 77, 80, 300], "SS304": [0.4, 16.7, 82.9, 136, 199, 326, 350, 3077], "Ti6Al4V": [0.8, 16.7, 54.8, 79.4, 107, 160, 171, 1415], "Al6061_T6": [17.7, 487, 1900, 2840, 3900, 5830, 6180, 36380], "Invar": [0.276, 15.6, 72.9, 117, 170, 281, 302, 2772], "Cu_RRR30": [345, 8910, 28000, 36200, 42900, 51800, 53300, 140600]} W/m
- **Source:** [Material Properties at Low Temperature (CERN Accelerator School)](https://arxiv.org/pdf/1501.07100), Table A.3
- **Seen:** full text ✓
- **Quote:** "50       136      155 000     36 200      1280         497          260        117       79.4     25 300     2840     1080     70.4"
- **Note:** 304, 50-300 K: 2941 here against 2891 from the NIST fit (2%). Full table has 12 materials.

### `k_int_parma` Conductivity integrals from 4.2 K

- **Value:** {"to_20_80_290K": {"SS304": [16.3, 349, 3060], "G10": [2, 18, 153], "Al1100": [2740, 23300, 72100], "Al2024": [160, 2420, 22900], "Cu_OFHC": [11000, 60600, 152000]}} W/m
- **Source:** [Cryostat Design (CERN Accelerator School)](https://arxiv.org/pdf/1501.07154), Table 3
- **Seen:** full text ✓
- **Quote:** "Stainless steel AISI 304                           16.3        349            3,060 ... Typical glass-fibre/epoxy composite G-10          2          18             153"

### `mli_lhc` MLI heat flux achieved in a real cryostat

- **Value:** {"30 layers, 300-50 K": 1.0, "10 layers, 50-1.9 K": 0.05} W/m2
- **Source:** [Cryostat Design (CERN Accelerator School)](https://arxiv.org/pdf/1501.07154), p. 18
- **Seen:** full text ✓
- **Quote:** "Thermal efficiency of 30 layers of LHC MLI between 300 K and 50 K: ~1 W m−2; ... Thermal efficiency of 10 layers of LHC MLI between 50 K and 1.9 K: ~50 mW m−2."
- **Note:** Includes installation defects. Laboratory blankets do better.

### `mli_lbnl` MLI design rule for small magnets

- **Value:** {"300-40 K": 2.0, "50-4.2 K": 0.05} W/m2
- **Source:** [Cryogenic Refrigeration Requirements for Superconducting Insertion Devices (LBNL-53578)](https://www.osti.gov/servlets/purl/925747), eqs 21-22
- **Seen:** full text ✓
- **Quote:** "QR4.2 = 0.05As ... QR40 = 2.0AS ... With care one can improve on these values by a factor of 1.5 to 2."
- **Note:** Twice the LHC shield figure. Good worst case.

### `cu_magnetoresist` Copper transverse magnetoresistance (Kohler) fit

- **Value:** {"form": "log10(drho/rho) = -2.662 + 0.3168 x + 0.6229 x^2 - 0.1839 x^3 + 0.01827 x^4, x = log10(B*S), S = rho(273 K)/rho(T, B=0)", "example_computed": {"5 T, RRR 100: drho/rho": 1.215, "3 T, RRR 100: drho/rho": 0.688}} B in T
- **Source:** [NIST Monograph 177, Properties of Copper and Copper Alloys at Cryogenic Temperatures](https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph177.pdf), eq. 8-7, p. 8-23
- **Seen:** full text ✓
- **Quote:** "log (Ap/p) = -2.662 + 0.3168 log[e -5(7)] ... + 0.01827 (log[S -5(7)])^"
- **Note:** Checked by eye on the page image; the quote is the raw OCR. The source calls the uncertainty "sizeable".

### `cu_resistivity` Copper zero-field resistivity rho(T, RRR)

- **Value:** {"form": "rho = r0 + ri + rio; ri = P1 T^P2/(1 + P1 P3 T^(P2-P4) exp(-(P5/T)^P6)); rio = P7 ri r0/(ri+r0); r0 = 15.53 nOhm m / RRR", "P1": 1.171e-17, "P2": 4.49, "P3": 38410000000.0, "P4": 1.14, "P5": 50, "P6": 6.428, "P7": 0.4531} Ohm m
- **Source:** [NIST Monograph 177, Properties of Copper and Copper Alloys at Cryogenic Temperatures](https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph177.pdf), eq. 8-1, p. 8-4
- **Seen:** full text ✓
- **Quote:** "p(273 K) = 15.53"
- **Note:** The page PRINTS the exponent as (P2 + P4). That gives a resistivity of 4e-14 Ohm m at 273 K, which is wrong; (P2 - P4) gives 15.35 nOhm m, within 1.2% of the page's own 15.53. We use P2 - P4, results in Ohm m. The small rho_c term is dropped.

### `steel_yield` 316-type steel tensile strength, single heats

- **Value:** {"316L": {"300": [216, 530], "77": [314, 1235], "4": [431, 1440]}, "316": {"295": [228, 575], "76": [610, 1240], "4": [710, 1300]}, "316LN": {"293": [340, 715], "77": [800, 1520], "4": [1040, 1690]}} [yield, ultimate] MPa by temperature K
- **Source:** [Design-Relevant Mechanical Properties of 316-Type Stainless Steels for Superconducting Magnets (NIFS-430, 1996)](https://www.osti.gov/etdeweb/servlets/purl/405110), Table 3
- **Seen:** full text ✓
- **Quote:** "316L     [95]     300     216      530      65      73 ... 316LN   [34]     293     340      715      72      85 ... 4    1040     1690      51      53"
- **Note:** 316LN at 4 K, interlaboratory: 1065 +/- 15 MPa (Table 4). No opened source tabulates 304L; the NIST 304 review shows it only as a plot. For 304L use the design stress below.

### `steel_304L_design` 304L admissible stress at room temperature

- **Value:** 150 MPa
- **Source:** [Cryostat Design (CERN Accelerator School)](https://arxiv.org/pdf/1501.07154), section 4
- **Seen:** full text ✓
- **Quote:** "with σa = 150 MPa (value for 304L, with a safety factor of 1.5 on Rp1.0)"

### `epoxy_limits` Epoxy in an impregnated NbTi solenoid at 4 K

- **Value:** {"tensile_MPa": 23, "shear_MPa": 30, "crack_tensile_strain_pct": 2, "crack_shear_strain_pct": 0.2, "E_GPa": 4} 
- **Source:** [MICE coupling solenoid stress/training study (OSTI 1023409); MICE Note 280 for strain](https://www.osti.gov/servlets/purl/1023409), section on epoxy failure
- **Seen:** full text ✓
- **Quote:** "magnet has the tensile strength and the shear strength of 23 ... MPa and 30 MPa, respectively"
- **Note:** Strain limits from https://www.osti.gov/servlets/purl/984363: "When the tensile strain is more than 2% or shear strain is more than 0.2%, the epoxy resin will crack". Coil hoop stress of 50-100 MPa is normal practice (spec_typical_energy).

### `cfrp` Pultruded carbon-fibre tube, room temperature

- **Value:** {"tensile_modulus_GPa": [140, 83.4, 57.9], "tensile_strength_GPa": [2.5, 0.88, 0.485]} three tube types
- **Source:** [Simons Observatory: Design and Measured Performance of a Carbon Fiber Strut](https://arxiv.org/pdf/2201.06094), CFRP table
- **Seen:** full text ✓
- **Quote:** "GPa    140.    83.4    57.9 ... GPa    2.50    0.880   0.485"
- **Note:** NOT FOUND: a 4-300 K conductivity integral for carbon-fibre epoxy. Their data stop at 5 K. Either use G-10 or label the CFRP integral assumed.

## 5. Cryogenics and quench

### `cold_418d4_measured` Sumitomo RDE-418D4: MEASURED second-stage capacity at 4.2 K against first-stage load

- **Value:** {"first_stage_W": [0, 10, 20, 30, 40, 50], "second_stage_W_at_4.2K": [2.25, 2.25, 2.0, 2.0, 1.75, 1.49]} W
- **Source:** [Thermal Analysis of a Superconducting Undulator Cryostat for the APS Upgrade (IOP Conf. Ser. 755, 2020)](https://www.osti.gov/servlets/purl/1798825), Table 1
- **Seen:** full text ✓
- **Quote:** "Table 1. The measured 2nd stage cooling power of RDE-418D4 at 4.2 K ... 40                                  1.75 ... 50                                  1.49"
- **Note:** First-stage temperature is not given in the table. Model is RDE-418D4; the RDK-418D4 name was not found.

### `cold_415d` Sumitomo RDK-415D capacity

- **Value:** {"second_stage_W_at_4.2K": 1.5, "first_stage_W_at_60K": 63} W
- **Source:** [Cryogenic Refrigeration Requirements for Superconducting Insertion Devices (LBNL-53578, 2003)](https://www.osti.gov/servlets/purl/925747), section on candidate coolers
- **Seen:** full text ✓
- **Quote:** "1.5 W of cooling at 4.2 K while delivering 63 W of cooling at 60 K"
- **Note:** Line frequency not stated.

### `cold_415d_50K` Sumitomo RDK-415D first stage at 50 K

- **Value:** {"50 Hz": 35, "60 Hz": 45} W
- **Source:** [Authorised dealer listing](https://pr.mono.ipros.com/en/suzukishokan/product/detail/2000037420), product page, not opened
- **Seen:** snippet
- **Search-engine wording, not a quote from the source:** "1st (50K) : 35/45W 2nd (4.2K) : 1.5W"
- **Note:** The maker's page (shicryogenics.com) did not open for this entry. Compressors F-50L / CSA-71A / FA-70L named there; compressor input power NOT FOUND.

### `cold_mri_state` Refrigerator on current MRI magnets

- **Value:** {"second_stage_W": 1.5, "first_stage_W": 50, "shield_K": [40, 60]} W
- **Source:** [Magnets: Design, Manufacturing, Installation, Present & Future Technology (ISMRM 2017, 7979)](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html), elements list
- **Seen:** full text ✓
- **Quote:** "State of the art refrigerators can extract up to 1.5 watt from the helium tank ... which can typically absorb 50 watt. ... temperature is between 40 and 60 kelvin."

### `heat_osu` Heat load estimate, 1.5 T whole-body MRI cryostat

- **Value:** {"radiation_shield_W": 20, "radiation_cold_W": 0.4, "total_first_stage_W": 58, "total_second_stage_W": 0.6} W
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), conclusions
- **Seen:** full text ✓
- **Quote:** "the heat load from the thermal radiation is expected to be 20W at the first stage of the cryocooler and 0.4W at the second stage. ... is 58W at the first stage and 0.6W at the second stage"
- **Note:** Total is borrowed from "a similar, but proprietary, design"; section 4 says 56 W, the conclusions 58 W. Vessel used: 0.8 m ID, 1.0 m OD, 1.3 m long, which is smaller than a real shielded magnet, so 20 W is low.

### `heat_osu_mli` MLI fluxes used there

- **Value:** {"60 layers, 300-60 K": 1.0, "20 layers, 60-10 K": 0.05} W/m2
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), section 4
- **Seen:** full text ✓
- **Quote:** "the heat load per unit area is 1Wm−2 ... the heat flow per unit area is 50mWm−2"

### `heat_aps_4K` Itemised 4 K budget of a built zero-boil-off cryostat

- **Value:** {"HTS_main_leads_2pr": 0.424, "HTS_corrector_leads_8pr": 0.256, "supports_40_4K": 0.045, "radiation": 0.036, "LHe_piping": 0.04, "instrumentation": 0.02, "beam_chamber_support": 0.003, "total": 0.824} W
- **Source:** [Thermal Analysis of a Superconducting Undulator Cryostat for the APS Upgrade (IOP Conf. Ser. 755, 2020)](https://www.osti.gov/servlets/purl/1798825), Table 4
- **Seen:** full text ✓
- **Quote:** "Total 4 K Heat Load                                                              0.824"
- **Note:** Not an MRI magnet. Useful for the shape of a budget: leads dominate, which is why MRI leads are removed or intercepted.

### `quench_time` Quench of an MRI magnet

- **Value:** {"current_decay_s": [2, 5]} s
- **Source:** [Magnets: Design, Manufacturing, Installation, Present & Future Technology (ISMRM 2017, 7979)](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html), Magnet stored energy, quench
- **Seen:** full text ✓
- **Quote:** "Typically it takes 2-5 seconds for the current (and the field) to decay to zero. ... Usually there will be at least some liquid helium left in the magnet after a quench."
- **Note:** NOT FOUND: measured hot-spot temperature, internal voltage or litres lost for a 1.5 T NbTi MRI magnet.

### `quench_1T_sim` Simulated quench of 1 T MRI magnets

- **Value:** {"active_decay_s": [4, 6], "stray_5G_symmetric_m": 5, "stray_5G_asymmetric_m": 8} 
- **Source:** [Influence of Protection Circuit on Quench Characteristics for Clinical MRI Magnets (ISMRM 2011, 1831)](https://cds.ismrm.org/protected/11MProceedings/PDFfiles/1831.pdf), results
- **Seen:** full text ✓
- **Quote:** "dropped from ... 4~6 seconds ... 5 meters for the symmetric magnets and 8 meters (in the axial direction) for the asymmetric magnet"
- **Note:** The 5 G line GROWS during a passive quench because coils decay at different rates. Temperatures are in an image and were not read.

### `quench_osu` Quench simulation of the 1.5 T MgB2 design (mag_osu15_coils)

- **Value:** {"hotspot_K_at_100mV": 189, "hotspot_K_at_200mV": 216, "epoxy_shear_MPa": [52.5, 58.9]} 
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T full body MRI systems](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), Table 9
- **Seen:** full text ✓
- **Quote:** "1.5 T magnet | 0.0795 | 52.5 | 189 | ... 1.5 T magnet | 0.0894 | 58.9 | 216 |"
- **Note:** MgB2, active heaters. Not comparable to a passive NbTi quench; useful as a check of an adiabatic code only with their material data.

### `quench_velocity` Quench velocity along a potted NbTi conductor

- **Value:** {"form": "v = 5.7e-14 (1+B)^0.62 j^1.65", "j_range_A_m2": [100000000.0, 500000000.0]} m/s, T, A/m2 (conductor area without insulation)
- **Source:** [Quench Protection for the MICE Cooling Channel Coupling Magnet (MICE Note 193)](https://www.osti.gov/servlets/purl/926312), eq. 1, p. 3
- **Seen:** full text ✓
- **Quote:** "v ≈(5.7x10−14)(1+ B)0.62 j1.65"
- **Note:** At 200 A/mm2 and 4 T this gives about 7.7 m/s (computed here).

### `drift_supply` Joint resistance budget for 0.1 ppm/h class drift

- **Value:** {"loop_resistance_nOhm": 1, "joint_Ohm": "<1e-11", "switch_open_Ohm": [10, 100]} 
- **Source:** [Magnets: Design, Manufacturing, Installation, Present & Future Technology (ISMRM 2017, 7979)](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html), Persistent mode
- **Seen:** full text ✓
- **Quote:** "total resistance seen by the current in this loop is of the order of 1 nanoOhm. ... to increase to 10-100 ohm"
- **Note:** Per-joint limit "R<10^-11 ohm each" is from Table 3 of the conductor-requirements paper (PMC5472374).

## 6. Imaging, shimming, safety, manufacture

### `relax_brainweb` Tissue PD, T1, T2, T2* at 1.5 T with phantom label numbers

- **Value:** {"CSF": [23, 1, 2.569, 0.329, 0.058], "GM": [46, 0.86, 0.833, 0.083, 0.069], "WM": [70, 0.77, 0.5, 0.07, 0.061], "FAT1": [93, 1, 0.35, 0.07, 0.058], "MUSCLE": [116, 1, 0.9, 0.047, 0.03], "SKIN/MUSCLE": [139, 1, 0.569, 0.329, 0.058], "SKULL": [162, 0, 0, 0, 0], "VESSELS": [185, 0, 0, 0, 0], "FAT2": [209, 0.77, 0.5, 0.07, 0.061], "DURA": [232, 1, 2.569, 0.329, 0.058], "MARROW": [255, 0.77, 0.5, 0.07, 0.061]} [label, PD, T1 s, T2 s, T2* s]
- **Source:** [KomaMRI.jl default brain tissue table, citing BrainWeb tissue_mr_parameters.txt](https://github.com/JuliaHealth/KomaMRI.jl/blob/8f515b1b851b10e37a9d3a58a32f43901278a666/KomaMRIBase/src/datatypes/Phantom.jl), default_brain_tissue_properties
- **Seen:** full text
- **Quote:** ""CSF" => [1, 2.569, 0.329, 0.058, 0]"
- **Note:** The code cites the BrainWeb table; we did not open that table itself. Fat carries -220 Hz (3.4 ppm at 1.5 T). SKIN/MUSCLE T2 of 329 ms looks like a CSF value reused and should be treated as assumed.

### `relax_quoted` T1 at 1.5 T as quoted from other papers

- **Value:** {"GM_ms": 1200, "WM_ms": 650, "CSF_ms": [3836, 4282], "muscle_ms": 1130} ms
- **Source:** [In vivo T1 and T2 relaxation time maps at 50 mT (literature values quoted in discussion)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9292835/), discussion
- **Seen:** full text ✓
- **Quote:** "compared to 1200 ms and 650 ms at 1.5 T ... at 1.5T, reported values range from 3836 ± 470 ms to 4282 ms ... T1 of the muscle reported as 1130 ms"
- **Note:** In vivo values are 30-45% longer than the BrainWeb set. State which set the picture uses.

### `phantom` Digital head phantom, downloaded

- **Value:** {"files": ["analysis/imaging/phantom_src/brain2D.mat", "analysis/imaging/phantom_src/brain3D.mat"], "shape_3D": [434, 362, 362], "voxel_mm": 0.5, "labels": 12} 
- **Source:** [KomaMRI.jl repository (MIT licence), BrainWeb-derived](https://github.com/JuliaHealth/KomaMRI.jl), KomaMRIBase/src/datatypes/phantom/
- **Seen:** full text
- **Quote:** "Original file (ss=1) sample spacing is .5 mm."
- **Note:** Whole head with scalp, fat, skull, marrow. MIT covers the repository; BrainWeb's own site, read on 27 December 2026, names no licence. See THIRD-PARTY.md.

### `gnl_unity` MEASURED residual 3D distortion, 1.5 T MR-linac

- **Value:** {"DSV_cm": [20, 30, 40, 50], "max_mm": [0.4, 0.6, 1.0, 3.1], "B0_part_mm": 0.3, "B0_pp_ppm": 3} mm
- **Source:** [Longitudinal assessment of QA measurements in a 1.5 T MR-linac: Part II](https://pmc.ncbi.nlm.nih.gov/articles/PMC9398228/), abstract, Figure 11
- **Seen:** full text ✓
- **Quote:** "maximum distortion in a DSV of 20, 30, 40, and 50 cm is 0.4, 0.6, 1.0, and 3.1 mm, respectively ... the maximum B0‐distortion is ∼0.3 mm"

### `gnl_uncorrected` Displacement in head images when gradient correction is off

- **Value:** {"median_mm": 1.2, "max_mm": 3.9, "IQR_mm": [0.1, 2.3], "n": 28} mm
- **Source:** [Distortion Inherent to MRI Can Lead to Geometric Miss in Radiosurgery Planning](https://pmc.ncbi.nlm.nih.gov/articles/PMC5099096/), abstract
- **Seen:** full text ✓
- **Quote:** "Median displacement of the GTV due to gradient distortion was 1.2 mm (interquartile range 0.1 mm – 2.3 mm), with a minimum of 0 mm and a maximum of 3.9 mm."

### `shim_7T_wb` Passive shimming of a 7 T whole-body magnet, MEASURED

- **Value:** {"before_ppm": 85.36, "after_ppm": 7.91} ppm peak-to-peak
- **Source:** [On the passive shimming of a 7 T whole-body MRI superconducting magnet (Med. Phys. 2023)](https://pubmed.ncbi.nlm.nih.gov/37287208/), abstract
- **Seen:** abstract ✓
- **Quote:** "corrected from 85.36 to 7.91 ppm"

### `shim_iseult` Passive shimming of an 11.7 T whole-body magnet, MEASURED

- **Value:** {"before_ppm": 119, "after_ppm": 1.3, "sphere_cm": 22, "iterations": 8, "iron_kg": 30} ppm peak-to-peak
- **Source:** [Commissioning of the Iseult CEA 11.7 T whole-body MRI (MAGMA 36, 2023)](https://link.springer.com/content/pdf/10.1007/s10334-023-01063-5.pdf), Field homogeneity
- **Seen:** full text ✓
- **Quote:** "11.7 T was 119 ppm (peak–peak) and after 8 iterations of ... over a 22 cm diameter sphere) for a total iron mass of 30 kg."

### `shim_raw_error` As-built error before shimming

- **Value:** [300, 1000] ppm
- **Source:** [A novel passive shimming optimization method of MRI magnet (Sci. Rep. 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12322119/), discussion
- **Seen:** full text ✓
- **Quote:** "manufacturing tolerances and other factors cause about 300–1000 ppm errors, which can be shimmed by the passive shimming. ... typically 2–4 iterations"
- **Note:** No opened source gives before/after for a 1.5 T whole-body magnet.

### `tol_winding` Winding placement accuracy in production MRI magnets

- **Value:** {"winding_mm": 0.1, "return_after_ramp": "a few micron", "residual_ppm": "<1000"} mm
- **Source:** [Magnets: Design, Manufacturing, Installation, Present & Future Technology (ISMRM 2017, 7979)](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html), Magnetic design
- **Seen:** full text ✓
- **Quote:** "all windings are positioned with an accuracy of the order of 0.1 mm ... The residual inhomogeneity (typically < 1000 ppm) can be shimmed out nearly perfectly. ... within a few micron"

### `safety_sar` SAR limits, IEC 60601-2-33 (2010)

- **Value:** {"normal": {"whole_body": 2, "head": 3.2, "local_head_trunk": 10, "local_extremity": 20}, "first_level": {"whole_body": 4, "head": 3.2, "local_head_trunk": 20, "local_extremity": 40}, "partial_body": ["10-8r", "10-6r"]} W/kg over 6 min
- **Source:** [Safety Guidelines for Magnetic Resonance Imaging Equipment in Clinical Use (MHRA)](https://www.ismrm.org/smrt/files/con2033065.pdf), Table 8
- **Seen:** full text ✓
- **Quote:** "NORMAL ... 2            3.2         2–10         10          10          20 ... 4            3.2         4–10         20          20          40"
- **Note:** The standard itself was not opened; this is the UK regulator quoting it.

### `safety_dbdt` Gradient dB/dt limit

- **Value:** {"formula": "20 (1 + 0.36/ts_eff)", "ts_unit": "ms", "normal_pct": 80, "first_level_pct": 100} T/s
- **Source:** [Safety Guidelines for Magnetic Resonance Imaging Equipment in Clinical Use (MHRA)](https://www.ismrm.org/smrt/files/con2033065.pdf), Table 6
- **Seen:** full text ✓
- **Quote:** "dB/dt=20(1+0.36 / ts,eff)T s-1 (%) * ... does ... not exceed 80% of the directly determined mean threshold for PNS"

### `safety_noise` Noise and other significant-risk thresholds (FDA)

- **Value:** {"peak_dB": 140, "A_weighted_dBA_with_protection": 99, "whole_body_SAR_15min": 4, "head_SAR_10min": 3.2, "B0_adult_T": 8} 
- **Source:** [FDA guidance: Criteria for Significant Risk Investigations of MR Diagnostic Devices](https://www.fda.gov/media/71385/download), p. 2-3
- **Seen:** full text ✓
- **Quote:** "Peak unweighted sound pressure level greater than 140 dB. ... sound pressure level greater than 99 dBA with ... hearing protection in place."

### `chi_tissue` Tissue susceptibility (SI)

- **Value:** {"water": -9.05, "brain_GM_WM": [-9.2, -8.8], "deoxygenated_blood": -7.9} ppm
- **Source:** [Contributions to magnetic susceptibility of brain tissue](https://pmc.ncbi.nlm.nih.gov/articles/PMC5131875/), introduction
- **Seen:** full text ✓
- **Quote:** "−9.05 ppm) due to its large abundance ... range from about −9.2 to −8.8 ppm. ... χ = −7.9 ppm)"
- **Note:** NOT FOUND in an opened source: bone, fat, air. "Most human tissues -7.0 to -11.0 ppm" was seen only as a search extract.

### `build_steps` What a magnet factory does after assembly

- **Value:** {"cooldowns_in_life": 1, "transit_hold_weeks": [1, 2], "top_up_years": [1, 2]} 
- **Source:** [Magnets: Design, Manufacturing, Installation, Present & Future Technology (ISMRM 2017, 7979)](https://cds.ismrm.org/protected/17MProceedings/PDFfiles/7979.html), From factory test to hospital operation
- **Seen:** full text ✓
- **Quote:** "usually cooled down only once in their lifetime, as the first step of the factory testing. ... the helium will last for a transit time of 1-2 weeks."
- **Note:** NOT FOUND: durations for winding, impregnation, cure, cooldown, ramp of a production 1.5 T magnet. Label those assumed in build.json.

### `build_iseult` Durations for a one-off 132 t research magnet

- **Value:** {"fabrication_years": 7, "cooldown_months": 4, "tests_months": 4} 
- **Source:** [Commissioning of the Iseult CEA 11.7 T whole-body MRI (MAGMA 36, 2023)](https://link.springer.com/content/pdf/10.1007/s10334-023-01063-5.pdf), p. 2
- **Seen:** full text ✓
- **Quote:** "After seven years of fabrication at Belfort ... After 4 months of cooldown and another 4 months of"
- **Note:** Upper bound only.

### `ramp_design` Ramp-up time assumed for a persistent whole-body magnet

- **Value:** 120 min
- **Source:** [Conceptual designs of conduction cooled MgB2 magnets for 1.5 and 3.0 T](https://pmc.ncbi.nlm.nih.gov/articles/PMC5695883/), persistent switch section
- **Seen:** full text ✓
- **Quote:** "120 min"
- **Note:** A design input, not a measurement.

### `b1_birdcage` 64 MHz whole-body birdcage geometry (built test system and its model)

- **Value:** {"rungs": 16, "ID_mm": 740, "rung_mm": [570, 25, 4], "ring_mm": [40, 4], "cap_gap_mm": 5, "type": "high-pass, copper shield"} mm
- **Source:** [Effects of Tuning Conditions on Near Field of MRI Transmit Birdcage Coil at 64 MHz](https://pmc.ncbi.nlm.nih.gov/articles/PMC5809152/), methods
- **Seen:** full text ✓
- **Quote:** "64 MHz 16-rung high pass birdcage body coil, with an inner diameter of 740 mm, and 16 rectangular copper rungs (570 mm long, 25 mm wide and 4 mm thick). The rings were made of copper strips (40 mm wide and 4 mm thick)."
- **Note:** Their fields are normalised to the centre value, so this checks the SHAPE of B1, not absolute efficiency.

### `b1_measured` Whole-body shielded birdcage: MEASURED B1+ per root watt, with coil geometry

- **Value:** {"measured_uT_per_sqrtW": {"45.7 MHz": [0.163, 0.016], "120.6 MHz": [0.055, 0.013]}, "rungs": 24, "diameter_cm": 60, "length_cm": 40, "shield_gap_cm": 2, "phantom": {"volume_l": 25.5, "sigma_S_m": 0.55, "eps_r": 74}, "measured_variation_pct": [12.1, 19.2], "quoted_1p5T_body_coil_uT_per_sqrtW": 0.227} uT/sqrt(W) [mean, sd]
- **Source:** [Development of a Double Tuned 2H/31P Whole-Body Birdcage Transmit Coil at 7 T](https://pmc.ncbi.nlm.nih.gov/articles/PMC11783138/), sections 2.1, 2.3, 3, 4
- **Seen:** full text ✓
- **Quote:** "became 0.163 ± 0.016 μT/√W and 0.055 ± 0.013 μT/√W, respectively ... with a diameter of 60 cm and a length of 40 cm ... The distance between the coil and the shield was 2 cm. ... lower than the 0.227 μT/√W reported for a 1.5 T RF body coil using the same phantom"
- **Note:** Best RF hardware check found. 45.7 and 120.6 MHz bracket 64 MHz. The authors blame trap losses for part of the low value, so a lossless model should come out HIGHER. Rung width is not given. The 0.227 figure is second-hand: its original was not opened.

## 6b. For the five questions a physicist asks first (analysis/five.py)

### `spec_artist_homog_method` How GE measures V-RMS

- **Value:** linear terms zeroed 
- **Source:** [SIGNA Artist data sheet (GE HealthCare)](https://landing1.gehealthcare.com/rs/005-SHS-767/images/Artist_Datasheet.pdf), p. 3
- **Seen:** full text ✓
- **Quote:** "Volume Root-Mean-Square (V–RMS) values are computed from 24 measurements on each of 32 planes with linear terms set to zero"
- **Note:** Leave the order-1 harmonics out of our own figure before comparing.

### `spec_artist_grad_duty` GE SIGNA Artist gradient duty cycle and amplifier

- **Value:** {"duty_pct": 100, "amp_A": 830, "amp_V": 1650, "max_FOV_cm": 55, "max_FOV_z_cm": 50} 
- **Source:** [SIGNA Artist data sheet (GE HealthCare)](https://landing1.gehealthcare.com/rs/005-SHS-767/images/Artist_Datasheet.pdf), p. 4
- **Seen:** full text ✓
- **Quote:** "Duty Cycle 100% ... Gradient amplifier 830 Amps/1650 VoltsPeak ... *FOV 50cm in Z direction"
- **Note:** The sheet does not say at which amplitude the 100% holds. No linearity percentage is given.

### `spec_artist_rf` GE SIGNA Artist RF transmitter

- **Value:** {"body_kW": 16, "head_kW": 2, "B1_max_uT": 20} 
- **Source:** [SIGNA Artist data sheet (GE HealthCare)](https://landing1.gehealthcare.com/rs/005-SHS-767/images/Artist_Datasheet.pdf), p. 5
- **Seen:** full text ✓
- **Quote:** "16 kW Body ... 2 kW Head ... Maximum RF field with integrated body coil >20 uT"
- **Note:** 20 uT from 16 kW would be 0.158 uT per root watt: a lower bound for their coil in their test load, which is not described.

### `peak_field_typical_15` Peak field on the conductor, 1.5 T whole-body magnets

- **Value:** {"typical_above_T": 3, "short_magnet_T": 4.5} T
- **Source:** [Conductors for commercial MRI magnets beyond NbTi: requirements and challenges (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5472374/), magnet design section
- **Seen:** full text ✓
- **Quote:** "the peak magnetic field on conductor in a 1.5T magnet is above 3 tesla, both parallel and perpendicular to the main magnet axis. In shorter magnets, the peak field may increase to 4.5 tesla or even higher."
- **Note:** Their own electromagnetic analysis of typical designs, not a measurement.

### `ic_fraction_typical` Share of critical current an MRI magnet can use

- **Value:** {"n30_pct": 65, "n15_pct": 40} % of Ic
- **Source:** [Conductors for commercial MRI magnets beyond NbTi: requirements and challenges (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5472374/), Figure 6 text
- **Seen:** full text ✓
- **Quote:** "If the N -value is 30, this magnet can operate at 65% of I c . If the N -value is 15, the magnet must operate at no more than 40% of the critical current"
- **Note:** One example magnet in the paper; the limit is field decay, not quench.

### `tcs_mri_example` Temperature margin of an MRI winding, worked example

- **Value:** {"Top_K": 4.2, "Tcs_K": 7.5, "margin_K": 3.3} K
- **Source:** [Cable stability (CERN Accelerator School lecture, 2014)](https://arxiv.org/abs/1412.5373), section 6.1.1
- **Seen:** full text ✓
- **Quote:** "Assuming an operating temperature of 4.2 K, and a current sharing temperature of 7.5 K (consistent with the operating current and field range given above), the 3.3 K temperature margin"
- **Note:** A textbook example for a 1 to 2 T bore, not one named magnet. No peak field is given.

### `gnl_adc_15T` Gradient nonlinearity of two 1.5 T whole-body scanners, as peak error of the diffusion coefficient

- **Value:** {"DSV_cm": 48, "bore60_peak_pct": {"brain": 14, "spine": 58, "torso": 54}, "bore55_peak_pct": {"brain": 29, "spine": 83, "torso": 90}} % of ADC, before correction
- **Source:** [Effects of gradient nonlinearity, its correction methods and distortion on diffusion weighted imaging (ISMRM 2012, 0258)](https://cds.ismrm.org/protected/12MProceedings/PDFfiles/0258.pdf), Table 1
- **Seen:** full text ✓
- **Quote:** "Spine 58% ... 83% ... Torso 54% ... 90%"
- **Note:** Computed by the maker from actual field maps of the two systems. The diffusion coefficient goes as gradient squared. The size of the torso ellipsoid is not given.

### `gnl_order_3T` Residual distortion over a 50 cm sphere after correction, 3 T wide bore

- **Value:** {"rmse_vendor_mm": 1.8, "rmse_9th_mm": 0.77, "max_5th_mm": 10.96, "max_9th_mm": 2.21} mm
- **Source:** [Image-based gradient non-linearity characterization to determine higher-order spherical harmonic coefficients for improved spatial position accuracy in magnetic resonance imaging](https://pmc.ncbi.nlm.nih.gov/articles/PMC5360473/), abstract and results
- **Seen:** full text ✓
- **Quote:** "A decrease in the root-mean-square error (RMSE) over a 50 cm diameter spherical volume from 1.80 mm to 0.77 mm"
- **Note:** Measured with a fiducial phantom, after correction; 5th order fitted and vendor coefficients are different cases.

### `sar_per_b1_15T` SAR per unit B1 with a 1.5 T body coil in a human model

- **Value:** {"whole_body_W_kg": 0.055, "head_W_kg": 0.1741, "B1rms_uT": 1.0} W/kg at 1 uT B1+rms
- **Source:** [Evaluation of a compact 3T MRI scanner for patients with implanted devices (Magn. Reson. Imaging)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10528046/), Table 2
- **Seen:** full text ✓
- **Quote:** "1.5T Body Coil 0.1741 0.0550"
- **Note:** Simulated in the Duke body model. The study is about brain scans, so the head is probably at the centre; the table does not say.

### `sar_clinical_15T` Whole-body SAR reported by 1.5 T scanners in routine cardiac exams

- **Value:** {"median": 1.7, "IQR": [0.5, 3.2]} W/kg
- **Source:** [What is the SAR for Routine Clinical MRI Exams at 1.5T? (ISMRM 2015, 0302)](https://cds.ismrm.org/protected/15MProceedings/PDFfiles/0302.pdf), results
- **Seen:** full text ✓
- **Quote:** "The median whole body SAR for entire cardiac exams was 1.7 W/kg (IQR 0.5-3.2)"
- **Note:** 123 cardiovascular exams, scanner log files.

## 7. Looked for and NOT found

Do not fill these from memory and present them as published; label them assumed.

- A MEASURED whole-body 1.5 T magnet with a full coil table. The measured benchmark with a full table is the 7 T animal magnet (`mag_a7_*`); the whole-body tables (`mag_osu*`) are designs.
- A measured air-core solenoid with turns, current and geometry all given; the TEAM benchmark problems were not obtained.
- Absolute measured B1 per root watt for a 64 MHz birdcage of known geometry (`b1_measured` is at 45.7 and 120.6 MHz).
- Data sheets for Siemens Aera and Avanto, GE 450w and any Philips 1.5 T; ppm or 5 G lines for Sola and Altea.
- Ic of MRI wire-in-channel grades above 4 T, and their bare size and insulation thickness.
- 4-300 K conductivity integral of carbon-fibre epoxy; 4 K yield of 6061-T6; tabulated cryogenic yield of 304L.
- RDK-408D2 capacity and compressor input power.
- Measured hot-spot temperature, internal voltage or litres of helium lost in a quench of a 1.5 T NbTi MRI magnet.
- Before/after shimming figures for a 1.5 T whole-body magnet.
- Susceptibility of bone, fat and air from an opened source.
- Factory durations for winding, impregnation, cure, cooldown and ramp of a production magnet.
- The text of IEC 60601-2-33 and the BrainWeb tissue table. (BrainWeb's site was read later: it names no licence, see `THIRD-PARTY.md`.)
