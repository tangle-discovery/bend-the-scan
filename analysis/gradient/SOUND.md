# The sound of the scanner
`sound.py` writes `sound.json` in two to four minutes; `--quick` skips the four other material cases. `--waveforms` reuses the stored transfer functions when only the page's sequence has changed. The browser plays the gradient waveforms through a bank of resonators fitted to our vibration model.
**The scanner has not been built, and the model has not been checked against a recording.**

## Chain
Gradient waveform -> winding currents -> J x B on all six windings (**computed**) -> motion of the epoxy tube (finite elements) -> pressure in an open duct whose wall moves with the tube -> pressure at the patient's ear (`ear_m`, metres from the magnet centre: right, front, towards the head).
The ear is off centre on purpose. By symmetry a Z gradient makes no sound at z = 0, and a Y gradient none on the left-right axis.

## Recurrence (one step per audio sample, rate fs)
Each row of `axes.X.resonators` is `[f, zeta, amp, phase]`.
```
lam = 2*pi*f*(-zeta + i*sqrt(1 - zeta^2))
E = exp(lam/fs);  D = (E - 1)/lam          # set once
u = (G(t+1/fs) - G(t)) * fs / 1000         # mT/m -> T/m/s
z = E*z + D*u                              # complex, starts at 0
p = sum of amp * Re(exp(i*phase) * z)      # Pa at t+1/fs, over all rows and axes
```
It is exact for a constant slew within each sample. There are 20 resonators an axis; many are fitting terms, not physical tube modes.

## Waveforms
`sequences.*.gx, gy, gz` are breakpoints `[ms, mT/m]` that start at zero, end at zero and repeat every `period_ms`. Interpolate linearly.
- `spin_echo_sagittal` and `spin_echo_axial` are the page's own scan in its two views, at its default gradient. `page_waveforms.mjs` runs `page/src/seq.js` itself, so they follow the page. `gy_loop` is 1: the phase axis (`phase_axis`) already carries the rms step, `phase_rms_over_peak` (0.58) of the largest. To play line l of `phase_lines`, multiply that axis by `((N/2 - l)/(N/2)) / phase_rms_over_peak`.
- `spin_echo_interleaved`, `epi` and `fast_gradient_echo` were written for the sound. No picture is computed from them.
- `nerve.fraction_of_limit` compares dB/dt with 80 % of the published limit (`refs/published.json`, safety_dbdt), counting each unbroken run of ramps as one long ramp, with the largest phase step. `fraction_effective_ramp_time` is a looser reading: field change over the run divided by the peak rate, point by point (the definition is from memory). EPI and the fast gradient echo are slowed until they are at 0.95 or less.

## Levels
`level.LAeq_dBA` is the A-weighted average over one loop. `band.two_sigma_dB` is its uncertainty: the spread of four other material choices, plus an **assumed** 6 dB for the wall coupling. `LAeq_other_materials_dBA` lists those four.
**Do not play true levels.** Scale to a comfortable volume and print the computed level beside it. Relative loudness between sequences is meaningful only if one scale is used for all.

## Check
`check.p_Pa[k]` is `p[16*(k+1)]` for `epi` at fs = 8000, from rest, `gy` factor 1.
`axes.*.fit` gives the error of the bank against the full model, 100 to 4000 Hz. `level.waveform_error_pct` gives it for each sequence.

## Assumed
Tube stiffness 20 GPa in the windings and 10 GPa in the epoxy, density 3500 and 1900 kg/m3, loss factor 0.05, 4 % loss in air. The bore wall moves exactly as the tube does. No patient, no ear protection, no pump or cold head. A tap test and one microphone recording would settle most of it.
