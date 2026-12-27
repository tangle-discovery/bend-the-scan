# The picture, computed in the browser

Teaching design, not a medical device. Files: `page_phantom.json` (spins, tissues, gradient fields), `page_sequence.json` (waveforms), `../magnet/perturb_page.json` (main field error), `page_ref.json` (answer to test against). Python twin: `page_kspace()` in `page_export.py`.

**Axes.** x left-right, y up (anterior), z along the bore (towards the head). Isocentre is the origin. Metres, tesla, seconds. gamma = 42.577478518e6 Hz/T.

**1. Spins.** Decode `maps["128"].axial` (run lengths; row 0 is the bottom). Cell (row,col) is one spin at `u=(col-n/2)*d, v=(row-n/2)*d`, with n and d_m beside the map. `planes` says which of x,y,z are u, v and the constant w. Skip spins with PD 0. The 256 map gives a smoother picture when it is bent; use it if speed allows.

**2. Fields at each spin** (once per coil move). All fields are sums of solid harmonics `sum c_k H_k(x/r0,y/r0,z/r0)`, r0 = `r0_m` in the file (0.225 m here; half the imaging sphere), k in the order A0_0, A1_0, A1_1, B1_1, A2_0, A2_1, B2_1, ... (A is cos, B is sin, index n_m):

    pm=1; cr=1; ci=0; r2=X*X+Y*Y+Z*Z                 // X=x/r0 ...
    for m=0..nmax:
      if m>0: (cr,ci) = (cr*X-ci*Y, cr*Y+ci*X);  if m>1: pm *= sqrt((2m-1)/(2m))
      a=0; b=pm
      for n=m..nmax:
        H[A n_m] = b*cr;  if m>0: H[B n_m] = b*ci
        (a,b) = (b, ((2n+1)*Z*b - sqrt(n*n-m*m)*r2*a)/sqrt((n+1)^2-m*m))

- `gx(r), gy(r), gz(r)`: use `gradient_fields.x/.y/.z`. Result is in METRES: where the coil says the spin is. A perfect coil gives x, y, z.
- `dB0(r)` in tesla = 1e-6 * B0_T * (states.nominal or .asbuilt or .shimmed, ppm) + 1e-6 * B0_T * sum over coils (millimetres moved * basis[coil].dz, .dx ...).
- **Lock the scanner first**: zero the k=0 coefficient (centre frequency), and, for "after linear shim", k=1,2,3 too. Without the lock a 1 mm move throws the picture out of the field of view (true, but a blank screen).
- Fat (tissue `fat:1`): add `fat_shift_T` (-5.17e-6 at 1.5 T; it grows with B0).

**3. Brightness of each spin** at the echo, spin echo, ideal 90/180:

    m = PD * (1 - 2*exp(-(TR-TE/2)/T1) + exp(-TR/T1)) * exp(-TE/T2)

Gradient echo, flip a: `m = PD*sin(a)*(1-E1)/(1-cos(a)*E1)*exp(-TE/T2star)`, E1=exp(-TR/T1), and add the phase in section 4.

**4. k-space.** Nx=Ny=N samples, fov 0.256 m. Readout along u, phase encode along v. Line l=0..N-1, sample i=0..N-1:

    kx = (i-N/2)/fov      ky = (l-N/2)/fov      t = (i-N/2)*dwell      // t=0 at the echo
    U = gu(r) + dB0(r)/Gr                    // Gr readout gradient, T/m (3.0583e-3 in the page sequence)
    V = gv(r)
    S[l][i] = sum over spins  m * exp(-t/T2) * exp(-2*pi*1j*(kx*U + ky*V))

`gu` is gx for axial and grid, gy for sagittal; `gv` is gy, and gz for sagittal. This is exact free precession for the constant readout gradient, because gamma*Gr*t = kx: field error acts exactly like a shift dB0/Gr along the readout. That is the whole secret of the bent picture. Gradient echo only: multiply each m by exp(-2*pi*1j*gamma*dB0*TE).

Speed: for each line and spin make one start phasor and one step phasor exp(-2*pi*1j*U/fov)*exp(-dwell/T2) and multiply along i; that is N*spins complex multiplications per line (about 1 million), so one line per frame is easy.

**5. Picture.** `I[row][col] = |sum_l sum_i S[l][i] exp(+2*pi*1j*((i-N/2)*(col-N/2)+(l-N/2)*(row-N/2))/N)| / N^2`. Row 0 is the bottom. Show it after any number of lines, the missing ones zero, and the picture arrives as it does on a scanner.

**6. Straightening it.** The value belonging at true place (u,v) is found at picture position (U,V); interpolate I there and multiply by the Jacobian dU/du*dV/dv - dU/dv*dV/du.

**7. The slice bends too.** The pulse excites the spins whose frequency matches, wherever they are:

    height(u,v) = w0 + dw,   dw = -dB0(u, v, w0+dw) / Gs        // dB0 in T after the same lock/shim as the picture, Gs slice gradient in T/m, dw in m

Start from dw = 0 and repeat the line 8 times (stable while the error's own slope along w is below Gs, which holds in every case here). Draw the sheet at (u, v, w0+dw). One step alone, `-dB0(u,v,w0)/Gs`, is right to 0.5 mm once the linear shim is on, but up to 1.4 mm off for a raw 1 mm coil move on the axial slice. Checked against the Bloch-computed height of the excited spins in `slice_check.json`: with 9.395 mT/m and M3 moved 1 mm, side view, the slice moves up to 29.5 mm at |u|,|v| <= 90 mm (3.2 mm after linear shim) and the formula is within 0.3 mm. The rest is the curved gradient; add `-(gw(r)-w)` inside the loop to get within 0.01 mm. Seen from the side it is the same law as the picture shift, with Gs in place of Gr. A picture that keeps the flat plane's anatomy while the sheet bends must say so; `simulate.py` picks the spins from the bent sheet.

**8. Left out here, kept in `simulate.py`.** Anatomy from the bent slice, slice profile, B1, susceptibility, noise, and magnetisation stored from one repetition to the next.

**Noise**, if wanted: independent Gaussian on re and im of each sample, `noise.sigma_k` at the top of `page_phantom.json`.

**Visitor's own object.** Tissue 13, doped water: PD = brightness 0 to 1, T1 300 ms, T2 100 ms, no fat shift.

**Another magnet.** `B0_T`, tissue times, fat shift, noise, `r0_m`, `Gr_T_m` and `Gs_T_m` all come from `page_phantom.json`, which `page_export.py` rewrites from `design.json`. Read them; hard-code none.

**Test.** `page_ref.json`: k-space for `axial` and `grid`, n=128, N=128, fat shift on, main field `B0_coef_T` (tesla, locked and linearly shimmed as built), page sequence. Relative rms difference must be under 1e-3; `image_abs_spot` lists [row, col, |I|].
