# Model — Interferometer Lab

One zero-crate Rust core (`src/lib.rs` radio, `src/ligo.rs` laser, `src/binary.rs` its signals) powers the
CLI (`interf`), the Windows GUI (`interf-gui`, embedded UI served on
127.0.0.1) and the browser build (same core compiled to WASM, hand-written
`extern "C"` exports, no wasm-bindgen). Desktop and browser therefore run
identical physics; the flat f64 layout is shared (`flatten_radio` /
`flatten_ligo`).

## Radio aperture synthesis

Chain: sky → visibilities → gridding + inverse FFT → dirty image/beam →
Högbom CLEAN → restored image + residual.

- **Sky**: point / Gaussian components, positions in synthesized beams
  θ = λ/Bmax so arrays compare directly; physical θ is reported
  (VLA 36 km @ 1.4 GHz → 1.23″; EHT 10 000 km @ 230 GHz → 26.9 µas).
  Primary-beam attenuation exp(−4 ln2 r²/θ_PB²), θ_PB = λ/D_dish.
- **Visibilities** (van Cittert–Zernike): V(u,v) = Σ F_k
  exp(−2πi(u l_k + v m_k)) exp(−2π²σ_k²(u²+v²)). Baseline (east, north) →
  (u, v, w) by the standard equatorial rotation with hour angle, declination
  and array latitude; Earth rotation sweeps each baseline along an elliptical
  uv track. The w-term is always in the visibilities; correcting for it is optional
  (see Wide field below).
- **Arrays**: 2-antenna, triangle, VLA-like Y (27), ALMA-like spiral (36),
  EHT-like sparse (8), MeerKAT-like core+outriggers (40), SKA-like random
  (48), filled hex aperture. Layouts are schematic, normalized to Bmax.
- **Imaging**: nearest-neighbour gridding on a zero-padded 256² grid
  (displayed centre 128²), natural/uniform/robust weighting via uv-cell
  density, optional Gaussian uv taper, radix-2 FFT written in-core.
- **CLEAN**: Högbom, gain and iteration count exposed, threshold
  max(3σ_img, 1% of dirty peak); components restored with an elliptical
  Gaussian fitted to the dirty-beam FWHM, plus residual.
- **Multi-scale CLEAN** (optional): Gaussian components at scales
  0 / 0.35 / 0.7 / 1.4 / 2.8 × beam FWHM; per iteration the scale
  explaining the most residual energy at the peak wins (mild Cornwell
  scale bias), amplitude by least squares against the scale-convolved
  beam template (FFT convolution). Halo sky: recovered 2.01 Jy vs
  Högbom 1.65 (true 1.90); lobes 2.72 vs 2.62 (true 2.75). Residual rms
  is slightly worse than Högbom at equal iterations — flux accuracy on
  extended structure is what it buys.
- **Spectral index / MFS**: 1–8 channels over Δν/ν up to 120%; uv scales
  with frequency (bandwidth synthesis: VLA snapshot sidelobe 18% → 5.8%
  with 8 channels), component fluxes S0(ν/f0)^α with per-component α
  (flat cores, steep lobes/halo), primary beam narrows with ν. Imaging
  is two-term Taylor MT-MFS: dirty D0/D1 and PSFs PSF_m = FT{x^m·sampling}.
  Each minor-cycle step solves the 2×2 system for (I0, I1) at the peak,
  including the PSF1 cross term, and subtracts both from both residuals;
  the α map is restored I1/I0, masked at 8% of peak. Double source
  (α = 0 / −1, 4 channels ±40%): measured −0.01 / −1.02. Up to v0.25 the
  cross term was dropped, which gave −0.20 / −1.18.
- **Errors/noise**: per-antenna Gaussian phase/amplitude errors (seeded,
  reproducible), thermal noise from the radiometer equation
  σ_vis = SEFD/√(2·BW·t). σ_img propagates the actual imaging weights,
  σ_vis √Σw² / Σw, and matches the measured rms within 5%.
- **Wide field / w-term**: visibility phase is exact,
  -2π[ul + vm + w(√(1-l²-m²)-1)]. The field-of-view slider sets the
  synthesized beam in radians (a low-frequency-array scenario: 60° field
  = 141 arcmin beam); at 0 the physical θ=λ/B makes the w-term negligible.
  Ignoring w in the 2-D FFT defocuses off-axis sources (60° field, double
  at ±5 beams: dirty peak 0.84 vs 0.98 small-field, max w phase 0.34
  cycles). Correction: CLEAN subtracts the exact position-dependent PSF,
  cached in radial bins of q(r)=(√(1-(θr)²)-1)/θ — residual rms
  0.0048 → 0.0023, dynamic range 176 → 409. Real imagers apply the same
  physics in gridding (w-projection) or faceting; minor-cycle PSF-variant
  subtraction is equivalent for component removal. Composes with
  multi-scale, MT-MFS and self-calibration (model visibilities carry the
  w phase too).
- **Polarization (Stokes Q/U/V)**: per-component polarization fraction,
  intrinsic EVPA, component RM and circular fraction (flat cores ~2%,
  jet knots 25-35%, lobes 40% with RM +50/-30, halo 10% RM 80).
  EVPA rotates as chi0 + (RM_comp + RM_global) lambda^2 per channel;
  Q/U/V visibilities imaged with the same minor cycle (iterations capped
  at 250, components of either sign); gains solved on I are applied to
  Q/U/V too.
  P = sqrt(Q^2+U^2) debiased, EVPA masked at 3 sigma_P. Instrumental
  leakage slider adds a D-term (I -> Q/U at fixed 40 deg phase):
  5% leakage on an unpolarized sky fakes exactly 5.0% polarization.
  Faraday RM synthesis from per-channel Q/U at the I peak:
  F(phi) = sum P_k exp(-2i phi (lambda_k^2 - lambda0^2)); RM=100,
  8 channels over +-50% bandwidth recovers phi=100 rad/m2 while the
  channel-averaged pol fraction depolarizes by factor 0.28. At RM=300
  the Faraday peak aliases to -134 — lambda^2 Nyquist, as in real life.
- **Primary beam / A-projection**: PB FWHM slider in synthesized beams
  (0 = physical Bmax/dish). Per-antenna Gaussian voltage patterns with
  pointing offsets (rms % of PB, seeded) rotating by parallactic angle;
  baseline response A_i A_j per component/channel (PB narrows with nu).
  Apparent flux: PB 12 beams, sources at +-5 beams -> 1.21 Jy recovered
  of 1.24 apparent (2 true); PB-corrected (flat-sky divide, cutoff 0.15)
  1.95 Jy. Pointing 10% PB: residual rms 0.0008 -> 0.0019, dynamic
  range 591 -> 311; A-projection (CLEAN templates per 2-D position bin
  carrying A_i A_j / mean-PB, composing with w-term q) recovers
  residual 0.0010, dynamic range 613. Self-cal model carries the A
  factor; direction-dependent gains are not self-calibratable in
  general, which is the point.
- **Mosaicking**: pointings-per-side (1-3 in UI, core to 5x5) and
  spacing in PB FWHM. Each pointing is a full visibility set with beam
  centres offset; total time split (per-vis noise x sqrt(npt)). Joint
  deconvolution: templates carry A_i A_j / S(r) with mosaic sensitivity
  S(r)=sqrt(sum_p PB_p(r)^2) (linear-mosaic normalisation; single
  pointing reduces to mean PB). PB12, sources at +-8 beams: single
  sensitivity 0.29, apparent 0.56/0.58 Jy; 3x3 at half-PB spacing
  sensitivity 1.19, apparent 2.44/2.38, PB-corrected 2.05/2.00 Jy,
  dynamic range 378 -> 1743. S>1 is overlap gain in apparent units;
  corrected flux is physical. Self-cal gains
  are solved per pointing.
- **Ionospheric phase screen**: Kolmogorov Fourier modes (28 modes,
  amplitude k^-11/6, unit variance), pierce point = antenna position
  + 0.06 x direction(beams) + frozen-flow drift per step; phase rms
  slider at f0, dispersive 1/nu per channel. Double sep10, 60 deg:
  dirty peak 0.98 -> 0.68, residual rms 0.0017 -> 0.0086, dynamic
  range 591 -> 80; 120 deg peak 0.27, dyn 24. DI self-cal (3 rounds)
  partially helps (peak 0.93, dyn 150) but cannot fit direction
  dependence. DD correction with the exact screen recovers
  flux 1.94 and dyn 616, matching the screen-free 591. At 120 deg even
  the exact screen fails (flux 1.07, dyn 50): the dirty image is too
  smeared for its peak to mark a source. A-projection never uses the
  screen; before v0.26 it did, which hid the ionosphere for free.
- **Detector network + localization** (LIGO tab): H/L/V/K/I sites,
  approximate published arm azimuths, exact antenna-pattern tensor
  F+/Fx with polarization psi and inclination iota; per-detector SNR
  = optimal SNR in that detector's own noise x pattern factor. Hanford,
  Livingston and LIGO-India share the noise budget and its sliders;
  Virgo and KAGRA use the published curves of LIGO-T1800545, sampled at
  41 points from 10 Hz to 5 kHz (narrow lines dropped, BNS SNR within
  1%). Design: BNS range 128 and 134 Mpc. Early runs: 63 and 25 Mpc, as
  planned in 2018; in O4 Virgo reached a median of 53 Mpc and KAGRA
  stayed below 10. Fisher errors and the stochastic search use the same
  per-detector noise. Arrival delays vs
  geocentre; timing Fisher matrix sigma_t=1/(2 pi rho sigma_f),
  sigma_f = effective bandwidth of the signal in this noise, arrival time marginalised. GW170817-like at design:
  network SNR 96, HLV area 0.9 deg2 (4.0 with the early Virgo curve); HL alone = ring (timing only;
  amplitude ratios ignored). Sky map = network SNR grid 72x36.
- **Facet calibration** (iono correction mode 2): screen estimated
  from data — uncorrected first-pass CLEAN model, per-facet peeling
  of other facets, per-antenna phase solve per facet (5x5, 5-beam)
  and time block (6) by iterative weighted phasor averaging with
  dispersive scaling, two model/gain rounds, then DD template
  imaging with estimated phases. 60 deg screen, 4 channels:
  uncorrected dyn 80 (1 channel); facet flux 2.14 (true 2), dyn 157. Estimated phases are effective phases
  fitting the smeared model, not the true screen (baseline phase
  error vs truth ~66 deg) — flux recovery is the honest metric.
- **FRB**: nu^-2 sweep (630 ms at DM 500, 1.2-1.6 GHz), intra-channel
  smearing, nu^-4 scattering as a one-sided exponential convolution
  (fluence conserved, peak delayed), incoherent dedispersion, Macquart z.
- **CMB / SZ**: thermal SZ with the Itoh relativistic expansion to
  second order in theta_e: null 217.5 GHz for cold gas, x1.022 at
  10 keV. The power spectrum is a smooth curve through the Planck
  peaks with a baryon-dependent odd/even ratio, not a Boltzmann code.
- **PTA**: exact Hellings-Downs curve, HD(0)=0.5, HD(180)=0.25;
  residual rms from h_c = A (f/yr^-1)^-2/3 integrated above 1/T
  (285 ns for A=2.4e-15 over 15 yr). The SNR is a scaling law.
- **OH masers**: four 18 cm lines with opacities 1:5:9:1 and gain
  e^tau; sigma-pair splittings 0.59 (1665) and 0.354 (1667) km/s per mG;
  saturation ignored, so lines narrow as sqrt(tau).
- **Air shower**: isothermal atmosphere, Cherenkov angle from the
  refractive index at X_max, ring at tan(theta_c) x distance;
  geomagnetic and Askaryan fields add as vectors. Profile illustrative.
- **LISA**: Robson+2019 instrument noise and galactic confusion (band
  ends at 1 Hz), the same PhenomD amplitude as LIGO, sky-averaged
  SNR^2 = 16/5 int |h|^2/S_n df, from the frequency at mission start.
  1e5+1e5 Msun at z=3: SNR 653, 513 from the inspiral alone.
- **Burst/glitch**: sine-Gaussian excess power vs chirp MF + chi2
  veto. **HI line cube**: rotating disk, moment maps, W50=348 vs
  346 km/s expected, horn/dip 2.2. **Solar Type II**: plasma drift
  -9.7 MHz/min at 1000 km/s from 51 MHz.
- **Template bank**: Mc ratio 0.95-1.05 log-spaced; 50 templates
  recover 87% BNS SNR (0.2% spacing still loses 13% - why real
  banks are huge), best ratio locates Mc; trials noise max grows
  sqrt(2 ln(81N)).
- **Fisher PE**: 5-param (lnMc, eta, lnD, tc, phic) Fisher matrix from
  1PN inspiral phase (chirp mass and eta) and amplitude derivatives, scaled to network SNR.
  BNS 100 Mpc HLV design: sigma Mc 0.0025%, sigma D 2.5% (lower
  bound, no inclination degeneracy).
- **Bandpass+delay calibration**: per-antenna ripple + delay phase
  slope; per-channel gain solve vs true model (idealized calibrator
  scan). 20% ripple + 0.5 ns, 8 ch: dyn 9 -> 1607 calibrated.
- **Matched-filter game**: chirp injected into coloured noise
  (freq domain), template Mc ratio slider, arrival-time search;
  BNS exact template recovers SNR 37.2 of 34.9 (the noise adds +-1 and
  the time search picks the maximum), 10% mismatch 11%,
  noise-only max 3.0 sigma.
- **Stochastic background**: cross-correlation SNR integral with
  exact Allen-Romano overlap reduction gamma(f) per pair (HL
  gamma0=-0.891, first zero 64.5 Hz); SNR ~ sqrt(T), Omega sensitivity reported.
- **Feathering**: TP image (truth blurred by single-dish beam)
  Fourier-combined with CLEAN image, F = FT[TP] + (1-W) FT[clean],
  W=exp(-2pi^2 sigma_tp^2 k^2) (already contained in TP);
  halo flux 1.899/1.900 Jy feathered.
- **VLBI tab**: delay-rate fringe search (64x64 DFT plane),
  peak SNR ~ snr_vis sqrt(N), coherence sinc losses, phase
  referencing transfer sigma_phi ~ (cycle/coh)^(5/6), target SNR over
  a 4 h track.
- **21 cm EoR tab**: 2-D power spectrum, horizon wedge slope
  D_M H(z)/(c(1+z)) (3.4 at z=8), foreground leakage exp decay
  above horizon, EoR window + buffer, thermal noise ~1/t,
  optional subtraction residual 1e-4.
- **Pulsar tab**: thin-screen scintillation dynamic spectrum
  (96x64), dnu_d = 8 MHz (nu/1.4)^4.4 (30/DM)^2, tau_d = 30 min
  (nu/1.4)^1.2 (30/DM); Gaussian field, exponential correlation,
  exp intensity. DM sweep 4.15 ms DM (nu_lo^-2-nu_hi^-2); folding
  smear unless dedispersed; gating gain 1/sqrt(2 duty).
- **RFI + flagging game**: narrowband transmitter in one channel
  (terrestrial fringe phase) + broadband impulsive bursts every 7th
  step, amplitude slider. Flagger: whole-channel median outlier,
  whole-step median outlier, per-channel MAD sigma clip (2 passes);
  flagged vis excluded from imaging/self-cal/facet. 20 Jy, 8 chan:
  unflagged dyn 1607 -> 89; flagged (5 sigma) dyn 1596, flagged
  25.3%. At 3 Jy the threshold matters: 3 sigma dyn 1332 vs 5 sigma
  dyn 461. UI score = 300 log10(dyn)
  - 500 flagged_frac - flux-error penalty. Stokes I only.
- **Closure quantities**: closure phase arg(V_ij V_jk conj(V_ik)) over
  sampled triangles and closure amplitude |V_ij||V_kl|/(|V_ik||V_jl|) over
  sampled quadruples, residualled against the true sky. Antenna gains
  cancel exactly, so residuals sit at the thermal level (0.3° / 0.5% at
  40° phase errors) while the image decorrelates — the reason VLBI fits
  closure quantities.
- **Self-calibration**: rounds of image → CLEAN-component model
  visibilities → Stefcal alternating least squares for antenna gains
  V_obs = g_i conj(g_j) V_model per solution interval (phase-only or
  amplitude+phase; reference phase and overall amplitude scale fixed,
  the two degeneracies) → divide gains out → re-image. At 35° phase rms
  the dirty peak recovers 0.70 → 1.00 Jy/beam in 3 rounds; closure
  phases are unchanged to <0.01°, as they must be.

### Known limitations (deliberate)
- No bandwidth/time smearing. Polarization leakage is a single
  effective D-term, not per-antenna Jones matrices; no beam squint.
  PB is a Gaussian main lobe only — no sidelobes/nulls, no holography. w-correction is
  minor-cycle PSF-variant, not w-projection gridding.
  Self-calibration assumes the CLEAN model is adequate; with a very
  sparse array or a bad first model it can converge to a wrong sky
  (try EHT + 60° errors) — closure quantities remain honest regardless.
- Nearest-neighbour gridding leaves small phase errors for far off-axis
  sources; zero-padding keeps them ≪ 0.1 rad inside the displayed field.
- Multi-scale scale selection happens at the residual peak (no full
  matched-filter search over all scales/positions), and spectral imaging
  is two Taylor terms only.

## LIGO noise budget

Analytic ASD components, summed in quadrature, calibrated to aLIGO design
(min ≈ 2.8e-24 /√Hz near 146 Hz, BNS range ≈ 193 Mpc):

| component | scaling |
|---|---|
| seismic | 4e-23 (15/f)^3.5 / isolation |
| suspension thermal | 5e-24 (50/f)^1.5 √(T/293) |
| coating thermal | 2e-24 √(100/f) √(T/293) √(loss) |
| radiation pressure | 2e-24 (50/f)² √(P/125 W) (40 kg/m) |
| shot noise | 1e-24 √(1+(f/f_pole)²) / √(P/125 W), f_pole = 85 Hz·(4 km/L) |

All displacement noises scale as 4 km/L in strain. SNR: |h̃(f)|
integrated from 10 Hz to the end of the signal (at most 2 kHz) against the
PSD, single detector, optimal orientation. Horizon = distance at SNR 8;
range = horizon/2.26 (sky/orientation average).

**Signal** (`src/binary.rs`):

- *Two neutron stars* (both below 3 M☉): Newtonian inspiral
  |h̃(f)| = √(5/24) π^(−2/3) (Gℳ/c³)^(5/6) (c/D) f^(−7/6) up to f_ISCO.
- *Black holes*: PhenomD inspiral-merger-ringdown amplitude (Khan et al.
  2016), with spins along the orbital axis. GW150914-like at design: SNR 97, of which 56 from
  the inspiral up to f_ISCO. Checked against LALSuite's IMRPhenomD:
  amplitude within 0.5% at 112 points up to 100:1 and spins up to 0.99, SNR
  within 1% for LIGO, Virgo, KAGRA (the last two without spin) and LISA. This confirms the implementation, not the model.
- *Waveform plot*: Newtonian chirp that bends over to the peak frequency
  and strain of numerical relativity at t = 0, then the l = m = 2 mode of
  the remnant (spin and mass from Khan et al. 2016,
  frequency and decay time fitted to tabulated Kerr modes).
  GW150914-like: peak 1.85e-21, 273 Hz, 3.7 ms; SEOBNRv4
  gives 1.86e-21, 273 Hz, 3.8 ms. The peak's strain and frequency are fits
  to SEOBNRv4 (2% and 5%, spins to 0.95, up to 18:1); the envelope around
  it is good to about 15% of the peak, 23% at 10:1.
  Decay times are within 3% of SEOBNRv4 up to 5:1 and spin 0.8, but at
  spin 0.95 shorter by 4% for equal masses, 17% at 5:1 and 31% at 18:1:
  the models' final spins differ slightly, which matters near the maximum.
- *Spin* (±0.95 on the sliders): GW150914-like SNR at design is 80 with both
  spins at -0.9, 97 without, 122 at +0.9. The last stable orbit is that of
  a Kerr hole with the mass-weighted spin, never past the merger's peak;
  it only divides the SNR into inspiral and the rest.

### Known limitations
- Component shapes are power-law caricatures, not the full aLIGO noise model
  (no violin modes, no Newtonian/gravity-gradient noise).
- Spins point along the orbital axis: no precession. PhenomD was fitted to
  numerical relativity up to 18:1 and spins of 0.85 (0.98 for equal
  masses); beyond that it is extrapolated, in LISA up to 10^4:1, and the
  page says so.
- Spin changes the merger and ringdown of the plotted waveform, not the
  pace of its Newtonian inspiral, nor the time from 20 Hz or LISA's
  starting frequency. The matched filter and the Fisher matrix have no
  spin in their phase, so real mass errors are larger when spin is unknown.
- Two neutron stars ignore the spins.
  A neutron star falling into a black hole is treated as a black hole: no
  tides, no disruption.
- Masses are used as detector-frame masses at every distance: multiply by
  1+z yourself for distant sources.
- The matched filter gives signal and template the same Newtonian phase at
  all frequencies. The Fisher matrix takes phase information only below
  f_ISCO, so mass errors of heavy binaries are upper estimates.
- GW150914 anchor is *optimal orientation at design sensitivity* (SNR ≈ 97);
  the real detectors at O1 sensitivity with antenna-pattern factors ~0.4–0.6
  recorded ≈ 19 (H1) / 13 (L1), network 24.

- **Squeezed light**: injected dB + type + optical loss. Phase
  quadrature: shot PSD x[(1-eta)e^-2r+eta], radiation pressure
  anti-squeezed x[(1-eta)e^+2r+eta]. Frequency-dependent (filter
  cavity): both get the squeezed factor. At design, 10 dB / 10% loss:
  FD BNS range 193 -> 240 Mpc (+24%), GW150914-like SNR 97 -> 121;
  phase-only range 210 Mpc, GW150914-like SNR 97 -> 106, but its
  inspiral part 56 -> 40, and 100+100 Msun 215 -> 176 (heavy
  binaries live at low f where anti-squeezing hurts) — the O3->O4
  lesson. Loss caps it: 15 dB injected at 10% loss = 8.9 dB effective,
  range 249 Mpc, barely past 10 dB injected. Era presets carry
  squeezing: O3 3 dB phase, A+/Voyager/CE 10 dB FD.

## Validation anchors (`interf validate`, 136/136)

Point-source dirty peak = flux; 2-antenna fringe sidelobe = 100%; VLA-Y
sidelobe snapshot 18% → 8 h 5.5%; CLEAN recovers double-source flux
1.97/2.00 Jy; θ anchors above; radiometer BW×4 → σ/2; 30° phase rms →
coherence exp(−σ_φ²) = 0.76; filled aperture beats EHT sidelobes;
pol fraction/EVPA recovery, Faraday RM peak + depol factor,
leakage false polarization, PB apparent/corrected flux,
pointing degradation + A-projection recovery, squeeze ratios
(FD both quadratures, phase anti-squeeze penalty, loss cap, range gain), wide-field defocus + w-corrected residual, MS-CLEAN halo flux vs Högbom, α recovery 0/−1 double source,
bandwidth-synthesis snapshot sidelobe, closure-phase immunity at 40° errors, self-cal peak recovery
0.70→1.00, residual gain rms, closure invariance under self-cal,
amp+phase self-cal flux; aLIGO min ASD, BNS range, GW150914-like
optimal SNR, shot ∝ 1/√P,
radiation pressure ∝ √P, seismic wall, chirp mass, f_ISCO, horizon/range,
arm-length scaling.

## Regression tests (`tests/regressions.rs`)

Each test pins an error that v0.25 made: image noise against the measured
rms, unbiased α and beam steepening, feathered halo flux, mosaic self-cal,
bounded facet CLEAN, A-projection leaving the ionosphere alone, waveform
aliasing, matched-filter noise, FRB scattering and its overflow at high DM, LISA overflow for light
binaries, and the Faraday plot against the reported RM. Merger SNR and waveform are
pinned to LALSuite values.
