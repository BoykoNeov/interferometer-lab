# Decision log

- **D1** Both halves of the brief in one lab: radio aperture synthesis *and*
  LIGO noise budget, as two tabs sharing one Rust core. They are the same
  idea — interferometry — at opposite ends of the spectrum.
- **D2** Zero external crates; hand-written FFT, RNG, HTTP GUI server and
  WASM exports, matching the other simulator projects. One core, three
  surfaces (CLI / Windows GUI / WASM web), no parallel JS model.
- **D3** Sky positions in synthesized beams (θ = λ/Bmax), physical scale
  reported. Switching arrays then compares uv geometry fairly instead of
  sources flying off the field; baseline/frequency sliders move the
  physical scale, primary beam and noise.
- **D4** Internal FFT grid zero-padded to 256², centre 128² displayed.
  Nearest-neighbour gridding on 128² gave CLEAN flux bias +14%; padding
  halves the uv cell and the bias drops to −1.4% (1.972/2.000 Jy).
- **D5** CLEAN threshold max(3σ, 1% dirty peak). Deeper cleaning mostly
  fits sidelobes/noise and inflates recovered flux.
- **D6** LIGO ASD is a calibrated analytic budget, not a digitized curve,
  so every slider (power, mass, temperature, coating, isolation, arm
  length) acts through its physical scaling. Calibrated on BNS range
  (193 Mpc vs ~190 design) and min ASD (2.8e-24).
- **D7** SNR quoted for optimal orientation, single detector, with
  horizon/range = 2.26 shown explicitly — the GW150914 anchor states its
  convention instead of pretending to reproduce the O1 network SNR.
- **D8** Seeded RNG everywhere: noise, phase errors, dropped antennas and
  random arrays are reproducible run-to-run and identical across surfaces.
- **D9** CLEAN subtracts the *full* beam, not a window. A ±96 px window
  diverged on the 2-antenna fringe (clean peak 14 350 Jy): stripes do not
  decay, so overlapping partial subtractions amplify. Full subtraction
  converges (recovered 0.99/1.00 Jy) and a sweep test over all
  array×sky×snapshot combinations guards it.
- **D10** Self-calibration is the real loop (CLEAN model → Stefcal gain
  solve per solution interval → correct → re-image), not a cosmetic
  coherence rescale; closure phase/amplitude residuals against truth are
  shown before/after to prove gains cancel and the correction is honest.
  Closure amplitudes use quadruples — a triangle product retains |g_j|²
  and is not a closure quantity (caught when EHT showed 35% residual
  under 10% amp errors; quadruples give 0.04%).
- **D11** Multi-scale CLEAN + spectral index share one minor cycle:
  scale-convolved PSF templates T0/T1/T2 from the Taylor PSFs, so
  MS-CLEAN and MT-MFS compose instead of being separate imagers.
  One channel / Högbom mode reduces exactly to the v0.1 behaviour
  (all earlier anchors unchanged). The α bias of ~0.2 at ±40% bandwidth
  was blamed on Taylor truncation; it was a dropped cross term (D34).
- **D12** Wide-field scenario is parameterized by field of view in
  degrees (beam size in radians), not by distorting the physical
  baseline/frequency: at 0° the exact w phase is still computed with
  physical θ and is negligible, so all earlier anchors are unchanged.
  Correction is position-dependent-PSF CLEAN (radial q bins), chosen
  over w-projection gridding because it composes with the existing
  MS/MT-MFS template minor cycle; equivalence and the real-world
  alternatives are documented in MODEL.md.
- **D13** Stokes Q/U/V are full visibility sets imaged with the same
  minor cycle (not derived from I components), so leakage, Faraday
  depolarization and noise behave honestly. Faraday spectrum is
  sampled at the I peak only — a teaching RM synthesis, not a
  Faraday cube. Self-cal gains solved on I are applied to
  Q/U/V since v0.26.
- **D14** A-projection is the same minor-cycle position-dependent-PSF
  machinery as the w-term (D12), generalized to 2-D position bins
  carrying A_i A_j/mean-PB per visibility; not gridding-convolution
  A-projection. Pointing offsets use a separate RNG so default noise
  sequences (and anchors) are unchanged.
- **D15** Squeezing as PSD factors on the two quantum components
  (shot / radiation pressure) with vacuum-mixing loss, not a full
  two-photon formalism with ponderomotive correlations. The
  phase-vs-FD contrast and loss ceiling are the teaching points;
  default 0 dB keeps design anchors exact.
- **D16** Mosaic = concatenated per-pointing visibility sets imaged
  jointly with the A-projection template machinery (forced on in
  mosaic mode), apparent flux normalised by S(r)=sqrt(sum PB_p^2).
  Not per-pointing imaging + linear co-add; joint deconvolution is
  the modern practice and reuses D14 exactly.
- **D17** Ionosphere as a seeded Kolmogorov mode screen in the
  AProj direction-dependent machinery; correction is exact-screen
  DD template subtraction (upper bound of facet calibration), not
  screen estimation. DI self-cal deliberately left unable to fix it.
- **D18** Network localization is timing-Fisher only (amplitude/
  phase coherence across detectors ignored), equal sensitivities,
  approximate arm azimuths. Honest order-of-magnitude areas, not
  BAYESTAR posteriors.
- **D19** Facet calibration estimates effective per-facet/block
  antenna phases against the CLEAN model (peeling + phasor solve),
  closing the D17 known-screen caveat. No screen-parameter fit;
  phases are not claimed to equal the true screen.
- **D20** RFI flagger is median/MAD statistics (channel, step,
  sigma-clip), not model-based; flagged visibilities are marked,
  not removed, so closure indexing stays valid.
- **D21** Pulsar scintillation is a separable-correlation Gaussian field, not a phase-screen FFT; scalings are the physics, scintle shapes illustrative.
- **D22** EoR wedge is analytic leakage model, not delay-transform of simulated visibilities; slope is exact cosmology, leakage profile illustrative.
- **D23** VLBI fringe search is direct DFT plane (not FFT) for clarity; phase-ref residual phase model is cycle/coherence ratio, illustrative.
- **D24** Feathering TP image derived from truth sky (no TP noise/calibration error); demonstrates short-spacing recovery, not a data product.
- **D25** Overlap reduction function is analytic approximation, not exact Bessel form; both detectors share ASD model.
- **D26** Matched filter is freq-domain, single template + time shifts; no chi-squared veto / bank trials factor beyond analytic noise max.
- **D27** Bandpass calibration solves against true model (idealized calibrator); real transfer adds calibrator SNR/structure errors.
- **D28** Fisher PE is inspiral-only, 4 params, no spin/inclination; sigma(D) is a lower bound.
- **D29** Scenario format v1: all five tabs' sliders + array/sky/scamp/tab as JSON; share link = base64url in URL hash; save/load JSON file. UI-only, no core change.
- **D30** Bank is 1-D in Mc only (no eta/spin); spacing lesson is the point.
- **D31** Burst chi2 is energy-ratio proxy, not full TF chi2. HI disk flat curve + exponential density. Solar density Newkirk-like.
- **D32** FRB/CMB/PTA analytic cores; PTA SNR illustrative scaling, HD curve exact.
- **D33** Maser/shower/LISA analytic cores; LISA ASD Robson-like + confusion approx.
- **D34** v0.26 review: where an anchor's reference value had been copied
  from the model's own output, the reference now comes from theory or
  literature. Errors found that way are pinned in `tests/regressions.rs`.
  Supersedes D25 (overlap reduction is now exact), D28 (Fisher matrix
  gained eta at 1PN) and the known-screen caveat of D17.
- **D35** Hermitian input is transformed in real pairs, model predictions
  are shared between rounds, and Stokes images run on threads on the
  desktop. Results are the same as with plain loops up to rounding.
- **D36** UI: one table (`MODULES`) declares each experiment's controls,
  presets, figures and text; one plot class draws every figure with axes,
  hover readout and CSV/PNG export. The WASM core runs in a worker and
  only the newest request is kept, so sliders stay responsive.
- **D37** Presets start from the defaults instead of the current sliders,
  so a preset always shows the same thing. LIGO detector and source
  presets are two separate groups that combine.
- **D38** Scenario links stay at v1. Values are clamped to the control's
  range and unknown keys are ignored, so old and damaged links are safe.
- **D39** LIGO signals include merger and ringdown. PhenomB instead of the
  PhenomA then in the LISA tab: against LALSuite's PhenomD, PhenomA was
  24% high for GW150914 and 80% at 10:1, PhenomB 7% and 38%. Neutron-star
  pairs keep the ISCO cutoff, so BNS ranges are unchanged. Reference values
  in the tests come from LALSuite, not from this code.
- **D40** LISA uses the same PhenomB amplitude as LIGO; PhenomA is gone. Its
  SNRs were 20-23% high for equal heavy masses (1e5+1e5 at z=3: 800, now
  707, PhenomD 653) and 50% high at 1e6+3e5.
- **D41** Virgo and KAGRA use tabulated published curves (LIGO-T1800545)
  rather than more parameters in the LIGO noise budget: their low-frequency
  noise and cryogenic optics do not fit its scalings. One control switches
  both between design and early runs; the O1 and O3 presets pick early
  runs. The LIGO sliders no longer change them.
- **D42** PhenomD replaces PhenomB for LIGO and LISA (supersedes the model
  choice in D39 and D40). PhenomB was 7% high for GW150914, 38% at 10:1 and
  a factor 5.5 at 1e4:1. Only the amplitude is used, with the published fits
  collapsed to zero spin: three numbers per coefficient. The remnant's spin,
  mass and mode now come from the same paper, and the ringdown shown in the
  waveform plot uses them too.
- **D43** Spins along the orbital axis for LIGO and LISA, one slider per
  black hole. PhenomD's full coefficient table replaces the zero-spin
  collapse of D42; without spin the results are the same. The sliders stop
  at 0.95 because the waveform-peak fits were checked to there. The
  "inspiral only" SNR now ends at the Kerr orbit, since spin moves it. The
  phases used by the matched filter and the Fisher matrix stay spinless.
