# Interferometer Lab

Radio aperture synthesis (uv coverage → dirty beam → CLEAN) and a LIGO
noise-budget / inspiral-SNR simulator. One zero-crate Rust core for the
desktop and the browser.

## Run

- **Windows**: double-click `interf-gui.exe` — opens the lab in your browser,
  fully offline. Close the console window to stop it.
- **Web**: open `web/index.html` (single file, WASM core embedded).
- **CLI**: `interf validate` (118 anchors), `interf radio [array] [sky] [hours] [phase_deg] [selfcal_rounds] [amp_pct] [amp_selfcal]`,
  `interf ligo [m1] [m2] [distance_Mpc]`.

## Build

```bat
build-windows.bat     :: interf.exe + interf-gui.exe
```
```sh
./build-wasm.sh       # web/index.html with embedded WASM
cargo test            # anchor tests
```

Requires Rust (https://rustup.rs) once; no crates are downloaded.

## Try this

1. *Ghost fringes: 2 antennas* — one baseline, 100% sidelobes, endless
   ghost stripes. Then raise Earth-rotation synthesis and watch a real
   array's uv tracks fill in and the ghosts collapse.
2. *Snapshot vs 8 h* on the VLA-Y, then scrub CLEAN iterations from 0.
3. EHT-like sparse array + 15° phase errors: why VLBI imaging is hard.
   Then *Self-cal rescue*: 35° phase + 10% amp errors, watch the peak
   recover while closure phases refuse to move.
4. *Multi-scale halo* vs Högbom on the same sky (recovered flux), and
   *Spectral index α map*: flat vs steep double source, 4 channels.
5. *Wide field w-term (60°)*: off-axis defocus with 2-D FFT, then flip
   w-term correction on and watch dynamic range recover.
6. *Polarization + Faraday RM*: lobes depolarize in the channel average
   while the Faraday spectrum finds the RM; then leakage 5% +
   polarization scale 0 for fake polarization.
7. *Primary beam + pointing*: apparent flux loss at PB edge, pointing
   artifacts self-cal can't fix, then A-projection + flat-sky divide.
8. LIGO tab: squeezed light 10 dB fixed-phase vs frequency-dependent —
   BNS range up either way, GW150914 SNR down without the filter cavity.
9. *Mosaic 3x3*: sources outside one PB, recovered by overlapping
   pointings with joint deconvolution.
10. *Ionosphere screen*: 60 deg Kolmogorov screen defocuses the field;
    DI self-cal partially helps, DD correction recovers it.
11. *Network sky map* (LIGO tab): HLV triangulation vs HL ring.
12. *Facet calibration*: estimate the ionospheric screen from data.
13. *RFI flagging game*: tune the flagger threshold, maximize score.
14. *Pulsar tab*: scintillation dynamic spectrum, DM sweep, gating.
15. *21 cm EoR tab*: foreground wedge vs EoR window.
16. *VLBI tab*: delay-rate fringe-fit + phase referencing.
17. *Feathering*: total-power short spacings (Wide field group).
18. *Stochastic background*: cross-correlation SNR (LIGO tab).
19. *Matched-filter game*: template mismatch vs recovered SNR.
20. *Bandpass+delay*: Errors group, 8 channels, calibration on/off.
21. *Fisher PE*: sigma Mc/D/tc stat cards (LIGO tab).
22. *Share link / Save / Load*: scenario JSON in URL hash or file.
23. *Template bank*: bank size slider in matched-filter group.
24. *Tour / burst / HI cube / solar Type II*: seven tabs total.
25. *Report / FRB / CMB-SZE / PTA*: ten tabs total.
26. *Regroup / maser / air shower / LISA*: thirteen tabs.
4. LIGO tab: sweep laser power and watch shot noise vs radiation pressure
   trade off; compare O1 → design → Cosmic Explorer BNS range.

Model equations, anchors and limitations: `docs/MODEL.md`.
Design choices: `docs/DECISIONS.md`.
