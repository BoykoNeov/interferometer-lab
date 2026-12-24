# Interferometer Lab

Thirteen interactive experiments in interferometry and radio astronomy:
aperture synthesis and CLEAN, VLBI fringes, HI galaxies, 21 cm cosmology,
LIGO, LISA, pulsar timing, pulsars, fast radio bursts, solar bursts, the
CMB, OH masers and cosmic-ray showers. One zero-crate Rust core serves the
browser, the desktop and the command line.

## Run

- **Web**: open `index.html` (single file, WASM core embedded, works offline).
- **Windows**: double-click `interf-gui.exe`. It opens the lab in your
  browser, fully offline. Close the console window to stop it.
- **CLI**: `interf validate` (134 anchors),
  `interf radio [array] [sky] [hours] [phase_deg] [selfcal_rounds] [amp_pct] [amp_selfcal]`,
  `interf ligo [m1] [m2] [distance_Mpc]`.

## Build

```bat
build-windows.bat     :: interf.exe + interf-gui.exe
```
```sh
./build-wasm.sh       # index.html with embedded WASM
cargo test --release  # anchors and regression tests
node tests/browser.js # opens index.html and tries every experiment
```

Requires Rust (https://rustup.rs) once; no crates are downloaded. The web
build also needs `rustup target add wasm32-unknown-unknown` and Python 3.
The browser test needs Node with Playwright
(`npm install --no-save playwright && npx playwright install chromium`).
The interface lives in `src/ui.html`; `index.html` is generated from it.

## Try this

**Guided tour** (top right) walks through all thirteen experiments. On your own:

1. *Two antennas*: one baseline gives endless stripes. Choose the VLA array
   and press play next to Earth-rotation synthesis to watch the ghosts fade.
2. *Watch CLEAN*: press play next to CLEAN iterations.
3. *Self-calibration*: 35° phase errors, repaired from the data alone. Set
   the rounds to 0 to see the damage.
4. *Extended halo*: switch between point and multi-scale CLEAN and compare
   the recovered flux.
5. *Polarisation*: Faraday rotation washes out the average, and the Faraday
   spectrum finds it again.
6. *RFI game*: tune the flagging threshold for the best score.
7. LIGO: raise the laser power and watch shot noise fall while radiation
   pressure grows, then add squeezed light. Click the sky map to move the
   source.
8. VLBI: *Delay out of range* shows a fringe wrapping to a wrong delay.

Hover over any figure for values. Figures export as CSV or PNG, *Copy link*
shares the exact settings, and *Report* saves results and settings as Markdown.

Model equations, anchors and limitations: `docs/MODEL.md`.
Design choices: `docs/DECISIONS.md`.
