//! Radio interferometer (aperture synthesis) core.
//!
//! One zero-crate Rust core powers the CLI, the Windows GUI and the browser
//! (WASM) build. The model is the textbook van Cittert–Zernike chain:
//!
//!   sky I(l,m) --FT--> visibilities V(u,v) sampled on baselines
//!   sampled V --grid + inverse FFT--> dirty image = sky (*) dirty beam
//!   dirty image --Högbom CLEAN--> components + residual, restored image
//!
//! Positions on the sky are measured in synthesized beams
//! (theta = lambda / Bmax) so arrays can be compared directly; the physical
//! angular scale is reported in the header. See docs/MODEL.md.

pub mod ligo;
pub mod pulsar;
pub mod eor;
pub mod vlbi;
pub mod line;
pub mod solar;
pub mod frb;
pub mod cmb;
pub mod pta;
pub mod maser;
pub mod shower;
pub mod lisa;
#[cfg(target_arch = "wasm32")]
pub mod wasm;

use std::f64::consts::PI;

pub const N: usize = 128; // displayed image size
const M: usize = 256; // internal FFT grid (zero-padded: finer uv cells,
                      // less gridding phase error; centre N x N is shown)
pub const C_LIGHT: f64 = 299_792_458.0;

/// Deterministic RNG (splitmix64) so noise / errors are reproducible.
pub struct Rng(pub u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed ^ 0x9E37_79B9_7F4A_7C15)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn gauss(&mut self) -> f64 {
        // Box–Muller
        let u1 = self.unit().max(1e-12);
        let u2 = self.unit();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

#[derive(Clone, Debug)]
pub struct RadioInput {
    pub array: usize,       // 0 two,1 three,2 VLA-Y,3 ALMA spiral,4 EHT,5 MeerKAT,6 SKA-random,7 filled
    pub sky: usize,         // sky preset
    pub sep_beams: f64,     // characteristic source separation, synthesized beams
    pub hours: f64,         // Earth-rotation synthesis duration (0 = snapshot)
    pub dec_deg: f64,
    pub lat_deg: f64,
    pub freq_ghz: f64,
    pub baseline_km: f64,   // Bmax
    pub robust: f64,        // -2 uniform .. +2 natural
    pub taper: f64,         // 0 none .. 1 strong uv taper
    pub clean_iter: f64,
    pub clean_gain: f64,
    pub phase_err_deg: f64, // per-antenna phase error rms
    pub amp_err_pct: f64,   // per-antenna amplitude error rms
    pub sefd_jy: f64,
    pub bw_mhz: f64,
    pub missing_frac: f64,  // fraction of antennas dropped
    pub dl_beams: f64,      // pixel size in beams (zoom)
    pub seed: f64,
    pub selfcal_rounds: f64, // 0 = off; image->model->solve gains->re-image
    pub selfcal_amp: f64,    // 0 phase-only, 1 amplitude+phase
    pub solint_steps: f64,   // time steps per gain solution interval
    pub clean_mode: f64,     // 0 Högbom point, 1 multi-scale
    pub nchan: f64,          // frequency channels (multi-frequency synthesis)
    pub bw_frac: f64,        // total fractional bandwidth, e.g. 0.8 = ±40%
    pub field_deg: f64,      // wide-field scenario: image width in degrees
                             // (0 = physical small field, w-term negligible)
    pub w_correct: f64,      // 1 = position-dependent PSF (w-term) CLEAN
    pub rm_global: f64,      // foreground Faraday rotation measure, rad/m^2
    pub pol_scale: f64,      // scale factor on component polarization fractions
    pub leakage_pct: f64,    // instrumental I->Q/U leakage (D-term), percent
    pub pb_beams: f64,       // primary-beam FWHM in synthesized beams (0 = physical Bmax/dish)
    pub pointing_pct: f64,   // per-antenna pointing error rms, % of PB FWHM
    pub a_correct: f64,      // 1 = A-projection (position-dependent PB PSF)
    pub pb_correct: f64,     // 1 = divide image by PB model (flat-sky)
    pub mosaic_side: f64,    // pointings per side (1 = single pointing)
    pub mosaic_spacing: f64, // pointing spacing, fraction of PB FWHM
    pub iono_deg: f64,       // ionospheric phase rms at f0, degrees
    pub iono_correct: f64,   // 1 = known screen, 2 = facet-estimated
    pub rfi_level: f64,      // RFI amplitude, Jy (0 = clean spectrum)
    pub rfi_flag: f64,       // 1 = auto-flag (sigma clip) before imaging
    pub rfi_thresh: f64,     // flagging threshold, sigma (MAD-based)
    pub feather: f64,        // 1 = total-power feathering
    pub tp_beam: f64,        // single-dish beam FWHM, synthesized beams
    pub bp_pct: f64,         // bandpass ripple amplitude rms, %
    pub delay_ns: f64,       // per-antenna delay error rms, ns
    pub bp_cal: f64,         // 1 = bandpass+delay calibration
}

impl Default for RadioInput {
    fn default() -> Self {
        RadioInput {
            array: 2,
            sky: 1,
            sep_beams: 4.0,
            hours: 8.0,
            dec_deg: 40.0,
            lat_deg: 34.0,
            freq_ghz: 1.4,
            baseline_km: 36.0,
            robust: 0.5,
            taper: 0.0,
            clean_iter: 600.0,
            clean_gain: 0.1,
            phase_err_deg: 0.0,
            amp_err_pct: 0.0,
            sefd_jy: 300.0,
            bw_mhz: 1000.0,
            missing_frac: 0.0,
            dl_beams: 0.2,
            seed: 42.0,
            selfcal_rounds: 0.0,
            selfcal_amp: 0.0,
            solint_steps: 1.0,
            clean_mode: 0.0,
            nchan: 1.0,
            bw_frac: 0.8,
            field_deg: 0.0,
            w_correct: 0.0,
            rm_global: 0.0,
            pol_scale: 1.0,
            leakage_pct: 0.0,
            pb_beams: 0.0,
            pointing_pct: 0.0,
            a_correct: 0.0,
            pb_correct: 0.0,
            mosaic_side: 1.0,
            mosaic_spacing: 0.5,
            iono_deg: 0.0,
            iono_correct: 0.0,
            rfi_level: 0.0,
            rfi_flag: 0.0,
            rfi_thresh: 5.0,
            feather: 0.0,
            tp_beam: 8.0,
            bp_pct: 0.0,
            delay_ns: 0.0,
            bp_cal: 0.0,
        }
    }
}

/// Antenna (east, north) positions in units of Bmax, plus (latitude, dish m).
pub fn array_layout(array: usize) -> (Vec<(f64, f64)>, f64, f64) {
    let mut pts: Vec<(f64, f64)> = Vec::new();
    let (lat, dish) = match array {
        0 => {
            pts = vec![(-0.5, 0.0), (0.5, 0.0)];
            (34.0, 25.0)
        }
        1 => {
            for k in 0..3 {
                let a = PI / 2.0 + k as f64 * 2.0 * PI / 3.0;
                pts.push((0.5 * a.cos(), 0.5 * a.sin()));
            }
            (34.0, 25.0)
        }
        2 => {
            // VLA-like Y: 3 arms, 9 antennas each, spacing growing outward.
            for arm in 0..3 {
                let a = PI / 2.0 + arm as f64 * 2.0 * PI / 3.0;
                for k in 0..9 {
                    let r = 0.035 + 0.465 * ((k as f64) / 8.0).powf(1.55);
                    pts.push((r * a.cos(), r * a.sin()));
                }
            }
            (34.0, 25.0)
        }
        3 => {
            // ALMA-like spiral, 36 antennas.
            for i in 0..36 {
                let r = 0.5 * (((i as f64) + 0.5) / 36.0).sqrt();
                let a = i as f64 * 2.399_963; // golden angle
                pts.push((r * a.cos(), r * a.sin()));
            }
            (-23.0, 12.0)
        }
        4 => {
            // EHT-like: 8 stations scattered over the Earth (schematic).
            pts = vec![
                (-0.46, 0.12),
                (-0.31, -0.36),
                (-0.06, 0.46),
                (0.14, -0.22),
                (0.36, 0.31),
                (0.49, -0.04),
                (0.04, 0.03),
                (-0.16, 0.21),
            ];
            (20.0, 10.0)
        }
        5 => {
            // MeerKAT-like: dense core + outriggers, 40 antennas.
            let mut rng = Rng::new(7);
            for i in 0..40 {
                if i < 28 {
                    pts.push((0.11 * rng.gauss(), 0.11 * rng.gauss()));
                } else {
                    let r = 0.28 + 0.22 * rng.unit();
                    let a = 2.0 * PI * rng.unit();
                    pts.push((r * a.cos(), r * a.sin()));
                }
            }
            (-30.7, 13.5)
        }
        6 => {
            // SKA-like random power-law distribution, 48 antennas.
            let mut rng = Rng::new(11);
            for _ in 0..48 {
                let r = 0.5 * rng.unit().powf(0.55);
                let a = 2.0 * PI * rng.unit();
                pts.push((r * a.cos(), r * a.sin()));
            }
            (-26.0, 15.0)
        }
        _ => {
            // Filled aperture reference: hex grid inside a disc.
            let step = 0.115;
            let mut row = -5i32;
            while row <= 5 {
                let y = row as f64 * step * 0.866;
                let off = if row % 2 == 0 { 0.0 } else { step / 2.0 };
                let mut col = -5i32;
                while col <= 5 {
                    let x = col as f64 * step + off;
                    if x * x + y * y <= 0.25 {
                        pts.push((x, y));
                    }
                    col += 1;
                }
                row += 1;
            }
            (34.0, 25.0)
        }
    };
    // Normalize so the longest baseline is exactly Bmax (diameter 1).
    let mut dmax = 0.0f64;
    for i in 0..pts.len() {
        for j in i + 1..pts.len() {
            let d = ((pts[i].0 - pts[j].0).powi(2) + (pts[i].1 - pts[j].1).powi(2)).sqrt();
            dmax = dmax.max(d);
        }
    }
    if dmax > 0.0 {
        for p in pts.iter_mut() {
            p.0 /= dmax;
            p.1 /= dmax;
        }
    }
    (pts, lat, dish)
}

/// Sky components: (x, y, flux_Jy at f0, sigma_beams, alpha,
/// pol_frac, chi0_deg, rm, v_frac) with S(nu) = S0 (nu/f0)^alpha and
/// EVPA chi(lambda) = chi0 + (rm + RM_global) lambda^2.
pub type SkyComp = (f64, f64, f64, f64, f64, f64, f64, f64, f64);
pub fn sky_components(sky: usize, sep: f64) -> Vec<SkyComp> {
    let s = sep.max(0.1);
    match sky {
        0 => vec![(0.0, 0.0, 1.0, 0.0, -0.7, 0.20, 30.0, 0.0, 0.01)],
        1 => vec![(-s / 2.0, 0.0, 1.0, 0.0, 0.0, 0.10, 0.0, 0.0, 0.0),
                  (s / 2.0, 0.0, 1.0, 0.0, -1.0, 0.30, 45.0, 0.0, 0.0)],
        2 => vec![(-s / 2.0, 0.0, 1.0, 0.0, 0.0, 0.05, 10.0, 0.0, 0.0),
                  (s / 2.0, 0.3 * s, 0.3, 0.0, -0.8, 0.25, 70.0, 20.0, 0.0)],
        3 => vec![
            // Core + one-sided jet knots.
            (0.0, 0.0, 1.0, 0.0, 0.0, 0.02, 0.0, 0.0, 0.005),
            (0.35 * s, 0.12 * s, 0.5, 0.05, -0.7, 0.25, 109.0, 10.0, 0.0),
            (0.7 * s, 0.24 * s, 0.25, 0.1, -0.8, 0.30, 109.0, 15.0, 0.0),
            (1.05 * s, 0.36 * s, 0.12, 0.18, -1.0, 0.35, 100.0, 25.0, 0.0),
            (-0.3 * s, -0.1 * s, 0.08, 0.08, -0.6, 0.15, 20.0, 0.0, 0.0),
        ],
        4 => vec![
            // Cygnus-A-like double lobes with hotspots and a weak core.
            (-s / 2.0, 0.0, 0.85, 0.16 * s, -1.0, 0.40, 90.0, 50.0, 0.0),
            (s / 2.0, 0.0, 0.85, 0.16 * s, -1.0, 0.40, 90.0, -30.0, 0.0),
            (-0.62 * s, 0.05 * s, 0.45, 0.0, -0.8, 0.30, 80.0, 50.0, 0.0),
            (0.62 * s, -0.05 * s, 0.45, 0.0, -0.8, 0.30, 100.0, -30.0, 0.0),
            (0.0, 0.0, 0.15, 0.0, 0.0, 0.02, 0.0, 0.0, 0.0),
        ],
        5 => vec![
            // Core + extended halo (M87 / cluster-like).
            (0.0, 0.0, 1.0, 0.0, 0.0, 0.02, 0.0, 0.0, 0.01),
            (0.0, 0.0, 0.7, 0.35 * s, -1.2, 0.10, 60.0, 80.0, 0.0),
            (0.45 * s, 0.2 * s, 0.2, 0.06 * s, -0.7, 0.20, 40.0, 30.0, 0.0),
        ],
        _ => {
            // Random field, 14 sources (confusion).
            let mut rng = Rng::new(99);
            let mut v = vec![(0.0, 0.0, 1.0, 0.0, -0.3, 0.10, 20.0, 0.0, 0.0)];
            for _ in 0..13 {
                let a = 2.0 * PI * rng.unit();
                let r = s * (0.25 + 0.85 * rng.unit());
                v.push((
                    r * a.cos(),
                    r * a.sin(),
                    0.06 + 0.4 * rng.unit().powi(2),
                    0.0,
                    -0.2 - rng.unit(),
                    0.15 * rng.unit(),
                    180.0 * rng.unit(),
                    60.0 * (rng.unit() - 0.5),
                    0.0,
                ));
            }
            v
        }
    }
}

/// Baseline (east, north) in Bmax units -> (u, v, w) in Bmax units
/// (i.e. u_beams = u_wavelengths * theta). Standard equatorial rotation.
fn uvw(be: f64, bn: f64, ha: f64, dec: f64, lat: f64) -> (f64, f64, f64) {
    // Equatorial components: Bx toward (H=0, dec=0), By east, Bz north pole.
    let bx = -bn * lat.sin();
    let by = be;
    let bz = bn * lat.cos();
    let (sh, ch) = ha.sin_cos();
    let (sd, cd) = dec.sin_cos();
    let u = sh * bx + ch * by;
    let v = -sd * ch * bx + sd * sh * by + cd * bz;
    let w = cd * ch * bx - cd * sh * by + sd * bz;
    (u, v, w)
}

/// In-place iterative radix-2 FFT on interleaved complex data.
/// inverse=true uses the +i exponent (imaging direction), unnormalized.
fn fft1d(data: &mut [f64], inverse: bool) {
    let n = data.len() / 2;
    // Bit reversal.
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            data.swap(2 * i, 2 * j);
            data.swap(2 * i + 1, 2 * j + 1);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2;
    while len <= n {
        let ang = sign * 2.0 * PI / len as f64;
        let (wr, wi) = (ang.cos(), ang.sin());
        for i in (0..n).step_by(len) {
            let (mut cwr, mut cwi) = (1.0, 0.0);
            for k in 0..len / 2 {
                let a = i + k;
                let b = i + k + len / 2;
                let (br, bi) = (data[2 * b], data[2 * b + 1]);
                let tr = br * cwr - bi * cwi;
                let ti = br * cwi + bi * cwr;
                data[2 * b] = data[2 * a] - tr;
                data[2 * b + 1] = data[2 * a + 1] - ti;
                data[2 * a] += tr;
                data[2 * a + 1] += ti;
                let nwr = cwr * wr - cwi * wi;
                cwi = cwr * wi + cwi * wr;
                cwr = nwr;
            }
        }
        len <<= 1;
    }
}

/// 2-D inverse FFT of an M x M complex grid -> real image, fft-shifted so the
/// phase centre is at (M/2, M/2). Row index = y (m), column = x (l).
fn ifft2_image(grid: &[f64]) -> Vec<f64> {
    let mut data = grid.to_vec();
    for r in 0..M {
        fft1d(&mut data[r * 2 * M..(r + 1) * 2 * M], true);
    }
    let mut col = vec![0.0; 2 * M];
    for c in 0..M {
        for r in 0..M {
            col[2 * r] = data[r * 2 * M + 2 * c];
            col[2 * r + 1] = data[r * 2 * M + 2 * c + 1];
        }
        fft1d(&mut col, true);
        for r in 0..M {
            data[r * 2 * M + 2 * c] = col[2 * r];
            data[r * 2 * M + 2 * c + 1] = col[2 * r + 1];
        }
    }
    let mut img = vec![0.0; M * M];
    for r in 0..M {
        for c in 0..M {
            let sr = (r + M / 2) % M;
            let sc = (c + M / 2) % M;
            img[sr * M + sc] = data[r * 2 * M + 2 * c];
        }
    }
    img
}

/// Crop the centre N x N of an M x M image for display.
fn crop(img: &[f64]) -> Vec<f64> {
    let off = (M - N) / 2;
    let mut out = vec![0.0; N * N];
    for r in 0..N {
        out[r * N..(r + 1) * N].copy_from_slice(&img[(r + off) * M + off..(r + off) * M + off + N]);
    }
    out
}

pub struct RadioResult {
    pub header: [f64; 80],
    pub uv: Vec<(f64, f64)>,
    pub antennas: Vec<(f64, f64)>,
    pub truth: Vec<f64>,
    pub beam: Vec<f64>,
    pub dirty: Vec<f64>,
    pub clean: Vec<f64>,
    pub residual: Vec<f64>,
    pub alpha: Vec<f64>,
    pub stokes_q: Vec<f64>,
    pub stokes_u: Vec<f64>,
    pub stokes_v: Vec<f64>,
    pub pol_p: Vec<f64>,
    pub evpa: Vec<f64>,
    pub faraday: Vec<f64>, // |F(phi)|, 128 bins over -1000..1000 rad/m^2
}


/// One visibility with its baseline/time identity and the noiseless true
/// value (for closure quantities, which must be compared against truth).
#[derive(Clone)]
struct Vis {
    u: f64,
    v: f64,
    re: f64,
    im: f64,
    tre: f64,
    tim: f64,
    i: usize,
    j: usize,
    step: usize,
    pt: usize, // mosaic pointing index
    x: f64, // fractional frequency offset (nu - f0)/f0
    w: f64, // w coordinate in Bmax units (channel-scaled)
    chan: usize,
    flagged: bool,
}

struct Imaging {
    beam: Vec<f64>,
    dirty: Vec<f64>,
    clean: Vec<f64>,
    residual: Vec<f64>,
    alpha_img: Vec<f64>,
    /// (bx, by, flux_Jy, sigma_pix, alpha)
    components: Vec<(usize, usize, f64, f64, f64)>,
    dirty_peak: f64,
    iter_done: usize,
    recovered: f64,
    fwhm_x: f64,
    fwhm_y: f64,
    sidelobe: f64,
    wsum: f64,
    occupied: f64,
}

fn stamp_gauss(img: &mut [f64], cx: f64, cy: f64, peak: f64, sx: f64, sy: f64) {
    let rad_x = (3.5 * sx).ceil() as i32;
    let rad_y = (3.5 * sy).ceil() as i32;
    for dy in -rad_y..=rad_y {
        for dx in -rad_x..=rad_x {
            let c = cx.round() as i32 + dx;
            let r = cy.round() as i32 + dy;
            if c < 0 || c >= M as i32 || r < 0 || r >= M as i32 {
                continue;
            }
            let d2 = (dx * dx) as f64 / (sx * sx) + (dy * dy) as f64 / (sy * sy);
            img[r as usize * M + c as usize] += peak * (-d2 / 2.0).exp();
        }
    }
}


/// 2-D FFT in place on interleaved complex M x M data (no shift).
fn fft2(data: &mut [f64], inverse: bool) {
    for r in 0..M {
        fft1d(&mut data[r * 2 * M..(r + 1) * 2 * M], inverse);
    }
    let mut col = vec![0.0; 2 * M];
    for c in 0..M {
        for r in 0..M {
            col[2 * r] = data[r * 2 * M + 2 * c];
            col[2 * r + 1] = data[r * 2 * M + 2 * c + 1];
        }
        fft1d(&mut col, inverse);
        for r in 0..M {
            data[r * 2 * M + 2 * c] = col[2 * r];
            data[r * 2 * M + 2 * c + 1] = col[2 * r + 1];
        }
    }
}

/// Convolve an M x M image (centre at M/2) with a unit-integral Gaussian
/// of width sigma pixels, via FFT. Used for multi-scale CLEAN templates:
/// beam convolved with the component scale.
fn convolve_gauss(img: &[f64], sigma: f64) -> Vec<f64> {
    if sigma < 0.3 {
        return img.to_vec();
    }
    let mut a = vec![0.0f64; 2 * M * M];
    let mut k = vec![0.0f64; 2 * M * M];
    for r in 0..M {
        for c in 0..M {
            let sr = (r + M / 2) % M;
            let sc = (c + M / 2) % M;
            a[2 * (r * M + c)] = img[sr * M + sc];
            let dy = r.min(M - r) as f64;
            let dx = c.min(M - c) as f64;
            k[2 * (r * M + c)] = (-(dx * dx + dy * dy) / (2.0 * sigma * sigma)).exp()
                / (2.0 * PI * sigma * sigma);
        }
    }
    fft2(&mut a, false);
    fft2(&mut k, false);
    for n in 0..M * M {
        let (ar, ai) = (a[2 * n], a[2 * n + 1]);
        let (kr, ki) = (k[2 * n], k[2 * n + 1]);
        a[2 * n] = ar * kr - ai * ki;
        a[2 * n + 1] = ar * ki + ai * kr;
    }
    fft2(&mut a, true);
    let norm = 1.0 / (M * M) as f64;
    let mut out = vec![0.0f64; M * M];
    for r in 0..M {
        for c in 0..M {
            let sr = (r + M / 2) % M;
            let sc = (c + M / 2) % M;
            out[sr * M + sc] = a[2 * (r * M + c)] * norm;
        }
    }
    out
}

/// Grid + FFT + CLEAN + restore, with two-term Taylor multi-frequency
/// synthesis (I(nu) = I0 + I1 x, x = (nu-f0)/f0, alpha = I1/I0) and
/// optional multi-scale components. Dirty images D0/D1 and PSFs
/// PSF_m = FT{x^m sampling} give the MT-MFS minor cycle:
///   res0 -= amp (T0 + alpha T1),  res1 -= amp (T1 + alpha T2)
/// where T_m are scale-convolved PSFs. With one channel x=0 and this
/// reduces exactly to Högbom / multi-scale CLEAN of I0.
/// w-term phase factor q(r) = (sqrt(1-(theta_b r)^2)-1)/theta_b, in beam
/// units: visibility phase cycles = u x + v y + w q(r). theta_b is the
/// synthesized beam in radians; q -> -theta_b r^2/2 for small fields.
fn q_of_r(r_beams: f64, theta_b: f64) -> f64 {
    let l = (theta_b * r_beams).min(0.999);
    ((1.0 - l * l).sqrt() - 1.0) / theta_b.max(1e-12)
}

/// Direction-dependent primary-beam model: per-antenna Gaussian voltage
/// patterns with pointing offsets rotating by the parallactic angle.
/// Baseline response for a source at (x,y) beams is A_i A_j (voltage
/// product); apparent flux uses the mean power pattern.
#[derive(Clone)]
pub struct AProj {
    offsets: Vec<(f64, f64)>, // per antenna, beams
    q_ang: Vec<f64>,          // parallactic angle per time step, rad
    pub pb: f64,              // PB FWHM in beams at f0
    centers: Vec<(f64, f64)>, // mosaic pointing centres, beams
    // Ionospheric phase screen: Kolmogorov Fourier modes (kx, ky, amp,
    // phase), antenna positions (normalised, array diameter ~1), and
    // phase rms at f0 in radians. Phase ~ 1/nu (dispersive).
    iono_modes: Vec<(f64, f64, f64, f64)>,
    ant_pos: Vec<(f64, f64)>,
    iono_rms: f64,
    // Facet-estimated phases: [facet][time block][antenna] at f0,
    // facet centres on a 5x5 grid -10..10 beams, 6 time blocks.
    // When present, templates use these instead of the true screen.
    iono_est: Option<Vec<Vec<Vec<f64>>>>,
    iono_est_steps: usize,
}
impl AProj {
    fn voltage(&self, ant: usize, step: usize, pt: usize, x: f64, y: f64, fac: f64) -> f64 {
        let (ox, oy) = self.offsets[ant];
        let q = self.q_ang[step.min(self.q_ang.len() - 1)];
        let (cq, sq) = (q.cos(), q.sin());
        let (rx, ry) = (ox * cq - oy * sq, ox * sq + oy * cq);
        let (cx, cy) = self.centers[pt.min(self.centers.len() - 1)];
        let d2 = (x - cx - rx).powi(2) + (y - cy - ry).powi(2);
        (-2.0 * (2.0f64).ln() * d2 / (self.pb * fac).powi(2)).exp()
    }
    /// Mosaic sensitivity S(r) = sqrt(sum_p PB_p(r)^2): the apparent-flux
    /// attenuation of the joint mosaic (linear-mosaic normalisation).
    /// Single pointing reduces to the mean power pattern.
    fn sensitivity(&self, x: f64, y: f64, fac: f64) -> f64 {
        self.centers.iter().map(|&(cx, cy)| {
            let d2 = (x - cx).powi(2) + (y - cy).powi(2);
            (-8.0 * (2.0f64).ln() * d2 / (self.pb * fac).powi(2)).exp()
        }).sum::<f64>().sqrt().max(1e-9)
    }
    /// Ionospheric phase (rad) for one antenna toward direction (x,y)
    /// beams at channel factor fac: pierce point = antenna position
    /// plus direction offset through the screen, frozen-flow drift
    /// with time step. Normalised screen has unit variance.
    fn iono_phase(&self, ant: usize, step: usize, x: f64, y: f64, fac: f64) -> f64 {
        if let Some(est) = &self.iono_est {
            let f = facet_index(x, y);
            let nb = est[f].len().max(1);
            let block = (step * nb / self.iono_est_steps.max(1)).min(nb - 1);
            return est[f][block][ant.min(est[f][block].len() - 1)] / fac;
        }
        if self.iono_rms <= 0.0 { return 0.0; }
        let (ax, ay) = self.ant_pos[ant.min(self.ant_pos.len() - 1)];
        let rx = ax * 2.0 + x * 0.06 + step as f64 * 0.012;
        let ry = ay * 2.0 + y * 0.06 + step as f64 * 0.007;
        let screen: f64 = self.iono_modes.iter()
            .map(|&(kx, ky, amp, ph)| amp * (2.0 * PI * (kx * rx + ky * ry) + ph).cos())
            .sum();
        self.iono_rms / fac * screen
    }
    /// A_i A_j / S(r): template factor per unit apparent flux.
    fn factor(&self, i: usize, j: usize, step: usize, pt: usize,
              x: f64, y: f64, fac: f64) -> f64 {
        self.voltage(i, step, pt, x, y, fac)
            * self.voltage(j, step, pt, x, y, fac)
            / self.sensitivity(x, y, fac)
    }
}

fn image_and_clean(vis: &[Vis], inp: &RadioInput, dl: f64, sigma_img: f64, theta_b: f64, aproj: Option<&AProj>) -> Imaging {
    let du = 1.0 / (M as f64 * dl);
    let mut density = vec![0.0f64; M * M];
    let cell = |u: f64| -> i32 { (u / du).round() as i32 };
    for v in vis {
        if v.flagged { continue; }
        for sgn in [1.0, -1.0] {
            let iu = cell(sgn * v.u).rem_euclid(M as i32) as usize;
            let iv = cell(sgn * v.v).rem_euclid(M as i32) as usize;
            density[iv * M + iu] += 1.0;
        }
    }
    let alpha_w = ((2.0 - inp.robust.clamp(-2.0, 2.0)) / 4.0).clamp(0.0, 1.0);
    let multi_freq = vis.iter().any(|v| v.x.abs() > 1e-9);
    let mut grid_v0 = vec![0.0f64; 2 * M * M];
    let mut grid_v1 = vec![0.0f64; 2 * M * M];
    let mut grid_w0 = vec![0.0f64; 2 * M * M];
    let mut grid_w1 = vec![0.0f64; 2 * M * M];
    let mut grid_w2 = vec![0.0f64; 2 * M * M];
    let mut wsum = 0.0;
    // (u, v, w, x, weight) per visibility, for w-term PSF templates.
    let mut vis_w: Vec<(f64, f64, f64, f64, f64, usize, usize, usize, usize)> = Vec::with_capacity(vis.len());
    for v in vis {
        if v.flagged { continue; }
        let r2 = v.u * v.u + v.v * v.v;
        let taper_w = (-2.7726 * (inp.taper.clamp(0.0, 1.0)).powi(2) * r2).exp();
        for sgn in [1.0, -1.0] {
            let iu = cell(sgn * v.u).rem_euclid(M as i32) as usize;
            let iv = cell(sgn * v.v).rem_euclid(M as i32) as usize;
            let d = density[iv * M + iu].max(1.0);
            let w = taper_w / d.powf(alpha_w);
            if sgn > 0.0 { vis_w.push((v.u, v.v, v.w, v.x, w, v.i, v.j, v.step, v.pt)); }
            let idx = iv * M + iu;
            grid_v0[2 * idx] += w * v.re;
            grid_v0[2 * idx + 1] += w * sgn * v.im;
            grid_v1[2 * idx] += w * v.x * v.re;
            grid_v1[2 * idx + 1] += w * v.x * sgn * v.im;
            grid_w0[2 * idx] += w;
            grid_w1[2 * idx] += w * v.x;
            grid_w2[2 * idx] += w * v.x * v.x;
            wsum += w;
        }
    }
    let norm = |grid: &[f64]| -> Vec<f64> {
        let mut img = ifft2_image(grid);
        for x in img.iter_mut() { *x /= wsum; }
        img
    };
    let mut dirty = norm(&grid_v0);
    let mut dirty1 = norm(&grid_v1);
    let mut beam = norm(&grid_w0);
    let mut psf1 = norm(&grid_w1);
    let mut psf2 = norm(&grid_w2);
    let bpeak = beam[(M / 2) * M + M / 2];
    if bpeak.abs() > 1e-12 {
        for img in [&mut dirty, &mut dirty1, &mut beam, &mut psf1, &mut psf2] {
            for x in img.iter_mut() { *x /= bpeak; }
        }
    }
    let fwhm_axis = |horizontal: bool| -> f64 {
        let c = M / 2;
        let get = |k: usize| if horizontal { beam[c * M + c + k] } else { beam[(c + k) * M + c] };
        let mut k = 1;
        while k < M / 2 - 1 && get(k) > 0.5 { k += 1; }
        if k >= M / 2 - 1 { return M as f64; }
        let (a, b) = (get(k - 1), get(k));
        let frac = if (a - b).abs() > 1e-12 { (a - 0.5) / (a - b) } else { 0.0 };
        2.0 * (k as f64 - 1.0 + frac)
    };
    let fwhm_x = fwhm_axis(true);
    let fwhm_y = fwhm_axis(false);
    let fwhm_pix = 0.5 * (fwhm_x + fwhm_y);
    let excl = (2.0 * fwhm_x.min(fwhm_y)).max(4.0);
    let mut sidelobe = 0.0f64;
    for r in 0..M {
        for c in 0..M {
            let dx = c as f64 - M as f64 / 2.0;
            let dy = r as f64 - M as f64 / 2.0;
            if (dx * dx + dy * dy).sqrt() > excl
                && dx.abs() < N as f64 / 2.0 && dy.abs() < N as f64 / 2.0 {
                sidelobe = sidelobe.max(beam[r * M + c].abs());
            }
        }
    }
    // Templates: (sigma_pix, peak_factor, T0, T1, T2, pf1, pf2) with
    // T_m = (PSF_m (*) G_sigma) / pf0. With w-correction the PSF depends
    // on source distance from phase centre (non-coplanar baselines
    // defocus off-axis sources), so templates are cached per radial bin
    // of q(r); without it there is a single bin at q=0.
    let scales: Vec<f64> = if inp.clean_mode > 0.5 {
        [0.0, 0.35, 0.7, 1.4, 2.8].iter().map(|k| k * fwhm_pix.min(12.0)).collect()
    } else {
        vec![0.0]
    };
    let w_correct = inp.w_correct > 0.5 && theta_b > 1e-4;
    // Template bins: (centre_x_beams, centre_y_beams, q). A-projection
    // needs 2-D position bins; w-correction alone needs radial q bins.
    let bins: Vec<(f64, f64, f64)> = if aproj.is_some() {
        // Finer bins when the ionospheric screen is being corrected:
        // phase varies on ~few-beam direction scales (isoplanatic patch).
        let centers_1d: &[f64] = if inp.iono_correct > 0.5 {
            &[-10.0, -7.5, -5.0, -2.5, 0.0, 2.5, 5.0, 7.5, 10.0]
        } else {
            &[-10.0, -5.0, 0.0, 5.0, 10.0]
        };
        let mut v = Vec::new();
        for &cy in centers_1d {
            for &cx in centers_1d {
                let r = (cx * cx + cy * cy).sqrt();
                v.push((cx, cy, if w_correct { q_of_r(r, theta_b) } else { 0.0 }));
            }
        }
        v
    } else if w_correct {
        [0.0, 1.5, 3.0, 4.5, 6.0, 8.0, 10.0, 13.0]
            .iter().map(|&r| (0.0, 0.0, q_of_r(r, theta_b))).collect()
    } else {
        vec![(0.0, 0.0, 0.0)]
    };
    type Template = (f64, f64, Vec<f64>, Vec<f64>, Vec<f64>, f64, f64);
    let mut template_cache: Vec<Option<Template>> =
        (0..bins.len() * scales.len()).map(|_| None).collect();
    let make_template = |bin: (f64, f64, f64), sigma: f64,
                         vis_w: &[(f64, f64, f64, f64, f64, usize, usize, usize, usize)],
                         beam: &[f64], psf1: &[f64], psf2: &[f64]| -> Template {
        // PSF_m for a source at the bin centre: grid weights carry the
        // w-term phase exp(-2 pi i w q) and the A-projection factor
        // A_i A_j / mean-PB for that direction.
        let (cx, cy, q) = bin;
        let psf_m = |m: i32| -> Vec<f64> {
            if q.abs() < 1e-12 && aproj.is_none() {
                return match m { 0 => beam.to_vec(), 1 => psf1.to_vec(), _ => psf2.to_vec() };
            }
            let mut grid = vec![0.0f64; 2 * M * M];
            for &(u, v, w, x, wt, ai, aj, step, pt) in vis_w {
                let mut coeff = wt * x.powi(m);
                let mut dphi = 0.0;
                if let Some(ap) = aproj {
                    coeff *= ap.factor(ai, aj, step, pt, cx, cy, 1.0 + x);
                    dphi = ap.iono_phase(aj, step, cx, cy, 1.0 + x)
                        - ap.iono_phase(ai, step, cx, cy, 1.0 + x);
                }
                let phz = -2.0 * PI * w * q + dphi;
                let (cr, ci) = (coeff * phz.cos(), coeff * phz.sin());
                let iu = cell(u).rem_euclid(M as i32) as usize;
                let iv = cell(v).rem_euclid(M as i32) as usize;
                let idx = iv * M + iu;
                grid[2 * idx] += cr;
                grid[2 * idx + 1] += ci;
                let iu2 = cell(-u).rem_euclid(M as i32) as usize;
                let iv2 = cell(-v).rem_euclid(M as i32) as usize;
                let idx2 = iv2 * M + iu2;
                grid[2 * idx2] += cr;
                grid[2 * idx2 + 1] -= ci;
            }
            let mut img = ifft2_image(&grid);
            for val in img.iter_mut() { *val /= wsum * bpeak; }
            img
        };
        let c0 = convolve_gauss(&psf_m(0), sigma);
        let pf0 = c0[(M / 2) * M + M / 2].max(1e-6);
        let (t1, pf1, t2, pf2) = if multi_freq {
            let c1 = convolve_gauss(&psf_m(1), sigma);
            let c2 = convolve_gauss(&psf_m(2), sigma);
            let pf1 = c1[(M / 2) * M + M / 2];
            let pf2 = c2[(M / 2) * M + M / 2];
            (c1.iter().map(|x| x / pf0).collect::<Vec<_>>(), pf1,
             c2.iter().map(|x| x / pf0).collect::<Vec<_>>(), pf2)
        } else {
            (Vec::new(), 0.0, Vec::new(), 0.0)
        };
        let t0: Vec<f64> = c0.iter().map(|x| x / pf0).collect();
        (sigma, pf0, t0, t1, t2, pf1, pf2)
    };
    // CLEAN minor cycle.
    let dirty_peak = dirty.iter().cloned().fold(f64::MIN, f64::max);
    let threshold = (3.0 * sigma_img).max(0.01 * dirty_peak.abs());
    let mut residual = dirty.clone();
    let mut residual1 = dirty1.clone();
    let mut components: Vec<(usize, usize, f64, f64, f64)> = Vec::new();
    let max_iter = inp.clean_iter.clamp(0.0, 5000.0) as usize;
    let gain = inp.clean_gain.clamp(0.01, 1.0);
    let lo = M / 2 - N / 2 + 8;
    let hi = M / 2 + N / 2 - 8;
    let mut iter_done = 0usize;
    // Least-squares amplitude of a template at (bx,by) in an image.
    let ls_amp = |img: &[f64], t: &[f64], bx: usize, by: usize, rad: i32| -> (f64, f64) {
        let (mut num, mut den) = (0.0, 0.0);
        for dy in -rad..=rad {
            let r = by as i32 + dy;
            let br = M as i32 / 2 + dy;
            if r < 0 || r >= M as i32 || br < 0 || br >= M as i32 { continue; }
            for dx in -rad..=rad {
                let c = bx as i32 + dx;
                let bc = M as i32 / 2 + dx;
                if c < 0 || c >= M as i32 || bc < 0 || bc >= M as i32 { continue; }
                let tv = t[br as usize * M + bc as usize];
                num += img[r as usize * M + c as usize] * tv;
                den += tv * tv;
            }
        }
        if den > 1e-12 { (num / den, den) } else { (0.0, 0.0) }
    };
    for _ in 0..max_iter {
        let (mut best, mut bx, mut by) = (0.0f64, M / 2, M / 2);
        for r in lo..hi {
            for c in lo..hi {
                let a = residual[r * M + c].abs();
                if a > best { best = a; bx = c; by = r; }
            }
        }
        if best < threshold { break; }
        // Divergence guard: mismatched DD templates (bin edges, deep
        // cleaning) can amplify instead of subtract. Stop rather than
        // run away to unphysical fluxes.
        if iter_done > 20 && best > 3.0 * dirty_peak.abs() { break; }
        // Radial w-term bin for this component position.
        let bin = if bins.len() > 1 {
            let x_beams = (bx as f64 - M as f64 / 2.0) * dl;
            let y_beams = (by as f64 - M as f64 / 2.0) * dl;
            if aproj.is_some() {
                bins.iter().enumerate()
                    .min_by(|a, b| {
                        let da = (a.1.0 - x_beams).powi(2) + (a.1.1 - y_beams).powi(2);
                        let db = (b.1.0 - x_beams).powi(2) + (b.1.1 - y_beams).powi(2);
                        da.partial_cmp(&db).unwrap()
                    })
                    .map(|(i, _)| i).unwrap_or(0)
            } else {
                let q = q_of_r((x_beams * x_beams + y_beams * y_beams).sqrt(), theta_b);
                bins.iter().enumerate()
                    .min_by(|a, b| (a.1.2 - q).abs().partial_cmp(&(b.1.2 - q).abs()).unwrap())
                    .map(|(i, _)| i).unwrap_or(0)
            }
        } else { 0 };
        for si in 0..scales.len() {
            let idx = bin * scales.len() + si;
            if template_cache[idx].is_none() {
                template_cache[idx] = Some(make_template(
                    bins[bin], scales[si], &vis_w, &beam, &psf1, &psf2));
            }
        }
        // Choose the scale explaining the most residual energy at the peak,
        // with a mild bias toward larger scales (Cornwell scale bias).
        let mut chosen = 0usize;
        let mut amp = residual[by * M + bx];
        if scales.len() > 1 {
            let mut best_score = f64::MIN;
            for si in 0..scales.len() {
                let (sigma, _pf0, t0, _, _, _, _) =
                    template_cache[bin * scales.len() + si].as_ref().unwrap();
                let rad = (3.0 * (sigma + fwhm_pix)).ceil() as i32;
                let rad = rad.clamp(6, 64);
                let (a, den) = ls_amp(&residual, t0, bx, by, rad);
                let bias = 1.0 + 0.1 * (1.0 + sigma / fwhm_pix.max(1.0)).ln();
                let score = a * a * den * bias;
                if score > best_score {
                    best_score = score;
                    chosen = si;
                    amp = a;
                }
            }
        }
        let (sigma, pf0, t0, t1, t2, pf1, pf2) =
            template_cache[bin * scales.len() + chosen].as_ref().unwrap();
        let (sigma, pf0, pf1, pf2) = (*sigma, *pf0, *pf1, *pf2);
        // Spectral index of this component from the Taylor residual.
        let alpha_c = if multi_freq && pf2.abs() > 1e-4 && amp.abs() > 1e-9 {
            let rad = (3.0 * (sigma + fwhm_pix)).ceil() as i32;
            let (amp1, _) = ls_amp(&residual1, t0, bx, by, rad.clamp(6, 64));
            ((amp1 * pf0 / amp - pf1) / pf2).clamp(-2.5, 1.5)
        } else {
            0.0
        };
        let flux = gain * amp / pf0;
        components.push((bx, by, flux, sigma, alpha_c));
        // Subtract templates (full field: truncation diverges on fringe
        // beams, decision D9).
        let sub = gain * amp;
        let r_lo = (by as i32 - M as i32 / 2).max(0) as usize;
        let r_hi = (by as i32 + M as i32 / 2).min(M as i32) as usize;
        let c_lo = (bx as i32 - M as i32 / 2).max(0) as usize;
        let c_hi = (bx as i32 + M as i32 / 2).min(M as i32) as usize;
        for r in r_lo..r_hi {
            let br = (r as i32 - by as i32 + M as i32 / 2) as usize;
            for c in c_lo..c_hi {
                let bc = (c as i32 - bx as i32 + M as i32 / 2) as usize;
                let bi = br * M + bc;
                if multi_freq {
                    residual[r * M + c] -= sub * (t0[bi] + alpha_c * t1[bi]);
                    residual1[r * M + c] -= sub * (t1[bi] + alpha_c * t2[bi]);
                } else {
                    residual[r * M + c] -= sub * t0[bi];
                }
            }
        }
        iter_done += 1;
    }
    let recovered: f64 = components.iter().map(|c| c.2).sum();
    let sigma_x = (fwhm_x.min(28.0) / 2.3548).max(0.6);
    let sigma_y = (fwhm_y.min(28.0) / 2.3548).max(0.6);
    let mut clean = residual.clone();
    let mut stamps0 = vec![0.0f64; M * M];
    let mut stamps1 = vec![0.0f64; M * M];
    for &(bx, by, flux, sigma, alpha_c) in &components {
        let sx = (sigma_x.powi(2) + sigma.powi(2)).sqrt();
        let sy = (sigma_y.powi(2) + sigma.powi(2)).sqrt();
        let peak = flux * sigma_x * sigma_y / (sx * sy);
        stamp_gauss(&mut clean, bx as f64, by as f64, peak, sx, sy);
        stamp_gauss(&mut stamps0, bx as f64, by as f64, peak, sx, sy);
        stamp_gauss(&mut stamps1, bx as f64, by as f64, peak * alpha_c, sx, sy);
    }
    // Alpha map from restored components only, masked where I0 is faint.
    let peak0 = stamps0.iter().cloned().fold(0.0f64, f64::max);
    let mut alpha_img = vec![999.0f64; M * M];
    if multi_freq && peak0 > 0.0 {
        for n in 0..M * M {
            if stamps0[n] > 0.08 * peak0 {
                alpha_img[n] = (stamps1[n] / stamps0[n]).clamp(-2.5, 1.5);
            }
        }
    }
    let occupied = density.iter().filter(|&&d| d > 0.0).count() as f64;
    Imaging { beam, dirty, clean, residual, alpha_img, components, dirty_peak,
              iter_done, recovered, fwhm_x, fwhm_y, sidelobe, wsum, occupied }
}

fn pair_index(na: usize, i: usize, j: usize) -> usize {
    // i < j; visibilities are stored step-major, then i<j pairs.
    i * (na - 1) - (i * i - i) / 2 + (j - i - 1)
}

/// Closure phase / amplitude residuals against the true sky.
/// Antenna-based gains cancel exactly in these quantities, so with only
/// calibration errors present the residuals stay at the thermal-noise
/// level no matter how large the phase errors are. Returns
/// (phase rms deg, amplitude rms %, triangles used).
fn closure_stats(vis: &[Vis], na: usize, steps: usize, nchan: usize) -> (f64, f64, f64) {
    if na < 3 { return (0.0, 0.0, 0.0); }
    let nbase = na * (na - 1) / 2;
    let get = |step: usize, i: usize, j: usize| -> &Vis {
        // Channel 0 of each (step, baseline); vis are step/pair/channel-major.
        &vis[(step * nbase + pair_index(na, i, j)) * nchan]
    };
    let step_stride = (steps / 13).max(1);
    let (mut sp, mut sa, mut count) = (0.0, 0.0, 0usize);
    let mut tri = 0usize;
    let total_tri = steps.div_ceil(step_stride) * na * (na - 1) * (na - 2) / 6;
    let tri_stride = (total_tri / 4000).max(1);
    let mut step = 0;
    while step < steps {
        for i in 0..na {
            for j in i + 1..na {
                for k in j + 1..na {
                    tri += 1;
                    if tri % tri_stride != 0 { continue; }
                    let (a, b, c) = (get(step, i, j), get(step, j, k), get(step, i, k));
                    // Closure: Vij * Vjk * conj(Vik); gains cancel.
                    let closure = |x: &Vis, y: &Vis, z: &Vis, true_: bool| -> (f64, f64) {
                        let (xr, xi) = if true_ { (x.tre, x.tim) } else { (x.re, x.im) };
                        let (yr, yi) = if true_ { (y.tre, y.tim) } else { (y.re, y.im) };
                        let (zr, zi) = if true_ { (z.tre, z.tim) } else { (z.re, z.im) };
                        let pr = xr * yr - xi * yi;
                        let pi = xr * yi + xi * yr;
                        (pr * zr + pi * zi, pi * zr - pr * zi)
                    };
                    let (or, oi) = closure(a, b, c, false);
                    let (tr, ti) = closure(a, b, c, true);
                    let t_amp = (tr * tr + ti * ti).sqrt();
                    if t_amp < 1e-4 { continue; }
                    let mut dphi = oi.atan2(or) - ti.atan2(tr);
                    while dphi > PI { dphi -= 2.0 * PI; }
                    while dphi < -PI { dphi += 2.0 * PI; }
                    sp += dphi * dphi;
                    count += 1;
                }
            }
        }
        step += step_stride;
    }
    // Closure amplitudes need quadruples: |Vij||Vkl| / (|Vik||Vjl|),
    // in which every antenna gain magnitude appears once top and bottom.
    let mut count_a = 0usize;
    if na >= 4 {
        let mut quad = 0usize;
        let total_quad = steps.div_ceil(step_stride)
            * na * (na - 1) * (na - 2) * (na - 3) / 24;
        let quad_stride = (total_quad / 4000).max(1);
        let mut step = 0;
        while step < steps {
            for i in 0..na {
                for j in i + 1..na {
                    for k in j + 1..na {
                        for l in k + 1..na {
                            quad += 1;
                            if quad % quad_stride != 0 { continue; }
                            let amp = |v: &Vis, t: bool| {
                                let (r, im) = if t { (v.tre, v.tim) } else { (v.re, v.im) };
                                (r * r + im * im).sqrt()
                            };
                            let (a, b, c, d) = (get(step, i, j), get(step, k, l),
                                                get(step, i, k), get(step, j, l));
                            let den_t = amp(c, true) * amp(d, true);
                            if den_t < 1e-3 { continue; }
                            let obs = amp(a, false) * amp(b, false)
                                / (amp(c, false) * amp(d, false)).max(1e-12);
                            let tru = amp(a, true) * amp(b, true) / den_t;
                            if tru < 1e-3 { continue; }
                            let ratio = obs / tru - 1.0;
                            sa += ratio * ratio;
                            count_a += 1;
                        }
                    }
                }
            }
            step += step_stride;
        }
    }
    if count == 0 { return (0.0, 0.0, 0.0); }
    ((sp / count as f64).sqrt().to_degrees(),
     if count_a > 0 { (sa / count_a as f64).sqrt() * 100.0 } else { 0.0 },
     count as f64)
}

/// One self-calibration round: build model visibilities from CLEAN
/// components, solve antenna gains per solution interval (Stefcal-style
/// alternating least squares for Vobs = g_i conj(g_j) Vmodel), and divide
/// them out. Returns (residual gain phase rms deg, gain amp rms %).
fn selfcal_correct(
    vis: &mut [Vis],
    components: &[(usize, usize, f64, f64, f64)],
    dl: f64,
    theta_b: f64,
    aproj: &AProj,
    na: usize,
    steps: usize,
    solint: usize,
    amp_mode: bool,
) -> (f64, f64) {
    // Aggregate components per pixel, keep the strongest 400.
    let mut agg: std::collections::BTreeMap<(usize, usize, i32, i32), f64> = Default::default();
    for &(bx, by, flux, sigma, alpha_c) in components {
        *agg.entry((bx, by, (sigma * 2.0).round() as i32,
                    (alpha_c * 4.0).round() as i32)).or_insert(0.0) += flux;
    }
    // (x_beams, y_beams, flux, sigma_beams, alpha)
    let mut model: Vec<(f64, f64, f64, f64, f64)> = agg
        .into_iter()
        .map(|((bx, by, sig2, alp4), f)| ((bx as f64 - M as f64 / 2.0) * dl,
                              (by as f64 - M as f64 / 2.0) * dl, f,
                              sig2 as f64 / 2.0 * dl, alp4 as f64 / 4.0))
        .collect();
    model.sort_by(|a, b| b.2.abs().partial_cmp(&a.2.abs()).unwrap());
    model.truncate(400);
    if model.is_empty() || na < 2 { return (0.0, 0.0); }
    // Model visibilities.
    let vm: Vec<(f64, f64)> = vis
        .iter()
        .map(|v| {
            let (mut re, mut im) = (0.0, 0.0);
            for &(x, y, f, sig, alp) in &model {
                let damp = (-2.0 * PI * PI * sig * sig * (v.u * v.u + v.v * v.v)).exp();
                let fk = f * (1.0 + v.x).powf(alp) * damp
                    * aproj.factor(v.i, v.j, v.step, v.pt, x, y, 1.0 + v.x);
                let phz = -2.0 * PI * (v.u * x + v.v * y
                    + v.w * q_of_r((x * x + y * y).sqrt(), theta_b));
                re += fk * phz.cos();
                im += fk * phz.sin();
            }
            (re, im)
        })
        .collect();
    let solint = solint.max(1);
    let mut all_gains: Vec<(f64, f64)> = Vec::new();
    let mut interval_start = 0;
    while interval_start < steps {
        let interval_end = (interval_start + solint).min(steps);
        let idx: Vec<usize> = vis
            .iter()
            .enumerate()
            .filter(|(_, v)| !v.flagged && v.step >= interval_start && v.step < interval_end)
            .map(|(n, _)| n)
            .collect();
        // Stefcal iterations.
        let mut g = vec![(1.0f64, 0.0f64); na];
        for _ in 0..30 {
            let mut num = vec![(0.0f64, 0.0f64); na];
            let mut den = vec![0.0f64; na];
            for &n in &idx {
                let v = &vis[n];
                let (mr, mi) = vm[n];
                let (gi, gj) = (g[v.i], g[v.j]);
                // g_i update: num += g_j * conj(Vm) * Vobs
                let (ar, ai) = (gj.0 * mr + gj.1 * mi, gj.1 * mr - gj.0 * mi);
                num[v.i].0 += ar * v.re - ai * v.im;
                num[v.i].1 += ar * v.im + ai * v.re;
                den[v.i] += (gj.0 * gj.0 + gj.1 * gj.1) * (mr * mr + mi * mi);
                // g_j update: num += g_i * Vm * conj(Vobs)
                let (br, bi) = (gi.0 * mr - gi.1 * mi, gi.0 * mi + gi.1 * mr);
                num[v.j].0 += br * v.re + bi * v.im;
                num[v.j].1 += bi * v.re - br * v.im;
                den[v.j] += (gi.0 * gi.0 + gi.1 * gi.1) * (mr * mr + mi * mi);
            }
            for a in 0..na {
                if den[a] > 1e-12 {
                    g[a] = (num[a].0 / den[a], num[a].1 / den[a]);
                }
                if !amp_mode {
                    let m = (g[a].0 * g[a].0 + g[a].1 * g[a].1).sqrt().max(1e-12);
                    g[a] = (g[a].0 / m, g[a].1 / m);
                }
            }
            // Fix the degenerate reference phase on antenna 0.
            let (r0, i0) = g[0];
            let m0 = (r0 * r0 + i0 * i0).sqrt().max(1e-12);
            let (cr, ci) = (r0 / m0, -i0 / m0); // conj phase factor
            for a in 0..na {
                g[a] = (g[a].0 * cr - g[a].1 * ci, g[a].0 * ci + g[a].1 * cr);
            }
            if amp_mode {
                // Fix degenerate overall amplitude scale.
                let mean_log: f64 = g.iter()
                    .map(|x| (x.0 * x.0 + x.1 * x.1).sqrt().max(1e-12).ln())
                    .sum::<f64>() / na as f64;
                let scale = (-mean_log).exp();
                for a in 0..na { g[a] = (g[a].0 * scale, g[a].1 * scale); }
            }
        }
        // Apply: Vcorr = Vobs / (g_i conj(g_j)).
        for &n in &idx {
            let (gi, gj) = (g[vis[n].i], g[vis[n].j]);
            let dr = gi.0 * gj.0 + gi.1 * gj.1;
            let di = gi.1 * gj.0 - gi.0 * gj.1;
            let dd = (dr * dr + di * di).max(1e-12);
            let (re, im) = (vis[n].re, vis[n].im);
            vis[n].re = (re * dr + im * di) / dd;
            vis[n].im = (im * dr - re * di) / dd;
        }
        all_gains.extend(g.iter().cloned());
        interval_start = interval_end;
    }
    if all_gains.is_empty() { return (0.0, 0.0); }
    let phase_rms = (all_gains.iter()
        .map(|x| x.1.atan2(x.0).powi(2)).sum::<f64>() / all_gains.len() as f64)
        .sqrt().to_degrees();
    let amp_rms = (all_gains.iter()
        .map(|x| ((x.0 * x.0 + x.1 * x.1).sqrt() - 1.0).powi(2)).sum::<f64>()
        / all_gains.len() as f64).sqrt() * 100.0;
    (phase_rms, amp_rms)
}

/// Facet centres: 5x5 grid, -10..10 beams in 5-beam steps.
pub fn facet_index(x: f64, y: f64) -> usize {
    let ix = ((x + 10.0) / 5.0).round().clamp(0.0, 4.0) as usize;
    let iy = ((y + 10.0) / 5.0).round().clamp(0.0, 4.0) as usize;
    iy * 5 + ix
}

/// Facet calibration: estimate per-antenna ionospheric phases per
/// facet from the data itself. Model = aggregated CLEAN components
/// from an uncorrected first pass. For each facet, other facets'
/// model (with current phase estimates) is peeled from the
/// visibilities, then antenna phases toward this facet are solved by
/// iterative weighted phasor averaging (phase scaled to f0 via the
/// dispersive 1/nu law). Two peeling rounds. Returns (estimates
/// [facet][antenna], rms error vs true screen in degrees, using the
/// step-averaged true phase per facet/antenna).
fn estimate_facet_phases(
    vis: &[Vis], components: &[(usize, usize, f64, f64, f64)],
    dl: f64, theta_b: f64, aproj: &AProj, na: usize, steps: usize,
) -> (Vec<Vec<Vec<f64>>>, f64) {
    // Aggregate model like self-calibration.
    let mut agg: std::collections::BTreeMap<(usize, usize, i32, i32), f64> = Default::default();
    for &(bx, by, flux, sigma, alpha_c) in components {
        *agg.entry((bx, by, (sigma * 2.0).round() as i32,
                    (alpha_c * 4.0).round() as i32)).or_insert(0.0) += flux;
    }
    let mut model: Vec<(f64, f64, f64, f64, f64)> = agg.into_iter()
        .map(|((bx, by, sig2, alp4), f)| ((bx as f64 - M as f64 / 2.0) * dl,
                              (by as f64 - M as f64 / 2.0) * dl, f,
                              sig2 as f64 / 2.0 * dl, alp4 as f64 / 4.0))
        .collect();
    model.sort_by(|a, b| b.2.abs().partial_cmp(&a.2.abs()).unwrap());
    model.truncate(300);
    let nblocks = 6usize;
    let mut est = vec![vec![vec![0.0; na]; nblocks]; 25];
    if model.is_empty() { return (est, 0.0); }
    // Per-visibility per-facet model visibilities (no iono phase).
    let vm_facet: Vec<Vec<(f64, f64)>> = vis.iter().map(|v| {
        let mut per = vec![(0.0, 0.0); 25];
        for &(x, y, f, sig, alp) in &model {
            let damp = (-2.0 * PI * PI * sig * sig * (v.u * v.u + v.v * v.v)).exp();
            let fk = f * (1.0 + v.x).powf(alp) * damp
                * aproj.factor(v.i, v.j, v.step, v.pt, x, y, 1.0 + v.x);
            let phz = -2.0 * PI * (v.u * x + v.v * y
                + v.w * q_of_r((x * x + y * y).sqrt(), theta_b));
            let e = &mut per[facet_index(x, y)];
            e.0 += fk * phz.cos();
            e.1 += fk * phz.sin();
        }
        per
    }).collect();
    for _round in 0..2 {
        for facet in 0..25 {
            // Skip facets with negligible model flux.
            let flux: f64 = model.iter()
                .filter(|c| facet_index(c.0, c.1) == facet)
                .map(|c| c.2.abs()).sum();
            if flux < 0.02 { continue; }
            // Peeled residual + facet model per visibility.
            let resid: Vec<(f64, f64, f64, f64)> = vis.iter().enumerate().map(|(n, v)| {
                let (mut re, mut im) = (v.re, v.im);
                for f2 in 0..25 {
                    if f2 == facet { continue; }
                    let (mr, mi) = vm_facet[n][f2];
                    if mr == 0.0 && mi == 0.0 { continue; }
                    let blk = (v.step * nblocks / steps.max(1)).min(nblocks - 1);
                    let dphi = (est[f2][blk][v.j] - est[f2][blk][v.i]) / (1.0 + v.x);
                    let (c, s) = (dphi.cos(), dphi.sin());
                    re -= mr * c - mi * s;
                    im -= mr * s + mi * c;
                }
                let (mr, mi) = vm_facet[n][facet];
                (re, im, mr, mi)
            }).collect();
            // Iterative phasor averaging per time block (screen drifts).
            for blk in 0..nblocks {
            let mut phi = est[facet][blk].clone();
            for _ in 0..25 {
                let mut sums = vec![(0.0f64, 0.0f64); na];
                for (n, v) in vis.iter().enumerate() {
                    if (v.step * nblocks / steps.max(1)).min(nblocks - 1) != blk { continue; }
                    let (re, im, mr, mi) = resid[n];
                    let w = mr * mr + mi * mi;
                    if w < 1e-9 || v.flagged { continue; }
                    // delta = arg(Vresid / Vmodel) = (phi_j-phi_i)/fac
                    let dr = re * mr + im * mi;
                    let di = im * mr - re * mi;
                    let delta = di.atan2(dr) * (1.0 + v.x);
                    // Antenna i: phi_i = phi_j - delta; j: phi_j = phi_i + delta.
                    let ai_ang = phi[v.j] - delta;
                    sums[v.i].0 += w * ai_ang.cos();
                    sums[v.i].1 += w * ai_ang.sin();
                    let aj_ang = phi[v.i] + delta;
                    sums[v.j].0 += w * aj_ang.cos();
                    sums[v.j].1 += w * aj_ang.sin();
                }
                for a in 0..na {
                    if sums[a].0 != 0.0 || sums[a].1 != 0.0 {
                        phi[a] = sums[a].1.atan2(sums[a].0);
                    }
                }
                // Reference: mean phase zero (degenerate overall phase).
                let mean = phi.iter().sum::<f64>() / na as f64;
                for p in phi.iter_mut() { *p -= mean; }
            }
            est[facet][blk] = phi;
            }
        }
    }
    // Error vs step-averaged true screen, per facet with flux.
    let (mut se, mut cnt) = (0.0, 0usize);
    for facet in 0..25 {
        let flux: f64 = model.iter()
            .filter(|c| facet_index(c.0, c.1) == facet)
            .map(|c| c.2.abs()).sum();
        if flux < 0.02 { continue; }
        let cx = -10.0 + 5.0 * (facet % 5) as f64;
        let cy = -10.0 + 5.0 * (facet / 5) as f64;
        for blk in 0..nblocks {
        let st0 = blk * steps.max(1) / nblocks;
        let st1 = ((blk + 1) * steps.max(1) / nblocks).max(st0 + 1);
        let mut true_phi: Vec<f64> = (0..na).map(|a| {
            (st0..st1).map(|st| aproj.iono_phase(a, st, cx, cy, 1.0))
                .sum::<f64>() / (st1 - st0) as f64
        }).collect();
        let mean = true_phi.iter().sum::<f64>() / na as f64;
        for p in true_phi.iter_mut() { *p -= mean; }
        // Baseline-difference error (wrap- and reference-safe).
        for a in 0..na { for b in (a + 1)..na {
            let mut d = (est[facet][blk][b] - est[facet][blk][a])
                - (true_phi[b] - true_phi[a]);
            while d > PI { d -= 2.0 * PI; }
            while d < -PI { d += 2.0 * PI; }
            se += d * d;
            cnt += 1;
        } }
        }
    }
    let err_deg = if cnt > 0 { (se / cnt as f64).sqrt().to_degrees() } else { 0.0 };
    (est, err_deg)
}

pub fn simulate_radio(inp: &RadioInput) -> RadioResult {
    let (mut antennas, _lat0, dish) = array_layout(inp.array);
    let mut rng = Rng::new(inp.seed as u64);
    // Drop antennas (keep at least 2).
    if inp.missing_frac > 0.01 && antennas.len() > 2 {
        let keep = ((antennas.len() as f64) * (1.0 - inp.missing_frac.clamp(0.0, 0.9)))
            .round()
            .max(2.0) as usize;
        let mut idx: Vec<usize> = (0..antennas.len()).collect();
        for i in (1..idx.len()).rev() {
            let j = (rng.unit() * (i + 1) as f64) as usize;
            idx.swap(i, j);
        }
        idx.truncate(keep);
        idx.sort_unstable();
        antennas = idx.iter().map(|&i| antennas[i]).collect();
    }
    let na = antennas.len();
    let dec = inp.dec_deg.to_radians();
    let lat = inp.lat_deg.to_radians();
    let lambda = C_LIGHT / (inp.freq_ghz.max(0.01) * 1e9);
    let bmax_m = inp.baseline_km.max(0.001) * 1000.0;
    let theta_rad = lambda / bmax_m;
    let theta_arcsec = theta_rad * 206_265.0;
    // Primary beam FWHM in synthesized beams: (lambda/D) / (lambda/Bmax).
    let pb_beams = if inp.pb_beams > 0.5 { inp.pb_beams } else { bmax_m / dish };
    // Wide-field scenario: field_deg sets the synthesized beam size in
    // radians (image width / beams across), making the w-term phase
    // w*(sqrt(1-l^2-m^2)-1) significant. 0 = physical theta (negligible).
    let dl0 = inp.dl_beams.clamp(0.05, 0.8);
    let theta_b = if inp.field_deg > 0.1 {
        inp.field_deg.to_radians() / (N as f64 * dl0)
    } else {
        theta_rad
    };
    let comps = sky_components(inp.sky, inp.sep_beams);
    // Mosaic pointing centres (1x1 = single pointing at phase centre).
    let side = inp.mosaic_side.round().clamp(1.0, 5.0) as usize;
    let spacing = inp.mosaic_spacing.clamp(0.1, 1.5) * pb_beams;
    let centers: Vec<(f64, f64)> = (0..side).flat_map(|iy| {
        (0..side).map(move |ix| {
            ((ix as f64 - (side - 1) as f64 / 2.0) * spacing,
             (iy as f64 - (side - 1) as f64 / 2.0) * spacing)
        })
    }).collect();
    let sens = |x: f64, y: f64| -> f64 {
        centers.iter().map(|&(cx, cy)| {
            let d2 = (x - cx).powi(2) + (y - cy).powi(2);
            (-8.0 * (2.0f64).ln() * d2 / pb_beams.powi(2)).exp()
        }).sum::<f64>().sqrt()
    };
    // Effective (mosaic-sensitivity attenuated) components.
    let eff: Vec<SkyComp> = comps
        .iter()
        .map(|&(x, y, f, s, a, pf, chi, rm, vf)| {
            (x, y, f * sens(x, y), s, a, pf, chi, rm, vf)
        })
        .collect();
    let true_flux: f64 = eff.iter().map(|c| c.2).sum();
    let alpha_true = if true_flux > 0.0 {
        eff.iter().map(|c| c.2 * c.4).sum::<f64>() / true_flux
    } else { 0.0 };

    // Time steps.
    let hours = inp.hours.clamp(0.0, 12.0);
    let steps = if hours < 0.05 {
        1
    } else {
        ((hours * 6.0).round() as usize).clamp(5, 49)
    };
    let t_step = if hours < 0.05 {
        60.0
    } else {
        hours * 3600.0 / steps as f64
    };
    let sigma_vis = inp.sefd_jy / (2.0 * inp.bw_mhz.max(0.1) * 1e6 * t_step).sqrt();
    // Frequency channels for multi-frequency synthesis: uv scales with
    // frequency (bandwidth synthesis fills the uv plane radially) and
    // component fluxes follow S0 (nu/f0)^alpha.
    let nchan = inp.nchan.round().clamp(1.0, 8.0) as usize;
    let bw_frac = inp.bw_frac.clamp(0.0, 1.2);
    let chan_fac: Vec<f64> = if nchan == 1 {
        vec![1.0]
    } else {
        (0..nchan).map(|k| 1.0 - bw_frac / 2.0 + bw_frac * k as f64 / (nchan - 1) as f64).collect()
    };
    let npt = centers.len() as f64;
    let sigma_chan = sigma_vis * (nchan as f64).sqrt() * npt.sqrt();

    // Direction-dependent primary beam: per-antenna pointing offsets
    // (separate RNG so default noise sequence is unchanged), rotating
    // with parallactic angle over the track.
    let aproj = {
        let mut prng = Rng::new(1234);
        let sig = inp.pointing_pct / 100.0 * pb_beams;
        let offsets: Vec<(f64, f64)> = (0..na)
            .map(|_| (sig * prng.gauss(), sig * prng.gauss())).collect();
        let q_ang: Vec<f64> = (0..steps).map(|step| {
            let ha = if steps == 1 { 0.0 } else {
                (-hours / 2.0 + hours * step as f64 / (steps - 1) as f64)
                    * 15.0f64.to_radians()
            };
            ha.sin().atan2(lat.tan() * dec.cos() - dec.sin() * ha.cos())
        }).collect();
        // Kolmogorov screen modes: amplitude ~ k^-11/6 (phase PSD
        // ~ k^-11/3), normalised to unit variance. Separate RNG.
        let mut irng = Rng::new(777);
        let mut modes: Vec<(f64, f64, f64, f64)> = Vec::new();
        let mut var = 0.0;
        for m in 0..28 {
            let k = 0.5 * (16.0f64).powf(m as f64 / 27.0);
            let ang = irng.unit() * 2.0 * PI;
            let amp = k.powf(-11.0 / 6.0);
            var += amp * amp / 2.0;
            modes.push((k * ang.cos(), k * ang.sin(), amp,
                        irng.unit() * 2.0 * PI));
        }
        let norm = var.sqrt();
        for m in modes.iter_mut() { m.2 /= norm; }
        AProj { offsets, q_ang, pb: pb_beams, centers: centers.clone(),
                iono_modes: modes, ant_pos: antennas.clone(),
                iono_rms: inp.iono_deg.max(0.0).to_radians(),
                iono_est: None, iono_est_steps: 1 }
    };
    // Collect visibilities in beam units, with antenna/time identity.
    // Bandpass: per-antenna ripple + delay (seeded, separate RNG).
    let mut brng = Rng::new(4242);
    let bp_delay: Vec<f64> = (0..na).map(|_| inp.delay_ns * brng.gauss()).collect();
    let bp_rip: Vec<(f64,f64,f64)> = (0..na).map(|_|
        (inp.bp_pct/100.0*brng.gauss(), 2.0*PI*brng.unit(), brng.gauss()*30.0)).collect();
    let bp_gain = |ant: usize, fac: f64| -> (f64, f64) {
        // (amplitude, phase rad) at channel factor fac
        let (rip, ph0, ph_slope) = bp_rip[ant];
        let amp = 1.0 + rip * (2.0*PI*(fac-1.0)*3.0 + ph0).sin();
        let phase = 2.0*PI*inp.freq_ghz*fac*bp_delay[ant]
            + (inp.bp_pct/100.0)*ph_slope*(fac-1.0);
        (amp, phase)
    };
    let phase_sig = inp.phase_err_deg.to_radians();
    let amp_sig = inp.amp_err_pct / 100.0;
    let mut vis: Vec<Vis> = Vec::new();
    // Stokes Q/U/V visibilities, parallel to `vis`.
    let mut vis_q: Vec<Vis> = Vec::new();
    let mut vis_u: Vec<Vis> = Vec::new();
    let mut vis_v: Vec<Vis> = Vec::new();
    let mut umax = 0.0f64;
    for pt in 0..centers.len() {
    for step in 0..steps {
        let ha = if steps == 1 {
            0.0
        } else {
            (-hours / 2.0 + hours * step as f64 / (steps - 1) as f64) * 15.0f64.to_radians()
        };
        let ph: Vec<f64> = (0..na).map(|_| phase_sig * rng.gauss()).collect();
        let am: Vec<f64> = (0..na).map(|_| 1.0 + amp_sig * rng.gauss()).collect();
        for i in 0..na {
            for j in i + 1..na {
                let be = antennas[j].0 - antennas[i].0;
                let bn = antennas[j].1 - antennas[i].1;
                let (u0, v0, w0) = uvw(be, bn, ha, dec, lat);
                // Antenna-based errors shared across channels (bandpass
                // assumed calibrated); thermal noise per channel.
                let dphi = ph[j] - ph[i];
                let gain = am[i] * am[j];
                let (c, sn) = (dphi.cos(), dphi.sin());
                for (chan, &fac) in chan_fac.iter().enumerate() {
                    let (u, v) = (u0 * fac, v0 * fac);
                    umax = umax.max((u * u + v * v).sqrt());
                    let (mut re, mut im) = (0.0, 0.0);
                    let (mut qre, mut qim, mut ure, mut uim, mut vre, mut vim)
                        = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                    let lam2 = (lambda / fac).powi(2);
                    for &(x, y, f, s_, a, pf, chi0, rm_c, vf) in &eff {
                        let damp = if s_ > 0.0 {
                            (-2.0 * PI * PI * s_ * s_ * (u * u + v * v)).exp()
                        } else {
                            1.0
                        };
                        // Spectral index + per-antenna primary beams:
                        // fk = true flux * A_i A_j (eff flux f is already
                        // attenuated by the mean PB at f0, so divide it out).
                        let att0 = aproj.sensitivity(x, y, 1.0);
                        let fk = f / att0 * fac.powf(a) * damp
                            * aproj.voltage(i, step, pt, x, y, fac)
                            * aproj.voltage(j, step, pt, x, y, fac);
                        let phz = -2.0 * PI * (u * x + v * y
                            + w0 * fac * q_of_r((x * x + y * y).sqrt(), theta_b))
                            + aproj.iono_phase(j, step, x, y, fac)
                            - aproj.iono_phase(i, step, x, y, fac);
                        let (cp, sp) = (phz.cos(), phz.sin());
                        re += fk * cp;
                        im += fk * sp;
                        // Stokes Q/U: EVPA rotates with lambda^2 (Faraday).
                        let chi = chi0.to_radians()
                            + (rm_c + inp.rm_global) * lam2;
                        let pamp = (pf * inp.pol_scale).clamp(0.0, 1.0) * fk;
                        let qk = pamp * (2.0 * chi).cos();
                        let uk = pamp * (2.0 * chi).sin();
                        qre += qk * cp; qim += qk * sp;
                        ure += uk * cp; uim += uk * sp;
                        vre += vf * fk * cp; vim += vf * fk * sp;
                    }
                    // Instrumental leakage I -> Q/U (D-term, phase 40 deg).
                    let leak = inp.leakage_pct / 100.0;
                    qre += leak * 0.766 * re; qim += leak * 0.766 * im;
                    ure += leak * 0.643 * re; uim += leak * 0.643 * im;
                    let (bai, bpi) = bp_gain(i, fac);
                    let (baj, bpj) = bp_gain(j, fac);
                    let g2 = gain * bai * baj;
                    let dphi2 = dphi + bpj - bpi;
                    let (c2, sn2) = (dphi2.cos(), dphi2.sin());
                    let _ = (c, sn);
                    let obs = |tre: f64, tim: f64, rng: &mut Rng| {
                        (g2 * (tre * c2 - tim * sn2)
                            + sigma_chan / (2.0f64).sqrt() * rng.gauss(),
                         g2 * (tre * sn2 + tim * c2)
                            + sigma_chan / (2.0f64).sqrt() * rng.gauss())
                    };
                    let (re2, im2) = obs(re, im, &mut rng);
                    let (q2, qi2) = obs(qre, qim, &mut rng);
                    let (u2, ui2) = obs(ure, uim, &mut rng);
                    let (v2, vi2) = obs(vre, vim, &mut rng);
                    vis.push(Vis { u, v, re: re2, im: im2, tre: re, tim: im,
                                   i, j, step, pt, x: fac - 1.0, w: w0 * fac, chan, flagged: false });
                    vis_q.push(Vis { u, v, re: q2, im: qi2, tre: qre, tim: qim,
                                     i, j, step, pt, x: fac - 1.0, w: w0 * fac, chan, flagged: false });
                    vis_u.push(Vis { u, v, re: u2, im: ui2, tre: ure, tim: uim,
                                     i, j, step, pt, x: fac - 1.0, w: w0 * fac, chan, flagged: false });
                    vis_v.push(Vis { u, v, re: v2, im: vi2, tre: vre, tim: vim,
                                     i, j, step, pt, x: fac - 1.0, w: w0 * fac, chan, flagged: false });
                }
            }
        }
    }
    }
    // ---- RFI injection + flagging game ----
    // Narrowband transmitter in one channel (terrestrial direction,
    // fringe phase across baselines) + broadband impulsive bursts on
    // some time steps. Flagger: per-channel median/MAD sigma clip on
    // amplitudes, two passes (AOFlagger-lite). Flagged visibilities
    // are excluded from imaging/self-cal/facet solves.
    let mut flagged_frac = 0.0;
    if inp.rfi_level > 0.0 {
        let rfi_chan = if nchan > 1 { nchan / 3 } else { 0 };
        for v in vis.iter_mut() {
            if v.chan == rfi_chan {
                let phz = 2.0 * PI * (v.u * 18.0 - v.v * 13.0)
                    + v.step as f64 * 0.7;
                v.re += inp.rfi_level * phz.cos();
                v.im += inp.rfi_level * phz.sin();
            }
            if v.step % 7 == 3 {
                let phz = 2.0 * PI * (v.u * -25.0 + v.v * 9.0)
                    + v.chan as f64 * 1.3;
                v.re += 0.4 * inp.rfi_level * phz.cos();
                v.im += 0.4 * inp.rfi_level * phz.sin();
            }
        }
        if inp.rfi_flag > 0.5 {
            let thresh = inp.rfi_thresh.clamp(2.0, 20.0);
            // Strategy 1: whole-channel flag — a narrowband transmitter
            // raises its channel's median amplitude far above the rest.
            // Strategy 2: whole-step flag — impulsive bursts raise a
            // time step's median. Strategy 3: per-channel sigma clip.
            let median = |mut a: Vec<f64>| -> f64 {
                if a.is_empty() { return 0.0; }
                a.sort_by(|x, y| x.partial_cmp(y).unwrap());
                a[a.len() / 2]
            };
            let amp = |v: &Vis| (v.re * v.re + v.im * v.im).sqrt();
            let chan_med: Vec<f64> = (0..nchan).map(|ch| median(
                vis.iter().filter(|v| v.chan == ch).map(|v| amp(v)).collect()
            )).collect();
            let med_all = median(chan_med.clone());
            let mad_all = median(chan_med.iter()
                .map(|m| (m - med_all).abs()).collect()).max(0.02 * med_all);
            for ch in 0..nchan {
                if chan_med[ch] > med_all + thresh * 1.4826 * mad_all {
                    for v in vis.iter_mut() {
                        if v.chan == ch { v.flagged = true; }
                    }
                }
            }
            let step_med: Vec<f64> = (0..steps).map(|st| median(
                vis.iter().filter(|v| v.step == st && !v.flagged)
                    .map(|v| amp(v)).collect()
            )).collect();
            let med_s = median(step_med.clone());
            let mad_s = median(step_med.iter()
                .map(|m| (m - med_s).abs()).collect()).max(0.02 * med_s);
            for st in 0..steps {
                if step_med[st] > med_s + thresh * 1.4826 * mad_s {
                    for v in vis.iter_mut() {
                        if v.step == st { v.flagged = true; }
                    }
                }
            }
            for _pass in 0..2 {
                for ch in 0..nchan {
                    let mut amps: Vec<f64> = vis.iter()
                        .filter(|v| v.chan == ch && !v.flagged)
                        .map(|v| (v.re * v.re + v.im * v.im).sqrt())
                        .collect();
                    if amps.len() < 16 { continue; }
                    amps.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let med = amps[amps.len() / 2];
                    let mut dev: Vec<f64> = amps.iter()
                        .map(|a| (a - med).abs()).collect();
                    dev.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let mad = dev[dev.len() / 2].max(1e-6);
                    let cut = med + thresh * 1.4826 * mad;
                    for v in vis.iter_mut() {
                        if v.chan == ch
                            && (v.re * v.re + v.im * v.im).sqrt() > cut {
                            v.flagged = true;
                        }
                    }
                }
            }
            flagged_frac = vis.iter().filter(|v| v.flagged).count() as f64
                / vis.len().max(1) as f64;
        }
    }
    // Bandpass+delay calibration: per-channel antenna gains solved
    // against the true model (idealized calibrator scan), divided out.
    let mut bp_resid_deg = 0.0;
    if inp.bp_cal > 0.5 && (inp.bp_pct > 0.0 || inp.delay_ns > 0.0) {
        for chan in 0..nchan {
            let mut g: Vec<(f64,f64)> = vec![(1.0,0.0); na];
            for _ in 0..30 {
                for ant in 0..na {
                    let (mut nr, mut ni, mut den) = (0.0, 0.0, 0.0);
                    for v in vis.iter().filter(|v| v.chan==chan && !v.flagged
                        && (v.i==ant || v.j==ant)) {
                        // Vobs = g_i conj(g_j) Vtrue
                        let (other, flip) = if v.i==ant { (v.j,false) } else { (v.i,true) };
                        let (gr, gi) = g[other];
                        // model with other gain: flip? conj(g_other)*Vt : g_other*Vt then conj handled
                        let (mr, mi) = if flip {
                            // Vobs = g_other conj(g_ant) Vt -> conj(Vobs)=conj(g_other) g_ant conj(Vt)
                            (gr*v.tre + gi*v.tim, gr*v.tim - gi*v.tre) // conj(g)*Vt? placeholder replaced below
                        } else {
                            (gr*v.tre + gi*v.tim, -gr*v.tim + gi*v.tre)
                        };
                        let _ = (mr, mi);
                        // Direct: target t = Vobs / (other factor), solve g_ant
                        // i==ant: Vobs = g_ant * conj(g_j) Vt => g_ant = Vobs/(conj(g_j)Vt)
                        // j==ant: Vobs = g_i * conj(g_ant) Vt => conj(g_ant)=Vobs/(g_i Vt)
                        let (dr, di) = if flip {
                            (gr*v.tre - gi*v.tim, gr*v.tim + gi*v.tre) // g_i*Vt
                        } else {
                            (gr*v.tre + gi*v.tim, gr*v.tim - gi*v.tre) // conj(g_j)*Vt
                        };
                        let dd = dr*dr + di*di;
                        if dd < 1e-12 { continue; }
                        let (tr, ti) = ((v.re*dr + v.im*di)/dd, (v.im*dr - v.re*di)/dd);
                        let w = dd;
                        if flip { nr += tr*w; ni += -ti*w; } else { nr += tr*w; ni += ti*w; }
                        den += w;
                    }
                    if den > 0.0 { g[ant] = (nr/den, ni/den); }
                }
            }
            // residual phase vs true bp gain
            let fac = chan_fac[chan];
            let mut ds: Vec<f64> = Vec::new();
            for ant in 0..na {
                let (_, ph) = bp_gain(ant, fac);
                let est = (-g[ant].1).atan2(g[ant].0);
                let mut d = est - ph;
                while d > PI { d -= 2.0*PI; }
                while d < -PI { d += 2.0*PI; }
                ds.push(d);
            }
            // reference phase per channel is arbitrary: remove circular mean
            let (ms, mc) = ds.iter().fold((0.0,0.0), |(a,b),d| (a+d.sin(), b+d.cos()));
            let mean = ms.atan2(mc);
            let mut acc = 0.0;
            for d in &ds {
                let mut dd = d - mean;
                while dd > PI { dd -= 2.0*PI; }
                while dd < -PI { dd += 2.0*PI; }
                acc += dd*dd;
            }
            bp_resid_deg += (acc/na as f64).sqrt().to_degrees();
            for set in [&mut vis, &mut vis_q, &mut vis_u, &mut vis_v] {
                for v in set.iter_mut().filter(|v| v.chan==chan) {
                    let (gr, gi) = g[v.i];
                    let (hr, hi) = g[v.j];
                    // divide by g_i conj(g_j)
                    let (dr, di) = (gr*hr + gi*hi, gi*hr - gr*hi);
                    let dd = dr*dr + di*di;
                    if dd > 1e-12 {
                        let (r, im) = (v.re, v.im);
                        v.re = (r*dr + im*di)/dd;
                        v.im = (im*dr - r*di)/dd;
                    }
                }
            }
        }
        bp_resid_deg /= nchan.max(1) as f64;
    }
    let nvis = vis.len();

    // Image, then optionally self-calibrate: model from CLEAN components,
    // solve antenna gains, correct, re-image. Closure quantities are
    // measured before and after — they must not change (gains cancel).
    let dl = inp.dl_beams.clamp(0.05, 0.8);
    let du = 1.0 / (M as f64 * dl);
    let sigma_img = sigma_vis * npt.sqrt() / ((nvis / nchan).max(1) as f64).sqrt();
    let (closure_phase, closure_amp, n_closure) = closure_stats(&vis, na, steps, nchan);
    let facet_mode = inp.iono_correct > 1.5 && inp.iono_deg > 0.5;
    let mut aproj_img = aproj.clone();
    let mut facet_err_deg = 0.0;
    let aproj_corr = if inp.a_correct > 0.5 || centers.len() > 1 || inp.iono_correct > 0.5 { Some(&aproj) } else { None };
    let mut img = image_and_clean(&vis, inp, dl, sigma_img, theta_b,
        if facet_mode { None } else { aproj_corr });
    if facet_mode {
        // Estimate the screen from the uncorrected first-pass model,
        // then re-image with estimated-phase templates.
        // Two estimation rounds: the second uses the improved model
        // from the first corrected image (real facet calibration
        // iterates model and gains together).
        for _ in 0..2 {
            let (est, err) = estimate_facet_phases(
                &vis, &img.components, dl, theta_b, &aproj, na, steps);
            facet_err_deg = err;
            aproj_img.iono_est = Some(est);
            aproj_img.iono_est_steps = steps;
            img = image_and_clean(&vis, inp, dl, sigma_img, theta_b, Some(&aproj_img));
        }
    }
    let aproj_corr = if facet_mode { Some(&aproj_img) } else { aproj_corr };
    let peak_before = img.dirty_peak;
    let resid_before = {
        let c = crop(&img.residual);
        let mean = c.iter().sum::<f64>() / c.len() as f64;
        (c.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / c.len() as f64).sqrt()
    };
    let rounds = inp.selfcal_rounds.clamp(0.0, 8.0) as usize;
    let (mut gain_phase_rms, mut gain_amp_rms, mut rounds_done) = (0.0, 0.0, 0usize);
    for _ in 0..rounds {
        if img.components.is_empty() { break; }
        let (gp, ga) = selfcal_correct(
            &mut vis, &img.components, dl, theta_b, &aproj, na, steps,
            inp.solint_steps.clamp(1.0, 49.0) as usize,
            inp.selfcal_amp > 0.5,
        );
        gain_phase_rms = gp;
        gain_amp_rms = ga;
        rounds_done += 1;
        img = image_and_clean(&vis, inp, dl, sigma_img, theta_b, aproj_corr);
    }
    let (closure_phase_after, _, _) = closure_stats(&vis, na, steps, nchan);
    let Imaging { beam, dirty, clean, residual, alpha_img,
                  components: img_components,
                  dirty_peak, iter_done, recovered, fwhm_x, fwhm_y,
                  sidelobe, wsum, occupied } = img;
    let fwhm_pix = 0.5 * (fwhm_x + fwhm_y);
    let sigma_x = (fwhm_x.min(28.0) / 2.3548).max(0.6);
    let sigma_y = (fwhm_y.min(28.0) / 2.3548).max(0.6);
    let clean_sigma_pix = (fwhm_pix.min(24.0) / 2.3548).max(0.6);
    // Truth image: effective sky convolved with the clean beam.
    let mut truth = vec![0.0; M * M];
    for &(x, y, f, s_, _a, ..) in &eff {
        let cx = M as f64 / 2.0 + x / dl;
        let cy = M as f64 / 2.0 + y / dl;
        let sig_src = s_ / dl;
        let sx = (sigma_x.powi(2) + sig_src.powi(2)).sqrt();
        let sy = (sigma_y.powi(2) + sig_src.powi(2)).sqrt();
        let peak = f * sigma_x * sigma_y / (sx * sy);
        stamp_gauss(&mut truth, cx, cy, peak, sx, sy);
    }

    let stats = |img: &[f64]| {
        let peak = img.iter().cloned().fold(f64::MIN, f64::max);
        let mean = img.iter().sum::<f64>() / img.len() as f64;
        let rms = (img.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / img.len() as f64).sqrt();
        (peak, rms)
    };
    let (clean_peak, _) = stats(&crop(&clean));
    let (res_peak, res_rms) = stats(&crop(&residual));
    let (_, dirty_rms) = stats(&crop(&dirty));
    let cells_in_disc = PI * (umax / du).powi(2);
    let uv_fill = 1.0 - (-occupied / cells_in_disc.max(1.0)).exp();
    let coherence = (-phase_sig * phase_sig).exp();

    // Downsample uv points for display (keep both signs implicit in UI).
    let stride = (nvis / 4000).max(1);
    let uv: Vec<(f64, f64)> = vis
        .iter()
        .step_by(stride)
        .map(|v| (v.u, v.v))
        .collect();


    // Stokes Q/U/V imaging: same minor cycle, capped iterations. (Self-cal
    // gains are solved on I; Stokes visibilities are imaged uncorrected.)
    let mut inp_stokes = inp.clone();
    inp_stokes.clean_iter = inp.clean_iter.min(250.0);
    let img_q = image_and_clean(&vis_q, &inp_stokes, dl, sigma_img, theta_b, aproj_corr);
    let img_u = image_and_clean(&vis_u, &inp_stokes, dl, sigma_img, theta_b, aproj_corr);
    let img_v = image_and_clean(&vis_v, &inp_stokes, dl, sigma_img, theta_b, aproj_corr);
    let (q_img, u_img, v_img) = (img_q.clean, img_u.clean, img_v.clean);
    // Polarized intensity (debiased) and EVPA, masked where I is faint.
    let (_, q_rms) = stats(&crop(&img_q.residual));
    let mut pol_p = vec![0.0f64; M * M];
    let mut evpa = vec![999.0f64; M * M];
    for n in 0..M * M {
        let p2 = q_img[n] * q_img[n] + u_img[n] * u_img[n] - q_rms * q_rms;
        pol_p[n] = if p2 > 0.0 { p2.sqrt() } else { 0.0 };
        if clean[n] > 0.08 * clean_peak && pol_p[n] > 3.0 * q_rms {
            evpa[n] = 0.5 * u_img[n].atan2(q_img[n]).to_degrees();
        }
    }
    // Fractional polarization + EVPA at the I peak.
    let peak_idx = clean.iter().enumerate()
        .max_by(|a, b| a.1.partial_cmp(b.1).unwrap()).map(|(i, _)| i).unwrap_or(0);
    let pol_frac_peak = if clean[peak_idx] > 0.0 {
        pol_p[peak_idx] / clean[peak_idx]
    } else { 0.0 };
    let evpa_peak = 0.5 * u_img[peak_idx].atan2(q_img[peak_idx]).to_degrees();
    // Faraday RM synthesis: per-channel Q/U dirty values at the I peak,
    // F(phi) = sum_k P_k exp(-2i phi (lambda_k^2 - lambda0^2)).
    let dirty_at = |set: &[Vis], fac: f64| -> f64 {
        let mut grid = vec![0.0f64; 2 * M * M];
        let mut cnt = 0.0;
        for v in set.iter().filter(|v| (v.x - (fac - 1.0)).abs() < 1e-9) {
            for sgn in [1.0, -1.0] {
                let iu = ((sgn * v.u / du).round() as i32).rem_euclid(M as i32) as usize;
                let iv = ((sgn * v.v / du).round() as i32).rem_euclid(M as i32) as usize;
                grid[2 * (iv * M + iu)] += v.re;
                grid[2 * (iv * M + iu) + 1] += sgn * v.im;
                cnt += 1.0;
            }
        }
        let img = ifft2_image(&grid);
        if cnt > 0.0 { img[peak_idx] / cnt } else { 0.0 }
    };
    let lam2_ch: Vec<f64> = chan_fac.iter().map(|f| (lambda / f).powi(2)).collect();
    let lam20 = lam2_ch.iter().sum::<f64>() / lam2_ch.len() as f64;
    let p_ch: Vec<(f64, f64)> = chan_fac.iter()
        .map(|&f| (dirty_at(&vis_q, f), dirty_at(&vis_u, f))).collect();
    let mut faraday = vec![0.0f64; 128];
    let (mut rm_peak, mut f_peak) = (0.0, -1.0f64);
    for b in 0..128 {
        let phi = -1000.0 + 2000.0 * b as f64 / 127.0;
        let (mut fr, mut fi) = (0.0, 0.0);
        for (k, &(qk, uk)) in p_ch.iter().enumerate() {
            let phz = -2.0 * phi * (lam2_ch[k] - lam20);
            // (Q + iU) * exp(i phz)
            fr += qk * phz.cos() - uk * phz.sin();
            fi += qk * phz.sin() + uk * phz.cos();
        }
        faraday[b] = (fr * fr + fi * fi).sqrt() / nchan as f64;
        if faraday[b] > f_peak { f_peak = faraday[b]; rm_peak = phi; }
    }
    // Bandwidth depolarization factor for the global RM.
    let depol = {
        let (mut sr, mut si) = (0.0, 0.0);
        for &l2 in &lam2_ch {
            let phz = 2.0 * inp.rm_global * l2;
            sr += phz.cos(); si += phz.sin();
        }
        (sr * sr + si * si).sqrt() / nchan as f64
    };

    // Flat-sky (PB-corrected) image: divide by mean PB model, cutoff 0.15
    // so edge noise does not explode without bound.
    let recovered_corr: f64 = img_components.iter().map(|&(bx, by, flux, _, _)| {
        let x = (bx as f64 - M as f64 / 2.0) * dl;
        let y = (by as f64 - M as f64 / 2.0) * dl;
        flux / aproj.sensitivity(x, y, 1.0).max(0.15)
    }).sum();
    // Total-power feathering: single-dish image (truth blurred by TP
    // beam) supplies short spacings the interferometer misses.
    // Fourier combine: F = W*FT[TP] + (1-W)*FT[clean],
    // W = exp(-2 pi^2 sigma_tp^2 k^2).
    let mut feather_flux = 0.0;
    let clean_feathered: Vec<f64> = if inp.feather > 0.5 {
        let sig_tp = (inp.tp_beam.max(1.0) / dl / 2.3548).max(0.6);
        let tp = convolve_gauss(&truth, sig_tp);
        let to_fft = |img: &[f64]| -> Vec<f64> {
            let mut a = vec![0.0f64; 2 * M * M];
            for r in 0..M { for c in 0..M {
                let sr = (r + M / 2) % M; let sc = (c + M / 2) % M;
                a[2 * (r * M + c)] = img[sr * M + sc];
            }}
            fft2(&mut a, false); a
        };
        let mut ft_tp = to_fft(&tp);
        let ft_cl = to_fft(&clean);
        for r in 0..M { for c in 0..M {
            let ky = r.min(M - r) as f64 / M as f64;
            let kx = c.min(M - c) as f64 / M as f64;
            let w = (-2.0 * PI * PI * sig_tp * sig_tp * (kx * kx + ky * ky)).exp();
            let i = 2 * (r * M + c);
            ft_tp[i] = w * ft_tp[i] + (1.0 - w) * ft_cl[i];
            ft_tp[i + 1] = w * ft_tp[i + 1] + (1.0 - w) * ft_cl[i + 1];
        }}
        fft2(&mut ft_tp, true);
        let mut out = vec![0.0f64; M * M];
        for r in 0..M { for c in 0..M {
            let sr = (r + M / 2) % M; let sc = (c + M / 2) % M;
            out[sr * M + sc] = ft_tp[2 * (r * M + c)] / (M * M) as f64;
        }}
        let beam_area = 2.0 * PI * sigma_x * sigma_y;
        feather_flux = out.iter().sum::<f64>() / beam_area;
        out
    } else { clean.clone() };
    let clean_display: Vec<f64> = if inp.feather > 0.5 {
        clean_feathered.clone()
    } else if inp.pb_correct > 0.5 {
        clean.iter().enumerate().map(|(n, &val)| {
            let x = ((n % M) as f64 - M as f64 / 2.0) * dl;
            let y = ((n / M) as f64 - M as f64 / 2.0) * dl;
            val / aproj.sensitivity(x, y, 1.0).max(0.15)
        }).collect()
    } else {
        clean.clone()
    };
    let mut header = [0.0f64; 80];
    header[0] = N as f64;
    header[1] = na as f64;
    header[2] = (na * (na - 1) / 2) as f64;
    header[3] = nvis as f64;
    header[4] = umax * bmax_m / lambda / 1000.0; // k lambda
    header[5] = theta_arcsec;
    header[6] = fwhm_x.min(N as f64);
    header[7] = fwhm_y.min(N as f64);
    header[8] = fwhm_pix.min(N as f64) * dl * theta_arcsec;
    header[9] = sidelobe;
    header[10] = dirty_peak;
    header[11] = clean_peak;
    header[12] = res_rms;
    header[13] = res_peak;
    header[14] = recovered;
    header[15] = true_flux;
    header[16] = if res_rms > 0.0 {
        clean_peak / res_rms
    } else {
        0.0
    };
    header[17] = sigma_img;
    header[18] = sigma_vis;
    header[19] = coherence;
    header[20] = dl;
    header[21] = N as f64 * dl;
    header[22] = iter_done as f64;
    header[23] = pb_beams;
    header[24] = inp.lat_deg;
    header[25] = dish;
    header[26] = (-4.0 * (2.0f64).ln() * (inp.sep_beams / 2.0).powi(2) / pb_beams.powi(2)).exp();
    header[27] = uv_fill;
    header[28] = clean_sigma_pix;
    header[29] = dirty_rms;
    header[30] = wsum;
    header[31] = uv.len() as f64;
    header[32] = antennas.len() as f64;
    header[33] = umax;
    header[34] = steps as f64;
    header[35] = closure_phase;
    header[36] = closure_amp;
    header[37] = gain_phase_rms;
    header[38] = gain_amp_rms;
    header[39] = rounds_done as f64;
    header[40] = peak_before;
    header[41] = resid_before;
    header[42] = closure_phase_after;
    header[43] = recovered;
    header[44] = n_closure;
    header[45] = {
        let mut vals: Vec<f64> = crop(&alpha_img).into_iter()
            .filter(|a| *a < 900.0).collect();
        if vals.is_empty() { 999.0 } else {
            vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
            vals[vals.len() / 2]
        }
    };
    header[46] = alpha_true;
    header[47] = nchan as f64;
    header[48] = inp.field_deg;
    header[49] = vis.iter().map(|v| (v.w * q_of_r(inp.sep_beams / 2.0, theta_b)).abs())
        .fold(0.0f64, f64::max); // max w-term phase, cycles, at sep/2
    header[50] = theta_b.to_degrees() * 60.0; // beam size, arcmin
    header[51] = if inp.w_correct > 0.5 { 1.0 } else { 0.0 };
    header[52] = pol_frac_peak;
    header[53] = evpa_peak;
    header[54] = if nchan > 1 { rm_peak } else { 9999.0 };
    header[55] = depol;
    header[56] = pb_beams;
    header[57] = inp.pointing_pct;
    header[58] = if inp.a_correct > 0.5 { 1.0 } else { 0.0 };
    header[59] = if inp.pb_correct > 0.5 { 1.0 } else { 0.0 };
    header[60] = recovered_corr;
    header[61] = centers.len() as f64;
    header[62] = aproj.sensitivity(inp.sep_beams / 2.0, 0.0, 1.0);
    header[63] = aproj.sensitivity(0.0, 0.0, 1.0);
    header[64] = inp.iono_deg;
    header[65] = (-inp.iono_deg.to_radians().powi(2)).exp(); // coherence
    header[66] = inp.iono_correct;
    header[67] = facet_err_deg;
    header[68] = flagged_frac;
    header[69] = inp.rfi_level;
    header[70] = feather_flux;
    header[71] = if inp.feather > 0.5 { inp.tp_beam } else { 0.0 };
    header[72] = inp.bp_pct;
    header[73] = inp.delay_ns;
    header[74] = inp.bp_cal;
    header[75] = bp_resid_deg;

    RadioResult {
        header,
        uv,
        antennas,
        truth: crop(&truth),
        beam: crop(&beam),
        dirty: crop(&dirty),
        clean: crop(&clean_display),
        residual: crop(&residual),
        alpha: crop(&alpha_img),
        stokes_q: crop(&q_img),
        stokes_u: crop(&u_img),
        stokes_v: crop(&v_img),
        pol_p: crop(&pol_p),
        evpa: crop(&evpa),
        faraday,
    }
}

/// Flat layout shared by WASM and the desktop GUI JSON:
/// header[80], uv pairs, antenna pairs, then 11 images
/// (truth/beam/dirty/clean/residual/alpha/Q/U/V/P/EVPA) + Faraday spectrum[128].
pub fn flatten_radio(r: &RadioResult) -> Vec<f64> {
    let mut out = Vec::with_capacity(72 + 2 * r.uv.len() + 2 * r.antennas.len() + 11 * N * N + 128);
    out.extend_from_slice(&r.header);
    for &(u, v) in &r.uv {
        out.push(u);
        out.push(v);
    }
    for &(x, y) in &r.antennas {
        out.push(x);
        out.push(y);
    }
    out.extend_from_slice(&r.truth);
    out.extend_from_slice(&r.beam);
    out.extend_from_slice(&r.dirty);
    out.extend_from_slice(&r.clean);
    out.extend_from_slice(&r.residual);
    out.extend_from_slice(&r.alpha);
    out.extend_from_slice(&r.stokes_q);
    out.extend_from_slice(&r.stokes_u);
    out.extend_from_slice(&r.stokes_v);
    out.extend_from_slice(&r.pol_p);
    out.extend_from_slice(&r.evpa);
    out.extend_from_slice(&r.faraday);
    out
}

pub fn flat_to_json(flat: &[f64]) -> String {
    let mut s = String::with_capacity(flat.len() * 8);
    s.push_str("{\"flat\":[");
    for (i, x) in flat.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        // Compact but exact-enough formatting.
        if x.abs() >= 0.001 || *x == 0.0 {
            s.push_str(&format!("{x:.5}"));
        } else {
            s.push_str(&format!("{x:.3e}"));
        }
    }
    s.push_str("]}");
    s
}

/// Validation anchors: (name, model value, reference, pass).
pub fn validate() -> Vec<(String, f64, f64, bool)> {
    let mut out: Vec<(String, f64, f64, bool)> = Vec::new();
    let mut add = |name: &str, model: f64, reference: f64, pass: bool| {
        out.push((name.to_string(), model, reference, pass));
    };
    // 1. Point source at phase centre: dirty peak = flux.
    let r = simulate_radio(&RadioInput {
        sky: 0,
        sefd_jy: 0.0,
        ..Default::default()
    });
    add("point-source dirty peak (Jy)", r.header[10], 1.0, (r.header[10] - 1.0).abs() < 0.03);
    // 2. Two antennas, snapshot: beam is a pure fringe, sidelobe = 100%.
    let r2 = simulate_radio(&RadioInput {
        array: 0,
        hours: 0.0,
        sefd_jy: 0.0,
        clean_iter: 0.0,
        ..Default::default()
    });
    add("2-antenna fringe sidelobe", r2.header[9], 1.0, r2.header[9] > 0.9);
    // 3. Earth rotation fills uv plane: sidelobes collapse vs snapshot.
    let snap = simulate_radio(&RadioInput {
        hours: 0.0,
        sefd_jy: 0.0,
        ..Default::default()
    });
    let full = simulate_radio(&RadioInput {
        sefd_jy: 0.0,
        ..Default::default()
    });
    add(
        "VLA-Y sidelobe 8h vs snapshot",
        full.header[9],
        snap.header[9],
        full.header[9] < 0.6 * snap.header[9],
    );
    // 4. CLEAN recovers the double-source flux.
    add(
        "CLEAN recovered flux, double (Jy)",
        full.header[14],
        full.header[15],
        (full.header[14] / full.header[15] - 1.0).abs() < 0.15,
    );
    // 5. Resolution: VLA A-config at 1.4 GHz ~ 1.2 arcsec.
    add(
        "theta VLA 36 km @1.4 GHz (arcsec)",
        full.header[5],
        1.23,
        (full.header[5] - 1.23).abs() < 0.1,
    );
    // 6. EHT: 10,000 km at 230 GHz ~ 27 microarcsec.
    let eht = simulate_radio(&RadioInput {
        array: 4,
        freq_ghz: 230.0,
        baseline_km: 10_000.0,
        lat_deg: 20.0,
        sefd_jy: 0.0,
        ..Default::default()
    });
    add(
        "theta EHT (microarcsec)",
        eht.header[5] * 1e6,
        27.0,
        (eht.header[5] * 1e6 - 27.0).abs() < 3.0,
    );
    // 7. Radiometer equation: 4x bandwidth -> half the image noise.
    let n1 = simulate_radio(&RadioInput::default());
    let n2 = simulate_radio(&RadioInput {
        bw_mhz: 4000.0,
        ..Default::default()
    });
    let ratio = n1.header[17] / n2.header[17];
    add("noise ratio BW x4", ratio, 2.0, (ratio - 2.0).abs() < 0.05);
    // 8. Phase errors decorrelate: 30 deg rms -> coherence exp(-sigma^2).
    let pe = simulate_radio(&RadioInput {
        sky: 0,
        phase_err_deg: 30.0,
        sefd_jy: 0.0,
        ..Default::default()
    });
    let expect = (-(30.0f64.to_radians()).powi(2)).exp();
    add(
        "coherence at 30 deg phase rms",
        pe.header[10],
        expect,
        (pe.header[10] - expect).abs() < 0.12,
    );
    // 9. Filled aperture has lower sidelobes than sparse EHT-like array.
    let filled = simulate_radio(&RadioInput {
        array: 7,
        sefd_jy: 0.0,
        ..Default::default()
    });
    add(
        "filled-aperture sidelobe",
        filled.header[9],
        eht.header[9],
        filled.header[9] < eht.header[9],
    );
    // 10. Closure phases are immune to antenna phase errors.
    let cl = simulate_radio(&RadioInput {
        phase_err_deg: 40.0,
        ..Default::default()
    });
    add(
        "closure phase resid @40deg errors (deg)",
        cl.header[35],
        0.0,
        cl.header[35] < 2.0 && cl.header[40] < 0.75,
    );
    // 11. Self-calibration recovers the peak that phase errors stole.
    let sc = simulate_radio(&RadioInput {
        phase_err_deg: 35.0,
        selfcal_rounds: 3.0,
        ..Default::default()
    });
    add(
        "selfcal dirty peak 35deg, 3 rounds",
        sc.header[10],
        sc.header[40],
        sc.header[10] > 0.92 && sc.header[10] > sc.header[40] + 0.15,
    );
    // 12. Residual gain phases shrink round by round (last round small).
    add(
        "selfcal residual gain phase rms (deg)",
        sc.header[37],
        0.0,
        sc.header[37] < 12.0,
    );
    // 13. Closure phases are invariant under self-calibration.
    add(
        "closure invariance under selfcal (deg)",
        (sc.header[42] - sc.header[35]).abs(),
        0.0,
        (sc.header[42] - sc.header[35]).abs() < 0.5,
    );
    // 14. Amplitude+phase selfcal also fixes amplitude errors.
    let sca = simulate_radio(&RadioInput {
        phase_err_deg: 25.0,
        amp_err_pct: 15.0,
        selfcal_rounds: 3.0,
        selfcal_amp: 1.0,
        ..Default::default()
    });
    add(
        "amp+phase selfcal recovered flux (Jy)",
        sca.header[14],
        sca.header[15],
        (sca.header[14] / sca.header[15] - 1.0).abs() < 0.12,
    );
    // 15. Multi-scale CLEAN recovers extended flux Högbom misses.
    let halo_h = simulate_radio(&RadioInput { sky: 5, sefd_jy: 0.0, ..Default::default() });
    let halo_m = simulate_radio(&RadioInput {
        sky: 5, sefd_jy: 0.0, clean_mode: 1.0, ..Default::default()
    });
    add(
        "MS-CLEAN halo flux vs Hogbom (Jy)",
        halo_m.header[14],
        halo_h.header[14],
        (halo_m.header[14] - halo_m.header[15]).abs()
            < (halo_h.header[14] - halo_h.header[15]).abs(),
    );
    // 16. Spectral index: double source, alpha 0 (left) vs -1 (right),
    // 4 channels over +-40% bandwidth, MT-MFS Taylor imaging.
    let sp = simulate_radio(&RadioInput {
        nchan: 4.0, bw_frac: 0.8, sefd_jy: 0.0, ..Default::default()
    });
    // sep 4 beams, dl 0.2 -> sources at centre +-10 px.
    let a_left = sp.alpha[(N / 2) * N + N / 2 - 10];
    let a_right = sp.alpha[(N / 2) * N + N / 2 + 10];
    add("alpha left source (true 0)", a_left, 0.0, a_left.abs() < 0.35);
    add("alpha right source (true -1)", a_right, -1.0, (a_right + 1.0).abs() < 0.4);
    // 17. Bandwidth synthesis fills uv radially: snapshot sidelobes fall.
    let snap1 = simulate_radio(&RadioInput { hours: 0.0, sefd_jy: 0.0, ..Default::default() });
    let snap8 = simulate_radio(&RadioInput {
        hours: 0.0, sefd_jy: 0.0, nchan: 8.0, bw_frac: 1.0, ..Default::default()
    });
    add(
        "snapshot sidelobe 8chan vs 1chan",
        snap8.header[9],
        snap1.header[9],
        snap8.header[9] < 0.6 * snap1.header[9],
    );
    // 18. Wide field: w-term defocuses off-axis sources; position-
    // dependent PSF CLEAN refocuses them.
    let wide_off = simulate_radio(&RadioInput {
        sep_beams: 10.0, field_deg: 60.0, sefd_jy: 0.0, ..Default::default()
    });
    let wide_on = simulate_radio(&RadioInput {
        sep_beams: 10.0, field_deg: 60.0, w_correct: 1.0, sefd_jy: 0.0,
        ..Default::default()
    });
    add("wide-field dirty peak defocus (Jy)", wide_off.header[10], 1.0,
        wide_off.header[10] < 0.9);
    add("w-corrected residual rms vs uncorrected", wide_on.header[12],
        wide_off.header[12], wide_on.header[12] < 0.65 * wide_off.header[12]);
    add("max w-term phase (cycles)", wide_off.header[49], 0.34,
        wide_off.header[49] > 0.2);
    // 19. Polarization: point source p=20%, EVPA=30 deg recovered.
    let pol = simulate_radio(&RadioInput { sky: 0, sefd_jy: 0.0, ..Default::default() });
    add("pol fraction at peak", pol.header[52], 0.20,
        (pol.header[52] - 0.20).abs() < 0.02);
    add("EVPA at peak (deg)", pol.header[53], 30.0,
        (pol.header[53] - 30.0).abs() < 3.0);
    // 20. Faraday RM synthesis recovers RM=100 from 8 channels.
    let far = simulate_radio(&RadioInput {
        nchan: 8.0, bw_frac: 1.0, rm_global: 100.0, sefd_jy: 0.0,
        ..Default::default()
    });
    add("Faraday RM peak (rad/m2)", far.header[54], 100.0,
        (far.header[54] - 100.0).abs() < 40.0);
    add("bandwidth depol factor RM100", far.header[55], 0.28,
        far.header[55] < 0.5);
    // 21. Leakage: unpolarized sky + 5% D-term = 5% false polarization.
    let leak = simulate_radio(&RadioInput {
        sky: 0, pol_scale: 0.0, leakage_pct: 5.0, sefd_jy: 0.0,
        ..Default::default()
    });
    add("false pol from 5% leakage", leak.header[52], 0.05,
        (leak.header[52] - 0.05).abs() < 0.01);
    // 22. Primary beam: PB FWHM 12 beams, sources at +-5 beams ->
    // apparent flux 2*exp(-4ln2*25/144)=1.236, PB-corrected ~2.
    let pb_inp = RadioInput {
        sep_beams: 10.0, pb_beams: 12.0, sefd_jy: 0.0, ..Default::default()
    };
    let pb = simulate_radio(&pb_inp);
    add("PB apparent recovered flux", pb.header[14], 1.236,
        (pb.header[14] - 1.236).abs() < 0.08);
    add("PB-corrected recovered flux", pb.header[60], 2.0,
        (pb.header[60] - 2.0).abs() < 0.12);
    // 23. Pointing errors (10% PB) degrade residuals; A-projection
    // (position-dependent PB PSF) recovers them.
    let pt = simulate_radio(&RadioInput { pointing_pct: 10.0, ..pb_inp.clone() });
    let ac = simulate_radio(&RadioInput {
        pointing_pct: 10.0, a_correct: 1.0, ..pb_inp
    });
    add("pointing residual rms", pt.header[12], 0.0019,
        pt.header[12] > 1.5 * pb.header[12]);
    add("A-corrected residual rms", ac.header[12], 0.0010,
        ac.header[12] < 0.65 * pt.header[12]);
    // 24. Mosaicking: PB 12, sources at +-8 beams. Single pointing
    // sensitivity 0.29; 3x3 mosaic at half-PB spacing -> 1.19, and
    // PB-corrected flux recovers ~2 Jy either way (mosaic at far
    // better SNR / dynamic range).
    let mos_inp = RadioInput {
        sep_beams: 16.0, pb_beams: 12.0, sefd_jy: 0.0, ..Default::default()
    };
    let single = simulate_radio(&mos_inp);
    let mos = simulate_radio(&RadioInput {
        mosaic_side: 3.0, mosaic_spacing: 0.5, ..mos_inp
    });
    add("single-pointing sensitivity at 8 beams", single.header[62], 0.292,
        (single.header[62] - 0.292).abs() < 0.02);
    add("mosaic sensitivity at 8 beams", mos.header[62], 1.189,
        (mos.header[62] - 1.189).abs() < 0.05);
    add("mosaic PB-corrected flux", mos.header[60], 2.0,
        (mos.header[60] - 2.0).abs() < 0.15);
    // 25. Ionosphere: 60 deg rms screen (Kolmogorov modes, phase
    // ~1/nu, direction-dependent pierce points) defocuses the double;
    // DD template correction recovers flux/dynamic range; DI self-cal
    // alone only partially helps (it cannot fit direction dependence).
    let iono_inp = RadioInput {
        sep_beams: 10.0, iono_deg: 60.0,
        sefd_jy: 0.0, ..Default::default()
    };
    let iono = simulate_radio(&iono_inp);
    let iono_corr = simulate_radio(&RadioInput {
        iono_correct: 1.0, ..iono_inp.clone()
    });
    let iono_sc = simulate_radio(&RadioInput {
        selfcal_rounds: 3.0, ..iono_inp
    });
    add("iono dirty peak defocus (Jy)", iono.header[10], 0.68,
        iono.header[10] < 0.8);
    add("iono DD-corrected recovered flux", iono_corr.header[14], 1.95,
        iono_corr.header[14] > iono.header[14]
            && iono_corr.header[16] > 1.8 * iono.header[16]);
    add("iono DI selfcal dynamic range", iono_sc.header[16], 150.0,
        iono_sc.header[16] > iono.header[16]
            && iono_sc.header[16] < iono_corr.header[16] * 1.5);
    // 26. Facet calibration: screen estimated from data (peeling +
    // per-facet per-time-block phasor solve, two model rounds).
    // Recovers most flux without knowing the screen; dynamic range
    // stays below known-screen correction (model is smeared).
    let facet = simulate_radio(&RadioInput {
        sep_beams: 10.0, iono_deg: 60.0, iono_correct: 2.0,
        nchan: 4.0, sefd_jy: 0.0, ..Default::default()
    });
    add("facet-calibrated recovered flux", facet.header[14], 1.94,
        facet.header[14] > 1.85);
    add("facet-calibrated dynamic range", facet.header[16], 149.0,
        facet.header[16] > 120.0);
    // 27. RFI flagging: 20 Jy narrowband + impulsive bursts collapse
    // dynamic range; channel/step/sigma-clip flagger recovers it.
    let rfi_inp = RadioInput {
        nchan: 8.0, rfi_level: 20.0, sefd_jy: 0.0, ..Default::default()
    };
    let rfi_raw = simulate_radio(&rfi_inp);
    let rfi_flagged = simulate_radio(&RadioInput {
        rfi_flag: 1.0, rfi_thresh: 5.0, ..rfi_inp
    });
    add("RFI unflagged dynamic range", rfi_raw.header[16], 90.0,
        rfi_raw.header[16] < 200.0);
    add("RFI flagged dynamic range", rfi_flagged.header[16], 1407.0,
        rfi_flagged.header[16] > 1000.0);
    add("RFI flagged fraction", rfi_flagged.header[68], 0.253,
        rfi_flagged.header[68] > 0.1 && rfi_flagged.header[68] < 0.4);
    // Feathering: halo flux recovered better with total power.
    let halo = RadioInput { sky: 5, clean_mode: 1.0, sefd_jy: 0.0,
        ..Default::default() };
    let halo_raw = simulate_radio(&halo);
    let halo_f = simulate_radio(&RadioInput { feather: 1.0, ..halo });
    add("Feathered halo flux", halo_f.header[70], halo_f.header[15],
        (halo_f.header[70] - halo_f.header[15]).abs()
            < (halo_raw.header[14] - halo_raw.header[15]).abs());
    // Bandpass+delay: 20% ripple + 0.5 ns delays over 8 channels
    // decorrelate; per-channel gain calibration recovers.
    let bp_inp = RadioInput { nchan: 8.0, bw_frac: 0.8, bp_pct: 20.0,
        delay_ns: 0.5, sefd_jy: 0.0, ..Default::default() };
    let bp_raw = simulate_radio(&bp_inp);
    let bp_cal = simulate_radio(&RadioInput { bp_cal: 1.0, ..bp_inp });
    add("Bandpass uncalibrated dyn range", bp_raw.header[16], 100.0,
        bp_raw.header[16] < bp_cal.header[16] * 0.5);
    add("Bandpass calibrated dyn range", bp_cal.header[16], 1000.0,
        bp_cal.header[16] > 500.0);
    add("Bandpass residual phase (deg)", bp_cal.header[75], 0.0,
        bp_cal.header[75] < 20.0);
    out.extend(line::validate_line());
    out.extend(solar::validate_solar());
    out.extend(frb::validate_frb());
    out.extend(cmb::validate_cmb());
    out.extend(pta::validate_pta());
    out.extend(maser::validate_maser());
    out.extend(shower::validate_shower());
    out.extend(lisa::validate_lisa());
    out.extend(vlbi::validate_vlbi());
    out.extend(eor::validate_eor());
    out.extend(pulsar::validate_pulsar());
    out.extend(ligo::validate_ligo());
    out
}
