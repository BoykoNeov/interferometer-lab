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

pub mod binary;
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

/// Twiddle table for the length-M FFT: exp(-2 pi i k / M), k < M/2.
fn twiddles() -> Vec<(f64, f64)> {
    (0..M / 2)
        .map(|k| {
            let a = -2.0 * PI * k as f64 / M as f64;
            (a.cos(), a.sin())
        })
        .collect()
}

/// Bit-reversal permutation of 0..M.
fn bitrev(i: usize) -> usize {
    i.reverse_bits() >> (usize::BITS - M.trailing_zeros())
}

/// 2-D FFT in place on interleaved complex M x M data (no shift,
/// unnormalized). inverse = true uses the +i exponent (imaging direction).
/// The column pass runs butterflies on whole rows, so it stays
/// cache-friendly and vectorizes.
fn fft2(data: &mut [f64], inverse: bool) {
    let tw = twiddles();
    let sign = if inverse { -1.0 } else { 1.0 };
    // Rows.
    for row in data.chunks_exact_mut(2 * M) {
        for i in 0..M {
            let j = bitrev(i);
            if i < j {
                row.swap(2 * i, 2 * j);
                row.swap(2 * i + 1, 2 * j + 1);
            }
        }
        let mut len = 2;
        while len <= M {
            let stride = M / len;
            for block in row.chunks_exact_mut(2 * len) {
                let (lo, hi) = block.split_at_mut(len);
                for (k, (a, b)) in lo.chunks_exact_mut(2).zip(hi.chunks_exact_mut(2)).enumerate() {
                    let (wr, wi) = (tw[k * stride].0, sign * tw[k * stride].1);
                    let tr = b[0] * wr - b[1] * wi;
                    let ti = b[0] * wi + b[1] * wr;
                    b[0] = a[0] - tr;
                    b[1] = a[1] - ti;
                    a[0] += tr;
                    a[1] += ti;
                }
            }
            len <<= 1;
        }
    }
    // Columns: the same butterflies, one whole row at a time.
    let w = 2 * M;
    for i in 0..M {
        let j = bitrev(i);
        if i < j {
            let (lo, hi) = data.split_at_mut(j * w);
            lo[i * w..(i + 1) * w].swap_with_slice(&mut hi[..w]);
        }
    }
    let mut len = 2;
    while len <= M {
        let stride = M / len;
        for block in data.chunks_exact_mut(w * len) {
            let (lo, hi) = block.split_at_mut(w * len / 2);
            for (k, (ra, rb)) in lo.chunks_exact_mut(w).zip(hi.chunks_exact_mut(w)).enumerate() {
                let (wr, wi) = (tw[k * stride].0, sign * tw[k * stride].1);
                for (a, b) in ra.chunks_exact_mut(2).zip(rb.chunks_exact_mut(2)) {
                    let tr = b[0] * wr - b[1] * wi;
                    let ti = b[0] * wi + b[1] * wr;
                    b[0] = a[0] - tr;
                    b[1] = a[1] - ti;
                    a[0] += tr;
                    a[1] += ti;
                }
            }
        }
        len <<= 1;
    }
}

/// Inverse FFT of two Hermitian M x M grids in one transform. Both images
/// are real, so FFT(a + i b) carries one in the real part and the other in
/// the imaginary part. Images are fft-shifted (phase centre at M/2, M/2);
/// row index = y (m), column = x (l).
fn ifft2_images(ga: &[f64], gb: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut data: Vec<f64> = ga
        .chunks_exact(2)
        .zip(gb.chunks_exact(2))
        .flat_map(|(a, b)| [a[0] - b[1], a[1] + b[0]])
        .collect();
    fft2(&mut data, true);
    let (mut ia, mut ib) = (vec![0.0; M * M], vec![0.0; M * M]);
    for r in 0..M {
        let sr = (r + M / 2) % M;
        for c in 0..M {
            let sc = (c + M / 2) % M;
            let i = 2 * (r * M + c);
            ia[sr * M + sc] = data[i];
            ib[sr * M + sc] = data[i + 1];
        }
    }
    (ia, ib)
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
    /// (u, v, t): uv in Bmax units, t = 0..1 position along the track.
    pub uv: Vec<(f64, f64, f64)>,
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
    pub faraday: Vec<f64>, // |F(phi)|, 501 samples over -1000..1000 rad/m^2
}

/// One visibility with its baseline/time identity and the noiseless true
/// value (for closure quantities, which must be compared against truth).
/// Stored pointing/step/pair/channel-major: see `VisDims::index`.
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
    x: f64, // fractional frequency offset (nu - f0)/f0
    w: f64, // w coordinate in Bmax units (channel-scaled)
    chan: usize,
    flagged: bool,
}

/// Shape of the visibility set.
#[derive(Clone, Copy)]
struct VisDims {
    na: usize,
    npt: usize,
    steps: usize,
    nchan: usize,
}
impl VisDims {
    fn nbase(&self) -> usize {
        self.na * (self.na - 1) / 2
    }
    /// Visibilities of one (pointing, step) block.
    fn block(&self) -> usize {
        self.nbase() * self.nchan
    }
    fn index(&self, pt: usize, step: usize, i: usize, j: usize, chan: usize) -> usize {
        // i < j, pairs ordered (0,1), (0,2), ... (1,2), ...
        let pair = i * (2 * self.na - i - 1) / 2 + (j - i - 1);
        ((pt * self.steps + step) * self.nbase() + pair) * self.nchan + chan
    }
}

/// CLEAN component. flux and flux1 are the Taylor coefficients
/// I(nu) = flux + flux1 x, x = (nu - f0)/f0; alpha = flux1/flux.
#[derive(Clone, Copy)]
struct CleanComp {
    bx: usize,
    by: usize,
    flux: f64,
    flux1: f64,
    sigma: f64, // pixels
}

struct Imaging {
    beam: Vec<f64>,
    dirty: Vec<f64>,
    clean: Vec<f64>,
    residual: Vec<f64>,
    alpha_img: Vec<f64>,
    components: Vec<CleanComp>,
    dirty_peak: f64,
    iter_done: usize,
    recovered: f64,
    fwhm_x: f64,
    fwhm_y: f64,
    sidelobe: f64,
    wsum: f64,
    occupied: f64,
    sigma_img: f64, // thermal noise for the weighting actually used
}

fn stamp_gauss(img: &mut [f64], cx: f64, cy: f64, peak: f64, sx: f64, sy: f64) {
    let lim = |c: f64, s: f64| {
        ((c - 4.0 * s).floor().max(0.0) as usize, ((c + 4.0 * s).ceil().max(-1.0) + 1.0).min(M as f64) as usize)
    };
    let (c0, c1) = lim(cx, sx);
    let (r0, r1) = lim(cy, sy);
    for r in r0..r1 {
        let ey = ((r as f64 - cy) / sy).powi(2);
        for c in c0..c1 {
            let d2 = ((c as f64 - cx) / sx).powi(2) + ey;
            img[r * M + c] += peak * (-d2 / 2.0).exp();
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
    // The transfer function is real and separable, so no kernel FFT; and a
    // circular convolution does not care where the image centre sits.
    let k1: Vec<f64> = (0..M)
        .map(|k| (-2.0 * (PI * sigma * k.min(M - k) as f64 / M as f64).powi(2)).exp())
        .collect();
    let mut a: Vec<f64> = img.iter().flat_map(|&x| [x, 0.0]).collect();
    fft2(&mut a, false);
    let norm = 1.0 / (M * M) as f64;
    for r in 0..M {
        for c in 0..M {
            let k = k1[r] * k1[c] * norm;
            a[2 * (r * M + c)] *= k;
            a[2 * (r * M + c) + 1] *= k;
        }
    }
    fft2(&mut a, true);
    a.chunks_exact(2).map(|z| z[0]).collect()
}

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
    // How components relate to the PB across the band. true: components are
    // apparent flux at f0 and the chromatic PB lives in the A factor
    // (A-projection imaging). false: the image was made without A
    // correction, so its alpha already contains the PB slope.
    wideband: bool,
}
impl AProj {
    /// Voltage response of every antenna toward (x, y) at frequency factor
    /// fac = nu/f0. The primary beam narrows as 1/nu.
    fn voltages(&self, step: usize, pt: usize, x: f64, y: f64, fac: f64, out: &mut [f64]) {
        let (sq, cq) = self.q_ang[step.min(self.q_ang.len() - 1)].sin_cos();
        let (cx, cy) = self.centers[pt.min(self.centers.len() - 1)];
        let k = -2.0 * (2.0f64).ln() * (fac / self.pb).powi(2);
        let one = |(ox, oy): (f64, f64)| {
            let (rx, ry) = (ox * cq - oy * sq, ox * sq + oy * cq);
            (k * ((x - cx - rx).powi(2) + (y - cy - ry).powi(2))).exp()
        };
        if self.offsets.iter().all(|o| *o == (0.0, 0.0)) {
            out.fill(one((0.0, 0.0)));
        } else {
            for (v, o) in out.iter_mut().zip(&self.offsets) {
                *v = one(*o);
            }
        }
    }
    /// Mosaic sensitivity S(r) = sqrt(sum_p PB_p(r)^2): the apparent-flux
    /// attenuation of the joint mosaic (linear-mosaic normalisation).
    /// Single pointing reduces to the mean power pattern.
    fn sensitivity(&self, x: f64, y: f64, fac: f64) -> f64 {
        let k = -8.0 * (2.0f64).ln() * (fac / self.pb).powi(2);
        self.centers.iter()
            .map(|&(cx, cy)| (k * ((x - cx).powi(2) + (y - cy).powi(2))).exp())
            .sum::<f64>().sqrt().max(1e-9)
    }
    /// Ionospheric phase (rad) at f0 for one antenna toward direction (x,y)
    /// beams: pierce point = antenna position plus direction offset through
    /// the screen, frozen-flow drift with time step. Scales as 1/nu.
    fn iono_phase(&self, ant: usize, step: usize, x: f64, y: f64) -> f64 {
        if let Some(est) = &self.iono_est {
            let f = facet_index(x, y);
            let nb = est[f].len().max(1);
            let block = (step * nb / self.iono_est_steps.max(1)).min(nb - 1);
            return est[f][block][ant.min(est[f][block].len() - 1)];
        }
        if self.iono_rms <= 0.0 { return 0.0; }
        let (ax, ay) = self.ant_pos[ant.min(self.ant_pos.len() - 1)];
        let rx = ax * 2.0 + x * 0.06 + step as f64 * 0.012;
        let ry = ay * 2.0 + y * 0.06 + step as f64 * 0.007;
        let screen: f64 = self.iono_modes.iter()
            .map(|&(kx, ky, amp, ph)| amp * (2.0 * PI * (kx * rx + ky * ry) + ph).cos())
            .sum();
        self.iono_rms * screen
    }
}

/// One term of a predicted visibility set.
#[derive(Clone, Copy)]
struct ModelComp {
    pos: (f64, f64), // fringe-phase position, beams
    dir: (f64, f64), // direction for PB / screen lookups, beams
    q: f64,          // w-term factor
    flux: f64,
    flux1: f64,
    sigma: f64, // beams
    group: usize,
}

/// Predict visibilities of `comps` for every entry of `vis`, summed per
/// group: out[n * ngroups + group]. Phases are differences of per-antenna
/// phases, so sin/cos is evaluated once per antenna, component and channel
/// instead of once per baseline.
fn predict(vis: &[Vis], dims: VisDims, comps: &[ModelComp], ngroups: usize,
           ap: &AProj, with_iono: bool) -> Vec<(f64, f64)> {
    let nc = comps.len();
    let mut out = vec![(0.0, 0.0); vis.len() * ngroups];
    if nc == 0 { return out; }
    let mut comps = comps.to_vec();
    comps.sort_by_key(|c| c.group);
    let mut ranges = vec![(0usize, 0usize); ngroups];
    for (k, c) in comps.iter().enumerate() {
        if ranges[c.group].1 == 0 { ranges[c.group].0 = k; }
        ranges[c.group].1 = k + 1;
    }
    let any_sigma = comps.iter().any(|c| c.sigma > 0.0);
    let na = dims.na;
    // Per antenna, component-major: E = A exp(i phase).
    let (mut er, mut ei) = (vec![0.0f64; na * nc], vec![0.0f64; na * nc]);
    let mut iono = vec![0.0f64; na * nc];
    let mut volt = vec![1.0f64; na];
    let mut amp = vec![0.0f64; nc];
    for pt in 0..dims.npt {
        for step in 0..dims.steps {
            if with_iono {
                for a in 0..na {
                    for (k, c) in comps.iter().enumerate() {
                        iono[a * nc + k] = ap.iono_phase(a, step, c.dir.0, c.dir.1);
                    }
                }
            }
            for chan in 0..dims.nchan {
                let fac = 1.0 + vis[dims.index(pt, step, 0, 1, chan)].x;
                for (k, c) in comps.iter().enumerate() {
                    ap.voltages(step, pt, c.dir.0, c.dir.1, fac, &mut volt);
                    amp[k] = (c.flux + c.flux1 * (fac - 1.0))
                        / ap.sensitivity(c.dir.0, c.dir.1, if ap.wideband { 1.0 } else { fac });
                    for a in 0..na {
                        // Antenna uvw relative to antenna 0.
                        let (u, v, w) = if a == 0 { (0.0, 0.0, 0.0) } else {
                            let b = &vis[dims.index(pt, step, 0, a, chan)];
                            (b.u, b.v, b.w)
                        };
                        let phz = -2.0 * PI * (u * c.pos.0 + v * c.pos.1 + w * c.q)
                            + iono[a * nc + k] / fac;
                        let (s, co) = phz.sin_cos();
                        er[a * nc + k] = volt[a] * co;
                        ei[a * nc + k] = volt[a] * s;
                    }
                }
                for i in 0..na {
                    for j in i + 1..na {
                        let n = dims.index(pt, step, i, j, chan);
                        let r2 = vis[n].u * vis[n].u + vis[n].v * vis[n].v;
                        let (eir, eii) = (&er[i * nc..(i + 1) * nc], &ei[i * nc..(i + 1) * nc]);
                        let (ejr, eji) = (&er[j * nc..(j + 1) * nc], &ei[j * nc..(j + 1) * nc]);
                        for (g, &(lo, hi)) in ranges.iter().enumerate() {
                            let (mut re, mut im) = (0.0, 0.0);
                            for k in lo..hi {
                                let mut f = amp[k];
                                if any_sigma && comps[k].sigma > 0.0 {
                                    f *= (-2.0 * PI * PI * comps[k].sigma.powi(2) * r2).exp();
                                }
                                // E_j conj(E_i)
                                re += f * (ejr[k] * eir[k] + eji[k] * eii[k]);
                                im += f * (eji[k] * eir[k] - ejr[k] * eii[k]);
                            }
                            out[n * ngroups + g] = (re, im);
                        }
                    }
                }
            }
        }
    }
    out
}

/// CLEAN components merged per pixel and scale, strongest first.
fn merge_components(components: &[CleanComp], dl: f64, theta_b: f64, keep: usize) -> Vec<ModelComp> {
    let mut agg: std::collections::BTreeMap<(usize, usize, i32), (f64, f64, f64)> = Default::default();
    for c in components {
        let e = agg.entry((c.bx, c.by, (c.sigma * 16.0).round() as i32)).or_insert((0.0, 0.0, c.sigma));
        e.0 += c.flux;
        e.1 += c.flux1;
    }
    let mut model: Vec<ModelComp> = agg.into_iter().map(|((bx, by, _), (flux, flux1, sigma))| {
        let x = (bx as f64 - M as f64 / 2.0) * dl;
        let y = (by as f64 - M as f64 / 2.0) * dl;
        ModelComp { pos: (x, y), dir: (x, y), q: q_of_r(x.hypot(y), theta_b),
                    flux, flux1, sigma: sigma * dl, group: 0 }
    }).collect();
    model.sort_by(|a, b| b.flux.abs().total_cmp(&a.flux.abs()));
    model.truncate(keep);
    model
}

/// Largest |value| in the search box: (value, column, row).
fn peak_abs(img: &[f64], lo: usize, hi: usize) -> (f64, usize, usize) {
    let (mut best, mut bx, mut by) = (0.0f64, M / 2, M / 2);
    for r in lo..hi {
        let row = &img[r * M + lo..r * M + hi];
        // Lane-wise maximum: vectorizes, unlike a plain fold.
        let mut lanes = [0.0f64; 8];
        let mut chunks = row.chunks_exact(8);
        for ch in &mut chunks {
            for k in 0..8 {
                let a = ch[k].abs();
                lanes[k] = if a > lanes[k] { a } else { lanes[k] };
            }
        }
        let mut m = lanes.iter().cloned().fold(0.0, f64::max);
        for x in chunks.remainder() { m = m.max(x.abs()); }
        if m > best {
            best = m;
            by = r;
            bx = lo + row.iter().position(|x| x.abs() == m).unwrap_or(0);
        }
    }
    (best, bx, by)
}

/// Grid + FFT + CLEAN + restore, with two-term Taylor multi-frequency
/// synthesis (I(nu) = I0 + I1 x, x = (nu-f0)/f0, alpha = I1/I0) and
/// optional multi-scale components. Dirty images D0/D1 and PSFs
/// PSF_m = FT{x^m sampling} give the MT-MFS minor cycle: solve the 2x2
/// system [P0 P1; P1 P2] [a0; a1] = [res0; res1] at the peak, then
///   res0 -= a0 T0 + a1 T1,  res1 -= a0 T1 + a1 T2
/// where T_m are scale-convolved PSFs and P_m their peaks. With one channel
/// x=0 and this reduces exactly to Högbom / multi-scale CLEAN of I0.
/// sigma_chan is the noise per visibility component.
fn image_and_clean(vis: &[Vis], dims: VisDims, inp: &RadioInput, dl: f64, sigma_chan: f64,
                   theta_b: f64, aproj: Option<&AProj>) -> Imaging {
    let du = 1.0 / (M as f64 * dl);
    // Grid cells of a visibility and its conjugate.
    let wrap = |k: i32| k.rem_euclid(M as i32) as usize;
    let cells: Vec<(usize, usize)> = vis.iter().map(|v| {
        let (iu, iv) = ((v.u / du).round() as i32, (v.v / du).round() as i32);
        (wrap(iv) * M + wrap(iu), wrap(-iv) * M + wrap(-iu))
    }).collect();
    let mut density = vec![0.0f64; M * M];
    for (v, &(p, m)) in vis.iter().zip(&cells) {
        if v.flagged { continue; }
        density[p] += 1.0;
        density[m] += 1.0;
    }
    let alpha_w = ((2.0 - inp.robust.clamp(-2.0, 2.0)) / 4.0).clamp(0.0, 1.0);
    let taper_k = -2.7726 * inp.taper.clamp(0.0, 1.0).powi(2);
    let weights: Vec<f64> = vis.iter().zip(&cells).map(|(v, &(p, _))| {
        if v.flagged { return 0.0; }
        (taper_k * (v.u * v.u + v.v * v.v)).exp() / density[p].max(1.0).powf(alpha_w)
    }).collect();
    let w1: f64 = weights.iter().sum();
    let w2: f64 = weights.iter().map(|w| w * w).sum();
    let wsum = (2.0 * w1).max(1e-12);
    // Image noise for these weights: sigma sqrt(sum w^2) / sum w. Natural
    // weighting gives the radiometer limit; anything else is noisier.
    let sigma_img = if w1 > 0.0 { sigma_chan * w2.sqrt() / w1 } else { 0.0 };
    let multi_freq = dims.nchan > 1 && vis.iter().any(|v| v.x.abs() > 1e-9);
    // Grid value(n) (complex, one per visibility) with its conjugate.
    let grid = |value: &dyn Fn(usize) -> (f64, f64)| -> Vec<f64> {
        let mut g = vec![0.0f64; 2 * M * M];
        for (n, &(p, m)) in cells.iter().enumerate() {
            if weights[n] == 0.0 { continue; }
            let (re, im) = value(n);
            let s = weights[n] / wsum;
            g[2 * p] += s * re;
            g[2 * p + 1] += s * im;
            g[2 * m] += s * re;
            g[2 * m + 1] -= s * im;
        }
        g
    };
    let (dirty, beam) = ifft2_images(&grid(&|n| (vis[n].re, vis[n].im)), &grid(&|_| (1.0, 0.0)));
    let (dirty1, psf1, psf2) = if multi_freq {
        let gw1 = grid(&|n| (vis[n].x, 0.0));
        let (d1, p1) = ifft2_images(&grid(&|n| (vis[n].x * vis[n].re, vis[n].x * vis[n].im)), &gw1);
        let (p2, _) = ifft2_images(&grid(&|n| (vis[n].x * vis[n].x, 0.0)), &gw1);
        (d1, p1, p2)
    } else {
        (Vec::new(), Vec::new(), Vec::new())
    };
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
    for r in (M - N) / 2 + 1..(M + N) / 2 {
        for c in (M - N) / 2 + 1..(M + N) / 2 {
            let dx = c as f64 - M as f64 / 2.0;
            let dy = r as f64 - M as f64 / 2.0;
            if dx.hypot(dy) > excl { sidelobe = sidelobe.max(beam[r * M + c].abs()); }
        }
    }
    // With w-correction the PSF depends on source distance from the phase
    // centre (non-coplanar baselines defocus off-axis sources), so templates
    // are cached per radial bin of q(r); without it one bin at q=0.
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
        let step = if inp.iono_correct > 0.5 { 2.5 } else { 5.0 };
        let n = (20.0f64 / step) as usize + 1;
        (0..n * n).map(|k| {
            let (cx, cy) = (-10.0 + step * (k % n) as f64, -10.0 + step * (k / n) as f64);
            (cx, cy, if w_correct { q_of_r(cx.hypot(cy), theta_b) } else { 0.0 })
        }).collect()
    } else if w_correct {
        [0.0, 1.5, 3.0, 4.5, 6.0, 8.0, 10.0, 13.0]
            .iter().map(|&r| (0.0, 0.0, q_of_r(r, theta_b))).collect()
    } else {
        vec![(0.0, 0.0, 0.0)]
    };
    /// Scale-convolved PSFs, normalised to T0 peak = 1; pf_m = PSF_m there.
    /// A phase screen also moves a source: (ox, oy) is where the template
    /// peaks relative to the true position, so a component found at the
    /// residual peak belongs at peak - (ox, oy).
    struct Template { t: [Vec<f64>; 3], pf: [f64; 3], ox: isize, oy: isize }
    let no_pb = AProj { offsets: vec![(0.0, 0.0); dims.na], q_ang: vec![0.0], pb: 1e9,
        centers: vec![(0.0, 0.0)], iono_modes: Vec::new(), ant_pos: vec![(0.0, 0.0)],
        iono_rms: 0.0, iono_est: None, iono_est_steps: 1, wideband: true };
    let position_psfs = |bin: (f64, f64, f64)| -> [Vec<f64>; 3] {
        let (cx, cy, q) = bin;
        if q.abs() < 1e-12 && aproj.is_none() {
            return [beam.clone(), psf1.clone(), psf2.clone()];
        }
        // PSF for a source at the bin centre: weights carry the w phase and
        // the direction-dependent response A_i A_j / S, screen phase included.
        let comp = ModelComp { pos: (0.0, 0.0), dir: (cx, cy), q, flux: 1.0, flux1: 0.0,
                               sigma: 0.0, group: 0 };
        let ap = aproj.unwrap_or(&no_pb);
        let resp = predict(vis, dims, &[comp], 1, ap, true);
        let g0 = grid(&|n| resp[n]);
        if !multi_freq {
            let (p0, _) = ifft2_images(&g0, &g0);
            return [p0, Vec::new(), Vec::new()];
        }
        let scaled = |m: i32| grid(&|n| {
            let k = vis[n].x.powi(m);
            (resp[n].0 * k, resp[n].1 * k)
        });
        let (p0, p1) = ifft2_images(&g0, &scaled(1));
        let g2 = scaled(2);
        let (p2, _) = ifft2_images(&g2, &g2);
        [p0, p1, p2]
    };
    let mut psf_cache: Vec<Option<[Vec<f64>; 3]>> = (0..bins.len()).map(|_| None).collect();
    let mut cache: Vec<Option<Template>> = (0..bins.len() * scales.len()).map(|_| None).collect();
    let centre = (M / 2) * M + M / 2;
    // CLEAN minor cycle.
    let peak_all = |img: &[f64]| img.iter().cloned().fold(f64::MIN, f64::max);
    let dirty_peak = peak_all(&dirty);
    let lo = M / 2 - N / 2 + 8;
    let hi = M / 2 + N / 2 - 8;
    // Stokes Q/U/V can peak negative: thresholds use |peak|.
    let dirty_abs = peak_abs(&dirty, lo, hi).0;
    let threshold = (3.0 * sigma_img).max(0.01 * dirty_abs).max(1e-12);
    let mut residual = dirty.clone();
    let mut residual1 = dirty1;
    let mut components: Vec<CleanComp> = Vec::new();
    let max_iter = inp.clean_iter.clamp(0.0, 5000.0) as usize;
    let gain = inp.clean_gain.clamp(0.01, 1.0);
    let mut iter_done = 0usize;
    // Only the displayed field is searched, so point CLEAN need not update
    // the zero-padded margin on every iteration. Multi-scale fits windows
    // that reach into it, and feathering needs the whole image.
    let full = inp.clean_mode > 0.5 || inp.feather > 0.5;
    let (win_lo, win_hi) = if full { (0, M) } else { ((M - N) / 2, (M + N) / 2) };
    // Least-squares amplitude of a template at (bx,by) in an image.
    let ls_amp = |img: &[f64], t: &[f64], bx: usize, by: usize, rad: usize| -> (f64, f64) {
        let (mut num, mut den) = (0.0, 0.0);
        let (c0, c1) = (bx.saturating_sub(rad), (bx + rad + 1).min(M));
        for r in by.saturating_sub(rad)..(by + rad + 1).min(M) {
            let br = r + M / 2 - by;
            let trow = &t[br * M + c0 + M / 2 - bx..br * M + c1 + M / 2 - bx];
            for (x, tv) in img[r * M + c0..r * M + c1].iter().zip(trow) {
                num += x * tv;
                den += tv * tv;
            }
        }
        if den > 1e-12 { (num / den, den) } else { (0.0, 0.0) }
    };
    let mut lowest = f64::INFINITY;
    while iter_done < max_iter {
        let (best, bx, by) = peak_abs(&residual, lo, hi);
        // Threshold also stops an empty (fully flagged) data set.
        if best < threshold { break; }
        // Divergence guard: mismatched DD templates (bin edges, deep
        // cleaning) can amplify instead of subtract. Stop rather than
        // run away to unphysical fluxes.
        if best > 2.0 * lowest { break; }
        lowest = lowest.min(best);
        let bin = if bins.len() > 1 {
            let x = (bx as f64 - M as f64 / 2.0) * dl;
            let y = (by as f64 - M as f64 / 2.0) * dl;
            let q = q_of_r(x.hypot(y), theta_b);
            let dist = |b: &(f64, f64, f64)| if aproj.is_some() {
                (b.0 - x).powi(2) + (b.1 - y).powi(2)
            } else {
                (b.2 - q).abs()
            };
            bins.iter().enumerate()
                .min_by(|a, b| dist(a.1).total_cmp(&dist(b.1)))
                .map_or(0, |(i, _)| i)
        } else { 0 };
        for (si, &sigma) in scales.iter().enumerate() {
            let slot = &mut cache[bin * scales.len() + si];
            if slot.is_some() { continue; }
            let psfs = psf_cache[bin].get_or_insert_with(|| position_psfs(bins[bin]));
            let mut t = [Vec::new(), Vec::new(), Vec::new()];
            let mut pf = [0.0; 3];
            for m in 0..if multi_freq { 3 } else { 1 } {
                t[m] = convolve_gauss(&psfs[m], sigma);
            }
            // The peak is within a couple of beams of the centre.
            let reach = (2.0 * fwhm_pix).ceil().min(24.0) as usize;
            let (mut at, mut ox, mut oy) = (centre, 0isize, 0isize);
            if aproj.is_some() {
                for r in M / 2 - reach..=M / 2 + reach {
                    for c in M / 2 - reach..=M / 2 + reach {
                        if t[0][r * M + c] > t[0][at] * (1.0 + 1e-9) {
                            at = r * M + c;
                            (ox, oy) = (c as isize - M as isize / 2, r as isize - M as isize / 2);
                        }
                    }
                }
            }
            for m in 0..if multi_freq { 3 } else { 1 } { pf[m] = t[m][at]; }
            pf[0] = pf[0].max(1e-6);
            for img in t.iter_mut() { for x in img.iter_mut() { *x /= pf[0]; } }
            *slot = Some(Template { t, pf, ox, oy });
        }
        // Choose the scale explaining the most residual energy at the peak,
        // with a mild bias toward larger scales (Cornwell scale bias).
        let mut chosen = 0usize;
        let (mut r0, mut r1) = (residual[by * M + bx],
                                if multi_freq { residual1[by * M + bx] } else { 0.0 });
        if scales.len() > 1 {
            let radius = |sigma: f64| ((3.0 * (sigma + fwhm_pix)).ceil() as usize).clamp(6, 64);
            let mut best_score = f64::MIN;
            for (si, &sigma) in scales.iter().enumerate() {
                let tp = cache[bin * scales.len() + si].as_ref().unwrap();
                let (cx, cy) = source_pixel(bx, by, tp.ox, tp.oy);
                let (a, den) = ls_amp(&residual, &tp.t[0], cx, cy, radius(sigma));
                let bias = 1.0 + 0.1 * (1.0 + sigma / fwhm_pix.max(1.0)).ln();
                let score = a * a * den * bias;
                if score > best_score {
                    best_score = score;
                    chosen = si;
                    r0 = a;
                }
            }
            if multi_freq {
                let tp = cache[bin * scales.len() + chosen].as_ref().unwrap();
                let (cx, cy) = source_pixel(bx, by, tp.ox, tp.oy);
                r1 = ls_amp(&residual1, &tp.t[0], cx, cy, radius(scales[chosen])).0;
            }
        }
        let Template { t, pf, ox, oy } = cache[bin * scales.len() + chosen].as_ref().unwrap();
        // Joint solve for the two Taylor coefficients at the peak.
        let det = pf[0] * pf[2] - pf[1] * pf[1];
        let (a0, a1) = if multi_freq && det > 1e-3 * pf[0] * pf[0] {
            ((pf[2] * r0 - pf[1] * r1) / det, (pf[0] * r1 - pf[1] * r0) / det)
        } else {
            (r0 / pf[0], 0.0)
        };
        let (flux, flux1) = (gain * a0, gain * a1);
        let (bx, by) = source_pixel(bx, by, *ox, *oy);
        components.push(CleanComp { bx, by, flux, flux1, sigma: scales[chosen] });
        // Subtract templates over the whole window (truncating to the beam
        // core diverges on fringe beams, decision D9).
        let (s0, s1) = (flux * pf[0], flux1 * pf[0]);
        let c_lo = win_lo.max(bx.saturating_sub(M / 2));
        let c_hi = win_hi.min(bx + M / 2);
        for r in win_lo.max(by.saturating_sub(M / 2))..win_hi.min(by + M / 2) {
            let br = (r + M / 2 - by) * M;
            let tr = br + c_lo + M / 2 - bx..br + c_hi + M / 2 - bx;
            let row = &mut residual[r * M + c_lo..r * M + c_hi];
            if multi_freq {
                let row1 = &mut residual1[r * M + c_lo..r * M + c_hi];
                for ((((x, y), t0), t1), t2) in row.iter_mut().zip(row1)
                    .zip(&t[0][tr.clone()]).zip(&t[1][tr.clone()]).zip(&t[2][tr]) {
                    *x -= s0 * t0 + s1 * t1;
                    *y -= s0 * t1 + s1 * t2;
                }
            } else {
                for (x, t0) in row.iter_mut().zip(&t[0][tr]) { *x -= s0 * t0; }
            }
        }
        iter_done += 1;
    }
    let recovered: f64 = components.iter().map(|c| c.flux).sum();
    let (sigma_x, sigma_y) = clean_beam(fwhm_x, fwhm_y);
    let mut clean = residual.clone();
    let mut stamps0 = vec![0.0f64; M * M];
    let mut stamps1 = vec![0.0f64; M * M];
    for c in merge_components(&components, 1.0, 0.0, usize::MAX) {
        let sx = sigma_x.hypot(c.sigma);
        let sy = sigma_y.hypot(c.sigma);
        let k = sigma_x * sigma_y / (sx * sy);
        let (px, py) = (c.pos.0 + M as f64 / 2.0, c.pos.1 + M as f64 / 2.0);
        stamp_gauss(&mut stamps0, px, py, c.flux * k, sx, sy);
        if multi_freq { stamp_gauss(&mut stamps1, px, py, c.flux1 * k, sx, sy); }
    }
    for (x, s) in clean.iter_mut().zip(&stamps0) { *x += s; }
    // Alpha map from restored components only, masked where I0 is faint.
    let peak0 = stamps0.iter().cloned().fold(0.0f64, f64::max);
    let mut alpha_img = vec![999.0f64; M * M];
    if multi_freq && peak0 > 0.0 {
        for n in 0..M * M {
            if stamps0[n] > 0.08 * peak0 {
                alpha_img[n] = (stamps1[n] / stamps0[n]).clamp(-3.0, 2.0);
            }
        }
    }
    let occupied = density.iter().filter(|&&d| d > 0.0).count() as f64;
    Imaging { beam, dirty, clean, residual, alpha_img, components, dirty_peak,
              iter_done, recovered, fwhm_x, fwhm_y, sidelobe, wsum, occupied, sigma_img }
}

/// True source pixel for a residual peak, given the template peak offset.
fn source_pixel(bx: usize, by: usize, ox: isize, oy: isize) -> (usize, usize) {
    let shift = |b: usize, o: isize| (b as isize - o).clamp(0, M as isize - 1) as usize;
    (shift(bx, ox), shift(by, oy))
}

/// Restoring-beam sigmas (pixels) from the dirty-beam FWHMs.
fn clean_beam(fwhm_x: f64, fwhm_y: f64) -> (f64, f64) {
    ((fwhm_x.min(28.0) / 2.3548).max(0.6), (fwhm_y.min(28.0) / 2.3548).max(0.6))
}

/// Closure phase / amplitude residuals against the true sky.
/// Antenna-based gains cancel exactly in these quantities, so with only
/// calibration errors present the residuals stay at the thermal-noise
/// level no matter how large the phase errors are. Returns
/// (phase rms deg, amplitude rms %, triangles used).
fn closure_stats(vis: &[Vis], dims: VisDims) -> (f64, f64, f64) {
    let VisDims { na, steps, .. } = dims;
    if na < 3 { return (0.0, 0.0, 0.0); }
    let get = |step: usize, i: usize, j: usize| -> &Vis {
        // First pointing and channel of each (step, baseline).
        &vis[dims.index(0, step, i, j, 0)]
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

/// StEFCal: solve V_obs = g_i conj(g_j) V_model for antenna gains by
/// alternating least squares, averaging every second iterate so the fixed
/// point does not oscillate. fix_scale pins the mean log amplitude to 0
/// (degenerate when the model flux is itself being solved for).
fn solve_gains(vis: &[Vis], idx: &[usize], model: &dyn Fn(usize) -> (f64, f64),
               na: usize, amp_mode: bool, fix_scale: bool) -> Vec<(f64, f64)> {
    let mut g = vec![(1.0f64, 0.0f64); na];
    let data: Vec<(usize, usize, f64, f64, f64)> = idx.iter().filter(|&&n| !vis[n].flagged)
        .map(|&n| {
            // conj(Vm) Vobs and |Vm|^2
            let ((mr, mi), v) = (model(n), &vis[n]);
            (v.i, v.j, mr * v.re + mi * v.im, mr * v.im - mi * v.re, mr * mr + mi * mi)
        }).collect();
    for it in 0..60 {
        let mut num = vec![(0.0f64, 0.0f64); na];
        let mut den = vec![0.0f64; na];
        for &(i, j, cr, ci, m2) in &data {
            let (gi, gj) = (g[i], g[j]);
            // g_i <- g_j conj(Vm) Vobs;  g_j <- g_i Vm conj(Vobs)
            num[i].0 += gj.0 * cr - gj.1 * ci;
            num[i].1 += gj.0 * ci + gj.1 * cr;
            den[i] += (gj.0 * gj.0 + gj.1 * gj.1) * m2;
            num[j].0 += gi.0 * cr + gi.1 * ci;
            num[j].1 += gi.1 * cr - gi.0 * ci;
            den[j] += (gi.0 * gi.0 + gi.1 * gi.1) * m2;
        }
        let mut change = 0.0f64;
        for a in 0..na {
            if den[a] <= 1e-12 { continue; }
            let mut n = (num[a].0 / den[a], num[a].1 / den[a]);
            if it % 2 == 1 { n = (0.5 * (n.0 + g[a].0), 0.5 * (n.1 + g[a].1)); }
            if !amp_mode {
                let m = n.0.hypot(n.1).max(1e-12);
                n = (n.0 / m, n.1 / m);
            }
            change = change.max((n.0 - g[a].0).hypot(n.1 - g[a].1));
            g[a] = n;
        }
        if change < 1e-9 { break; }
    }
    // Reference phase on antenna 0, optional unit mean amplitude.
    let m0 = g[0].0.hypot(g[0].1).max(1e-12);
    let (mut cr, mut ci) = (g[0].0 / m0, -g[0].1 / m0);
    if amp_mode && fix_scale {
        let mean_log = g.iter().map(|x| x.0.hypot(x.1).max(1e-12).ln()).sum::<f64>() / na as f64;
        cr *= (-mean_log).exp();
        ci *= (-mean_log).exp();
    }
    for x in g.iter_mut() { *x = (x.0 * cr - x.1 * ci, x.0 * ci + x.1 * cr); }
    g
}

/// Divide antenna gains out: Vcorr = Vobs / (g_i conj(g_j)).
fn apply_gains(vis: &mut [Vis], idx: &[usize], g: &[(f64, f64)]) {
    for &n in idx {
        let v = &mut vis[n];
        let (gi, gj) = (g[v.i], g[v.j]);
        let dr = gi.0 * gj.0 + gi.1 * gj.1;
        let di = gi.1 * gj.0 - gi.0 * gj.1;
        let dd = (dr * dr + di * di).max(1e-12);
        (v.re, v.im) = ((v.re * dr + v.im * di) / dd, (v.im * dr - v.re * di) / dd);
    }
}

/// One self-calibration round: predict model visibilities from the CLEAN
/// components, solve antenna gains per pointing and solution interval on
/// Stokes I, and divide them out of all four Stokes sets. Returns
/// (residual gain phase rms deg, gain amp rms %).
fn selfcal_correct(stokes: [&mut Vec<Vis>; 4], components: &[CleanComp], dl: f64, theta_b: f64,
                   aproj: &AProj, dims: VisDims, solint: usize, amp_mode: bool) -> (f64, f64) {
    let model = merge_components(components, dl, theta_b, 400);
    if model.is_empty() || dims.na < 2 { return (0.0, 0.0); }
    let vm = predict(stokes[0], dims, &model, 1, aproj, false);
    let solint = solint.max(1);
    let mut intervals = Vec::new();
    for pt in 0..dims.npt {
        for start in (0..dims.steps).step_by(solint) {
            let end = (start + solint).min(dims.steps);
            let idx: Vec<usize> = ((pt * dims.steps + start) * dims.block()
                ..(pt * dims.steps + end) * dims.block()).collect();
            let g = solve_gains(stokes[0], &idx, &|n| vm[n], dims.na, amp_mode, true);
            intervals.push((idx, g));
        }
    }
    for set in stokes {
        for (idx, g) in &intervals { apply_gains(set, idx, g); }
    }
    let gains: Vec<(f64, f64)> = intervals.into_iter().flat_map(|(_, g)| g).collect();
    let n = gains.len() as f64;
    let phase_rms = (gains.iter().map(|x| x.1.atan2(x.0).powi(2)).sum::<f64>() / n)
        .sqrt().to_degrees();
    let amp_rms = (gains.iter().map(|x| (x.0.hypot(x.1) - 1.0).powi(2)).sum::<f64>() / n)
        .sqrt() * 100.0;
    (phase_rms, amp_rms)
}

/// Facet centres: 5x5 grid, -10..10 beams in 5-beam steps.
pub fn facet_index(x: f64, y: f64) -> usize {
    let ix = ((x + 10.0) / 5.0).round().clamp(0.0, 4.0) as usize;
    let iy = ((y + 10.0) / 5.0).round().clamp(0.0, 4.0) as usize;
    iy * 5 + ix
}

const NFACET: usize = 25;
const NBLOCK: usize = 6;
fn time_block(step: usize, steps: usize) -> usize {
    (step * NBLOCK / steps.max(1)).min(NBLOCK - 1)
}

/// Facet calibration: estimate per-antenna ionospheric phases per
/// facet from the data itself. Model = aggregated CLEAN components
/// from an uncorrected first pass. For each facet, other facets'
/// model (with current phase estimates) is peeled from the
/// visibilities, then antenna phases toward this facet are solved by
/// iterative weighted phasor averaging (phase scaled to f0 via the
/// dispersive 1/nu law). Two peeling rounds. Returns (estimates
/// [facet][time block][antenna], rms baseline-phase error vs the true
/// screen in degrees, using the block-averaged true phase).
fn estimate_facet_phases(
    vis: &[Vis], components: &[CleanComp], dl: f64, theta_b: f64,
    aproj: &AProj, truth: &AProj, dims: VisDims,
) -> (Vec<Vec<Vec<f64>>>, f64) {
    let VisDims { na, steps, .. } = dims;
    let mut est = vec![vec![vec![0.0; na]; NBLOCK]; NFACET];
    let mut model = merge_components(components, dl, theta_b, 300);
    if model.is_empty() { return (est, 0.0); }
    let mut facet_flux = [0.0f64; NFACET];
    for c in model.iter_mut() {
        c.group = facet_index(c.pos.0, c.pos.1);
        facet_flux[c.group] += c.flux.abs();
    }
    // Facets with negligible model flux are left at zero phase.
    let active: Vec<usize> = (0..NFACET).filter(|&f| facet_flux[f] >= 0.02).collect();
    let vm = predict(vis, dims, &model, NFACET, aproj, false);
    for _round in 0..2 {
        for &facet in &active {
            // Peeled residual against the facet model, per time block:
            // (i, j, |Vm|^2 exp(i delta)) with delta = phi_j - phi_i at f0.
            let mut eqs: Vec<Vec<(usize, usize, f64, f64)>> = vec![Vec::new(); NBLOCK];
            for (n, v) in vis.iter().enumerate() {
                let (mr, mi) = vm[n * NFACET + facet];
                let w = mr * mr + mi * mi;
                if v.flagged || w < 1e-9 { continue; }
                let blk = time_block(v.step, steps);
                let (mut re, mut im) = (v.re, v.im);
                for (f2, ests) in est.iter().enumerate() {
                    let (pr, pi) = vm[n * NFACET + f2];
                    if f2 == facet || (pr == 0.0 && pi == 0.0) { continue; }
                    let dphi = (ests[blk][v.j] - ests[blk][v.i]) / (1.0 + v.x);
                    let (s, c) = dphi.sin_cos();
                    re -= pr * c - pi * s;
                    im -= pr * s + pi * c;
                }
                let delta = (im * mr - re * mi).atan2(re * mr + im * mi) * (1.0 + v.x);
                let (s, c) = delta.sin_cos();
                eqs[blk].push((v.i, v.j, w * c, w * s));
            }
            for (blk, eq) in eqs.iter().enumerate() {
                let mut g: Vec<(f64, f64)> = est[facet][blk].iter()
                    .map(|p| (p.cos(), p.sin())).collect();
                for _ in 0..25 {
                    let mut sums = vec![(0.0f64, 0.0f64); na];
                    for &(i, j, c, s) in eq {
                        // phi_i = phi_j - delta,  phi_j = phi_i + delta
                        sums[i].0 += g[j].0 * c + g[j].1 * s;
                        sums[i].1 += g[j].1 * c - g[j].0 * s;
                        sums[j].0 += g[i].0 * c - g[i].1 * s;
                        sums[j].1 += g[i].1 * c + g[i].0 * s;
                    }
                    for (x, s) in g.iter_mut().zip(&sums) {
                        let m = s.0.hypot(s.1);
                        if m > 0.0 { *x = (s.0 / m, s.1 / m); }
                    }
                }
                // Reference: circular mean phase zero (degenerate).
                let (cs, ss) = g.iter().fold((0.0, 0.0), |a, x| (a.0 + x.0, a.1 + x.1));
                for (p, x) in est[facet][blk].iter_mut().zip(&g) {
                    *p = (x.1 * cs - x.0 * ss).atan2(x.0 * cs + x.1 * ss);
                }
            }
        }
    }
    // Error vs block-averaged true screen, per facet with flux.
    let (mut se, mut cnt) = (0.0, 0usize);
    for &facet in &active {
        let cx = -10.0 + 5.0 * (facet % 5) as f64;
        let cy = -10.0 + 5.0 * (facet / 5) as f64;
        for blk in 0..NBLOCK {
            let in_blk: Vec<usize> = (0..steps).filter(|&s| time_block(s, steps) == blk).collect();
            if in_blk.is_empty() { continue; }
            let true_phi: Vec<f64> = (0..na).map(|a| in_blk.iter()
                .map(|&st| truth.iono_phase(a, st, cx, cy)).sum::<f64>()
                / in_blk.len() as f64).collect();
            // Baseline-difference error (wrap- and reference-safe).
            for a in 0..na {
                for b in a + 1..na {
                    let d = wrap_phase((est[facet][blk][b] - est[facet][blk][a])
                        - (true_phi[b] - true_phi[a]));
                    se += d * d;
                    cnt += 1;
                }
            }
        }
    }
    let err_deg = if cnt > 0 { (se / cnt as f64).sqrt().to_degrees() } else { 0.0 };
    (est, err_deg)
}

/// Wrap a phase to [-pi, pi].
fn wrap_phase(d: f64) -> f64 {
    d - 2.0 * PI * (d / (2.0 * PI)).round()
}

fn median(mut a: Vec<f64>) -> f64 {
    if a.is_empty() { return 0.0; }
    a.sort_by(f64::total_cmp);
    a[a.len() / 2]
}

/// RFI flagger (AOFlagger-lite). Strategy 1: whole-channel flag, a
/// narrowband transmitter raises its channel's median amplitude far above
/// the rest. Strategy 2: whole-step flag, impulsive bursts raise a time
/// step's median. Strategy 3: per-channel MAD sigma clip, two passes.
/// Returns the flagged fraction.
fn flag_rfi(vis: &mut [Vis], dims: VisDims, thresh: f64) -> f64 {
    let amp = |v: &Vis| v.re.hypot(v.im);
    let outliers = |med: &[f64]| -> Vec<bool> {
        let m = median(med.to_vec());
        let mad = median(med.iter().map(|x| (x - m).abs()).collect()).max(0.02 * m);
        med.iter().map(|x| *x > m + thresh * 1.4826 * mad).collect()
    };
    let chan_med: Vec<f64> = (0..dims.nchan).map(|ch| median(
        vis.iter().filter(|v| v.chan == ch).map(amp).collect())).collect();
    let bad = outliers(&chan_med);
    for v in vis.iter_mut() { v.flagged |= bad[v.chan]; }
    let step_med: Vec<f64> = (0..dims.steps).map(|st| median(
        vis.iter().filter(|v| v.step == st && !v.flagged).map(amp).collect())).collect();
    let bad = outliers(&step_med);
    for v in vis.iter_mut() { v.flagged |= bad[v.step]; }
    for _pass in 0..2 {
        for ch in 0..dims.nchan {
            let amps: Vec<f64> = vis.iter()
                .filter(|v| v.chan == ch && !v.flagged).map(amp).collect();
            if amps.len() < 16 { continue; }
            let med = median(amps.clone());
            let mad = median(amps.iter().map(|a| (a - med).abs()).collect()).max(1e-6);
            let cut = med + thresh * 1.4826 * mad;
            for v in vis.iter_mut() {
                if v.chan == ch && v.re.hypot(v.im) > cut { v.flagged = true; }
            }
        }
    }
    vis.iter().filter(|v| v.flagged).count() as f64 / vis.len().max(1) as f64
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
    let dl = inp.dl_beams.clamp(0.05, 0.8);
    // Wide-field scenario: field_deg sets the synthesized beam size in
    // radians (image width / beams across), making the w-term phase
    // w*(sqrt(1-l^2-m^2)-1) significant. 0 = physical theta (negligible).
    let theta_b = if inp.field_deg > 0.1 {
        inp.field_deg.to_radians() / (N as f64 * dl)
    } else {
        theta_rad
    };
    // Mosaic pointing centres (1x1 = single pointing at phase centre).
    let side = inp.mosaic_side.round().clamp(1.0, 5.0) as usize;
    let spacing = inp.mosaic_spacing.clamp(0.1, 1.5) * pb_beams;
    let centers: Vec<(f64, f64)> = (0..side).flat_map(|iy| {
        (0..side).map(move |ix| {
            ((ix as f64 - (side - 1) as f64 / 2.0) * spacing,
             (iy as f64 - (side - 1) as f64 / 2.0) * spacing)
        })
    }).collect();

    // Time steps.
    let hours = inp.hours.clamp(0.0, 12.0);
    let steps = if hours < 0.05 {
        1
    } else {
        ((hours * 6.0).round() as usize).clamp(5, 49)
    };
    let t_step = if hours < 0.05 { 60.0 } else { hours * 3600.0 / steps as f64 };
    let hour_angle = |step: usize| if steps == 1 { 0.0 } else {
        (-hours / 2.0 + hours * step as f64 / (steps - 1) as f64) * 15.0f64.to_radians()
    };
    // Radiometer equation: noise on the real and on the imaginary part of
    // one full-band visibility.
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
    let npt = centers.len();
    // Per channel; the total time is split between mosaic pointings.
    let sigma_chan = sigma_vis * (nchan as f64 * npt as f64).sqrt();
    let dims = VisDims { na, npt, steps, nchan };

    // Direction-dependent primary beam: per-antenna pointing offsets
    // (separate RNG so default noise sequence is unchanged), rotating
    // with parallactic angle over the track.
    let aproj = {
        let mut prng = Rng::new(1234);
        let sig = inp.pointing_pct / 100.0 * pb_beams;
        let offsets: Vec<(f64, f64)> = (0..na)
            .map(|_| (sig * prng.gauss(), sig * prng.gauss())).collect();
        let q_ang: Vec<f64> = (0..steps).map(|step| {
            let ha = hour_angle(step);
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
        AProj { offsets, q_ang, pb: pb_beams, centers,
                iono_modes: modes, ant_pos: antennas.clone(),
                iono_rms: inp.iono_deg.max(0.0).to_radians(),
                iono_est: None, iono_est_steps: 1, wideband: true }
    };
    // Effective (mosaic-sensitivity attenuated) components.
    let comps = sky_components(inp.sky, inp.sep_beams);
    let eff: Vec<SkyComp> = comps.iter()
        .map(|&(x, y, f, s, a, pf, chi, rm, vf)| {
            (x, y, f * aproj.sensitivity(x, y, 1.0), s, a, pf, chi, rm, vf)
        })
        .collect();
    let true_flux: f64 = eff.iter().map(|c| c.2).sum();
    let alpha_true = if true_flux > 0.0 {
        eff.iter().map(|c| c.2 * c.4).sum::<f64>() / true_flux
    } else { 0.0 };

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

    // Visibilities. Every phase (fringe, w-term, screen) and beam factor is
    // antenna-based, V_ij = sum_k S_k E_jk conj(E_ik), so trigonometry is
    // per antenna; only the source-size taper is per baseline.
    let nc = eff.len();
    let nvis = npt * steps * dims.block();
    // Channel spectra: I flux, Q, U, V per component.
    let spectra: Vec<[f64; 4]> = chan_fac.iter().flat_map(|&fac| {
        let lam2 = (lambda / fac).powi(2);
        comps.iter().map(move |&(_, _, f, _, a, pf, chi0, rm_c, vf)| {
            let s = f * fac.powf(a);
            // EVPA rotates with lambda^2 (Faraday).
            let chi = chi0.to_radians() + (rm_c + inp.rm_global) * lam2;
            let p = (pf * inp.pol_scale).clamp(0.0, 1.0) * s;
            [s, p * (2.0 * chi).cos(), p * (2.0 * chi).sin(), vf * s]
        })
    }).collect();
    let leak = inp.leakage_pct / 100.0;
    let mut sets: [Vec<Vis>; 4] = std::array::from_fn(|_| Vec::with_capacity(nvis));
    let mut umax = 0.0f64;
    let mut field = vec![(0.0f64, 0.0f64); nchan * na * nc];
    let mut volt = vec![1.0f64; na];
    for pt in 0..npt {
        for step in 0..steps {
            let ha = hour_angle(step);
            let ph: Vec<f64> = (0..na).map(|_| phase_sig * rng.gauss()).collect();
            let am: Vec<f64> = (0..na).map(|_| 1.0 + amp_sig * rng.gauss()).collect();
            let ant_uvw: Vec<(f64, f64, f64)> = antennas.iter()
                .map(|&(e, n)| uvw(e, n, ha, dec, lat)).collect();
            for (k, &(x, y, ..)) in eff.iter().enumerate() {
                let q = q_of_r(x.hypot(y), theta_b);
                let iono: Vec<f64> = (0..na).map(|a| aproj.iono_phase(a, step, x, y)).collect();
                for (chan, &fac) in chan_fac.iter().enumerate() {
                    aproj.voltages(step, pt, x, y, fac, &mut volt);
                    for (a, &(u, v, w)) in ant_uvw.iter().enumerate() {
                        let phz = -2.0 * PI * fac * (u * x + v * y + w * q) + iono[a] / fac;
                        field[(chan * na + a) * nc + k] = (volt[a] * phz.cos(), volt[a] * phz.sin());
                    }
                }
            }
            for i in 0..na {
                for j in i + 1..na {
                    let (u0, v0, w0) = (ant_uvw[j].0 - ant_uvw[i].0,
                                        ant_uvw[j].1 - ant_uvw[i].1,
                                        ant_uvw[j].2 - ant_uvw[i].2);
                    for (chan, &fac) in chan_fac.iter().enumerate() {
                        let (u, v) = (u0 * fac, v0 * fac);
                        let r2 = u * u + v * v;
                        umax = umax.max(r2);
                        let ei = &field[(chan * na + i) * nc..][..nc];
                        let ej = &field[(chan * na + j) * nc..][..nc];
                        let mut st = [(0.0f64, 0.0f64); 4];
                        for k in 0..nc {
                            let s_ = eff[k].3;
                            let damp = if s_ > 0.0 { (-2.0 * PI * PI * s_ * s_ * r2).exp() } else { 1.0 };
                            let re = damp * (ej[k].0 * ei[k].0 + ej[k].1 * ei[k].1);
                            let im = damp * (ej[k].1 * ei[k].0 - ej[k].0 * ei[k].1);
                            for (acc, f) in st.iter_mut().zip(&spectra[chan * nc + k]) {
                                acc.0 += f * re;
                                acc.1 += f * im;
                            }
                        }
                        // Instrumental leakage I -> Q/U (D-term, phase 40 deg).
                        let (ire, iim) = st[0];
                        for (s, d) in [(1, 0.766), (2, 0.643)] {
                            st[s].0 += leak * d * ire;
                            st[s].1 += leak * d * iim;
                        }
                        let (bai, bpi) = bp_gain(i, fac);
                        let (baj, bpj) = bp_gain(j, fac);
                        let g = am[i] * am[j] * bai * baj;
                        let (sn, c) = (ph[j] - ph[i] + bpj - bpi).sin_cos();
                        for (set, &(tre, tim)) in sets.iter_mut().zip(&st) {
                            let re = g * (tre * c - tim * sn) + sigma_chan * rng.gauss();
                            let im = g * (tre * sn + tim * c) + sigma_chan * rng.gauss();
                            set.push(Vis { u, v, re, im, tre, tim, i, j, step,
                                           x: fac - 1.0, w: w0 * fac, chan, flagged: false });
                        }
                    }
                }
            }
        }
    }
    let umax = umax.sqrt();
    let [mut vis, mut vis_q, mut vis_u, mut vis_v] = sets;
    // ---- RFI injection + flagging game ----
    // Narrowband transmitter in one channel (terrestrial direction, fringe
    // phase across baselines) + broadband impulsive bursts on some time
    // steps. Stokes I only. Flagged visibilities are excluded from
    // imaging/self-cal/facet solves.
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
            flagged_frac = flag_rfi(&mut vis, dims, inp.rfi_thresh.clamp(2.0, 20.0));
        }
    }
    // Bandpass+delay calibration: per-channel antenna gains solved
    // against the true model (idealized calibrator scan), divided out.
    let mut bp_resid_deg = 0.0;
    if inp.bp_cal > 0.5 && (inp.bp_pct > 0.0 || inp.delay_ns > 0.0) {
        for (chan, &fac) in chan_fac.iter().enumerate() {
            let idx: Vec<usize> = (chan..nvis).step_by(nchan).collect();
            let g = solve_gains(&vis, &idx, &|n| (vis[n].tre, vis[n].tim), na, true, false);
            // Phase error vs the true bandpass (g = conj of the applied
            // phase), up to the arbitrary per-channel reference phase.
            let ds: Vec<f64> = g.iter().enumerate()
                .map(|(a, x)| (-x.1).atan2(x.0) - bp_gain(a, fac).1).collect();
            let (ms, mc) = ds.iter().fold((0.0, 0.0), |(a, b), d| (a + d.sin(), b + d.cos()));
            let mean = ms.atan2(mc);
            bp_resid_deg += (ds.iter().map(|d| wrap_phase(d - mean).powi(2)).sum::<f64>()
                / na as f64).sqrt().to_degrees() / nchan as f64;
            for set in [&mut vis, &mut vis_q, &mut vis_u, &mut vis_v] {
                apply_gains(set, &idx, &g);
            }
        }
    }

    // Image, then optionally self-calibrate: model from CLEAN components,
    // solve antenna gains, correct, re-image. Closure quantities are
    // measured before and after — they must not change (gains cancel).
    let du = 1.0 / (M as f64 * dl);
    let (closure_phase, closure_amp, n_closure) = closure_stats(&vis, dims);
    // What the imager is told about direction-dependent effects. Each
    // correction must be asked for: pointing offsets only with A-projection,
    // the true screen only with known-screen correction.
    let screen_on = inp.iono_correct > 0.5 && inp.iono_deg > 0.5;
    let facet_mode = inp.iono_correct > 1.5 && screen_on;
    let mut ap_img = aproj.clone();
    if inp.a_correct < 0.5 { ap_img.offsets = vec![(0.0, 0.0); na]; }
    if !screen_on || facet_mode { ap_img.iono_rms = 0.0; }
    let dd_imaging = inp.a_correct > 0.5 || npt > 1 || screen_on;
    ap_img.wideband = dd_imaging && !facet_mode;
    let image = |set: &[Vis], opts: &RadioInput, ap: &AProj| {
        image_and_clean(set, dims, opts, dl, sigma_chan, theta_b,
                        if ap.wideband { Some(ap) } else { None })
    };
    let mut img = image(&vis, inp, &ap_img);
    let mut facet_err_deg = 0.0;
    if facet_mode {
        // Estimate the screen from the uncorrected first-pass model,
        // then re-image with estimated-phase templates.
        // Two estimation rounds: the second uses the improved model
        // from the first corrected image (real facet calibration
        // iterates model and gains together).
        for _ in 0..2 {
            let (est, err) = estimate_facet_phases(
                &vis, &img.components, dl, theta_b, &ap_img, &aproj, dims);
            facet_err_deg = err;
            ap_img.iono_est = Some(est);
            ap_img.iono_est_steps = steps;
            ap_img.wideband = true;
            img = image(&vis, inp, &ap_img);
        }
    }
    let peak_before = img.dirty_peak;
    let stats = |img: &[f64]| {
        let peak = img.iter().cloned().fold(f64::MIN, f64::max);
        let mean = img.iter().sum::<f64>() / img.len() as f64;
        let rms = (img.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / img.len() as f64).sqrt();
        (peak, rms)
    };
    let resid_before = stats(&crop(&img.residual)).1;
    let rounds = inp.selfcal_rounds.clamp(0.0, 8.0) as usize;
    let (mut gain_phase_rms, mut gain_amp_rms, mut rounds_done) = (0.0, 0.0, 0usize);
    for _ in 0..rounds {
        if img.components.is_empty() { break; }
        (gain_phase_rms, gain_amp_rms) = selfcal_correct(
            [&mut vis, &mut vis_q, &mut vis_u, &mut vis_v],
            &img.components, dl, theta_b, &ap_img, dims,
            inp.solint_steps.clamp(1.0, 49.0) as usize,
            inp.selfcal_amp > 0.5,
        );
        rounds_done += 1;
        img = image(&vis, inp, &ap_img);
    }
    let (closure_phase_after, _, _) = closure_stats(&vis, dims);

    // Stokes Q/U/V imaging: same minor cycle, capped iterations.
    let mut inp_stokes = inp.clone();
    inp_stokes.clean_iter = inp.clean_iter.min(250.0);
    inp_stokes.feather = 0.0;
    let stokes_image = |set: &[Vis]| image(set, &inp_stokes, &ap_img);
    #[cfg(not(target_arch = "wasm32"))]
    let [img_q, img_u, img_v] = std::thread::scope(|s| {
        let f = &stokes_image;
        [&vis_q, &vis_u, &vis_v].map(|set| s.spawn(move || f(set)))
            .map(|h| h.join().expect("Stokes imaging thread"))
    });
    #[cfg(target_arch = "wasm32")]
    let [img_q, img_u, img_v] = [&vis_q, &vis_u, &vis_v].map(|set| stokes_image(set));

    let Imaging { beam, dirty, clean, residual, alpha_img,
                  components: img_components,
                  dirty_peak, iter_done, recovered, fwhm_x, fwhm_y,
                  sidelobe, wsum, occupied, sigma_img } = img;
    let fwhm_pix = 0.5 * (fwhm_x + fwhm_y);
    let (sigma_x, sigma_y) = clean_beam(fwhm_x, fwhm_y);
    let clean_sigma_pix = (fwhm_pix.min(24.0) / 2.3548).max(0.6);
    // Truth image: effective sky convolved with the clean beam.
    let mut truth = vec![0.0; M * M];
    for &(x, y, f, s_, _a, ..) in &eff {
        let cx = M as f64 / 2.0 + x / dl;
        let cy = M as f64 / 2.0 + y / dl;
        let (sx, sy) = (sigma_x.hypot(s_ / dl), sigma_y.hypot(s_ / dl));
        stamp_gauss(&mut truth, cx, cy, f * sigma_x * sigma_y / (sx * sy), sx, sy);
    }

    let (clean_peak, _) = stats(&crop(&clean));
    let (res_peak, res_rms) = stats(&crop(&residual));
    let (_, dirty_rms) = stats(&crop(&dirty));
    let cells_in_disc = PI * (umax / du).powi(2);
    let uv_fill = (occupied / cells_in_disc.max(1.0)).min(1.0);
    let coherence = (-phase_sig * phase_sig).exp();

    // Downsample uv points for display (both signs implicit in the UI). An
    // odd stride keeps every channel represented.
    let stride = (nvis / 6000).max(1) | 1;
    let uv: Vec<(f64, f64, f64)> = vis.iter().step_by(stride)
        .map(|v| (v.u, v.v, v.step as f64 / (steps - 1).max(1) as f64))
        .collect();

    // Polarized intensity (debiased) and EVPA, masked where I is faint.
    let (q_img, u_img, v_img) = (img_q.clean, img_u.clean, img_v.clean);
    let q_rms = stats(&crop(&img_q.residual)).1;
    let mut pol_p = vec![0.0f64; M * M];
    let mut evpa = vec![999.0f64; M * M];
    for n in 0..M * M {
        let p2 = q_img[n] * q_img[n] + u_img[n] * u_img[n] - q_rms * q_rms;
        pol_p[n] = p2.max(0.0).sqrt();
        if clean[n] > 0.08 * clean_peak && pol_p[n] > 3.0 * q_rms {
            evpa[n] = 0.5 * u_img[n].atan2(q_img[n]).to_degrees();
        }
    }
    // Fractional polarization + EVPA at the I peak (displayed field).
    let (_, px, py) = peak_abs(&clean, (M - N) / 2, (M + N) / 2);
    let peak_idx = py * M + px;
    let pol_frac_peak = if clean[peak_idx] > 0.0 {
        pol_p[peak_idx] / clean[peak_idx]
    } else { 0.0 };
    let evpa_peak = 0.5 * u_img[peak_idx].atan2(q_img[peak_idx]).to_degrees();
    // Faraday RM synthesis: per-channel Q/U dirty values at the I peak (a
    // direct Fourier sum towards one pixel, no gridding),
    // F(phi) = sum_k P_k exp(-2i phi (lambda_k^2 - lambda0^2)).
    let (lx, ly) = ((px as f64 - M as f64 / 2.0) * dl, (py as f64 - M as f64 / 2.0) * dl);
    let mut p_ch = vec![(0.0f64, 0.0f64); nchan];
    for (q, u) in vis_q.iter().zip(&vis_u) {
        let (s, c) = (2.0 * PI * (q.u * lx + q.v * ly)).sin_cos();
        p_ch[q.chan].0 += q.re * c - q.im * s;
        p_ch[q.chan].1 += u.re * c - u.im * s;
    }
    let per_chan = (nvis / nchan) as f64;
    for p in p_ch.iter_mut() { *p = (p.0 / per_chan, p.1 / per_chan); }
    let lam2_ch: Vec<f64> = chan_fac.iter().map(|f| (lambda / f).powi(2)).collect();
    let lam20 = lam2_ch.iter().sum::<f64>() / lam2_ch.len() as f64;
    let faraday_at = |phi: f64| {
        let (mut fr, mut fi) = (0.0, 0.0);
        for (&(qk, uk), l2) in p_ch.iter().zip(&lam2_ch) {
            let (s, c) = (-2.0 * phi * (l2 - lam20)).sin_cos();
            // (Q + iU) * exp(i phz)
            fr += qk * c - uk * s;
            fi += qk * s + uk * c;
        }
        fr.hypot(fi) / nchan as f64
    };
    let faraday: Vec<f64> = (0..=500).map(|b| faraday_at(-1000.0 + 4.0 * b as f64)).collect();
    // Peak on a fine grid, finer than the plotted samples.
    let (mut rm_peak, mut f_peak) = (0.0, -1.0f64);
    for k in -1000..=1000 {
        let f = faraday_at(k as f64);
        if f > f_peak * (1.0 + 1e-9) { f_peak = f; rm_peak = k as f64; }
    }
    // Bandwidth depolarization factor for the global RM.
    let depol = {
        let (mut sr, mut si) = (0.0, 0.0);
        for &l2 in &lam2_ch {
            let phz = 2.0 * inp.rm_global * l2;
            sr += phz.cos(); si += phz.sin();
        }
        sr.hypot(si) / nchan as f64
    };

    // Flat-sky (PB-corrected) image: divide by mean PB model, cutoff 0.15
    // so edge noise does not explode without bound.
    let pix = |k: usize| (k as f64 - M as f64 / 2.0) * dl;
    let recovered_corr: f64 = img_components.iter()
        .map(|c| c.flux / aproj.sensitivity(pix(c.bx), pix(c.by), 1.0).max(0.15)).sum();
    // Total-power feathering: the single-dish image (truth blurred by the
    // TP beam) supplies short spacings the interferometer misses. Its
    // transform already carries W = exp(-2 pi^2 sigma_tp^2 k^2), so
    // F = FT[TP] + (1-W) FT[clean], i.e. out = TP + clean - clean (*) TP beam.
    let mut feather_flux = 0.0;
    let mut clean_display = clean;
    if inp.feather > 0.5 {
        let sig_tp = (inp.tp_beam.max(1.0) / dl / 2.3548).max(0.6);
        let tp = convolve_gauss(&truth, sig_tp);
        let low = convolve_gauss(&clean_display, sig_tp);
        for (x, (t, l)) in clean_display.iter_mut().zip(tp.iter().zip(&low)) { *x += t - l; }
        feather_flux = clean_display.iter().sum::<f64>() / (2.0 * PI * sigma_x * sigma_y);
    }
    if inp.pb_correct > 0.5 {
        // Same correction for the reference sky, so the panels compare.
        for n in 0..M * M {
            let s = aproj.sensitivity(pix(n % M), pix(n / M), 1.0).max(0.15);
            clean_display[n] /= s;
            truth[n] /= s;
        }
    }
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
    header[61] = npt as f64;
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
/// header[80], uv triples (u, v, track position), antenna pairs, then 11 images
/// (truth/beam/dirty/clean/residual/alpha/Q/U/V/P/EVPA) + Faraday spectrum[501].
pub fn flatten_radio(r: &RadioResult) -> Vec<f64> {
    let mut out = Vec::with_capacity(80 + 3 * r.uv.len() + 2 * r.antennas.len() + 11 * N * N + r.faraday.len());
    out.extend_from_slice(&r.header);
    for &(u, v, t) in &r.uv {
        out.extend_from_slice(&[u, v, t]);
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
        // Compact but exact-enough formatting; NaN/inf are not valid JSON.
        if !x.is_finite() {
            s.push_str("null");
        } else if x.abs() >= 0.001 || *x == 0.0 {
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
