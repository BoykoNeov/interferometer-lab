//! LISA: millihertz GW sensitivity (Robson, Cornish & Liu 2019), galactic
//! binary confusion foreground, massive black-hole merger SNR with a
//! PhenomA inspiral-merger-ringdown amplitude (Ajith et al. 2007).

use std::f64::consts::PI;

#[derive(Clone, Copy)]
pub struct LisaInput {
    pub m1: f64, pub m2: f64,     // source-frame solar masses (massive BH)
    pub z: f64, pub years: f64,
}
impl Default for LisaInput {
    fn default() -> Self { LisaInput { m1: 1e5, m2: 1e5, z: 3.0, years: 4.0 } }
}
/// Rows of `curve`: f (Hz), total sqrt(S_n), instrument-only sqrt(S_n),
/// binary track sqrt(16/5 f) |h~| (0 outside its band). SNR^2 is the
/// integral of (track / total)^2 over ln f.
pub struct LisaResult { pub header: [f64; 32], pub curve: Vec<f64> }

const F_STAR: f64 = 19.09e-3; // c / (2 pi L), L = 2.5 Gm

/// Sky-averaged instrument noise PSD, 1/Hz.
fn s_instrument(f: f64) -> f64 {
    let l = 2.5e9; // arm m
    let p_oms = (15e-12f64).powi(2) * (1.0 + (2e-3 / f).powi(4));
    let p_acc = (3e-15f64).powi(2) * (1.0 + (0.4e-3 / f).powi(2))
        * (1.0 + (f / 8e-3).powi(4)) / (2.0 * PI * f).powi(4);
    (10.0 / (3.0 * l * l)) * (p_oms + 2.0 * (1.0 + (f / F_STAR).cos().powi(2)) * p_acc)
        * (1.0 + 0.6 * (f / F_STAR).powi(2))
}

/// Unresolved galactic binaries, 1/Hz. Fit parameters exist for 0.5, 1, 2
/// and 4 yr (more binaries are resolved and removed with time);
/// interpolated in between, held outside.
fn s_confusion(f: f64, years: f64) -> f64 {
    // The fit has vanished by 10 mHz; far above, exp() overflows (inf * 0).
    if f > 0.02 { return 0.0; }
    // years, alpha, beta, kappa, gamma, f_knee
    const FIT: [[f64; 6]; 4] = [
        [0.5, 0.133, 243.0, 482.0, 917.0, 0.00258],
        [1.0, 0.171, 292.0, 1020.0, 1680.0, 0.00215],
        [2.0, 0.165, 299.0, 611.0, 1340.0, 0.00173],
        [4.0, 0.138, -221.0, 521.0, 1680.0, 0.00113],
    ];
    let s = |p: &[f64; 6]| 9e-45 * f.powf(-7.0 / 3.0)
        * (-f.powf(p[1]) + p[2] * f * (p[3] * f).sin()).exp()
        * (1.0 + (p[4] * (p[5] - f)).tanh());
    let y = years.clamp(0.5, 4.0);
    let i = FIT.iter().rposition(|p| p[0] <= y).unwrap_or(0).min(2);
    let w = (y / FIT[i][0]).ln() / (FIT[i + 1][0] / FIT[i][0]).ln();
    s(&FIT[i]) * (1.0 - w) + s(&FIT[i + 1]) * w
}

/// PhenomA amplitude |h~(f)| of a binary of redshifted masses (Msun) at
/// luminosity distance dl (m), optimally oriented.
struct PhenomA { amp: f64, merge: f64, ring: f64, sigma: f64, cut: f64 }
impl PhenomA {
    fn new(m1: f64, m2: f64, dl: f64) -> Self {
        const TSUN: f64 = 4.925_491e-6; // G Msun / c^3
        let m = (m1 + m2) * TSUN;
        let eta = m1 * m2 / (m1 + m2).powi(2);
        let k = |a: f64, b: f64, c: f64| (a * eta * eta + b * eta + c) / (PI * m);
        let merge = k(0.29740, 0.044810, 0.095560);
        let amp = (5.0 * eta / 24.0).sqrt() * PI.powf(-2.0 / 3.0)
            * m.powf(5.0 / 6.0) * (2.998e8 / dl) * merge.powf(-7.0 / 6.0);
        PhenomA { amp, merge, ring: k(0.59411, 0.089794, 0.19111),
            sigma: k(0.50801, 0.077515, 0.022369), cut: k(0.84845, 0.12848, 0.27299) }
    }
    fn h(&self, f: f64) -> f64 {
        let x = f / self.merge;
        self.amp * if f < self.merge { x.powf(-7.0 / 6.0) }
        else if f < self.ring { x.powf(-2.0 / 3.0) }
        else if f < self.cut {
            let hw2 = self.sigma * self.sigma / 4.0;
            (self.ring / self.merge).powf(-2.0 / 3.0) * hw2 / ((f - self.ring).powi(2) + hw2)
        } else { 0.0 }
    }
}

pub fn simulate_lisa(inp: &LisaInput) -> LisaResult {
    let zp = 1.0 + inp.z;
    let (m1, m2) = (inp.m1 * zp, inp.m2 * zp);
    let dl_gpc = crate::eor::comoving_mpc(inp.z) * zp / 1000.0;
    let wave = PhenomA::new(m1, m2, dl_gpc * 3.086e25);
    let f_isco = 4397.0 / (m1 + m2);
    // Frequency when the mission starts, if merger ends it:
    // f0 = (5 / (256 T))^(3/8) (G Mc/c^3)^(-5/8) / pi.
    let tc = (m1 * m2).powf(0.6) / (m1 + m2).powf(0.2) * 4.925_491e-6;
    let t_obs = inp.years.max(0.01) * 3.156e7;
    let f_start = ((5.0 / (256.0 * t_obs)).powf(0.375) * tc.powf(-0.625) / PI).max(1e-5);

    let n = 300;
    let mut curve = Vec::with_capacity(4 * n);
    let (mut best_f, mut best_asd) = (0.0, f64::MAX);
    for i in 0..n {
        let f = 1e-5 * (1.0f64 / 1e-5).powf(i as f64 / (n - 1) as f64);
        let inst = s_instrument(f);
        let total = (inst + s_confusion(f, inp.years)).sqrt();
        if total < best_asd { best_asd = total; best_f = f; }
        let track = if f >= f_start { (3.2 * f).sqrt() * wave.h(f) } else { 0.0 };
        curve.extend([f, total, inst.sqrt(), track]);
    }
    // Sky/polarisation/inclination-averaged SNR^2 = 16/5 int |h~|^2/S_n df
    // (Robson+2019 eq. 26), midpoint rule in ln f.
    // The band ends at 1 Hz, so light binaries leave it before merging.
    let snr2 = |hi: f64| {
        let hi = hi.min(1.0);
        let nf = 1000;
        let span = (hi / f_start).ln();
        if span <= 0.0 { return 0.0; }
        (0..nf).map(|i| {
            let f = f_start * (span * (i as f64 + 0.5) / nf as f64).exp();
            3.2 * f * wave.h(f).powi(2) / (s_instrument(f) + s_confusion(f, inp.years))
                * span / nf as f64
        }).sum::<f64>()
    };
    let mut header = [0.0f64; 32];
    header[0] = best_f; header[1] = best_asd;
    header[2] = snr2(wave.cut).sqrt(); header[3] = f_isco;
    header[4] = dl_gpc; header[5] = n as f64;
    header[6] = snr2(f_isco.min(wave.cut)).sqrt(); // inspiral only
    header[7] = f_start; header[8] = wave.ring;
    LisaResult { header, curve }
}
pub fn flat_lisa(r: &LisaResult) -> Vec<f64> {
    let mut o = Vec::with_capacity(32 + r.curve.len());
    o.extend_from_slice(&r.header);
    o.extend_from_slice(&r.curve);
    o
}
pub fn validate_lisa() -> Vec<(String, f64, f64, bool)> {
    let r = simulate_lisa(&LisaInput::default());
    let near = simulate_lisa(&LisaInput { m1: 5e5, m2: 5e5, z: 1.0, years: 4.0 });
    // Low-frequency limit is acceleration noise alone:
    // sqrt(40/3) 3e-15 (0.4 mHz/f) / (L (2 pi f)^2) at 0.1 mHz, ~ 4.6e-17.
    let lf = (s_instrument(1e-4)).sqrt();
    let ok = |m: f64, r: f64, tol: f64| (m / r - 1.0).abs() < tol;
    vec![
        ("LISA best freq (mHz)".into(), r.header[0] * 1000.0, 8.0,
            (5.0..12.0).contains(&(r.header[0] * 1000.0))),
        ("LISA ASD at 0.1 mHz (1e-17/rtHz)".into(), lf * 1e17, 4.57, ok(lf, 4.57e-17, 0.05)),
        ("LISA MBH SNR 1e5+1e5 z=3".into(), r.header[2], 800.0,
            r.header[2] > r.header[6] && ok(r.header[2], 800.0, 0.1)),
        ("LISA MBH SNR 5e5+5e5 z=1".into(), near.header[2], 6600.0,
            ok(near.header[2], 6600.0, 0.1)),
        ("LISA d_L at z=3 (Gpc)".into(), r.header[4], 25.4, ok(r.header[4], 25.4, 0.01)),
        ("LISA f_ISCO redshifted (mHz)".into(), r.header[3] * 1000.0, 5.5,
            (r.header[3] * 1000.0 - 5.5).abs() < 0.1),
    ]
}
