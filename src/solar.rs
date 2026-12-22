//! Solar Type II burst: plasma emission at f_p ~ 9 sqrt(n_e) kHz,
//! shock moving through coronal density model -> frequency drift;
//! drift rate inverts to shock speed. Dynamic spectrum + harmonic.

use crate::Rng;

pub const NF: usize = 96; // freq channels, log 200 -> 10 MHz
pub const NT: usize = 64; // time bins, 0..20 min

#[derive(Clone, Copy)]
pub struct SolarInput {
    pub shock_kms: f64,   // shock speed
    pub start_r: f64,     // start height, solar radii from centre
    pub harmonic: f64,    // 1 = fundamental+harmonic, 0 = fundamental
    pub noise: f64,
    pub seed: u64,
}
impl Default for SolarInput {
    fn default() -> Self {
        SolarInput { shock_kms: 1000.0, start_r: 1.5, harmonic: 1.0,
                     noise: 0.05, seed: 42 }
    }
}

/// Newkirk-like density (cm^-3) at r solar radii.
fn density(r: f64) -> f64 {
    4.2e4 * 10f64.powf(4.32 / r)
}
fn plasma_mhz(r: f64) -> f64 {
    9.0e-3 * density(r).sqrt() // 9 sqrt(n) kHz -> MHz
}

pub struct SolarResult {
    pub header: [f64; 32],
    pub dynspec: Vec<f64>, // NF x NT, rows freq high->low
}

pub fn simulate_solar(inp: &SolarInput) -> SolarResult {
    let rsun_km = 6.957e5;
    let mut rng = Rng::new(inp.seed);
    let mut dynspec = vec![0.0; NF * NT];
    let freq = |i: usize| 200.0 * (10.0f64 / 200.0).powf(i as f64 / (NF - 1) as f64);
    let mut f_start = 0.0;
    let mut f_end = 0.0;
    for t in 0..NT {
        let t_min = 20.0 * t as f64 / (NT - 1) as f64;
        let r = inp.start_r + inp.shock_kms * t_min * 60.0 / rsun_km;
        let f1 = plasma_mhz(r);
        if t == 0 { f_start = f1; }
        f_end = f1;
        for i in 0..NF {
            let f = freq(i);
            let mut v = inp.noise * rng.gauss().abs();
            // fundamental lane, width 8% in log f
            v += (-0.5 * ((f.ln() - f1.ln()) / 0.08).powi(2)).exp();
            if inp.harmonic > 0.5 {
                v += 0.7 * (-0.5 * ((f.ln() - (2.0 * f1).ln()) / 0.08).powi(2)).exp();
            }
            dynspec[i * NT + t] = v;
        }
    }
    // drift rate at start: df/dt analytic via density gradient
    let r0 = inp.start_r;
    let dr_dt = inp.shock_kms / rsun_km; // Rsun/s
    // f ~ sqrt(n), ln n = const + 4.32 ln10 / r
    let dlnf_dr = -0.5 * 4.32 * 10f64.ln() / (r0 * r0);
    let drift = plasma_mhz(r0) * dlnf_dr * dr_dt * 60.0; // MHz/min
    let mut header = [0.0f64; 32];
    header[0] = f_start;
    header[1] = f_end;
    header[2] = drift;
    header[3] = inp.shock_kms;
    header[4] = NF as f64;
    header[5] = NT as f64;
    SolarResult { header, dynspec }
}

pub fn flat_solar(r: &SolarResult) -> Vec<f64> {
    let mut out = Vec::with_capacity(32 + NF * NT);
    out.extend_from_slice(&r.header);
    out.extend_from_slice(&r.dynspec);
    out
}

pub fn validate_solar() -> Vec<(String, f64, f64, bool)> {
    let mut out = Vec::new();
    let d = SolarInput::default();
    let r = simulate_solar(&d);
    out.push(("Type II start freq (MHz)".into(), r.header[0], 80.0,
        (30.0..200.0).contains(&r.header[0])));
    out.push(("Type II drift (MHz/min)".into(), r.header[2], -20.0,
        r.header[2] < 0.0));
    let fast = simulate_solar(&SolarInput { shock_kms: 2000.0, ..d });
    out.push(("Drift scales with shock speed".into(),
        fast.header[2] / r.header[2], 2.0,
        (fast.header[2] / r.header[2] - 2.0).abs() < 0.01));
    out
}
