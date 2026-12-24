//! Fast radio burst: DM sweep waterfall, scattering tail (one-sided
//! exponential convolved with the pulse), intra-channel smearing,
//! dedispersion recovery, DM -> redshift estimate (Macquart).

use crate::Rng;
pub const NF: usize = 96;
pub const NT: usize = 256;

#[derive(Clone, Copy)]
pub struct FrbInput {
    pub dm: f64,
    pub width_ms: f64,   // intrinsic Gaussian FWHM
    pub scatter_ms: f64, // 1/e scattering time at 1.4 GHz, ~ nu^-4
    pub freq_ghz: f64, pub bw_mhz: f64, pub dedisperse: f64,
    pub seed: u64,
}
impl Default for FrbInput {
    fn default() -> Self { FrbInput { dm: 500.0, width_ms: 1.0,
        scatter_ms: 1.0, freq_ghz: 1.4, bw_mhz: 400.0,
        dedisperse: 1.0, seed: 42 } }
}
pub struct FrbResult { pub header: [f64; 32], pub waterfall: Vec<f64>,
    pub profile: Vec<f64>,     // band average, dedispersed if asked
    pub profile_raw: Vec<f64> } // band average, never dedispersed


/// Cumulative distribution of a unit-area Gaussian (sigma) convolved with
/// a one-sided exponential (tau): an exponentially modified Gaussian.
fn scattered_cdf(t: f64, sigma: f64, tau: f64) -> f64 {
    let gauss = normal_cdf(t / sigma);
    if tau < 0.05 * sigma { return gauss; }
    let r = sigma / tau;
    let x = t / sigma - r;
    // For x < 0 the exponential can overflow while the CDF underflows.
    // Their exponents add up to -(t / sigma)^2 / 2, so combine them first.
    let tail = if x < 0.0 {
        normal_tail(-x, -0.5 * (t / sigma).powi(2))
    } else {
        (0.5 * r * r - t / tau).exp() * normal_cdf(x)
    };
    gauss - tail
}

/// Standard normal CDF, relative error ~1e-7 in both tails.
pub(crate) fn normal_cdf(x: f64) -> f64 {
    let tail = normal_tail(x.abs(), -0.5 * x * x);
    if x < 0.0 { tail } else { 1.0 - tail }
}

/// Upper normal tail beyond x >= 0 (Numerical Recipes erfc), with its
/// factor exp(-x^2 / 2) replaced by exp(exponent).
fn normal_tail(x: f64, exponent: f64) -> f64 {
    let z = x / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.5 * z);
    let poly = [0.17087277, -0.82215223, 1.48851587, -1.13520398, 0.27886807,
        -0.18628806, 0.09678418, 0.37409196, 1.00002368, -1.26551223]
        .iter().fold(0.0, |acc, c| acc * t + c);
    0.5 * t * (exponent + poly).exp()
}

pub fn simulate_frb(inp: &FrbInput) -> FrbResult {
    let f_lo = inp.freq_ghz - inp.bw_mhz / 2000.0;
    let f_hi = inp.freq_ghz + inp.bw_mhz / 2000.0;
    // sweep across band, ms: 4.15 DM (f_lo^-2 - f_hi^-2)
    let sweep = 4.15 * inp.dm * (f_lo.powi(-2) - f_hi.powi(-2));
    let tspan = (sweep * 1.4).max(20.0 * inp.width_ms);
    let mut rng = Rng::new(inp.seed);
    let mut wf = vec![0.0; NF * NT];
    let bin = tspan / NT as f64;
    let sigma0 = inp.width_ms.max(0.01) / 2.355;
    let chan_ghz = (f_hi - f_lo) / NF as f64;
    let chan_f = |i: usize| f_hi - (f_hi - f_lo) * i as f64 / (NF - 1) as f64;
    let arrival = |f: f64| 4.15 * inp.dm * (f.powi(-2) - f_hi.powi(-2));
    let t0 = 0.15 * tspan;
    for i in 0..NF {
        let f = chan_f(i);
        let start = arrival(f) + t0;
        let tau = inp.scatter_ms * (f / 1.4).powi(-4);
        // Dispersion inside one channel is a boxcar; add its variance.
        let smear = 8.3 * inp.dm * chan_ghz * f.powi(-3);
        let sigma = (sigma0 * sigma0 + smear * smear / 12.0).sqrt();
        // Mean flux in each time bin, unscattered intrinsic peak = 1.
        let scale = sigma0 * (2.0 * std::f64::consts::PI).sqrt() / bin;
        let mut prev = scattered_cdf(-start, sigma, tau);
        for t in 0..NT {
            let next = scattered_cdf((t + 1) as f64 * bin - start, sigma, tau);
            wf[i * NT + t] = (next - prev) * scale + 0.05 * rng.gauss();
            prev = next;
        }
    }
    let band_average = |dedisperse: bool| {
        let mut p = vec![0.0; NT];
        for i in 0..NF {
            let shift = if dedisperse { (arrival(chan_f(i)) / bin).round() as usize } else { 0 };
            // Circular shift keeps the off-pulse noise level uniform.
            for (t, v) in p.iter_mut().enumerate() {
                *v += wf[i * NT + (t + shift) % NT] / NF as f64;
            }
        }
        p
    };
    let profile_raw = band_average(false);
    let profile = if inp.dedisperse > 0.5 { band_average(true) } else { profile_raw.clone() };
    let peak = profile.iter().cloned().fold(0.0, f64::max);
    // Macquart mean DM-z: DM_IGM ~ 1000 z (rough), host 100
    let z_est = ((inp.dm - 100.0) / 1000.0).max(0.0);
    let mut header = [0.0f64; 32];
    header[0] = sweep; header[1] = peak; header[2] = z_est;
    header[3] = inp.scatter_ms; header[4] = NF as f64;
    header[5] = NT as f64; header[6] = tspan;
    header[7] = peak / (0.05 / (NF as f64).sqrt()); // peak S/N, one bin
    header[8] = 8.3 * inp.dm * chan_ghz * inp.freq_ghz.powi(-3); // channel smear ms
    header[9] = f_lo; header[10] = f_hi;
    FrbResult { header, waterfall: wf, profile, profile_raw }
}
pub fn flat_frb(r: &FrbResult) -> Vec<f64> {
    let mut o = Vec::with_capacity(32 + NF * NT + 2 * NT);
    o.extend_from_slice(&r.header);
    o.extend_from_slice(&r.waterfall);
    o.extend_from_slice(&r.profile);
    o.extend_from_slice(&r.profile_raw);
    o
}
pub fn validate_frb() -> Vec<(String, f64, f64, bool)> {
    let d = FrbInput::default();
    let r = simulate_frb(&d);
    let nod = simulate_frb(&FrbInput { dedisperse: 0.0, ..d });
    // Scattering conserves fluence and only delays and broadens.
    let quiet = |s: f64| simulate_frb(&FrbInput { scatter_ms: s, dm: 1.0, ..d });
    let (s0, s5) = (quiet(0.01), quiet(1.0));
    let fluence = |r: &FrbResult| r.profile.iter().sum::<f64>();
    let ratio = fluence(&s5) / fluence(&s0);
    vec![
        ("FRB scattering conserves fluence".into(), ratio, 1.0, (ratio - 1.0).abs() < 0.03),
        ("FRB sweep DM500 (ms)".into(), r.header[0], 629.7,
            (r.header[0] - 629.7).abs() < 1.0),
        ("FRB dedispersed peak gain".into(), r.header[1] / nod.header[1],
            10.0, r.header[1] > 5.0 * nod.header[1]),
        ("FRB z estimate DM500".into(), r.header[2], 0.4,
            (r.header[2] - 0.4).abs() < 0.01),
    ]
}
