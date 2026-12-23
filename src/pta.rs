//! Pulsar timing array: Hellings-Downs correlation of timing
//! residuals from a nanohertz GW background.

use crate::Rng;
#[derive(Clone, Copy)]
pub struct PtaInput {
    pub n_pulsar: f64, pub a_gwb: f64, // characteristic strain x1e-15
    pub years: f64, pub noise_ns: f64, pub seed: u64,
}
impl Default for PtaInput {
    fn default() -> Self { PtaInput { n_pulsar: 67.0, a_gwb: 2.4,
        years: 15.0, noise_ns: 100.0, seed: 42 } }
}
pub struct PtaResult { pub header: [f64; 32], pub bins: Vec<f64> }

/// Hellings-Downs curve (distinct pulsars).
pub fn hd(theta_deg: f64) -> f64 {
    let x = (1.0 - theta_deg.to_radians().cos()) / 2.0;
    0.5 - 0.25 * x + 1.5 * x * x.max(1e-9).ln()
}
pub fn simulate_pta(inp: &PtaInput) -> PtaResult {
    let n = inp.n_pulsar.clamp(5.0, 300.0) as usize;
    let mut rng = Rng::new(inp.seed);
    // random pulsar directions
    let dirs: Vec<(f64, f64, f64)> = (0..n).map(|_| {
        let (u, v) = (rng.unit() * 2.0 - 1.0, rng.unit() * 2.0 * std::f64::consts::PI);
        let s = (1.0 - u * u).sqrt();
        (s * v.cos(), s * v.sin(), u)
    }).collect();
    // Post-fit residual rms of an f^-2/3 background: 1.3 ns A_-15
    // (T/yr)^(5/3) (Shannon & Cordes 2010).
    let sig = 1.3 * inp.a_gwb * inp.years.powf(5.0 / 3.0);
    // White noise averaged over monthly observations.
    let noise_var = inp.noise_ns * inp.noise_ns / (inp.years * 12.0);
    let nb = 15;
    let (mut sum, mut cnt) = (vec![0.0; nb], vec![0usize; nb]);
    for i in 0..n { for j in i + 1..n {
        let dot = dirs[i].0 * dirs[j].0 + dirs[i].1 * dirs[j].1
            + dirs[i].2 * dirs[j].2;
        let theta = dot.clamp(-1.0, 1.0).acos().to_degrees();
        let b = ((theta / 180.0) * nb as f64) as usize;
        let b = b.min(nb - 1);
        let meas = hd(theta) * sig * sig
            + rng.gauss() * (sig * sig + noise_var);
        sum[b] += meas; cnt[b] += 1;
    }}
    let mut bins = Vec::with_capacity(3 * nb);
    let (mut chi2, mut dof): (f64, f64) = (0.0, 0.0);
    for b in 0..nb {
        let theta = (b as f64 + 0.5) * 180.0 / nb as f64;
        let mean = if cnt[b] > 0 { sum[b] / cnt[b] as f64 } else { 0.0 };
        let err = (sig * sig + noise_var) / (cnt[b].max(1) as f64).sqrt();
        bins.push(theta); bins.push(mean / (sig * sig)); bins.push(err / (sig * sig));
        if cnt[b] > 0 {
            chi2 += ((mean / (sig * sig) - hd(theta)) / (err / (sig * sig))).powi(2);
            dof += 1.0;
        }
    }
    // Cross-correlation SNR: sqrt(pairs) * rms(HD) * signal/(signal+noise),
    // with <HD^2> = 1/48 over the sphere.
    let pairs = (n * (n - 1) / 2) as f64;
    let snr = (pairs).sqrt() * sig * sig / (sig * sig + noise_var) / 48f64.sqrt();
    let mut header = [0.0f64; 32];
    header[0] = hd(0.0); header[1] = hd(90.0); header[2] = hd(180.0);
    header[3] = snr; header[4] = nb as f64; header[5] = chi2 / dof.max(1.0);
    header[6] = sig; header[7] = noise_var.sqrt();
    PtaResult { header, bins }
}
pub fn flat_pta(r: &PtaResult) -> Vec<f64> {
    let mut o = Vec::with_capacity(32 + r.bins.len());
    o.extend_from_slice(&r.header);
    o.extend_from_slice(&r.bins);
    o
}
pub fn validate_pta() -> Vec<(String, f64, f64, bool)> {
    let r = simulate_pta(&PtaInput::default());
    vec![
        ("HD(0)".into(), r.header[0], 0.5, (r.header[0] - 0.5).abs() < 0.01),
        ("HD(90) negative".into(), r.header[1], -0.15, r.header[1] < 0.0),
        ("HD(180)".into(), r.header[2], 0.25, (r.header[2] - 0.25).abs() < 0.01),
        ("PTA SNR 67 pulsars".into(), r.header[3], 6.8, (r.header[3] - 6.8).abs() < 0.3),
        ("PTA GW residual rms A=2.4e-15 15yr (ns)".into(), r.header[6], 285.0,
            (r.header[6] - 285.0).abs() < 3.0),
    ]
}
