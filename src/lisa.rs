//! LISA: millihertz GW sensitivity, galactic binary confusion
//! foreground, massive black-hole merger SNR.

#[derive(Clone, Copy)]
pub struct LisaInput {
    pub m1: f64, pub m2: f64,     // solar masses (massive BH)
    pub z: f64, pub years: f64,
}
impl Default for LisaInput {
    fn default() -> Self { LisaInput { m1: 1e5, m2: 1e5, z: 3.0, years: 4.0 } }
}
pub struct LisaResult { pub header: [f64; 32], pub curve: Vec<f64> }

/// LISA strain ASD approx (Robson+2019-ish analytic).
fn asd(f: f64, years: f64) -> f64 {
    let l = 2.5e9; // arm m
    let p_oms = (15e-12f64).powi(2) * (1.0 + (2e-3 / f).powi(4));
    let p_acc = (3e-15f64).powi(2) * (1.0 + (0.4e-3 / f).powi(2))
        * (1.0 + (f / 8e-3).powi(4)) / (2.0 * std::f64::consts::PI * f).powi(4);
    let sn = (10.0 / (3.0 * l * l)) * (p_oms + 2.0 * (1.0 + (f / 0.41e-3).cos()) * p_acc)
        * (1.0 + 0.6 * (f / 19.09e-3).powi(2));
    // galactic confusion, falls with observing time
    let conf = 9e-45 * f.powf(-7.0 / 3.0)
        * (-f.powf(0.138) * 221.0 * f.sin()).exp().min(1.0)
        * (4.0 / years);
    let conf = if f < 3e-3 { conf.min(1e-38) } else { conf * 1e-6 };
    (sn + conf).sqrt()
}
pub fn simulate_lisa(inp: &LisaInput) -> LisaResult {
    let n = 200;
    let mut curve = Vec::with_capacity(2 * n);
    let (mut best_f, mut best_asd) = (0.0, f64::MAX);
    for i in 0..n {
        let f = 1e-5 * (0.1f64 / 1e-5).powf(i as f64 / (n - 1) as f64);
        let a = asd(f, inp.years);
        if a < best_asd { best_asd = a; best_f = f; }
        curve.push(f); curve.push(a);
    }
    // merger SNR: inspiral integral, redshifted masses, luminosity
    // distance approx (flat LCDM rough: dL ~ 2.2 z/(1+z/2) * 4.3 Gpc... use fit)
    let dl_gpc = 4.3 * inp.z * (1.0 + 0.35 * inp.z);
    let mc = (inp.m1 * inp.m2).powf(0.6) / (inp.m1 + inp.m2).powf(0.2)
        * (1.0 + inp.z);
    let mtot = (inp.m1 + inp.m2) * (1.0 + inp.z);
    let f_isco = 4400.0 / mtot;
    let g: f64 = 6.674e-11; let c: f64 = 2.998e8; let msun: f64 = 1.989e30;
    let dl = dl_gpc * 3.086e25;
    let amp = (5.0 / 24.0f64).sqrt() * std::f64::consts::PI.powf(-2.0 / 3.0)
        * (g * mc * msun / c.powi(3)).powf(5.0 / 6.0) * (c / dl);
    let (mut snr2, nf) = (0.0, 400);
    for i in 0..nf {
        let f = 1e-5 * (f_isco / 1e-5).powf(i as f64 / (nf - 1) as f64);
        let df = f * (f_isco / 1e-5).ln() / nf as f64;
        let h = amp * f.powf(-7.0 / 6.0);
        snr2 += 4.0 * h * h / asd(f, inp.years).powi(2) * df;
    }
    let mut header = [0.0f64; 32];
    header[0] = best_f; header[1] = best_asd;
    header[2] = snr2.sqrt(); header[3] = f_isco;
    header[4] = dl_gpc; header[5] = n as f64;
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
    vec![
        ("LISA best freq (mHz)".into(), r.header[0] * 1000.0, 5.0,
            (1.0..20.0).contains(&(r.header[0] * 1000.0))),
        ("LISA MBH SNR 1e5+1e5 z=3".into(), r.header[2], 100.0,
            r.header[2] > 20.0),
        ("LISA f_ISCO redshifted (mHz)".into(), r.header[3] * 1000.0, 5.5,
            (r.header[3] * 1000.0 - 5.5).abs() < 0.5),
    ]
}
