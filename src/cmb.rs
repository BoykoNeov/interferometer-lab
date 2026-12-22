//! CMB / SZE: thermal SZ spectral distortion (null at 217 GHz)
//! + acoustic-peak power spectrum sketch.

#[derive(Clone, Copy)]
pub struct CmbInput {
    pub y: f64,        // Compton y x1e-4
    pub te_kev: f64,    // electron temperature
    pub omega_b: f64,   // baryon density (peak ratios)
}
impl Default for CmbInput {
    fn default() -> Self { CmbInput { y: 1.0, te_kev: 5.0, omega_b: 0.022 } }
}
pub struct CmbResult { pub header: [f64; 32], pub spec: Vec<f64>,
    pub dl: Vec<f64> }

/// SZ spectral function g(x), x=h nu/kT, T=2.725K: dT/T = y g(x)
fn g_sz(x: f64) -> f64 {
    let ex = x.exp();
    x * (ex + 1.0) / (ex - 1.0) - 4.0
}
pub fn simulate_cmb(inp: &CmbInput) -> CmbResult {
    let n = 200;
    let mut spec = Vec::with_capacity(2 * n);
    let (mut null_ghz, mut prev) = (0.0, g_sz(0.05));
    let mut dt_150 = 0.0;
    for i in 0..n {
        let f = 10.0 * (600.0f64 / 10.0).powf(i as f64 / (n - 1) as f64);
        let x = f / 56.78; // h nu / kT, T=2.725
        let dt = inp.y * 1e-4 * g_sz(x) * 2.725e6; // microK
        if (f - 150.0).abs() < 3.0 { dt_150 = dt; }
        if prev < 0.0 && g_sz(x) >= 0.0 { null_ghz = f; }
        prev = g_sz(x);
        spec.push(f); spec.push(dt);
    }
    // acoustic peaks: D_l sketch, peaks at l=220,540,810...
    let mut dl = Vec::with_capacity(2 * n);
    let baryon_boost = inp.omega_b / 0.022;
    for i in 0..n {
        let l = 2.0 * (2000.0f64 / 2.0).powf(i as f64 / (n - 1) as f64);
        let mut v = 1000.0 * (-((l / 1400.0).powi(2))).exp(); // damping tail
        for (k, &(lp, amp)) in [(220.0, 5800.0), (540.0, 2600.0),
            (810.0, 2500.0), (1120.0, 1600.0), (1440.0, 1100.0)]
            .iter().enumerate() {
            let a = if k % 2 == 0 { amp * baryon_boost } else { amp / baryon_boost };
            v += a * (-0.5 * ((l - lp) / (0.16 * lp)).powi(2)).exp();
        }
        if l < 30.0 { v = 1000.0; } // Sachs-Wolfe plateau
        dl.push(l); dl.push(v);
    }
    let peak1 = dl.chunks(2).filter(|c| (150.0..350.0).contains(&c[0]))
        .map(|c| c[1]).fold(0.0, f64::max);
    let peak2 = dl.chunks(2).filter(|c| (400.0..700.0).contains(&c[0]))
        .map(|c| c[1]).fold(0.0, f64::max);
    let mut header = [0.0f64; 32];
    header[0] = null_ghz; header[1] = dt_150;
    header[2] = peak1 / peak2; header[3] = n as f64;
    CmbResult { header, spec, dl }
}
pub fn flat_cmb(r: &CmbResult) -> Vec<f64> {
    let mut o = Vec::with_capacity(32 + r.spec.len() + r.dl.len());
    o.extend_from_slice(&r.header);
    o.extend_from_slice(&r.spec);
    o.extend_from_slice(&r.dl);
    o
}
pub fn validate_cmb() -> Vec<(String, f64, f64, bool)> {
    let r = simulate_cmb(&CmbInput::default());
    vec![
        ("SZ null (GHz)".into(), r.header[0], 217.0,
            (205.0..230.0).contains(&r.header[0])),
        ("SZ dT at 150GHz y=1e-4 (uK)".into(), r.header[1], -260.0,
            (-400.0..-150.0).contains(&r.header[1])),
        ("CMB peak1/peak2".into(), r.header[2], 2.2,
            r.header[2] > 1.5),
    ]
}
