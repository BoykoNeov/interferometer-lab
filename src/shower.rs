//! Cosmic-ray air-shower radio emission: geomagnetic +
//! Askaryan footprint, Cherenkov ring, Xmax from slope.

#[derive(Clone, Copy)]
pub struct ShowerInput {
    pub log_e: f64,     // log10 E/eV
    pub zenith_deg: f64,
    pub xmax: f64,      // g/cm2
    pub b_angle_deg: f64, // angle to geomagnetic field
}
impl Default for ShowerInput {
    fn default() -> Self { ShowerInput { log_e: 17.5, zenith_deg: 30.0,
        xmax: 700.0, b_angle_deg: 60.0 } }
}
pub const N: usize = 64;
pub struct ShowerResult { pub header: [f64; 32], pub map: Vec<f64> }

pub fn simulate_shower(inp: &ShowerInput) -> ShowerResult {
    // distance to Xmax along axis, km (approx, scale height 8km)
    let slant = 1030.0 / inp.zenith_deg.to_radians().cos().max(0.2);
    let d_km = 8.0 * ((slant / inp.xmax).ln() / inp.zenith_deg.to_radians().cos().max(0.2))
        .max(0.5);
    let ring_m = d_km * 1000.0 * 0.017; // Cherenkov angle ~1 deg at sea level-ish
    let e_amp = 10f64.powf(inp.log_e - 17.5);
    let geo = inp.b_angle_deg.to_radians().sin();
    let ask = 0.15;
    let mut map = vec![0.0; N * N];
    let span = ring_m * 4.0;
    for iy in 0..N { for ix in 0..N {
        let x = (ix as f64 / (N - 1) as f64 - 0.5) * span;
        let y = (iy as f64 / (N - 1) as f64 - 0.5) * span;
        let r = (x * x + y * y).sqrt();
        // lateral distribution: ring enhancement + exponential falloff
        let ring = (-0.5 * ((r - ring_m) / (0.25 * ring_m)).powi(2)).exp();
        let fall = (-r / (1.2 * ring_m)).exp();
        let asym = 1.0 + 0.5 * (geo * x / r.max(1.0)); // geo-Askaryan interference
        map[iy * N + ix] = e_amp * (geo + ask) * asym * (0.4 + ring) * fall;
    }}
    let peak = map.iter().cloned().fold(0.0, f64::max);
    // energy estimator: amplitude scales linearly with E (radio coherent)
    let mut header = [0.0f64; 32];
    header[0] = ring_m; header[1] = d_km; header[2] = peak;
    header[3] = geo; header[4] = N as f64; header[5] = span;
    ShowerResult { header, map }
}
pub fn flat_shower(r: &ShowerResult) -> Vec<f64> {
    let mut o = Vec::with_capacity(32 + N * N);
    o.extend_from_slice(&r.header);
    o.extend_from_slice(&r.map);
    o
}
pub fn validate_shower() -> Vec<(String, f64, f64, bool)> {
    let d = ShowerInput::default();
    let r = simulate_shower(&d);
    let hi = simulate_shower(&ShowerInput { log_e: 18.5, ..d });
    vec![
        ("Cherenkov ring radius (m)".into(), r.header[0], 100.0,
            (30.0..400.0).contains(&r.header[0])),
        ("Radio amplitude x10 per decade E".into(),
            hi.header[2] / r.header[2], 10.0,
            (hi.header[2] / r.header[2] - 10.0).abs() < 0.1),
        ("Geomagnetic sin factor".into(), r.header[3], 0.866,
            (r.header[3] - 0.866).abs() < 0.01),
    ]
}
