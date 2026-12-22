//! OH maser: four 18cm lines, exponential amplification,
//! Zeeman splitting -> line-of-sight magnetic field.

#[derive(Clone, Copy)]
pub struct MaserInput { pub tau: f64, pub b_mg: f64, pub v_sys: f64 }
impl Default for MaserInput {
    fn default() -> Self { MaserInput { tau: 12.0, b_mg: 3.0, v_sys: 0.0 } }
}
pub struct MaserResult { pub header: [f64; 32], pub spec: Vec<f64> }
// (freq MHz, LTE relative strength, Zeeman coeff Hz/mG for sigma comps)
const LINES: [(f64, f64, f64); 4] = [
    (1612.231, 1.0, 113.0), (1665.402, 5.0, 165.0),
    (1667.359, 9.0, 98.0), (1720.530, 1.0, 131.0),
];
pub fn simulate_maser(inp: &MaserInput) -> MaserResult {
    let n = 400;
    let mut spec = Vec::with_capacity(2 * n);
    let amp = inp.tau.exp();
    for i in 0..n {
        let v = -30.0 + 60.0 * i as f64 / (n - 1) as f64; // km/s rel 1667
        let mut s = 0.0;
        for &(f0, rel, zc) in &LINES {
            // velocity offset of line centre rel 1667.359
            let vc = 299792.458 * (1667.359 - f0) / 1667.359;
            // Zeeman sigma components: dv = c * zc*B / f0 (km/s), zc Hz/mG
            let dv = 299792.458 * (zc * inp.b_mg) / (f0 * 1e6);
            let g = |c: f64| (-0.5 * ((v - inp.v_sys - vc - c) / 0.5).powi(2)).exp();
            s += rel / 9.0 * amp * (0.5 * g(dv) + 0.5 * g(-dv));
        }
        spec.push(v); spec.push(s);
    }
    // Zeeman splitting of 1667 line, km/s and kHz
    let dv1667 = 2.0 * 299792.458 * (98.0 * inp.b_mg) / 1667.359e6;
    let mut header = [0.0f64; 32];
    header[0] = amp; header[1] = dv1667;
    header[2] = 2.0 * 98.0 * inp.b_mg / 1000.0; // kHz total split
    header[3] = n as f64;
    MaserResult { header, spec }
}
pub fn flat_maser(r: &MaserResult) -> Vec<f64> {
    let mut o = Vec::with_capacity(32 + r.spec.len());
    o.extend_from_slice(&r.header);
    o.extend_from_slice(&r.spec);
    o
}
pub fn validate_maser() -> Vec<(String, f64, f64, bool)> {
    let r = simulate_maser(&MaserInput::default());
    let r2 = simulate_maser(&MaserInput { tau: 13.0, ..MaserInput::default() });
    vec![
        ("Maser gain e^12".into(), r.header[0], 162755.0,
            (r.header[0] / 162754.79 - 1.0).abs() < 0.01),
        ("Maser gain ratio e".into(), r2.header[0] / r.header[0],
            std::f64::consts::E,
            (r2.header[0] / r.header[0] - std::f64::consts::E).abs() < 0.01),
        ("Zeeman split 1667 B=3mG (kHz)".into(), r.header[2], 0.588,
            (r.header[2] - 0.588).abs() < 0.01),
    ]
}
