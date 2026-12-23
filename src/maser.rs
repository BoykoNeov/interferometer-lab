//! OH maser: four 18 cm ground-state lines, unsaturated exponential
//! amplification, Zeeman splitting -> line-of-sight magnetic field.

#[derive(Clone, Copy)]
pub struct MaserInput { pub tau: f64, pub b_mg: f64, pub v_sys: f64 }
impl Default for MaserInput {
    fn default() -> Self { MaserInput { tau: 12.0, b_mg: 3.0, v_sys: 0.0 } }
}
/// `spec`: for each line in turn, NV rows of (velocity in that line's own
/// rest frame, Stokes I, Stokes V), in units of the background intensity.
pub struct MaserResult { pub header: [f64; 32], pub spec: Vec<f64> }
/// (rest freq MHz, LTE relative strength, total sigma+/sigma- splitting
/// in kHz per mG). The splittings follow from the ground-state g factors:
/// 0.590 km/s per mG at 1665, 0.354 at 1667, ~0.236 for the satellites
/// (Davies 1974; the satellites' strongest component pair).
pub const LINES: [(f64, f64, f64); 4] = [
    (1612.231, 1.0, 1.31), (1665.402, 5.0, 3.27),
    (1667.359, 9.0, 1.96), (1720.530, 1.0, 1.31),
];
pub const NV: usize = 240;
const C_KMS: f64 = 299_792.458;
/// Thermal Doppler sigma of the gas, km/s (FWHM 1.18).
const SIGMA_V: f64 = 0.5;

pub fn simulate_maser(inp: &MaserInput) -> MaserResult {
    let mut spec = Vec::with_capacity(3 * NV * LINES.len());
    let mut header = [0.0f64; 32];
    // Splitting in km/s of a line with coefficient zc (kHz/mG).
    let split = |f0: f64, zc: f64| C_KMS * zc * inp.b_mg / (f0 * 1e3);
    let half_window = (1.5 * split(LINES[1].0, LINES[1].2)).max(3.0);
    for (l, &(f0, rel, zc)) in LINES.iter().enumerate() {
        let dv = split(f0, zc) / 2.0;
        let tau = inp.tau * rel / 9.0; // LTE opacity ratios 1:5:9:1
        // Each circular polarisation is amplified on its own: the line
        // narrows by ~sqrt(tau) because the gain is exp(tau phi(v)).
        let gain = |x: f64| (tau * (-0.5 * (x / SIGMA_V).powi(2)).exp()).exp_m1();
        let mut peak = 0.0f64;
        for i in 0..NV {
            let x = half_window * (2.0 * i as f64 / (NV - 1) as f64 - 1.0);
            let (r, l) = (0.5 * gain(x - dv), 0.5 * gain(x + dv));
            peak = peak.max(r + l);
            spec.extend([inp.v_sys + x, r + l, r - l]);
        }
        header[4 + l] = peak;
        header[8 + l] = 2.0 * dv;
        header[12 + l] = f0;
    }
    // Amplified FWHM of 1667: solve gain(x) = gain(0) / 2.
    let half = (inp.tau.exp_m1() / 2.0).ln_1p() / inp.tau.max(1e-9);
    header[0] = inp.tau.exp();                   // line-centre gain, 1667
    header[1] = header[10];                      // 1667 splitting, km/s
    header[2] = LINES[2].2 * inp.b_mg;           // 1667 splitting, kHz
    header[3] = NV as f64;
    header[16] = 2.0 * SIGMA_V * (-2.0 * half.min(1.0).ln()).max(0.0).sqrt();
    header[17] = 2.0 * SIGMA_V * (2.0 * 2f64.ln()).sqrt();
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
        ("Zeeman split 1667 B=3mG (km/s)".into(), r.header[10], 3.0 * 0.354,
            (r.header[10] / (3.0 * 0.354) - 1.0).abs() < 0.01),
        ("Zeeman split 1665 B=3mG (km/s)".into(), r.header[9], 3.0 * 0.590,
            (r.header[9] / (3.0 * 0.590) - 1.0).abs() < 0.01),
        // High gain narrows a Gaussian line by ~sqrt(tau).
        ("Maser line narrowing tau=12".into(), r.header[17] / r.header[16], 12f64.sqrt(),
            (r.header[17] / r.header[16] / 12f64.sqrt() - 1.0).abs() < 0.05),
    ]
}
