//! CMB / SZE: thermal Sunyaev-Zel'dovich spectral distortion (null at
//! 217 GHz) with relativistic corrections, and a template
//! of the acoustic-peak power spectrum.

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

/// GHz per unit x = h nu / k T for T = 2.7255 K.
const GHZ_PER_X: f64 = 56.79;
const T_CMB: f64 = 2.7255;

/// dT/T per unit y: Kompaneets term plus relativistic corrections
/// to second order in theta = kT_e / m_e c^2 (Itoh, Kohyama & Nozawa 1998).
fn g_sz(x: f64, theta: f64) -> f64 {
    let xt = x / (x / 2.0).tanh();
    let s2 = (x / (x / 2.0).sinh()).powi(2);
    let y0 = xt - 4.0;
    let y1 = -10.0 + 23.5 * xt - 8.4 * xt * xt + 0.7 * xt.powi(3)
        + s2 * (-4.2 + 1.4 * xt);
    let y2 = -7.5 + 127.875 * xt - 173.6 * xt * xt + 65.8 * xt.powi(3) - 8.8 * xt.powi(4)
        + 11.0 / 30.0 * xt.powi(5)
        + s2 * (-86.8 + 131.6 * xt - 48.4 * xt * xt + 143.0 / 30.0 * xt.powi(3))
        + s2 * s2 * (-8.8 + 187.0 / 60.0 * xt);
    y0 + theta * (y1 + theta * y2)
}

/// Heights of peaks 2 and 3 relative to peak 1 (Hu et al. 2001 fits,
/// omega_m = 0.143, n = 0.965).
fn peak_ratios(wb: f64) -> (f64, f64) {
    let wm = 0.143f64;
    let h2 = 0.925 * wm.powf(0.18) * 2.4f64.powf(-0.035)
        / (1.0 + (wb / 0.0164).powf(12.0 * wm.powf(0.52))).powf(0.2);
    let h3 = 2.17 * wm.powf(0.59) * 3.6f64.powf(-0.035)
        / (1.0 + (wb / 0.044).powi(2)) / (1.0 + 1.63 * (1.0 - wb / 0.071) * wm);
    (h2, h3)
}

pub fn simulate_cmb(inp: &CmbInput) -> CmbResult {
    let n = 300;
    let theta = inp.te_kev / 510.999;
    let dt = |ghz: f64| inp.y * 1e-4 * g_sz(ghz / GHZ_PER_X, theta) * T_CMB * 1e6; // microK
    let mut spec = Vec::with_capacity(2 * n);
    for i in 0..n {
        let f = 10.0 * (600.0f64 / 10.0).powf(i as f64 / (n - 1) as f64);
        spec.extend([f, dt(f)]);
    }
    // Null by bisection: g is negative below, positive above.
    let (mut lo, mut hi) = (3.0, 5.0);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if g_sz(mid, theta) < 0.0 { lo = mid } else { hi = mid }
    }
    // Acoustic peaks: smooth curve through the extrema of the Planck 2018
    // TT spectrum. Baryon loading changes the odd/even contrast; ratios
    // follow Hu et al. (2001), peak 1 itself scaled as omega_b^0.4
    // (illustrative). Troughs and the damping tail are held fixed.
    let wb = inp.omega_b.clamp(0.005, 0.06);
    let (r2, r3) = peak_ratios(wb);
    let (f2, f3) = peak_ratios(0.0224);
    let p1 = (wb / 0.0224).powf(0.4);
    let (even, odd) = (p1 * r2 / f2, p1 * r3 / f3);
    let knots = [(2.0, 1000.0), (30.0, 1000.0), (220.6, 5733.0 * p1), (416.0, 1711.0),
        (537.5, 2586.0 * even), (675.0, 1800.0), (810.8, 2518.0 * odd), (1021.0, 1050.0),
        (1120.9, 1230.0 * even), (1311.0, 715.0), (1444.0, 797.0 * odd), (1690.0, 380.0),
        (1776.0, 400.0 * even), (2000.0, 235.0)];
    let mut dl = Vec::with_capacity(2 * n);
    for i in 0..n {
        let l = 2.0 * (2000.0f64 / 2.0).powf(i as f64 / (n - 1) as f64);
        let k = knots.iter().rposition(|p| p.0 <= l).unwrap_or(0).min(knots.len() - 2);
        let ((l0, d0), (l1, d1)) = (knots[k], knots[k + 1]);
        let u = ((l - l0) / (l1 - l0)).clamp(0.0, 1.0);
        dl.extend([l, d0 + (d1 - d0) * u * u * (3.0 - 2.0 * u)]);
    }
    let mut header = [0.0f64; 32];
    header[0] = 0.5 * (lo + hi) * GHZ_PER_X;
    header[1] = dt(150.0);
    header[2] = knots[2].1 / knots[4].1;
    header[3] = n as f64;
    header[4] = inp.y * 1e-4 * g_sz(150.0 / GHZ_PER_X, 0.0) * T_CMB * 1e6; // non-relativistic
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
    let cold = simulate_cmb(&CmbInput { te_kev: 0.0, ..Default::default() });
    let r = simulate_cmb(&CmbInput::default());
    let hot = simulate_cmb(&CmbInput { te_kev: 10.0, ..Default::default() });
    let heavy = simulate_cmb(&CmbInput { omega_b: 0.030, ..Default::default() });
    // Itoh et al. (1998) null: 3.830 (1 + 1.1674 theta - 0.8533 theta^2).
    let th = 10.0 / 510.999;
    let shift = 1.0 + 1.1674 * th - 0.8533 * th * th;
    vec![
        ("SZ null, cold electrons (GHz)".into(), cold.header[0], 217.5,
            (cold.header[0] - 217.5).abs() < 0.5),
        ("SZ null shift at 10 keV".into(), hot.header[0] / cold.header[0], shift,
            (hot.header[0] / cold.header[0] - shift).abs() < 0.002),
        ("SZ dT at 150GHz y=1e-4 (uK)".into(), cold.header[1], -260.0,
            (cold.header[1] + 260.0).abs() < 5.0),
        ("CMB peak1/peak2".into(), r.header[2], 2.2, (r.header[2] - 2.2).abs() < 0.1),
        ("CMB peak1/peak2 rises with baryons".into(), heavy.header[2], 2.8,
            heavy.header[2] > 1.15 * r.header[2]),
    ]
}
