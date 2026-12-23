//! 21 cm EoR power spectrum: foreground wedge in (k_perp, k_par),
//! delay-spectrum leakage, EoR window, thermal noise.

pub const NK: usize = 64;

#[derive(Clone, Copy)]
pub struct EorInput {
    pub redshift: f64,
    pub bw_mhz: f64,
    pub hours: f64,
    pub fg_level: f64,     // foreground power scale, mK^2-ish units
    pub buffer: f64,       // wedge buffer in k_par (h/Mpc)
    pub subtract: f64,     // 1 = foreground subtraction in wedge
    pub eor_amp: f64,      // EoR Delta^2 at k=0.2, mK^2
}

impl Default for EorInput {
    fn default() -> Self {
        EorInput {
            redshift: 8.0, bw_mhz: 10.0, hours: 1000.0,
            fg_level: 1.0, buffer: 0.1, subtract: 0.0, eor_amp: 10.0,
        }
    }
}

const H0: f64 = 70.0;
const OMEGA_M: f64 = 0.3;
const C_KMS: f64 = 299_792.458;
const NU_21: f64 = 1420.406; // MHz

/// H(z)/H0, flat LCDM.
fn e_z(z: f64) -> f64 {
    (OMEGA_M * (1.0 + z).powi(3) + 1.0 - OMEGA_M).sqrt()
}

/// Line-of-sight comoving distance in Mpc (Simpson).
pub fn comoving_mpc(z: f64) -> f64 {
    let n = 400;
    let sum: f64 = (0..=n).map(|i| {
        let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
        w / e_z(z * i as f64 / n as f64)
    }).sum();
    C_KMS / H0 * sum * z / (3.0 * n as f64)
}

/// Horizon wedge slope dk_par/dk_perp at redshift z: D_M H / (c (1+z)).
pub fn wedge_slope(z: f64) -> f64 {
    comoving_mpc(z) * H0 * e_z(z) / (C_KMS * (1.0 + z))
}

/// Smallest line-of-sight mode a band of bw_mhz can resolve, h/Mpc:
/// 2 pi nu21 H(z) / (c (1+z)^2 B).
pub fn kpar_min(z: f64, bw_mhz: f64) -> f64 {
    2.0 * std::f64::consts::PI * NU_21 * H0 * e_z(z)
        / (C_KMS * (1.0 + z).powi(2) * bw_mhz.max(0.1)) / (H0 / 100.0)
}

pub struct EorResult {
    pub header: Vec<f64>,
    pub grid: Vec<f64>, // NK x NK log10 P, rows k_par, cols k_perp
}

pub fn simulate_eor(inp: &EorInput) -> EorResult {
    let slope = wedge_slope(inp.redshift);
    let kmin = kpar_min(inp.redshift, inp.bw_mhz);
    let freq_mhz = NU_21 / (1.0 + inp.redshift);
    // k ranges log: k_perp 0.01..1, k_par 0.01..2 h/Mpc
    let kperp = |i: usize| 0.01 * (100.0f64).powf(i as f64 / (NK - 1) as f64);
    let kpar = |j: usize| 0.01 * (200.0f64).powf(j as f64 / (NK - 1) as f64);
    // Thermal noise Delta^2 (mK^2) at k~0.2: HERA-1000h-like ~ 1 mK^2,
    // scales 1/hours, worse at high k_perp (fewer baselines) and low z? 
    let noise0 = 1000.0 / inp.hours.max(1.0);
    let mut grid = vec![0.0f64; NK * NK];
    let (mut win_sig, mut win_noise, mut win_cells, mut wedge_cells) =
        (0.0, 0.0, 0usize, 0usize);
    for j in 0..NK {
        for i in 0..NK {
            let (kp, kl) = (kperp(i), kpar(j));
            let k = (kp * kp + kl * kl).sqrt();
            // EoR: Delta^2 ~ amp * (k/0.2)^0.5, suppressed low k_par
            let eor = inp.eor_amp * (k / 0.2).powf(0.5)
                * (1.0 - (-kl / 0.05).exp());
            // Foregrounds: huge at low k_par, wedge leakage:
            // P_fg ~ fg * 1e6 * exp(-(kl - slope*kp)/0.05) for kl>slope*kp,
            // full strength inside wedge, spectral smoothness falloff.
            let edge = slope * kp;
            let leak = if kl <= edge {
                1.0
            } else {
                (-(kl - edge) / 0.04).exp()
            };
            let mut fg = inp.fg_level * 2.0e5 * leak / (1.0 + (kl / 0.02).powi(2));
            if inp.subtract > 0.5 {
                fg *= 1.0e-4; // subtraction residual
            }
            let noise = noise0 * (1.0 + (kp / 0.3).powi(2));
            let total = eor + fg + noise;
            grid[j * NK + i] = total.log10();
            if kl > (edge + inp.buffer).max(kmin) {
                win_cells += 1;
                if (0.1..0.5).contains(&k) {
                    win_sig += eor;
                    win_noise += noise + fg;
                }
            } else {
                wedge_cells += 1;
            }
        }
    }
    let snr = if win_noise > 0.0 {
        // Independent modes: window cells, times line-of-sight depth.
        win_sig / win_noise * ((win_cells as f64) / 10.0 * inp.bw_mhz / 10.0).sqrt()
    } else { 0.0 };
    let mut header = vec![0.0f64; 32];
    header[0] = slope;
    header[1] = freq_mhz;
    header[2] = win_cells as f64 / (NK * NK) as f64;
    header[3] = wedge_cells as f64 / (NK * NK) as f64;
    header[4] = snr;
    header[5] = noise0;
    header[6] = NK as f64;
    header[7] = inp.redshift;
    header[8] = kmin;
    EorResult { header, grid }
}

pub fn flatten_eor(r: &EorResult) -> Vec<f64> {
    let mut out = r.header.clone();
    out.extend(&r.grid);
    out
}

pub fn validate_eor() -> Vec<(String, f64, f64, bool)> {
    let mut out = Vec::new();
    let mut add = |name: &str, model: f64, reference: f64, ok: bool| {
        out.push((name.to_string(), model, reference, ok));
    };
    let s8 = wedge_slope(8.0);
    add("Wedge slope z=8", s8, 3.44, (2.8..3.9).contains(&s8));
    // 2 pi 1420.4 MHz H(8) / (c 81 * 10 MHz) = 0.0381 /Mpc = 0.054 h/Mpc
    let k = kpar_min(8.0, 10.0);
    add("k_par resolution z=8, 10 MHz (h/Mpc)", k, 0.0544, (k - 0.0544).abs() < 0.001);
    let wide = simulate_eor(&EorInput { bw_mhz: 20.0, ..Default::default() });
    let s6 = wedge_slope(6.0);
    add("Wedge slope grows with z", s8 - s6, 0.64, s8 > s6);
    let r = simulate_eor(&EorInput::default());
    add("EoR window fraction", r.header[2], 0.27,
        (0.15..0.75).contains(&r.header[2]));
    add("Window SNR 1000h", r.header[4], 4.3, r.header[4] > 1.0);
    add("EoR SNR gain, 20 vs 10 MHz", wide.header[4] / r.header[4], 2f64.sqrt(),
        (wide.header[4] / r.header[4] / 2f64.sqrt() - 1.0).abs() < 0.1);
    let r10 = simulate_eor(&EorInput { hours: 10.0, ..Default::default() });
    add("SNR grows with hours", r.header[4] / r10.header[4].max(1e-9), 4.4,
        r.header[4] > 3.0 * r10.header[4]);
    out
}
