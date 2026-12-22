//! Fast radio burst: DM sweep waterfall, scattering tail,
//! dedispersion recovery, DM -> redshift estimate (Macquart).

use crate::Rng;
pub const NF: usize = 96;
pub const NT: usize = 64;

#[derive(Clone, Copy)]
pub struct FrbInput {
    pub dm: f64, pub width_ms: f64, pub scatter_ms: f64,
    pub freq_ghz: f64, pub bw_mhz: f64, pub dedisperse: f64,
    pub seed: u64,
}
impl Default for FrbInput {
    fn default() -> Self { FrbInput { dm: 500.0, width_ms: 1.0,
        scatter_ms: 1.0, freq_ghz: 1.4, bw_mhz: 400.0,
        dedisperse: 1.0, seed: 42 } }
}
pub struct FrbResult { pub header: [f64; 32], pub waterfall: Vec<f64>,
    pub profile: Vec<f64> }

pub fn simulate_frb(inp: &FrbInput) -> FrbResult {
    let f_lo = inp.freq_ghz - inp.bw_mhz / 2000.0;
    let f_hi = inp.freq_ghz + inp.bw_mhz / 2000.0;
    // sweep across band, ms: 4.15 DM (f_lo^-2 - f_hi^-2)
    let sweep = 4.15 * inp.dm * (f_lo.powi(-2) - f_hi.powi(-2));
    let tspan = (sweep * 1.4).max(20.0 * inp.width_ms);
    let mut rng = Rng::new(inp.seed);
    let mut wf = vec![0.0; NF * NT];
    let mut profile = vec![0.0; NT];
    for i in 0..NF {
        let f = f_hi - (f_hi - f_lo) * i as f64 / (NF - 1) as f64;
        let t_arr = 4.15 * inp.dm * (f.powi(-2) - f_hi.powi(-2));
        let tau = inp.scatter_ms * (f / 1.4).powf(-4.0);
        for t in 0..NT {
            let tt = tspan * t as f64 / (NT - 1) as f64;
            let dt = tt - t_arr - 0.15 * tspan;
            let mut v = 0.05 * rng.gauss().abs();
            if dt > -3.0 * inp.width_ms {
                v += (-0.5 * (dt / inp.width_ms).powi(2)).exp()
                    * if dt > 0.0 { (-dt / tau.max(0.01)).exp() } else { 1.0 };
            }
            wf[i * NT + t] = v;
        }
    }
    for i in 0..NF {
        let f = f_hi - (f_hi - f_lo) * i as f64 / (NF - 1) as f64;
        let t_arr = 4.15 * inp.dm * (f.powi(-2) - f_hi.powi(-2));
        let shift = if inp.dedisperse > 0.5 {
            (t_arr / tspan * (NT - 1) as f64).round() as i64
        } else { 0 };
        for t in 0..NT {
            let src = t as i64 + shift;
            if src >= 0 && (src as usize) < NT {
                profile[t] += wf[i * NT + src as usize] / NF as f64;
            }
        }
    }
    let peak = profile.iter().cloned().fold(0.0, f64::max);
    // Macquart mean DM-z: DM_IGM ~ 1000 z (rough), host 100
    let z_est = ((inp.dm - 100.0) / 1000.0).max(0.0);
    let mut header = [0.0f64; 32];
    header[0] = sweep; header[1] = peak; header[2] = z_est;
    header[3] = inp.scatter_ms; header[4] = NF as f64;
    header[5] = NT as f64; header[6] = tspan;
    FrbResult { header, waterfall: wf, profile }
}
pub fn flat_frb(r: &FrbResult) -> Vec<f64> {
    let mut o = Vec::with_capacity(32 + NF * NT + NT);
    o.extend_from_slice(&r.header);
    o.extend_from_slice(&r.waterfall);
    o.extend_from_slice(&r.profile);
    o
}
pub fn validate_frb() -> Vec<(String, f64, f64, bool)> {
    let d = FrbInput::default();
    let r = simulate_frb(&d);
    let nod = simulate_frb(&FrbInput { dedisperse: 0.0, ..d });
    vec![
        ("FRB sweep DM500 (ms)".into(), r.header[0], 630.0,
            (550.0..720.0).contains(&r.header[0])),
        ("FRB dedispersed peak gain".into(), r.header[1] / nod.header[1],
            5.0, r.header[1] > 2.0 * nod.header[1]),
        ("FRB z estimate DM500".into(), r.header[2], 0.4,
            (r.header[2] - 0.4).abs() < 0.01),
    ]
}
