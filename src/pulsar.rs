//! Pulsar scintillation + gating: thin-screen dynamic spectrum,
//! DM sweep, folding, on-pulse gating gain.

use crate::Rng;

pub const NF: usize = 96; // frequency channels
pub const NT: usize = 64; // time subintegrations
pub const NP: usize = 128; // pulse phase bins

#[derive(Clone, Copy)]
pub struct PulsarInput {
    pub period_ms: f64,
    pub dm: f64,          // pc cm^-3
    pub duty_pct: f64,    // pulse duty cycle %
    pub freq_ghz: f64,
    pub bw_mhz: f64,
    pub gate: f64,        // 1 = on-pulse gating
    pub dedisperse: f64,  // 1 = coherent/incoherent dedispersion
    pub seed: u64,
}

impl Default for PulsarInput {
    fn default() -> Self {
        PulsarInput {
            period_ms: 714.0, dm: 27.0, duty_pct: 5.0, freq_ghz: 1.4,
            bw_mhz: 400.0, gate: 1.0, dedisperse: 1.0, seed: 42,
        }
    }
}

pub struct PulsarResult {
    pub header: Vec<f64>,
    pub dynspec: Vec<f64>, // NF x NT, row-major freq
    pub profile: Vec<f64>, // NP folded profile (as observed)
    pub profile_ideal: Vec<f64>,
}

/// Scintillation bandwidth (MHz), Kolmogorov thin screen:
/// dnu_d ~ 8 MHz (nu/1.4GHz)^4.4 (30/DM)^2  (B0329+54-like anchor).
pub fn scint_bw_mhz(freq_ghz: f64, dm: f64) -> f64 {
    8.0 * (freq_ghz / 1.4).powf(4.4) * (30.0 / dm.max(1.0)).powi(2)
}

/// Scintillation timescale (minutes): tau_d ~ 30 (nu/1.4)^1.2 (30/DM).
pub fn scint_time_min(freq_ghz: f64, dm: f64) -> f64 {
    30.0 * (freq_ghz / 1.4).powf(1.2) * (30.0 / dm.max(1.0))
}

pub fn simulate_pulsar(inp: &PulsarInput) -> PulsarResult {
    let dnu = scint_bw_mhz(inp.freq_ghz, inp.dm);
    let tau = scint_time_min(inp.freq_ghz, inp.dm);
    // Observation: 60 min, NT subintegrations.
    let obs_min = 60.0;
    let chan_mhz = inp.bw_mhz / NF as f64;
    let sub_min = obs_min / NT as f64;
    // Correlation lengths in cells.
    let lf = (dnu / chan_mhz).max(0.3);
    let lt = (tau / sub_min).max(0.3);
    // Gaussian random field with separable exponential correlation
    // (AR(1) smoothing both axes), intensity = exp(field - var/2)
    // gives modulation index ~1 in strong scintillation.
    let mut rng = Rng::new(inp.seed.wrapping_add(4242));
    let mut field = vec![0.0f64; NF * NT];
    for x in field.iter_mut() { *x = rng.gauss(); }
    let af = (-1.0 / lt).exp(); // inner loop runs over time
    let at = (-1.0 / lf).exp(); // outer smoothing runs over freq
    for _ in 0..1 {
        for f in 0..NF {
            let mut prev = 0.0;
            for t in 0..NT {
                let i = f * NT + t;
                prev = af * prev + (1.0 - af * af).sqrt() * field[i];
                field[i] = prev;
            }
        }
        for t in 0..NT {
            let mut prev = 0.0;
            for f in 0..NF {
                let i = f * NT + t;
                prev = at * prev + (1.0 - at * at).sqrt() * field[i];
                field[i] = prev;
            }
        }
    }
    let mean: f64 = field.iter().sum::<f64>() / field.len() as f64;
    let var: f64 = field.iter().map(|x| (x - mean).powi(2)).sum::<f64>()
        / field.len() as f64;
    let sd = var.sqrt().max(1e-9);
    let dynspec: Vec<f64> = field.iter()
        .map(|x| ((x - mean) / sd - 0.5).exp()).collect();
    // Measured modulation index of band-averaged flux vs time.
    let band: Vec<f64> = (0..NT).map(|t| {
        (0..NF).map(|f| dynspec[f * NT + t]).sum::<f64>() / NF as f64
    }).collect();
    let bm: f64 = band.iter().sum::<f64>() / NT as f64;
    let bsd = (band.iter().map(|x| (x - bm).powi(2)).sum::<f64>()
        / NT as f64).sqrt();
    let mod_index = bsd / bm;
    let n_scintles = (inp.bw_mhz / dnu) * (obs_min / tau);

    // Pulse profile: Gaussian duty cycle; DM sweep across band
    // smears it unless dedispersed. Delay across band (ms):
    // dt = 4.15 DM (nu_lo^-2 - nu_hi^-2), nu in GHz.
    let nu_lo = inp.freq_ghz - inp.bw_mhz / 2000.0;
    let nu_hi = inp.freq_ghz + inp.bw_mhz / 2000.0;
    let dm_sweep_ms = 4.15 * inp.dm
        * (1.0 / (nu_lo * nu_lo) - 1.0 / (nu_hi * nu_hi));
    let duty = (inp.duty_pct / 100.0).clamp(0.005, 0.5);
    let sigma_bins = duty * NP as f64 / 2.355;
    let smear_bins = if inp.dedisperse > 0.5 {
        // residual intra-channel smearing
        dm_sweep_ms / NF as f64 / inp.period_ms * NP as f64
    } else {
        dm_sweep_ms / inp.period_ms * NP as f64
    };
    let eff_sigma = (sigma_bins * sigma_bins
        + (smear_bins / 2.355).powi(2)).sqrt();
    let amp = sigma_bins / eff_sigma; // flux conserved
    let mut profile = vec![0.0f64; NP];
    let mut profile_ideal = vec![0.0f64; NP];
    for i in 0..NP {
        let d = (i as f64 - NP as f64 / 2.0).abs();
        let dd = d.min(NP as f64 - d);
        profile[i] = amp * (-0.5 * (dd / eff_sigma).powi(2)).exp();
        profile_ideal[i] = (-0.5 * (dd / sigma_bins).powi(2)).exp();
    }
    // Gating: keep on-pulse window = 2*duty; noise sigma scales
    // sqrt(window), signal kept ~all: SNR gain = 1/sqrt(2*duty)
    // relative to ungated continuum-style averaging.
    let gate_frac = (2.0 * duty).min(1.0);
    let gate_gain = if inp.gate > 0.5 { 1.0 / gate_frac.sqrt() } else { 1.0 };
    let peak = profile.iter().cloned().fold(0.0, f64::max);

    let mut header = vec![0.0f64; 32];
    header[0] = dnu;
    header[1] = tau;
    header[2] = mod_index;
    header[3] = n_scintles;
    header[4] = dm_sweep_ms;
    header[5] = peak;
    header[6] = gate_gain;
    header[7] = gate_frac;
    header[8] = NF as f64;
    header[9] = NT as f64;
    header[10] = NP as f64;
    header[11] = inp.period_ms;
    header[12] = inp.dm;
    PulsarResult { header, dynspec, profile, profile_ideal }
}

pub fn flatten_pulsar(r: &PulsarResult) -> Vec<f64> {
    let mut out = r.header.clone();
    out.extend(&r.dynspec);
    out.extend(&r.profile);
    out.extend(&r.profile_ideal);
    out
}

pub fn validate_pulsar() -> Vec<(String, f64, f64, bool)> {
    let mut out = Vec::new();
    let mut add = |name: &str, model: f64, reference: f64, ok: bool| {
        out.push((name.to_string(), model, reference, ok));
    };
    // dnu scaling nu^4.4: ratio 2.8/1.4 GHz = 2^4.4 = 21.1
    let ratio = scint_bw_mhz(2.8, 30.0) / scint_bw_mhz(1.4, 30.0);
    add("Scintillation bw nu^4.4 ratio", ratio, 21.11, (ratio - 21.11).abs() < 0.1);
    // DM sweep: DM=27, 1.2-1.6 GHz: 4.15*27*(1/1.44-1/2.56)=34.0 ms
    let r = simulate_pulsar(&PulsarInput::default());
    add("DM sweep across 400 MHz", r.header[4], 34.0,
        (r.header[4] - 34.0).abs() < 1.0);
    // No dedispersion: peak crushed; dedispersed: peak ~1.
    let raw = simulate_pulsar(&PulsarInput {
        dedisperse: 0.0, dm: 200.0, period_ms: 100.0, ..Default::default()
    });
    add("Profile peak no dedispersion", raw.header[5], 0.10, raw.header[5] < 0.25);
    add("Profile peak dedispersed", r.header[5], 1.0, r.header[5] > 0.9);
    // Gating gain duty 5%: 1/sqrt(0.1)=3.16
    add("Gating SNR gain duty 5%", r.header[6], 3.16,
        (r.header[6] - 3.16).abs() < 0.05);
    // Modulation index: many scintles averaged -> m << 1.
    add("Band modulation index", r.header[2], 0.1, r.header[2] < 0.35);
    out
}
