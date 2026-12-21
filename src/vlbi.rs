//! VLBI fringe-fitting: delay-rate search plane, coherence loss,
//! phase referencing from a strong calibrator to a weak target.

use crate::Rng;
use std::f64::consts::PI;

pub const NF: usize = 64; // frequency channels
pub const NT: usize = 64; // time samples

#[derive(Clone, Copy)]
pub struct VlbiInput {
    pub snr_vis: f64,      // SNR per visibility (calibrator)
    pub delay_ns: f64,     // true residual delay
    pub rate_mhz: f64,     // true fringe rate, mHz
    pub bw_mhz: f64,       // total bandwidth
    pub tint_s: f64,       // coherent integration / scan length
    pub target_ratio: f64, // target/calibrator flux
    pub cycle_min: f64,    // phase-referencing cycle time
    pub coh_min: f64,      // atmospheric coherence time
    pub seed: u64,
}

impl Default for VlbiInput {
    fn default() -> Self {
        VlbiInput {
            snr_vis: 0.5, delay_ns: 120.0, rate_mhz: 8.0, bw_mhz: 256.0,
            tint_s: 300.0, target_ratio: 0.05, cycle_min: 4.0,
            coh_min: 10.0, seed: 42,
        }
    }
}

pub struct VlbiResult {
    pub header: Vec<f64>,
    pub plane: Vec<f64>, // NT(rate) x NF(delay) fringe amplitude
}

fn fringe_search(inp: &VlbiInput, snr_vis: f64, seed: u64)
    -> (Vec<f64>, f64, f64, f64)
{
    // Visibilities: V = snr * exp(i phi) + complex Gaussian noise (sigma 1
    // per component /sqrt2). phi = 2pi (nu * tau + rate * t).
    let mut rng = Rng::new(seed);
    let mut vre = vec![0.0f64; NF * NT];
    let mut vim = vec![0.0f64; NF * NT];
    for t in 0..NT {
        for f in 0..NF {
            let nu = (f as f64 / NF as f64 - 0.5) * inp.bw_mhz * 1e6;
            let tt = (t as f64 / NT as f64 - 0.5) * inp.tint_s;
            let phi = 2.0 * PI * (nu * inp.delay_ns * 1e-9
                + inp.rate_mhz * 1e-3 * tt);
            let i = t * NF + f;
            vre[i] = snr_vis * phi.cos() + rng.gauss() / std::f64::consts::SQRT_2;
            vim[i] = snr_vis * phi.sin() + rng.gauss() / std::f64::consts::SQRT_2;
        }
    }
    // Delay-rate search: delay bins span +-NF/(2*BW), rate +-NT/(2*tint).
    let mut plane = vec![0.0f64; NF * NT];
    let (mut best, mut best_d, mut best_r) = (0.0, 0.0, 0.0);
    for rd in 0..NT {
        let rate = (rd as f64 / NT as f64 - 0.5) * NT as f64 / inp.tint_s;
        for dd in 0..NF {
            let delay = (dd as f64 / NF as f64 - 0.5) * NF as f64
                / (inp.bw_mhz * 1e6);
            let (mut sr, mut si) = (0.0, 0.0);
            for t in 0..NT {
                let tt = (t as f64 / NT as f64 - 0.5) * inp.tint_s;
                for f in 0..NF {
                    let nu = (f as f64 / NF as f64 - 0.5) * inp.bw_mhz * 1e6;
                    let phi = -2.0 * PI * (nu * delay + rate * tt);
                    let i = t * NF + f;
                    sr += vre[i] * phi.cos() - vim[i] * phi.sin();
                    si += vre[i] * phi.sin() + vim[i] * phi.cos();
                }
            }
            let amp = (sr * sr + si * si).sqrt() / (NF * NT) as f64;
            plane[rd * NF + dd] = amp;
            if amp > best {
                best = amp;
                best_d = delay * 1e9;
                best_r = rate * 1e3;
            }
        }
    }
    // Peak SNR: amplitude * sqrt(N) (noise sigma of mean = 1/sqrt(N))
    (plane, best * ((NF * NT) as f64).sqrt(), best_d, best_r)
}

pub fn simulate_vlbi(inp: &VlbiInput) -> VlbiResult {
    let (plane, peak_snr, found_delay, found_rate) =
        fringe_search(inp, inp.snr_vis, inp.seed.wrapping_add(777));
    // Coherence if delay/rate uncorrected over full BW x tint:
    // sinc(pi * BW * tau) * sinc(pi * rate * tint)
    let sinc = |x: f64| if x.abs() < 1e-9 { 1.0 } else { x.sin() / x };
    let coh_uncorr = (sinc(PI * inp.bw_mhz * 1e6 * inp.delay_ns * 1e-9)
        * sinc(PI * inp.rate_mhz * 1e-3 * inp.tint_s)).abs();
    // Target: direct fringe search SNR scales with flux ratio.
    let target_direct_snr = peak_snr * inp.target_ratio;
    // Phase referencing: calibrator solutions transferred; residual
    // phase rms grows with cycle/coherence: sigma = cycle/coh rad,
    // coherence = exp(-sigma^2/2). Target coherent SNR after transfer:
    let sigma_phi = inp.cycle_min / inp.coh_min.max(0.1);
    let coh_pr = (-0.5 * sigma_phi * sigma_phi).exp();
    // Target integrated over full track (say 2 h) with transferred phase:
    let track_gain = (14400.0 / inp.tint_s).sqrt(); // 4 h track
    let target_pr_snr = target_direct_snr * coh_pr * track_gain;
    let mut header = vec![0.0f64; 32];
    header[0] = peak_snr;
    header[1] = found_delay;
    header[2] = found_rate;
    header[3] = coh_uncorr;
    header[4] = target_direct_snr;
    header[5] = target_pr_snr;
    header[6] = coh_pr;
    header[7] = sigma_phi * 180.0 / PI;
    header[8] = NF as f64;
    header[9] = NT as f64;
    header[10] = inp.delay_ns;
    header[11] = inp.rate_mhz;
    VlbiResult { header, plane }
}

pub fn flatten_vlbi(r: &VlbiResult) -> Vec<f64> {
    let mut out = r.header.clone();
    out.extend(&r.plane);
    out
}

pub fn validate_vlbi() -> Vec<(String, f64, f64, bool)> {
    let mut out = Vec::new();
    let mut add = |name: &str, model: f64, reference: f64, ok: bool| {
        out.push((name.to_string(), model, reference, ok));
    };
    let r = simulate_vlbi(&VlbiInput::default());
    // Peak SNR <= snr_vis*sqrt(N)=32, reduced by off-bin sinc loss
    add("Fringe peak SNR", r.header[0], 21.0,
        (16.0..36.0).contains(&r.header[0]));
    // Delay bin = 1/BW = 3.9 ns; recovered within 2 bins
    add("Recovered delay ns", r.header[1], 120.0,
        (r.header[1] - 120.0).abs() < 8.0);
    // Rate bin = 1/tint = 3.3 mHz
    add("Recovered rate mHz", r.header[2], 8.0,
        (r.header[2] - 8.0).abs() < 7.0);
    add("Uncorrected coherence", r.header[3], 0.0, r.header[3] < 0.1);
    // Weak target: direct fringe undetectable, phase-ref recovers
    add("Target direct SNR", r.header[4], 1.6, r.header[4] < 5.0);
    add("Target phase-ref SNR", r.header[5], 7.0, r.header[5] > 5.0);
    out
}
