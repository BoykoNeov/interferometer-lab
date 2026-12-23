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
    // The transform separates: channels -> delay for each time sample,
    // then time -> rate for each delay.
    let twiddle = |n: usize| -> Vec<(f64, f64)> {
        (0..n * n).map(|i| {
            let (a, b) = ((i / n) as f64 / n as f64 - 0.5, (i % n) as f64 - n as f64 / 2.0);
            let (s, c) = (-2.0 * PI * a * b).sin_cos();
            (c, s)
        }).collect()
    };
    let (wf, wt) = (twiddle(NF), twiddle(NT));
    let mut half = vec![(0.0f64, 0.0f64); NF * NT];
    for t in 0..NT {
        for f in 0..NF {
            let (a, b) = (vre[t * NF + f], vim[t * NF + f]);
            let row = &wf[f * NF..(f + 1) * NF];
            for (h, w) in half[t * NF..(t + 1) * NF].iter_mut().zip(row) {
                h.0 += a * w.0 - b * w.1;
                h.1 += a * w.1 + b * w.0;
            }
        }
    }
    let mut sum = vec![(0.0f64, 0.0f64); NF * NT];
    for t in 0..NT {
        for rd in 0..NT {
            let w = wt[t * NT + rd];
            for (s, h) in sum[rd * NF..(rd + 1) * NF].iter_mut().zip(&half[t * NF..(t + 1) * NF]) {
                s.0 += h.0 * w.0 - h.1 * w.1;
                s.1 += h.0 * w.1 + h.1 * w.0;
            }
        }
    }
    let plane: Vec<f64> = sum.iter().map(|s| s.0.hypot(s.1) / (NF * NT) as f64).collect();
    let (ibest, best) = plane.iter().enumerate()
        .fold((0, 0.0f64), |m, (i, &a)| if a > m.1 { (i, a) } else { m });
    let (rd, dd) = (ibest / NF, ibest % NF);
    // Sub-bin position: for a sinc response the two largest samples obey
    // offset = A1 / (A0 + A1). Neighbours wrap around the search window.
    let refine = |lo: f64, hi: f64| {
        let (a, sign) = if hi > lo { (hi, 1.0) } else { (lo, -1.0) };
        sign * a / (best + a)
    };
    let dfine = refine(plane[rd * NF + (dd + NF - 1) % NF], plane[rd * NF + (dd + 1) % NF]);
    let rfine = refine(plane[(rd + NT - 1) % NT * NF + dd], plane[(rd + 1) % NT * NF + dd]);
    let best_d = (dd as f64 - NF as f64 / 2.0 + dfine) / (inp.bw_mhz * 1e6) * 1e9;
    let best_r = (rd as f64 - NT as f64 / 2.0 + rfine) / inp.tint_s * 1e3;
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
    // phase rms follows Kolmogorov turbulence: sigma = (cycle/coh)^(5/6),
    // coherence = exp(-sigma^2/2). Target coherent SNR after transfer:
    let sigma_phi = (inp.cycle_min / inp.coh_min.max(0.1)).powf(5.0 / 6.0);
    let coh_pr = (-0.5 * sigma_phi * sigma_phi).exp();
    // Target integrated over full track (4 h) with transferred phase:
    let track_gain = (14400.0 / inp.tint_s).sqrt();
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
    // Half-width of the unambiguous search window; true values beyond it
    // alias back in.
    header[12] = NF as f64 / (2.0 * inp.bw_mhz * 1e6) * 1e9; // ns
    header[13] = NT as f64 / (2.0 * inp.tint_s) * 1e3;       // mHz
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
    // Delay bin = 1/BW = 3.9 ns; interpolated to a fraction of a bin
    add("Recovered delay ns", r.header[1], 120.0,
        (r.header[1] - 120.0).abs() < 1.0);
    // Rate bin = 1/tint = 3.3 mHz
    add("Recovered rate mHz", r.header[2], 8.0,
        (r.header[2] - 8.0).abs() < 1.0);
    add("Uncorrected coherence", r.header[3], 0.0, r.header[3] < 0.1);
    // Weak target: direct fringe undetectable, phase-ref recovers
    add("Target direct SNR", r.header[4], 1.1, r.header[4] < 5.0);
    add("Target phase-ref SNR", r.header[5], 6.6, r.header[5] > 5.0);
    out
}
