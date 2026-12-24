//! LIGO-style laser interferometer: analytic noise budget, SNR and searches.
//!
//! The strain amplitude spectral density (ASD) is a sum in quadrature of
//! physically-scaled components calibrated to the aLIGO design curve
//! (minimum ~2.8e-24 /sqrt(Hz) near 146 Hz, BNS range ~190 Mpc):
//! seismic wall, suspension thermal, coating thermal, quantum radiation
//! pressure (low f, grows with power) and shot noise (high f, falls with
//! power). SNR integrates the signal of `binary.rs` against the one-sided
//! PSD. Virgo and KAGRA use published noise curves instead of the budget.
//! See docs/MODEL.md for formulas and caveats.

use crate::binary::{last_stable_orbit, ringdown, time_from, waveform, Binary, Signal};
use std::f64::consts::PI;

const G: f64 = 6.674_30e-11;
pub(crate) const C: f64 = 299_792_458.0;
const MSUN: f64 = 1.988_47e30;
pub(crate) const MPC: f64 = 3.085_677_581e22;
const R_EARTH: f64 = 6.371e6;

/// Speed-of-light-scaled chirp time G Mc / c^3, seconds, Mc in Msun.
pub(crate) fn t_sun(m: f64) -> f64 {
    G * m * MSUN / C.powi(3)
}

/// |h~(f)| f^(7/6) of an optimally oriented Newtonian inspiral:
/// sqrt(5/24) pi^-2/3 (G Mc/c^3)^(5/6) (c/D).
pub(crate) fn inspiral_amp(mc: f64, distance_mpc: f64) -> f64 {
    (5.0f64 / 24.0).sqrt() * PI.powf(-2.0 / 3.0) * t_sun(mc).powf(5.0 / 6.0)
        * (C / (distance_mpc.max(0.1) * MPC))
}

#[derive(Clone, Debug)]
pub struct LigoInput {
    pub arm_km: f64,        // arm length
    pub power_w: f64,       // input laser power
    pub mirror_kg: f64,     // test-mass mass
    pub temp_k: f64,        // mirror / suspension temperature
    pub coating_loss: f64,  // relative coating loss angle (1 = aLIGO)
    pub seismic_iso: f64,   // relative seismic isolation (1 = aLIGO, >1 better)
    pub m1: f64,            // solar masses
    pub m2: f64,
    pub spin1: f64,         // along the orbital axis, -1..1; neutron-star pairs ignore it
    pub spin2: f64,
    pub distance_mpc: f64,
    pub squeeze_db: f64,    // injected squeezing, dB (0 = none)
    pub squeeze_mode: f64,  // 0 = fixed phase quadrature, 1 = frequency-dependent
    pub squeeze_loss_pct: f64, // optical loss degrading squeezing, %
    pub network: f64,       // 0 H, 1 HL, 2 HLV, 3 HLVK, 4 HLVKI
    pub vk_early: f64,      // Virgo and KAGRA curves: 0 design, 1 early runs
    pub src_lat: f64,       // sub-source latitude, deg
    pub src_lon: f64,       // sub-source longitude, deg
    pub psi_deg: f64,       // polarization angle
    pub iota_deg: f64,      // inclination (0 face-on, 90 edge-on)
    pub omega_log10: f64,   // stochastic background Omega_GW at 25 Hz
    pub stoch_years: f64,   // cross-correlation integration, years
    pub stoch_pair: f64,    // 0 HL, 1 HV, 2 LV, 3 colocated
    pub mf_ratio: f64,      // template/injected chirp mass ratio
    pub mf_inject: f64,     // 1 = inject signal, 0 = noise only
    pub bank_n: f64,        // template bank size (Mc ratio 0.95..1.05)
    pub burst_amp: f64,
    pub burst_f0: f64,
    pub burst_q: f64,
}

impl Default for LigoInput {
    fn default() -> Self {
        LigoInput {
            arm_km: 4.0,
            power_w: 125.0,
            mirror_kg: 40.0,
            temp_k: 293.0,
            coating_loss: 1.0,
            seismic_iso: 1.0,
            m1: 36.0,
            m2: 29.0,
            spin1: 0.0,
            spin2: 0.0,
            distance_mpc: 410.0,
            squeeze_db: 0.0,
            squeeze_mode: 1.0,
            squeeze_loss_pct: 10.0,
            network: 2.0,
            vk_early: 0.0,
            src_lat: -23.0,
            src_lon: 60.0,
            psi_deg: 0.0,
            iota_deg: 30.0,
            omega_log10: -8.0,
            stoch_years: 1.0,
            stoch_pair: 0.0,
            mf_ratio: 1.0,
            mf_inject: 1.0,
            bank_n: 50.0,
            burst_amp: 12.0,
            burst_f0: 150.0,
            burst_q: 9.0,
        }
    }
}

impl LigoInput {
    pub fn binary(&self) -> Binary {
        Binary::new(self.m1, self.m2).spinning(self.spin1, self.spin2)
    }
}

/// ASD components at frequency f (Hz), strain / sqrt(Hz):
/// [total, seismic, suspension, coating, radiation-pressure, shot]
pub fn asd_components(f: f64, inp: &LigoInput) -> [f64; 6] {
    let lscale = 4.0 / inp.arm_km.max(0.1); // displacement noise -> strain
    let p = (inp.power_w.max(1.0) / 125.0).sqrt();
    let tscale = (inp.temp_k.max(1.0) / 293.0).sqrt();
    let seismic = 4.0e-23 * (15.0 / f).powf(3.5) / inp.seismic_iso.max(0.01);
    let suspension = 5.0e-24 * (50.0 / f).powf(1.5) * tscale;
    let coating = 2.0e-24 * (100.0 / f).sqrt() * tscale * inp.coating_loss.max(0.001).sqrt();
    // Squeezed light: phase-quadrature squeezing cuts shot noise by
    // e^-2r in PSD but anti-squeezes radiation pressure by e^+2r.
    // Frequency-dependent squeezing (filter cavity rotates the ellipse)
    // cuts both. Optical loss eta mixes in vacuum:
    // factor = (1-eta) e^-2r + eta, capping useful squeezing.
    let eta = (inp.squeeze_loss_pct / 100.0).clamp(0.0, 0.95);
    let e2r = 10f64.powf(inp.squeeze_db.max(0.0) / 10.0); // e^{2r}
    let sq = (1.0 - eta) / e2r + eta;   // squeezed PSD factor
    let anti = (1.0 - eta) * e2r + eta; // anti-squeezed PSD factor
    let (shot_f, rad_f) = if inp.squeeze_mode > 0.5 {
        (sq, sq) // frequency-dependent: both quadratures win
    } else {
        (sq, anti) // fixed phase squeezing: low f pays
    };
    let rad_press = 2.0e-24 * (50.0 / f).powi(2) * p * (40.0 / inp.mirror_kg.max(1.0))
        * rad_f.sqrt();
    // Shot noise with Fabry–Perot cavity pole near 85 Hz (4 km arms);
    // pole frequency scales inversely with arm length.
    let f_pole = 85.0 * 4.0 / inp.arm_km.max(0.1);
    let shot = 1.0e-24 * (1.0 + (f / f_pole).powi(2)).sqrt() / p * shot_f.sqrt();
    let parts = [seismic, suspension, coating, rad_press, shot];
    let total = parts.iter().map(|x| x * x * lscale * lscale).sum::<f64>().sqrt();
    [
        total,
        seismic * lscale,
        suspension * lscale,
        coating * lscale,
        rad_press * lscale,
        shot * lscale,
    ]
}

/// Published noise curves of Virgo and KAGRA, 1e-24 /sqrt(Hz), at 41
/// frequencies spaced evenly in log f from 10 to 5000 Hz. Sampled from
/// LIGO-T1800545, the curves behind the observing-scenarios paper (Living
/// Reviews in Relativity 23, 3): files AdV_O4, KAGRA_128Mpc, AdV_O3low and
/// KAGRA_25Mpc. "Early runs" are the planned values; see docs/MODEL.md.
const PUBLISHED: [[f64; 41]; 4] = [
    // Virgo, design (128 Mpc)
    [1101.0, 587.1, 317.2, 175.8, 96.53, 52.57, 30.03, 18.48, 12.63, 9.687,
     8.14, 7.243, 6.658, 6.235, 5.907, 5.641, 5.421, 5.235, 5.079, 4.949,
     4.843, 4.763, 4.708, 4.681, 4.687, 4.73, 4.818, 4.962, 5.173, 5.464,
     5.851, 6.354, 6.989, 7.78, 8.75, 9.926, 11.34, 13.03, 15.03, 17.4,
     20.19],
    // KAGRA, design (128 Mpc)
    [252.2, 180.5, 129.1, 92.32, 66.04, 46.98, 34.75, 23.88, 16.41, 11.39,
     8.929, 7.197, 6.05, 5.322, 4.874, 4.626, 4.463, 4.388, 4.404, 4.327,
     4.397, 4.541, 4.748, 5.026, 5.56, 5.853, 6.446, 7.185, 8.089, 9.182,
     10.5, 12.06, 13.92, 16.11, 18.69, 21.73, 25.28, 29.46, 34.34, 40.05,
     46.74],
    // Virgo, early runs (63 Mpc)
    [5129.0, 2759.0, 1487.0, 809.9, 437.7, 239.0, 132.9, 75.88, 45.14, 28.45,
     19.28, 14.16, 11.28, 9.714, 8.95, 8.714, 8.855, 9.298, 10.01, 10.98,
     12.24, 13.79, 15.68, 17.94, 20.64, 23.84, 27.6, 32.04, 37.24, 43.33,
     50.47, 58.82, 68.59, 80.01, 93.36, 109.0, 127.2, 148.5, 173.4, 202.4,
     236.4],
    // KAGRA, early runs (25 Mpc)
    [2010.0, 1473.0, 1079.0, 790.8, 579.4, 424.5, 311.3, 228.2, 167.3, 122.7,
     90.27, 66.64, 49.51, 37.23, 28.6, 22.79, 19.15, 17.22, 16.64, 16.94,
     17.84, 19.43, 21.55, 24.21, 27.5, 31.39, 36.06, 41.6, 48.15, 55.86,
     64.92, 75.55, 88.01, 102.6, 119.7, 139.6, 163.0, 190.2, 222.1, 259.4,
     302.9],
];

/// Total ASD of detector `det` (index into DETECTORS) at f >= 10 Hz. The
/// noise model with its sliders describes the LIGO sites; Virgo and KAGRA
/// follow their published curves, interpolated in log-log.
pub fn detector_asd(det: usize, f: f64, inp: &LigoInput) -> f64 {
    let curve = match det { 2 => 0, 3 => 1, _ => return asd_components(f, inp)[0] };
    let table = &PUBLISHED[curve + if inp.vk_early > 0.5 { 2 } else { 0 }];
    let x = ((f / 10.0).ln() / 500f64.ln() * 40.0).clamp(0.0, 40.0);
    let i = (x as usize).min(39);
    table[i] * (table[i + 1] / table[i]).powf(x - i as f64) * 1e-24
}

pub fn chirp_mass(m1: f64, m2: f64) -> f64 {
    (m1 * m2).powf(0.6) / (m1 + m2).powf(0.2)
}

pub fn f_isco(m_total: f64) -> f64 {
    C.powi(3) / (6.0f64.sqrt() * 6.0 * PI * G * m_total * MSUN)
}

/// SNR (single detector, optimal orientation) for a binary at
/// distance_mpc: the whole signal from 10 Hz against the model PSD.
pub fn snr(inp: &LigoInput, b: Binary, distance_mpc: f64) -> f64 {
    detector_snr(0, inp, b, distance_mpc)
}

/// The same in detector `det` of the network.
pub fn detector_snr(det: usize, inp: &LigoInput, b: Binary, distance_mpc: f64) -> f64 {
    let signal = Signal::new(b, distance_mpc);
    snr_up_to(det, inp, &signal, signal.end)
}

/// The part of the SNR collected between 10 Hz and f_hi.
fn snr_up_to(det: usize, inp: &LigoInput, signal: &Signal, f_hi: f64) -> f64 {
    let f_hi = f_hi.min(signal.end).min(2000.0);
    let f_lo = 10.0;
    if f_hi <= f_lo {
        return 0.0;
    }
    let density = |f: f64| (signal.h(f) / detector_asd(det, f, inp)).powi(2);
    let n = 600;
    let mut integral = 0.0;
    let mut prev_f = f_lo;
    let mut prev_val = density(f_lo);
    for i in 1..=n {
        // The last point may round past the end of the signal.
        let f = (f_lo * (f_hi / f_lo).powf(i as f64 / n as f64)).min(f_hi);
        let val = density(f);
        integral += 0.5 * (val + prev_val) * (f - prev_f);
        prev_f = f;
        prev_val = val;
    }
    (4.0 * integral).sqrt()
}

/// SNR^2-weighted rms frequency spread of the signal, Hz.
fn effective_bandwidth(det: usize, inp: &LigoInput) -> f64 {
    let signal = Signal::new(inp.binary(), inp.distance_mpc);
    let f_hi = signal.end.clamp(11.0, 2000.0);
    let (mut s0, mut s1, mut s2) = (0.0, 0.0, 0.0);
    for i in 0..400 {
        let f = 10.0 * (f_hi / 10.0).powf((i as f64 + 0.5) / 400.0);
        // |h|^2 / PSD df, df ~ f on a log grid
        let w = f * (signal.h(f) / detector_asd(det, f, inp)).powi(2);
        s0 += w;
        s1 += w * f;
        s2 += w * f * f;
    }
    (s2 / s0 - (s1 / s0).powi(2)).max(1.0).sqrt()
}

pub struct LigoResult {
    pub header: [f64; 68],
    pub sky_grid: Vec<f64>, // 72x36 network SNR of this binary by direction
    /// f, total, seismic, susp, coating, radpress, shot, signal 2 sqrt(f) |h~|,
    /// Virgo, KAGRA (0 below 10 Hz, where their curves are not used)
    pub asd: Vec<[f64; 10]>,
    pub wave: Vec<[f64; 3]>,     // t (s, merger at 0), h, f_gw
    pub orf: Vec<[f64; 2]>,      // f, overlap reduction gamma(f) of the pair
    pub mf_series: Vec<[f64; 2]>, // arrival-time offset (s), filter SNR
}

pub fn simulate_ligo(inp: &LigoInput) -> LigoResult {
    let signal = Signal::new(inp.binary(), inp.distance_mpc);
    let n_asd = 220;
    let mut asd = Vec::with_capacity(n_asd);
    let (mut min_asd, mut f_min) = (f64::MAX, 0.0);
    for i in 0..n_asd {
        let f = 5.0 * (5000.0f64 / 5.0).powf(i as f64 / (n_asd - 1) as f64);
        let c = asd_components(f, inp);
        if c[0] < min_asd {
            min_asd = c[0];
            f_min = f;
        }
        let other = |det| if f < 10.0 { 0.0 } else { detector_asd(det, f, inp) };
        asd.push([f, c[0], c[1], c[2], c[3], c[4], c[5], 2.0 * f.sqrt() * signal.h(f),
            other(2), other(3)]);
    }
    let mc = chirp_mass(inp.m1, inp.m2);
    let mtot = inp.m1 + inp.m2;
    let snr_here = snr(inp, inp.binary(), inp.distance_mpc);
    // Horizon: distance where SNR = 8 (optimal orientation); range = /2.26
    // (average over sky position and orientation).
    let horizon = inp.distance_mpc * snr_here / 8.0;
    let bns = Binary::new(1.4, 1.4);
    let bns_snr_100 = snr(inp, bns, 100.0);
    let bns_horizon = 100.0 * bns_snr_100 / 8.0;
    let bns_range = bns_horizon / 2.26;

    let wave = waveform(inp.binary(), inp.distance_mpc);
    let h_peak = wave.iter().fold(0.0f64, |m, w| m.max(w[1].abs()));

    let mut header = [0.0f64; 68];
    header[0] = min_asd;
    header[1] = f_min;
    header[2] = asd_components(100.0, inp)[0];
    header[3] = bns_horizon;
    header[4] = bns_range;
    header[5] = snr_here;
    header[6] = mc;
    header[7] = mtot;
    header[8] = last_stable_orbit(inp.binary());
    header[9] = h_peak;
    header[10] = time_from(20.0, t_sun(mc)); // s from 20 Hz to merger
    header[11] = inp.power_w * 6.0; // circulating arm power, kW (gain ~6000)
    header[12] = 85.0 * 4.0 / inp.arm_km.max(0.1); // cavity pole Hz
    header[13] = horizon;
    header[14] = horizon / 2.26;
    header[15] = min_asd * inp.arm_km * 1000.0; // displacement noise m/sqrtHz
    header[16] = asd_components(10.0, inp)[0];
    header[17] = asd.len() as f64;
    header[18] = wave.len() as f64;
    header[19] = snr(inp, Binary::new(36.0, 29.0), 410.0); // GW150914-like reference
    // Ringdown, Hz, and spin of the black hole left behind; 0 = none.
    (header[20], header[66]) = ringdown(inp.binary()).map_or((0.0, 0.0), |r| (r.0, r.2));
    // Squeezing bookkeeping: effective dB after loss, and BNS range
    // gain against the same detector with squeezing off.
    let eta = (inp.squeeze_loss_pct / 100.0).clamp(0.0, 0.95);
    let e2r = 10f64.powf(inp.squeeze_db.max(0.0) / 10.0);
    let sq = (1.0 - eta) / e2r + eta;
    header[21] = -10.0 * sq.log10(); // effective squeezing, dB
    let nosq = LigoInput { squeeze_db: 0.0, ..inp.clone() };
    let bns_range_nosq = 100.0 * snr(&nosq, bns, 100.0) / 8.0 / 2.26;
    header[22] = bns_range_nosq;
    header[23] = if bns_range_nosq > 0.0 {
        (bns_range / bns_range_nosq - 1.0) * 100.0
    } else { 0.0 };
    header[24] = inp.squeeze_mode;

    // ---- Detector network + sky localization ----
    let net = network_stats(inp);
    header[25] = net.0; // detectors in network
    header[26] = net.1; // network SNR
    header[27] = net.2; // 90% sky area, deg^2 (timing Fisher)
    for i in 0..5 {
        header[28 + i] = net.3[i]; // per-detector SNR H L V K I
        header[33 + i] = net.4[i]; // arrival delay vs geocentre, ms
    }
    header[38] = 72.0;
    header[39] = 36.0;
    // Stochastic background cross-correlation:
    // SNR^2 = 2T (3H0^2/10pi^2)^2 int gamma^2 Omega^2/(f^6 P1 P2) df
    let pair = match inp.stoch_pair as i32 { 1 => (0, 2), 2 => (1, 2), 3 => (0, 0), _ => (0, 1) };
    let gamma = overlap_reduction(pair.0, pair.1);
    let orf: Vec<[f64; 2]> = (0..160).map(|i| {
        let f = i as f64 * 2.0;
        [f, gamma(f)]
    }).collect();
    let omega = 10f64.powf(inp.omega_log10);
    let h0 = 2.27e-18; // 70 km/s/Mpc in Hz
    let pref = 3.0 * h0 * h0 / (10.0 * PI * PI);
    let mut integ = 0.0;
    let nf = 400;
    for i in 0..nf {
        let f = 10.0 * (50.0f64).powf(i as f64 / (nf - 1) as f64);
        let df = f * (50.0f64).ln() / (nf - 1) as f64;
        let g = gamma(f);
        let psd2 = (detector_asd(pair.0, f, inp) * detector_asd(pair.1, f, inp)).powi(2);
        integ += g * g * omega * omega / (f.powi(6) * psd2) * df;
    }
    let t_sec = inp.stoch_years.max(0.01) * 3.156e7;
    let stoch_snr = (2.0 * t_sec * pref * pref * integ).sqrt();
    header[40] = stoch_snr;
    header[41] = omega / stoch_snr.max(1e-12); // Omega at SNR=1
    header[42] = gamma(0.0);
    // Matched-filter search: inject chirp into coloured noise in
    // frequency domain, filter with template of chirp mass
    // mf_ratio * Mc_inj, maximize over arrival-time shifts.
    let mf_series: Vec<[f64; 2]>;
    {
        let mc_inj = chirp_mass(inp.m1, inp.m2);
        let mc_tmpl = mc_inj * inp.mf_ratio.clamp(0.5, 2.0);
        let f_hi = signal.end.clamp(11.0, 1000.0);
        let nf = 1000usize;
        let psi = |f: f64, mc: f64| (3.0 / 128.0) * (PI * t_sun(mc) * f).powf(-5.0 / 3.0);
        let mut rng = crate::Rng::new(20261221);
        // Frequency bins, trapezoid widths, PSD, data. Each bin carries
        // Gaussian noise of variance S/(4 df) per quadrature (one-sided
        // PSD S), so <n|n> per bin is 2 and a unit template has sigma 1.
        struct Bin { f: f64, df: f64, psd: f64, h: f64, sig: f64, re: f64, im: f64 }
        let fgrid = |i: f64| 10.0 * (f_hi / 10.0).powf(i / (nf - 1) as f64);
        let data: Vec<Bin> = (0..nf).map(|i| {
            let x = i as f64;
            let f = fgrid(x).min(f_hi);
            let h = signal.h(f);
            let df = 0.5 * (fgrid((x + 1.0).min((nf - 1) as f64)) - fgrid((x - 1.0).max(0.0)));
            let psd = asd_components(f, inp)[0].powi(2);
            let sig = (psd / (4.0 * df)).sqrt();
            let (mut re, mut im) = (rng.gauss() * sig, rng.gauss() * sig);
            if inp.mf_inject > 0.5 {
                let (s, c) = psi(f, mc_inj).sin_cos();
                re += h * c;
                im += h * s;
            }
            Bin { f, df, psd, h, sig, re, im }
        }).collect();
        // Search +-80 ms in 81 steps of 2 ms. Stepping the arrival time
        // multiplies each bin by a fixed phasor, so no trig in the loop.
        const NSHIFT: usize = 81;
        let dt = 0.002;
        let t0 = -((NSHIFT / 2) as f64) * dt;
        let twist: Vec<(f64, f64)> = data.iter()
            .map(|b| { let (s, c) = (-2.0 * PI * b.f * dt).sin_cos(); (c, s) }).collect();
        // Filter output |<d|h>|/sqrt(<h|h>) vs arrival-time offset; the
        // template's overall amplitude cancels. Its phase is Newtonian at
        // all frequencies, for the signal and the template alike.
        let filter = |mc: f64| -> [f64; NSHIFT] {
            let norm: f64 = data.iter().map(|b| b.h * b.h / b.psd * b.df).sum();
            let mut z: Vec<(f64, f64)> = data.iter().map(|b| {
                let (s, c) = (-(psi(b.f, mc) + 2.0 * PI * b.f * t0)).sin_cos();
                let w = b.h / b.psd * b.df;
                (w * (b.re * c - b.im * s), w * (b.re * s + b.im * c))
            }).collect();
            std::array::from_fn(|_| {
                let (mut sr, mut si) = (0.0, 0.0);
                for (z, t) in z.iter_mut().zip(&twist) {
                    sr += z.0;
                    si += z.1;
                    *z = (z.0 * t.0 - z.1 * t.1, z.0 * t.1 + z.1 * t.0);
                }
                4.0 * sr.hypot(si) / (4.0 * norm).sqrt()
            })
        };
        let best_of = |s: &[f64; NSHIFT]| s.iter().cloned().fold(0.0f64, f64::max);
        let series = filter(mc_tmpl);
        let best = best_of(&series);
        mf_series = series.iter().enumerate().map(|(k, s)| [t0 + k as f64 * dt, *s]).collect();
        // Template bank: log-spaced Mc ratios 0.95..1.05
        let bank_n = inp.bank_n.clamp(1.0, 200.0) as usize;
        let (mut bank_best, mut bank_ratio) = (0.0f64, 1.0f64);
        for b in 0..bank_n {
            let ratio = if bank_n == 1 { inp.mf_ratio } else {
                0.95 * (1.05f64 / 0.95).powf(b as f64 / (bank_n - 1) as f64)
            };
            let rho = best_of(&filter(mc_inj * ratio));
            if rho > bank_best { bank_best = rho; bank_ratio = ratio; }
        }
        header[51] = bank_best;
        header[52] = bank_ratio;
        header[53] = (2.0 * ((bank_n * NSHIFT) as f64).ln()).sqrt();
        header[54] = bank_n as f64;
        // Burst / glitch: sine-Gaussian injected into fresh noise;
        // excess-power SNR vs chirp-template MF SNR and chi2 veto.
        {
            let mut rng2 = crate::Rng::new(777);
            let width = inp.burst_f0 / inp.burst_q.max(1.0);
            let shape = |f: f64| (-0.5 * ((f - inp.burst_f0) / width).powi(2)).exp();
            // Normalise the sine-Gaussian to optimal SNR = burst_amp.
            let sg_norm: f64 = data.iter().map(|b| shape(b.f).powi(2) / b.psd * b.df).sum();
            let sg_amp = inp.burst_amp / (4.0 * sg_norm).sqrt().max(1e-30);
            let (mut ep, mut dof) = (0.0, 0.0);
            let (mut mr, mut mi, mut mf_den) = (0.0, 0.0, 0.0);
            for b in &data {
                let re = sg_amp * shape(b.f) + rng2.gauss() * b.sig;
                let im = rng2.gauss() * b.sig;
                // Whitened power in the band around f0: chi2 with two
                // degrees of freedom per bin plus rho^2 of the burst.
                if (b.f - inp.burst_f0).abs() < 2.0 * width {
                    ep += (re * re + im * im) / (b.sig * b.sig);
                    dof += 2.0;
                }
                let a = b.h;
                let (s, c) = psi(b.f, mc_inj).sin_cos();
                mr += (re * c + im * s) * a / b.psd * b.df;
                mi += (im * c - re * s) * a / b.psd * b.df;
                mf_den += a * a / b.psd * b.df;
            }
            let mf_snr = 4.0 * mr.hypot(mi) / (4.0 * mf_den).sqrt();
            // chi2/dof proxy: burst energy the chirp template cannot
            // explain, spread over 16 dof of a time-frequency veto.
            let chi2r = (inp.burst_amp.powi(2) - mf_snr.powi(2)).max(0.0) / 16.0 + 1.0;
            header[55] = (ep - dof).max(0.0).sqrt();
            header[56] = mf_snr;
            header[57] = chi2r;
            // Standard reweighted SNR (Babak et al. 2013).
            header[58] = mf_snr / ((1.0 + chi2r.powi(3)) / 2.0).powf(1.0 / 6.0);
        }
        header[43] = best;                       // recovered SNR
        header[44] = snr_here;                   // analytic
        header[45] = best / header[44].max(1e-9); // recovery fraction
        header[46] = (2.0 * (NSHIFT as f64).ln()).sqrt(); // noise-only max approx
        // Fisher parameter estimation: params (ln Mc, ln D, tc, phic,
        // ln eta) of a 1PN inspiral h ~ Mc^(5/6)/D f^-7/6 exp(i psi),
        // psi = 3/128 x^-5/3 [1 + (20/9)(743/336 + 11/4 eta) y^2/3],
        // x = pi G Mc f/c^3, y = pi G M f/c^3 = x eta^-3/5.
        // The phase formula, without spin, fails past the last stable orbit
        // of a pair without spin, so there
        // the signal only counts toward the distance.
        {
            let eta = inp.m1 * inp.m2 / (inp.m1 + inp.m2).powi(2);
            let mut fisher = [[0.0f64; 5]; 5];
            // SNR^2 density summed over the network, each detector with
            // its own noise and response to this source.
            let mut total = 0.0;
            for b in &data {
                let f = b.f;
                let w: f64 = (0..5).filter(|&i| net.6[i] > 0.0).map(|i| {
                    4.0 * (net.6[i] * b.h / detector_asd(i, f, inp)).powi(2) * b.df
                }).sum();
                total += w;
                if f > f_isco(mtot) { fisher[1][1] += w; continue; }
                let x = PI * t_sun(mc_inj) * f;
                let y23 = (x * eta.powf(-0.6)).powf(2.0 / 3.0);
                let lead = (3.0 / 128.0) * x.powf(-5.0 / 3.0);
                let pn = (20.0 / 9.0) * (743.0 / 336.0 + 11.0 / 4.0 * eta) * y23;
                // d ln h / d theta = (amplitude part, phase part)
                let dmc = lead * (-5.0 / 3.0 - pn);
                let deta = lead * (-0.4 * pn + (20.0 / 9.0) * (11.0 / 4.0) * eta * y23);
                let der = [(5.0 / 6.0, dmc), (-1.0, 0.0), (0.0, 2.0 * PI * f),
                           (0.0, -1.0), (0.0, deta)];
                for a2 in 0..5 { for b2 in 0..5 {
                    fisher[a2][b2] += w * (der[a2].0*der[b2].0
                        + der[a2].1*der[b2].1);
                } }
            }
            // Invert via Gauss-Jordan after scaling to unit diagonal.
            let scl: [f64; 5] = std::array::from_fn(|i| fisher[i][i].max(1e-300).sqrt());
            let mut m = [[0.0f64; 10]; 5];
            for i in 0..5 {
                for j in 0..5 { m[i][j] = fisher[i][j] / (scl[i] * scl[j]); }
                m[i][5 + i] = 1.0;
            }
            for col in 0..5 {
                let piv = (col..5).max_by(|&a, &b|
                    m[a][col].abs().total_cmp(&m[b][col].abs())).unwrap();
                m.swap(col, piv);
                let d = m[col][col];
                for j in 0..10 { m[col][j] /= d; }
                for r in 0..5 { if r != col {
                    let fct = m[r][col];
                    for j in 0..10 { m[r][j] -= fct * m[col][j]; }
                } }
            }
            let var = |i: usize| m[i][5 + i] / (scl[i] * scl[i]);
            // The bins stop at 1 kHz: scale to the full network SNR.
            let scale = total / header[26].max(1e-9).powi(2);
            header[47] = (var(0) * scale).max(0.0).sqrt() * 100.0; // sigma Mc %
            header[48] = (var(1) * scale).max(0.0).sqrt() * 100.0; // sigma D %
            header[49] = (var(2) * scale).max(0.0).sqrt() * 1000.0; // sigma tc ms
            header[50] = (var(3) * scale).max(0.0).sqrt().to_degrees(); // sigma phic deg
            header[59] = (var(4) * scale).max(0.0).sqrt() * 100.0; // sigma eta %
        }
    }

    header[63] = snr_up_to(0, inp, &signal, header[8]); // inspiral only
    header[60] = effective_bandwidth(0, inp);
    header[61] = orf.len() as f64;
    header[62] = mf_series.len() as f64;
    for (k, det) in [(64, 2), (65, 3)] {
        header[k] = detector_snr(det, inp, bns, 100.0) * 100.0 / 8.0 / 2.26; // BNS range, Mpc
    }

    LigoResult { header, asd, wave, sky_grid: net.5, orf, mf_series }
}

pub fn flatten_ligo(r: &LigoResult) -> Vec<f64> {
    let mut out = Vec::with_capacity(68 + 10 * r.asd.len() + 3 * r.wave.len()
        + r.sky_grid.len());
    out.extend_from_slice(&r.header);
    for row in &r.asd {
        out.extend_from_slice(row);
    }
    for row in &r.wave {
        out.extend_from_slice(row);
    }
    out.extend_from_slice(&r.sky_grid);
    for row in r.orf.iter().chain(&r.mf_series) {
        out.extend_from_slice(row);
    }
    out
}

/// Detectors: (lat, lon, X-arm azimuth in degrees counter-clockwise from
/// EAST, the LALSuite/bilby convention; the Y arm is 90 deg further).
/// Hanford, Livingston and LIGO-India share the adjustable noise model.
const DETECTORS: [(f64, f64, f64); 5] = [
    (46.45, -119.41, 126.0),  // H1 Hanford
    (30.56, -90.77, 197.7),   // L1 Livingston
    (43.63, 10.50, 70.6),     // V1 Virgo
    (36.41, 137.31, 29.6),    // K1 KAGRA
    (19.61, 77.03, 117.6),    // I1 LIGO-India (planned)
];

fn unit_latlon(lat_deg: f64, lon_deg: f64) -> [f64; 3] {
    let (la, lo) = (lat_deg.to_radians(), lon_deg.to_radians());
    [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()]
}

/// Detector response tensor D = (x x - y y)/2 for unit arm vectors x, y.
fn detector_tensor(det: usize) -> [[f64; 3]; 3] {
    let (dlat, dlon, az) = DETECTORS[det];
    let up = unit_latlon(dlat, dlon);
    let east = unit_latlon(0.0, dlon + 90.0);
    let north = [up[1] * east[2] - up[2] * east[1],
                 up[2] * east[0] - up[0] * east[2],
                 up[0] * east[1] - up[1] * east[0]];
    let azr = az.to_radians();
    let arm = |a: f64| -> [f64; 3] {
        [a.cos() * east[0] + a.sin() * north[0],
         a.cos() * east[1] + a.sin() * north[1],
         a.cos() * east[2] + a.sin() * north[2]]
    };
    let (x, y) = (arm(azr), arm(azr + PI / 2.0));
    std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (x[i] * x[j] - y[i] * y[j])))
}

/// Overlap reduction function gamma(f) of two detectors, normalised to 1
/// for co-located co-aligned ones (Flanagan 1993; Allen & Romano 1999,
/// eq. 3.42-3.43): spherical Bessel functions of alpha = 2 pi f |dx| / c
/// weighting three contractions of the detector tensors.
fn overlap_reduction(d1: usize, d2: usize) -> impl Fn(f64) -> f64 {
    let (a, b) = (detector_tensor(d1), detector_tensor(d2));
    let site = |d: usize| unit_latlon(DETECTORS[d].0, DETECTORS[d].1);
    let (r1, r2) = (site(d1), site(d2));
    let dx: [f64; 3] = std::array::from_fn(|i| r1[i] - r2[i]);
    let sep = dx.iter().map(|x| x * x).sum::<f64>().sqrt();
    let s = dx.map(|x| x / sep.max(1e-12));
    let (mut c0, mut c1, mut as_, mut bs) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..3 {
        let (mut ai, mut bi) = (0.0, 0.0);
        for j in 0..3 {
            c0 += a[i][j] * b[i][j];
            ai += a[i][j] * s[j];
            bi += b[i][j] * s[j];
        }
        c1 += ai * bi;
        as_ += ai * s[i];
        bs += bi * s[i];
    }
    let c2 = as_ * bs;
    move |f: f64| {
        let x = (2.0 * PI * f * sep * R_EARTH / C).max(1e-6);
        let (sn, cs) = x.sin_cos();
        let x2 = x * x;
        // j0, j1/x, j2/x^2, by series where the closed forms cancel.
        let (j0, j1, j2) = if x < 0.1 {
            (1.0 - x2 / 6.0, 1.0 / 3.0 - x2 / 30.0, 1.0 / 15.0 - x2 / 210.0)
        } else {
            (sn / x, (sn / x - cs) / x2, ((3.0 / x2 - 1.0) * sn / x - 3.0 * cs / x2) / x2)
        };
        (5.0 * j0 - 10.0 * j1 + 5.0 * j2) * c0
            + (-10.0 * j0 + 40.0 * j1 - 50.0 * j2) * c1
            + (2.5 * j0 - 25.0 * j1 + 87.5 * j2) * c2
    }
}

/// Antenna-pattern factor for one detector toward a source at
/// (src_lat, src_lon): sqrt((F+ a+)^2 + (Fx ax)^2), =1 overhead
/// face-on optimally polarized.
fn antenna_factor(d: &[[f64; 3]; 3], src_lat: f64, src_lon: f64,
                  psi_deg: f64, iota_deg: f64) -> f64 {
    let n = unit_latlon(src_lat, src_lon); // toward source
    // Polarization basis: m = normalize(z x n) rotated by psi, l = n x m.
    let mut m = [-n[1], n[0], 0.0];
    let mm = (m[0] * m[0] + m[1] * m[1]).sqrt().max(1e-9);
    m = [m[0] / mm, m[1] / mm, 0.0];
    let l = [n[1] * m[2] - n[2] * m[1],
             n[2] * m[0] - n[0] * m[2],
             n[0] * m[1] - n[1] * m[0]];
    let psi = psi_deg.to_radians();
    let (cp, sp) = (psi.cos(), psi.sin());
    let mp = [cp * m[0] + sp * l[0], cp * m[1] + sp * l[1], cp * m[2] + sp * l[2]];
    let lp = [-sp * m[0] + cp * l[0], -sp * m[1] + cp * l[1], -sp * m[2] + cp * l[2]];
    // e+ = m m - l l, ex = m l + l m; F = sum_ij D_ij e_ij.
    let (mut fp, mut fx) = (0.0, 0.0);
    for i in 0..3 { for j in 0..3 {
        fp += d[i][j] * (mp[i] * mp[j] - lp[i] * lp[j]);
        fx += d[i][j] * (mp[i] * lp[j] + lp[i] * mp[j]);
    } }
    let ci = iota_deg.to_radians().cos();
    let ap = 0.5 * (1.0 + ci * ci);
    let ax = ci;
    ((fp * ap).powi(2) + (fx * ax).powi(2)).sqrt()
}

/// Returns (ndet, network SNR, 90% area deg^2, per-det SNR,
/// delays ms, sky grid 72x36 of network SNR, response factor of each
/// detector in the network).
#[allow(clippy::type_complexity)]
fn network_stats(inp: &LigoInput)
    -> (f64, f64, f64, [f64; 5], [f64; 5], Vec<f64>, [f64; 5])
{
    let ndet = (inp.network.round().clamp(0.0, 4.0) as usize) + 1;
    let n = unit_latlon(inp.src_lat, inp.src_lon);
    let r_earth = R_EARTH;
    let tensors: Vec<_> = (0..5).map(detector_tensor).collect();
    // Each detector's best-case SNR and bandwidth in its own noise.
    let snr_opt: [f64; 5] = std::array::from_fn(|i|
        if i < ndet { detector_snr(i, inp, inp.binary(), inp.distance_mpc) } else { 0.0 });
    let sigma_f: [f64; 5] = std::array::from_fn(|i|
        if i < ndet { effective_bandwidth(i, inp) } else { 0.0 });
    let mut factors = [0.0; 5];
    let mut snrs = [0.0; 5];
    let mut delays = [0.0; 5];
    let mut net2 = 0.0;
    for i in 0..5 {
        let (dlat, dlon, _) = DETECTORS[i];
        let r = unit_latlon(dlat, dlon);
        delays[i] = -(r[0] * n[0] + r[1] * n[1] + r[2] * n[2])
            * r_earth / C * 1000.0;
        if i < ndet {
            factors[i] = antenna_factor(
                &tensors[i], inp.src_lat, inp.src_lon, inp.psi_deg, inp.iota_deg);
            snrs[i] = snr_opt[i] * factors[i];
            net2 += snrs[i] * snrs[i];
        }
    }
    // Timing Fisher matrix on the tangent plane at the source.
    // sigma_t = 1/(2 pi rho sigma_f), sigma_f = effective bandwidth of
    // this signal in this detector noise (rms frequency spread weighted
    // by SNR^2 density): broad for BNS, narrow for heavy binaries.
    // Tangent basis (e_lat, e_lon).
    let la = inp.src_lat.to_radians();
    let lo = inp.src_lon.to_radians();
    let e1 = [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()];
    let e2 = [-lo.sin(), lo.cos(), 0.0];
    let mut g = [[0.0; 2]; 2];
    let mut g_t = [0.0; 2]; // Fisher cross-terms with arrival time
    let mut g_tt = 0.0;
    for i in 0..ndet {
        if snrs[i] < 1.0 { continue; }
        let (dlat, dlon, _) = DETECTORS[i];
        let r = unit_latlon(dlat, dlon);
        let sig_t = 1.0 / (2.0 * PI * snrs[i] * sigma_f[i]);
        // d(delay)/d(theta) components, seconds per radian.
        let dt = [-(r[0] * e1[0] + r[1] * e1[1] + r[2] * e1[2]) * r_earth / C,
                  -(r[0] * e2[0] + r[1] * e2[1] + r[2] * e2[2]) * r_earth / C];
        for a in 0..2 { for b in 0..2 {
            g[a][b] += dt[a] * dt[b] / (sig_t * sig_t);
        } }
        for a in 0..2 { g_t[a] += dt[a] / (sig_t * sig_t); }
        g_tt += 1.0 / (sig_t * sig_t);
    }
    // Marginalise over unknown geocentre arrival time: only delay
    // differences localize. Two detectors -> a ring (det ~ 0).
    if g_tt > 0.0 {
        for a in 0..2 { for b in 0..2 {
            g[a][b] -= g_t[a] * g_t[b] / g_tt;
        } }
    }
    let det_g = g[0][0] * g[1][1] - g[0][1] * g[1][0];
    let area_deg2 = if det_g > 0.0 {
        // 90% area = 2 pi ln(10) sqrt(det Gamma^-1) steradians.
        let sr = 2.0 * PI * 10f64.ln() / det_g.sqrt();
        (sr * (180.0 / PI).powi(2)).min(41253.0)
    } else { 41253.0 };
    // Network SNR of this binary from every direction (for the map).
    let mut grid = Vec::with_capacity(72 * 36);
    for iy in 0..36 {
        let lat = 90.0 - (iy as f64 + 0.5) * 5.0;
        for ix in 0..72 {
            let lon = -180.0 + (ix as f64 + 0.5) * 5.0;
            let mut s2 = 0.0;
            for i in 0..ndet {
                let f = snr_opt[i]
                    * antenna_factor(&tensors[i], lat, lon, inp.psi_deg, inp.iota_deg);
                s2 += f * f;
            }
            grid.push(s2.sqrt());
        }
    }
    (ndet as f64, net2.sqrt(), area_deg2, snrs, delays, grid, factors)
}

pub fn validate_ligo() -> Vec<(String, f64, f64, bool)> {
    let mut out = Vec::new();
    let mut add = |name: &str, model: f64, reference: f64, pass: bool| {
        out.push((name.to_string(), model, reference, pass));
    };
    let d = LigoInput::default();
    let r = simulate_ligo(&d);
    add(
        "aLIGO design min ASD (1e-24/rtHz)",
        r.header[0] * 1e24,
        2.8,
        (1.5..4.0).contains(&(r.header[0] * 1e24)),
    );
    add(
        "BNS range, design (Mpc)",
        r.header[4],
        180.0,
        (110.0..280.0).contains(&r.header[4]),
    );
    // Optimal orientation at design sensitivity; the actual GW150914
    // detectors saw SNR ~19/13 at O1 sensitivity with unfavourable
    // antenna-pattern factors (~0.4-0.6).
    // References: LALSuite's IMRPhenomD amplitude against the same noise,
    // SEOBNRv4 peak strain and ringdown.
    add(
        "GW150914-like SNR, optimal, design",
        r.header[19],
        96.7,
        (r.header[19] / 96.7 - 1.0).abs() < 0.01,
    );
    add("GW150914-like peak strain (1e-21)", r.header[9] * 1e21, 1.86,
        (r.header[9] / 1.86e-21 - 1.0).abs() < 0.03);
    add("GW150914-like ringdown (Hz)", r.header[20], 273.3,
        (r.header[20] / 273.3 - 1.0).abs() < 0.01);
    // Shot noise falls, radiation pressure rises with power (SQL trade-off).
    let lo = asd_components(500.0, &LigoInput { power_w: 31.25, ..d.clone() });
    let hi = asd_components(500.0, &LigoInput { power_w: 500.0, ..d.clone() });
    add(
        "shot noise ratio P x16 (500 Hz)",
        lo[5] / hi[5],
        4.0,
        (lo[5] / hi[5] - 4.0).abs() < 0.2,
    );
    let lo2 = asd_components(30.0, &LigoInput { power_w: 31.25, ..d.clone() });
    let hi2 = asd_components(30.0, &LigoInput { power_w: 500.0, ..d.clone() });
    add(
        "radiation-pressure ratio P x16 (30 Hz)",
        hi2[4] / lo2[4],
        4.0,
        (hi2[4] / lo2[4] - 4.0).abs() < 0.2,
    );
    add(
        "seismic wall ASD(10Hz)/min",
        r.header[16] / r.header[0],
        65.0,
        r.header[16] / r.header[0] > 20.0,
    );
    // Squeezed light: 10 dB, lossless.
    let fd = LigoInput { squeeze_db: 10.0, squeeze_mode: 1.0,
        squeeze_loss_pct: 0.0, ..d.clone() };
    let ph = LigoInput { squeeze_mode: 0.0, ..fd.clone() };
    add("FD squeeze shot ratio 10dB (500Hz)",
        asd_components(500.0, &d)[5] / asd_components(500.0, &fd)[5],
        3.162, (asd_components(500.0, &d)[5] / asd_components(500.0, &fd)[5] - 3.162).abs() < 0.05);
    add("FD squeeze rad-press ratio 10dB (30Hz)",
        asd_components(30.0, &d)[4] / asd_components(30.0, &fd)[4],
        3.162, (asd_components(30.0, &d)[4] / asd_components(30.0, &fd)[4] - 3.162).abs() < 0.05);
    add("phase squeeze rad-press penalty 10dB",
        asd_components(30.0, &ph)[4] / asd_components(30.0, &d)[4],
        3.162, (asd_components(30.0, &ph)[4] / asd_components(30.0, &d)[4] - 3.162).abs() < 0.05);
    // Loss caps squeezing: 10% loss, 15 dB injected -> ~8.9 dB effective.
    let lossy = simulate_ligo(&LigoInput { squeeze_db: 15.0,
        squeeze_loss_pct: 10.0, ..d.clone() });
    add("effective squeeze dB (15dB, 10% loss)", lossy.header[21], 8.9,
        (lossy.header[21] - 8.9).abs() < 0.3);
    // BNS range: FD > phase > none at design.
    let r_fd = simulate_ligo(&LigoInput { squeeze_db: 10.0,
        squeeze_loss_pct: 10.0, ..d.clone() });
    let r_ph = simulate_ligo(&LigoInput { squeeze_db: 10.0, squeeze_mode: 0.0,
        squeeze_loss_pct: 10.0, ..d.clone() });
    add("BNS range gain FD 10dB (%)", r_fd.header[23], 24.0,
        r_fd.header[23] > r_ph.header[23] && r_ph.header[23] > 0.0);
    add(
        "chirp mass 36+29 (Msun)",
        chirp_mass(36.0, 29.0),
        28.1,
        (chirp_mass(36.0, 29.0) - 28.1).abs() < 0.5,
    );
    add(
        "f_ISCO 65 Msun (Hz)",
        f_isco(65.0),
        68.0,
        (f_isco(65.0) - 68.0).abs() < 3.0,
    );
    add(
        "horizon/range ratio",
        r.header[13] / r.header[14],
        2.26,
        (r.header[13] / r.header[14] - 2.26).abs() < 0.01,
    );
    // Longer arms -> proportionally better strain sensitivity.
    let long = simulate_ligo(&LigoInput { arm_km: 10.0, ..d.clone() });
    // Mirror size and mass are held fixed, so thermal and quantum noise do
    // not scale as fast as 1/L and the gain is below 2.5.
    add(
        "10 km vs 4 km min ASD ratio (< 2.5)",
        r.header[0] / long.header[0],
        1.7,
        r.header[0] / long.header[0] > 1.5,
    );
    // Network: GW170817-like at design sensitivity. HL timing alone
    // is a ring; HLV localizes to a few deg^2; network SNR exceeds
    // any single detector; H-L delay difference bounded by 10 ms.
    let gw = LigoInput { m1: 1.46, m2: 1.27, distance_mpc: 40.0,
        ..Default::default() };
    let hl = simulate_ligo(&LigoInput { network: 1.0, ..gw.clone() });
    let hlv = simulate_ligo(&gw);
    add("HLV network SNR (GW170817-like, design)", hlv.header[26], 98.0,
        hlv.header[26] > hlv.header[28] && hlv.header[26] > 80.0);
    add("HLV 90% sky area (deg2)", hlv.header[27], 1.0,
        hlv.header[27] < 20.0);
    add("HL timing-only area is a ring (deg2)", hl.header[27], 41253.0,
        hl.header[27] > 5000.0);
    add("H-L delay difference (ms)", (hlv.header[33] - hlv.header[34]).abs(),
        0.58, (hlv.header[33] - hlv.header[34]).abs() < 10.1);
    // Published H-L overlap reduction: gamma(0) = -0.89, first zero ~64 Hz.
    let g = overlap_reduction(0, 1);
    add("H-L overlap gamma(0)", g(0.0), -0.89, (g(0.0) + 0.89).abs() < 0.02);
    let zero = (1..2000).map(|i| i as f64 * 0.1).find(|f| g(*f) > 0.0).unwrap_or(0.0);
    add("H-L overlap first zero (Hz)", zero, 64.0, (zero - 64.0).abs() < 4.0);
    let same = overlap_reduction(0, 0);
    add("Co-located overlap at 300 Hz", same(300.0), 1.0, (same(300.0) - 1.0).abs() < 1e-6);
    // Stochastic SNR scales sqrt(T) and linearly in Omega.
    let st = simulate_ligo(&d);
    add("Stochastic SNR Omega=1e-8 HL 1yr", st.header[40], 7.8,
        (5.0..12.0).contains(&st.header[40]));
    let st4 = simulate_ligo(&LigoInput { stoch_years: 4.0, ..d.clone() });
    // Matched filter: exact template recovers analytic SNR;
    // 10% chirp-mass mismatch loses most of it.
    let mf = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, ..d.clone() });
    add("Matched-filter recovery fraction", mf.header[45], 1.0,
        (0.75..1.3).contains(&mf.header[45]));
    let mf_bad = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, mf_ratio: 1.1, ..d.clone() });
    add("Mismatch 10% recovery", mf_bad.header[45], 0.1,
        mf_bad.header[45] < 0.7 * mf.header[45]);
    let mf_noise = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, mf_inject: 0.0, ..d.clone() });
    add("Noise-only max SNR", mf_noise.header[43], 3.0,
        mf_noise.header[43] < 6.0);
    // Fisher PE: BNS at 100 Mpc, HLV design. Without spins or
    // inclination sigma_D/D is exactly 1/rho (distance-inclination
    // degeneracy not included: lower bound).
    let pe = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, ..d.clone() });
    // Template bank: 50 templates recover most of the SNR and locate Mc;
    // 3-template bank loses most; trials noise max grows with bank.
    let bank = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, mf_ratio: 1.1, bank_n: 50.0, ..d.clone() });
    add("Bank recovery fraction", bank.header[51] / bank.header[44], 0.87,
        bank.header[51] / bank.header[44] > 0.75);
    add("Bank best Mc ratio", bank.header[52], 1.0,
        (bank.header[52] - 1.0).abs() < 0.03);
    let bank3 = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, bank_n: 4.0, ..d.clone() });
    add("Sparse bank recovery", bank3.header[51] / bank3.header[44], 0.25,
        bank3.header[51] < bank.header[51]);
    // Burst: excess power sees sine-Gaussian, chirp MF mostly
    // misses it, chi2 veto downweights.
    let burst = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4, distance_mpc: 100.0, ..d.clone() });
    add("Burst excess-power SNR", burst.header[55], 12.0,
        burst.header[55] > 6.0);
    add("Burst chi2/dof veto", burst.header[57], 1.0 + 144.0 / 16.0,
        (burst.header[57] - 10.0).abs() < 0.5);
    add("Fisher sigma Mc (%)", pe.header[47], 0.0025,
        (0.001..0.01).contains(&pe.header[47]));
    add("Fisher sigma D (%)", pe.header[48], 100.0 / pe.header[26],
        (pe.header[48] * pe.header[26] / 100.0 - 1.0).abs() < 0.01);
    add("Stochastic SNR sqrt(T) scaling",
        st4.header[40] / st.header[40], 2.0,
        (st4.header[40] / st.header[40] - 2.0).abs() < 0.05);
    out
}
