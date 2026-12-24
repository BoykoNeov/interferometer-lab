//! Coalescing binaries as seen by ground-based detectors: how strong the
//! signal is at each frequency, and what its last cycles look like.
//!
//! Black holes: PhenomB inspiral-merger-ringdown amplitude without spin
//! (Ajith et al. 2011, arXiv:0909.2867). Two neutron stars: Newtonian
//! inspiral that stops at the last stable orbit, because tides and the
//! equation of state decide what follows. Masses are detector-frame.

use crate::ligo::{chirp_mass, f_isco, inspiral_amp, t_sun, C, MPC};
use std::f64::consts::PI;

/// Heavier than any neutron star, Msun.
const MAX_NS: f64 = 3.0;

/// Fourier amplitude |h~(f)|, optimally oriented.
pub struct Signal {
    amp: f64, // Newtonian |h~| f^(7/6)
    /// Frequency where the signal ends, Hz.
    pub end: f64,
    imr: Option<PhenomB>,
}
struct PhenomB { m: f64, eta: f64, merge: f64, ring: f64, sigma: f64, at_merge: f64, at_ring: f64 }

impl PhenomB {
    fn new(m1: f64, m2: f64) -> (Self, f64) {
        let m = t_sun(m1 + m2);
        let eta = m1 * m2 / (m1 + m2).powi(2);
        let k = |c: [f64; 4]| (c[0] + eta * (c[1] + eta * (c[2] + eta * c[3]))) / (PI * m);
        let mut p = PhenomB { m, eta,
            merge: k([0.066, 0.6437, -0.05822, -7.092]),
            ring: k([0.185, 0.1469, -0.0249, 2.325]),
            sigma: k([0.0925, -0.4098, 1.829, -2.87]),
            at_merge: 1.0, at_ring: 1.0 };
        // Match the three pieces where they meet.
        p.at_merge = p.inspiral(p.merge) / p.merger(p.merge);
        p.at_ring = p.at_merge * p.merger(p.ring);
        (p, k([0.3236, -0.1331, -0.2714, 4.922]))
    }
    fn v(&self, f: f64) -> f64 { (PI * self.m * f).cbrt() }
    fn inspiral(&self, f: f64) -> f64 {
        f.powf(-7.0 / 6.0)
            * (1.0 + (451.0 * self.eta / 168.0 - 323.0 / 224.0) * self.v(f).powi(2))
    }
    fn merger(&self, f: f64) -> f64 {
        let v = self.v(f);
        f.powf(-2.0 / 3.0) * (1.0 - 1.8897 * v + 1.6557 * v * v)
    }
    /// Relative to the Newtonian amplitude at 1 Hz.
    fn shape(&self, f: f64) -> f64 {
        if f < self.merge { self.inspiral(f) }
        else if f < self.ring { self.at_merge * self.merger(f) }
        else {
            let hw2 = self.sigma * self.sigma / 4.0;
            self.at_ring * hw2 / ((f - self.ring).powi(2) + hw2)
        }
    }
}

/// Two neutron stars leave no black-hole merger signal to model.
fn is_bns(m1: f64, m2: f64) -> bool { m1.max(m2) < MAX_NS }

impl Signal {
    pub fn new(m1: f64, m2: f64, distance_mpc: f64) -> Self {
        let amp = inspiral_amp(chirp_mass(m1, m2), distance_mpc);
        if is_bns(m1, m2) { return Signal { amp, end: f_isco(m1 + m2), imr: None }; }
        let (imr, end) = PhenomB::new(m1, m2);
        Signal { amp, end, imr: Some(imr) }
    }
    pub fn h(&self, f: f64) -> f64 {
        if f > self.end { return 0.0; }
        self.amp * self.imr.as_ref().map_or_else(|| f.powf(-7.0 / 6.0), |p| p.shape(f))
    }
}

/// Fundamental l = m = 2 mode of the black hole left by a merger without
/// spin: (frequency Hz, decay time s). Remnant spin and radiated energy
/// from fits to numerical relativity, mode from Berti et al. 2006.
/// None for two neutron stars.
pub fn ringdown(m1: f64, m2: f64) -> Option<(f64, f64)> {
    if is_bns(m1, m2) { return None; }
    let eta = m1 * m2 / (m1 + m2).powi(2);
    let spin = eta * (12f64.sqrt() + eta * (-3.517 + 2.5763 * eta));
    let m = t_sun(m1 + m2) * (1.0 - 0.0572 * eta - 0.498 * eta * eta);
    let f = (1.5251 - 1.1568 * (1.0 - spin).powf(0.1292)) / (2.0 * PI * m);
    let q = 0.7 + 1.4187 * (1.0 - spin).powf(-0.4990);
    Some((f, q / (PI * f)))
}

/// Last cycles (40 for neutron stars, 10 for black holes, so that the
/// ringdown is visible; none below 20 Hz) as rows [t (s, 0 at merger), h, f_gw],
/// overhead and face-on. The inspiral is Newtonian. For black holes it
/// bends over to the peak frequency and amplitude found in numerical
/// relativity, then rings down.
pub fn waveform(m1: f64, m2: f64, distance_mpc: f64) -> Vec<[f64; 3]> {
    const N_INSPIRAL: usize = 1200;
    const N_RINGDOWN: usize = 200;
    let tc = t_sun(chirp_mass(m1, m2));
    let light = C / (distance_mpc.max(0.1) * MPC); // seconds to strain
    let newton_h = |f: f64| 4.0 * tc * light * (PI * tc * f).powf(2.0 / 3.0);
    let newton_f = |tau: f64| (5.0 / (256.0 * tau)).powf(0.375) * tc.powf(-0.625) / PI;
    // Phase to merger 2 (tau / (5 tc))^(5/8). Sample uniformly in phase,
    // not time: a uniform time grid aliases the thousands of cycles of a
    // light binary.
    let phase_of = |tau: f64| 2.0 * (tau / (5.0 * tc)).powf(0.625);
    let ring = ringdown(m1, m2);
    let (phase_end, cycles) = if ring.is_some() { (0.0, 10.0) } else { (phase_of(tc), 40.0) };
    let phase_start = phase_of(time_from(20.0, tc)).min(phase_end + cycles * 2.0 * PI);
    let taus = (0..N_INSPIRAL).map(|i| {
        let x = i as f64 / (N_INSPIRAL - 1) as f64;
        5.0 * tc * ((phase_start + (phase_end - phase_start) * x) / 2.0).powf(1.6)
    });

    let Some((f_ring, decay)) = ring else {
        // Newtonian only; not trusted far past the last stable orbit.
        let f_max = 1.6 * f_isco(m1 + m2);
        return taus.map(|tau| {
            let f = newton_f(tau).min(f_max);
            [-tau, newton_h(f) * phase_of(tau).cos(), f]
        }).collect();
    };
    // Peak values and the shapes below agree with SEOBNRv4 within 2% at
    // the peak and about 10% of the peak elsewhere, up to 10:1.
    let eta = m1 * m2 / (m1 + m2).powi(2);
    let f_peak = f_ring * (0.76 - 0.44 * eta);
    let h_peak = (0.885 + 0.42 * eta) * eta * t_sun(m1 + m2) * light;
    let excess = 1.0 - h_peak / newton_h(f_peak);
    let before = taus.map(|tau| {
        let f = (newton_f(tau.max(1e-12)).powi(-3) + f_peak.powi(-3)).powf(-1.0 / 3.0);
        [-tau, newton_h(f) * (1.0 - excess * (f / f_peak).powi(2)), f]
    });
    let after = (1..=N_RINGDOWN).map(|i| {
        let x = 6.0 * i as f64 / N_RINGDOWN as f64; // decay times
        [x * decay, h_peak / x.cosh(), f_peak + (f_ring - f_peak) * (x / 1.2).tanh()]
    });
    let mut wave: Vec<[f64; 3]> = before.chain(after).collect();
    // Amplitude to strain: accumulate the phase, zero at the peak.
    let mut phase = vec![0.0; wave.len()];
    for i in 1..wave.len() {
        phase[i] = phase[i - 1]
            + PI * (wave[i][2] + wave[i - 1][2]) * (wave[i][0] - wave[i - 1][0]);
    }
    let at_peak = phase[N_INSPIRAL - 1];
    for (w, p) in wave.iter_mut().zip(&phase) { w[1] *= (p - at_peak).cos(); }
    wave
}

/// Newtonian time to merger from frequency f, s; tc = G Mc / c^3.
pub fn time_from(f: f64, tc: f64) -> f64 {
    (5.0 / 256.0) * tc.powf(-5.0 / 3.0) * (PI * f).powf(-8.0 / 3.0)
}
