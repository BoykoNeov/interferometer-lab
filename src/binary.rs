//! Coalescing binaries as seen by ground-based detectors: how strong the
//! signal is at each frequency, and what its last cycles look like.
//!
//! Black holes: PhenomD inspiral-merger-ringdown amplitude without spin
//! (Khan et al. 2016, arXiv:1508.07253). Two neutron stars: Newtonian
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
    imr: Option<PhenomD>,
}

/// PhenomD amplitude without spin (Khan et al. 2016, arXiv:1508.07253), as
/// a factor on the Newtonian amplitude. Frequencies are x = G M f / c^3.
struct PhenomD {
    m: f64,         // G M / c^3, s
    pn: [f64; 10],  // inspiral series in x^(1/3)
    peak: f64,      // where the merger-ringdown part takes over
    mid: [f64; 4],  // value and slope at X_INSPIRAL, value halfway, value at peak
    ring: f64,      // ringdown frequency
    width: f64,     // of the ringdown line, gamma3 times the mode's own
    g1: f64,
    g2: f64,
}
/// End of the inspiral part, and of the model.
const X_INSPIRAL: f64 = 0.014;
const X_END: f64 = 0.2;

impl PhenomD {
    fn new(m1: f64, m2: f64) -> Self {
        let eta = m1 * m2 / (m1 + m2).powi(2);
        // The paper's fits in eta and spin (Table V), evaluated at zero spin.
        let fit = |c: [f64; 3]| c[0] + eta * (c[1] + eta * c[2]);
        let (e2, e3, pi2) = (eta * eta, eta.powi(3), PI * PI);
        let pn = [
            1.0,
            0.0,
            (-969.0 + 1804.0 * eta) / 672.0 * PI.powf(2.0 / 3.0),
            0.0,
            (-27_312_085.0 - 47_401_320.0 * eta + 35_371_056.0 * e2) / 8_128_512.0
                * PI.powf(4.0 / 3.0),
            42_840.0 * (4.0 * eta - 1.0) / 32_256.0 * PI.powf(8.0 / 3.0),
            -(336.0 * 3_248_849_057.0 * e2 - 324_322_727_232.0 * e3
                + 7.0 * 177_520_268_561.0
                + 12.0 * eta * (21_384_760_320.0 * pi2 - 545_384_828_789.0))
                / 60_085_960_704.0 * pi2,
            fit([-9880.9593, 219030.44, -658309.24]),
            fit([94419.328, -2068536.6, 6139670.6]),
            fit([-241352.86, 4915288.2, -14245101.0]),
        ];
        let halfway = fit([0.23434895, 3.0097119, -1.7732398]);
        let g1 = fit([0.0032971372, 0.070648874, -0.065041398]);
        let g2 = fit([0.79942605, -0.28200449, 1.9676897]);
        let g3 = fit([1.3291591, 0.05535898, -0.3386422]);
        let (ring, damp) = remnant_mode(eta);
        let width = damp * g3;
        // g2 < 1 without spin, so the merger-ringdown part has a maximum.
        let peak = ring + width * ((1.0 - g2 * g2).sqrt() - 1.0) / g2;
        let mut p = PhenomD { m: t_sun(m1 + m2), pn, peak, mid: [0.0; 4], ring, width, g1, g2 };
        let slope = pn.iter().enumerate()
            .map(|(k, a)| a * k as f64 / 3.0 * X_INSPIRAL.powf(k as f64 / 3.0 - 1.0)).sum();
        p.mid = [p.inspiral(X_INSPIRAL), slope, halfway, p.ringdown(peak)];
        p
    }
    fn inspiral(&self, x: f64) -> f64 {
        let v = x.cbrt();
        self.pn.iter().rev().fold(0.0, |sum, a| sum * v + a)
    }
    /// Quartic through the values at both ends and halfway, with the
    /// inspiral's slope at one end and none at the peak.
    fn intermediate(&self, x: f64) -> f64 {
        let [start, slope, halfway, top] = self.mid;
        let span = self.peak - X_INSPIRAL;
        let cubic = |t: f64| {
            let s = 1.0 - t;
            s * s * ((1.0 + 2.0 * t) * start + t * span * slope) + t * t * (3.0 - 2.0 * t) * top
        };
        let t = (x - X_INSPIRAL) / span;
        cubic(t) + (4.0 * t * (1.0 - t)).powi(2) * (halfway - cubic(0.5))
    }
    fn ringdown(&self, x: f64) -> f64 {
        let d = (x - self.ring) / self.width;
        self.g1 / self.width * (-self.g2 * d).exp() / (d * d + 1.0)
    }
    /// Relative to the Newtonian amplitude at 1 Hz.
    fn shape(&self, f: f64) -> f64 {
        let x = self.m * f;
        f.powf(-7.0 / 6.0) * if x < X_INSPIRAL { self.inspiral(x) }
            else if x < self.peak { self.intermediate(x) }
            else { self.ringdown(x) }
    }
}

/// Two neutron stars leave no black-hole merger signal to model.
fn is_bns(m1: f64, m2: f64) -> bool { m1.max(m2) < MAX_NS }

impl Signal {
    pub fn new(m1: f64, m2: f64, distance_mpc: f64) -> Self {
        let amp = inspiral_amp(chirp_mass(m1, m2), distance_mpc);
        if is_bns(m1, m2) { return Signal { amp, end: f_isco(m1 + m2), imr: None }; }
        let imr = PhenomD::new(m1, m2);
        Signal { amp, end: X_END / imr.m, imr: Some(imr) }
    }
    pub fn h(&self, f: f64) -> f64 {
        if f > self.end { return 0.0; }
        self.amp * self.imr.as_ref().map_or_else(|| f.powf(-7.0 / 6.0), |p| p.shape(f))
    }
}

/// Fundamental l = m = 2 mode of the black hole left by a merger without
/// spin, in units of the initial mass: (G M f / c^3, G M / (2 pi tau c^3)).
/// Remnant spin and radiated energy from Khan et al. 2016 (numerical
/// relativity); the mode is a fit, good to 0.1% for the spins that occur
/// (0 to 0.69), to the tabulated Kerr frequencies used by PhenomD.
fn remnant_mode(eta: f64) -> (f64, f64) {
    let poly = |c: &[f64], x: f64| c.iter().rev().fold(0.0, |sum, a| sum * x + a);
    let spin = eta * poly(&[12f64.sqrt(), -4.399_247_3, 9.397_292_2, -13.180_949_9], eta);
    let left = 1.0 - eta * poly(&[0.055_974_47, 0.580_951_08, -0.960_672_67, 3.352_411_25], eta);
    (poly(&[0.0594657, 0.0203599, 0.00689552, 0.0304602, -0.0444435, 0.0469005], spin) / left,
     poly(&[0.01416, -0.000385393, 5.57048e-05, -0.00513855, 0.00897391, -0.00862157], spin) / left)
}

/// Ringdown of the black hole left by a merger: (frequency Hz, decay time
/// s). None for two neutron stars.
pub fn ringdown(m1: f64, m2: f64) -> Option<(f64, f64)> {
    if is_bns(m1, m2) { return None; }
    let m = t_sun(m1 + m2);
    let (f, damp) = remnant_mode(m1 * m2 / (m1 + m2).powi(2));
    Some((f / m, m / (2.0 * PI * damp)))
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
