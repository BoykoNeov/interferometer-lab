//! Coalescing binaries as seen by ground-based detectors: how strong the
//! signal is at each frequency, and what its last cycles look like.
//!
//! Black holes: PhenomD inspiral-merger-ringdown amplitude with spins
//! along the orbital axis (Khan et al. 2016, arXiv:1508.07253). Two neutron stars: Newtonian
//! inspiral that stops at the last stable orbit, because tides and the
//! equation of state decide what follows. Masses are detector-frame.

use crate::ligo::{chirp_mass, f_isco, inspiral_amp, t_sun, C, MPC};
use std::f64::consts::PI;

/// Heavier than any neutron star, Msun.
const MAX_NS: f64 = 3.0;

/// Two bodies: detector-frame masses in Msun, and spins from -1 to 1 along
/// the orbital axis (positive: turning the same way as the orbit).
#[derive(Clone, Copy, Debug)]
pub struct Binary { pub m1: f64, pub m2: f64, pub s1: f64, pub s2: f64 }

impl Binary {
    /// Without spin.
    pub fn new(m1: f64, m2: f64) -> Self { Binary { m1, m2, s1: 0.0, s2: 0.0 } }
    pub fn spinning(self, s1: f64, s2: f64) -> Self {
        Binary { s1: s1.clamp(-MAX_SPIN, MAX_SPIN), s2: s2.clamp(-MAX_SPIN, MAX_SPIN), ..self }
    }
    pub fn total(&self) -> f64 { self.m1 + self.m2 }
    pub fn eta(&self) -> f64 { self.m1 * self.m2 / self.total().powi(2) }
    /// The heavier body first, as the PhenomD formulas want it.
    fn ordered(self) -> Self {
        if self.m1 >= self.m2 { self } else {
            Binary { m1: self.m2, m2: self.m1, s1: self.s2, s2: self.s1 }
        }
    }
    /// Two neutron stars leave no black-hole merger signal to model; their
    /// spins are ignored.
    fn is_bns(&self) -> bool { self.m1.max(self.m2) < MAX_NS }
    /// Spin weighted by mass squared, from -1 to 1.
    fn s_hat(&self) -> f64 {
        let (a, b) = (self.m1 * self.m1, self.m2 * self.m2);
        (a * self.s1 + b * self.s2) / (a + b)
    }
}
/// Beyond this the fits, and the Kerr mode table, are not usable.
const MAX_SPIN: f64 = 0.99;

/// Fourier amplitude |h~(f)|, optimally oriented.
pub struct Signal {
    amp: f64, // Newtonian |h~| f^(7/6)
    /// Frequency where the signal ends, Hz.
    pub end: f64,
    imr: Option<PhenomD>,
}

/// PhenomD amplitude (Khan et al. 2016, arXiv:1508.07253), as a factor on
/// the Newtonian amplitude. Frequencies are x = G M f / c^3.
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

/// The paper's fits to numerical relativity (Table V). With c the row,
/// eta the symmetric mass ratio and y = chi_PN - 1:
/// c0 + c1 eta + sum over k = 1..3 of y^k (quadratic in eta).
#[rustfmt::skip]
const FITS: [[f64; 11]; 7] = [
    // rho1
    [3931.89799, -17395.7587, 3132.37555, 343965.861,
     -1216256.58, -70698.006, 1383907.18, -3966276.19,
     -60017.5242, 803515.118, -2091710.37],
    // rho2
    [-40105.4765, 112253.017, 23561.6961, -3476180.7,
     11375936.7, 754313.113, -13084760.4, 36444584.9,
     596226.612, -7427790.11, 18928977.5],
    // rho3
    [83208.3547, -191237.726, -210916.245, 8717975.08,
     -26914942.4, -1988980.65, 30888030.0, -83908702.8,
     -1453503.2, 17063529.0, -42748659.7],
    // halfway
    [0.814983873, 2.57475535, 1.1610198, -2.36277718,
     6.77103871, 0.757078294, -2.72568969, 7.11403804,
     0.176693415, -0.797869098, 2.11623915],
    // gamma1
    [0.00692740274, 0.0302047429, 0.00630802434, -0.120741307,
     0.262715989, 0.00341517736, -0.107793386, 0.27098967,
     0.000737418594, -0.0274962104, 0.0733150789],
    // gamma2
    [1.0103444, 0.000899312201, 0.283949117, -4.04975296,
     13.2078282, 0.103962785, -7.02505916, 24.7848924,
     0.0309320248, -2.69240239, 9.60937446],
    // gamma3
    [1.30816156, -0.00553772969, -0.0678291794, -0.668983497,
     3.40314797, -0.0529657737, -0.99237932, 4.82068121,
     -0.00613413987, -0.384292533, 1.75617544],
];

impl PhenomD {
    fn new(binary: Binary) -> Self {
        let b = binary.ordered();
        let (eta, s1, s2) = (b.eta(), b.s1, b.s2);
        let delta = (b.m1 - b.m2) / b.total();
        // Spin combination that leads the post-Newtonian phase.
        let y = 0.5 * (s1 + s2) * (1.0 - 76.0 * eta / 113.0) + 0.5 * delta * (s1 - s2) - 1.0;
        let fit = |k: usize| {
            let c = &FITS[k];
            let q = |i: usize| c[i] + eta * (c[i + 1] + eta * c[i + 2]);
            c[0] + c[1] * eta + y * (q(2) + y * (q(5) + y * q(8)))
        };
        let (e2, e3, pi2) = (eta * eta, eta.powi(3), PI * PI);
        // Spins with the mass weights that recur below: heavier 1 + delta.
        let (sum, sq) = (s1 + s2, s1 * s1 + s2 * s2);
        let weigh = |a: f64, b: f64| (1.0 + delta) * a + (1.0 - delta) * b;
        let pn = [
            1.0,
            0.0,
            (-969.0 + 1804.0 * eta) / 672.0 * PI.powf(2.0 / 3.0),
            (81.0 * weigh(s1, s2) - 44.0 * eta * sum) / 48.0 * PI,
            (-27_312_085.0 - 10_287_648.0 * weigh(s1 * s1, s2 * s2)
                + 24.0 * eta * (-1_975_055.0 + 857_304.0 * sq - 994_896.0 * s1 * s2)
                + 35_371_056.0 * e2) / 8_128_512.0 * PI.powf(4.0 / 3.0),
            (285_197.0 * weigh(s1, s2)
                - 4.0 * eta * (91_902.0 * sum + 1_579.0 * delta * (s1 - s2))
                - 35_632.0 * e2 * sum
                + 42_840.0 * (4.0 * eta - 1.0) * PI) / 32_256.0 * PI.powf(5.0 / 3.0),
            -(336.0 * e2 * (3_248_849_057.0 - 2_943_675_504.0 * sq + 3_339_284_256.0 * s1 * s2)
                - 324_322_727_232.0 * e3
                + 7.0 * (177_520_268_561.0 - 107_414_046_432.0 * weigh(s1 * s1, s2 * s2)
                    - 11_087_290_368.0 * PI * weigh(s1, s2))
                + 12.0 * eta * (21_384_760_320.0 * pi2 - 545_384_828_789.0
                    - 176_491_177_632.0 * s1 * s2 + 202_603_761_360.0 * sq
                    + 77_287_373_856.0 * delta * (s1 * s1 - s2 * s2)
                    + 5_841_690_624.0 * PI * sum))
                / 60_085_960_704.0 * pi2,
            fit(0),
            fit(1),
            fit(2),
        ];
        let (halfway, g1, g2, g3) = (fit(3), fit(4), fit(5), fit(6));
        let Remnant { ring, damp, .. } = remnant(b);
        let width = damp * g3;
        // Maximum of the merger-ringdown part; for g2 > 1 (fast aligned
        // spins) it has none and the paper joins at its flattest point.
        let peak = ring + width * ((1.0 - g2 * g2).max(0.0).sqrt() - 1.0) / g2;
        let mut p = PhenomD { m: t_sun(b.total()), pn, peak, mid: [0.0; 4], ring, width, g1, g2 };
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

impl Signal {
    pub fn new(b: Binary, distance_mpc: f64) -> Self {
        let amp = inspiral_amp(chirp_mass(b.m1, b.m2), distance_mpc);
        if b.is_bns() { return Signal { amp, end: f_isco(b.total()), imr: None }; }
        let imr = PhenomD::new(b);
        Signal { amp, end: X_END / imr.m, imr: Some(imr) }
    }
    pub fn h(&self, f: f64) -> f64 {
        if f > self.end { return 0.0; }
        self.amp * self.imr.as_ref().map_or_else(|| f.powf(-7.0 / 6.0), |p| p.shape(f))
    }
}

/// Black hole left by a merger. The mode is its fundamental l = m = 2 one,
/// in units of the initial mass: G M f / c^3 and G M / (2 pi tau c^3).
struct Remnant { spin: f64, ring: f64, damp: f64 }

/// Spin and radiated energy from Khan et al. 2016 (numerical relativity);
/// the mode is a fit, good to 0.1% for all spins, to the tabulated Kerr
/// frequencies used by PhenomD.
fn remnant(b: Binary) -> Remnant {
    let poly = |c: &[f64], x: f64| c.iter().rev().fold(0.0, |sum, a| sum * x + a);
    let (eta, s_hat) = (b.eta(), b.s_hat());
    let s = s_hat * (1.0 - 2.0 * eta); // in units of the total mass squared
    let spin = eta * poly(&[12f64.sqrt(), -4.399_247_3, 9.397_292_2, -13.180_949_9], eta)
        + s * (1.0 + eta * poly(&[
            -0.085_091_782 - 5.837_029_3 * eta,
            0.101_466_524 - 2.096_774_7 * eta,
            -1.354_680_66 + 4.108_962_03 * eta,
            -0.867_696_935 + 2.064_046_84 * eta], s));
    let radiated = eta * poly(&[0.055_974_47, 0.580_951_08, -0.960_672_67, 3.352_411_25], eta)
        * (1.0 + s_hat * poly(&[-0.003_030_233_6, -2.006_611_09, 7.705_056_78], eta))
        / (1.0 + s_hat * poly(&[-0.671_440_305, -1.475_692_94, 7.304_676_21], eta));
    let left = 1.0 - radiated;
    let slack = 1.0 - spin.clamp(-1.0, 0.9985);
    Remnant {
        spin,
        ring: poly(&[0.1595264, -0.02070373, -0.367767, 0.5625978, -0.3924552, 0.1380825,
            -0.01980892], slack.powf(0.3)) / left,
        damp: poly(&[-0.000352982, 0.008635538, -0.05776338, 0.3431645, -0.5760747, 0.395989,
            -0.09944281], slack.powf(0.2)) / left,
    }
}

/// Black hole left by a merger: (ringdown frequency Hz, decay time s, spin).
/// None for two neutron stars.
pub fn ringdown(b: Binary) -> Option<(f64, f64, f64)> {
    if b.is_bns() { return None; }
    let (m, r) = (t_sun(b.total()), remnant(b));
    Some((r.ring / m, m / (2.0 * PI * r.damp), r.spin))
}

/// Frequency and strain (units of eta G M / (c^2 D)) of the strongest wave.
/// Fits to SEOBNRv4: within 2% in strain and 5% in frequency for mass
/// ratios up to 18 and spins up to 0.95.
fn peak(b: Binary, f_ring: f64) -> (f64, f64) {
    let (eta, s) = (b.eta(), b.s_hat());
    (f_ring * (0.7477 - 0.3812 * eta - (0.0248 + 0.161 * eta) * s - 0.0313 * s * s),
     0.8838 + 0.4372 * eta + (0.0786 - 0.3143 * eta) * s)
}

/// Frequency of the last stable orbit, Hz: that of a light particle around
/// a Kerr hole with the binary's total mass and mass-weighted spin, but
/// not past the peak of the merger. Aligned spin lets the pair get closer.
pub fn last_stable_orbit(b: Binary) -> f64 {
    let still = f_isco(b.total());
    let Some((f_ring, ..)) = ringdown(b) else { return still };
    let a = (b.m1 * b.s1 + b.m2 * b.s2) / b.total();
    // Bardeen, Press & Teukolsky 1972, radius in G M / c^2.
    let z1 = 1.0 + (1.0 - a * a).cbrt() * ((1.0 + a).cbrt() + (1.0 - a).cbrt());
    let z2 = (3.0 * a * a + z1 * z1).sqrt();
    let r = 3.0 + z2 - a.signum() * ((3.0 - z1) * (3.0 + z1 + 2.0 * z2)).max(0.0).sqrt();
    (still * 6f64.powf(1.5) / (r.powf(1.5) + a)).min(peak(b, f_ring).0)
}

/// Last cycles (40 for neutron stars, 10 for black holes, so that the
/// ringdown is visible; none below 20 Hz) as rows [t (s, 0 at merger), h, f_gw],
/// overhead and face-on. The inspiral is Newtonian, without spin. For black holes it
/// bends over to the peak frequency and amplitude found in numerical
/// relativity, then rings down.
pub fn waveform(b: Binary, distance_mpc: f64) -> Vec<[f64; 3]> {
    const N_INSPIRAL: usize = 1200;
    const N_RINGDOWN: usize = 200;
    let tc = t_sun(chirp_mass(b.m1, b.m2));
    let light = C / (distance_mpc.max(0.1) * MPC); // seconds to strain
    let newton_h = |f: f64| 4.0 * tc * light * (PI * tc * f).powf(2.0 / 3.0);
    let newton_f = |tau: f64| (5.0 / (256.0 * tau)).powf(0.375) * tc.powf(-0.625) / PI;
    // Phase to merger 2 (tau / (5 tc))^(5/8). Sample uniformly in phase,
    // not time: a uniform time grid aliases the thousands of cycles of a
    // light binary.
    let phase_of = |tau: f64| 2.0 * (tau / (5.0 * tc)).powf(0.625);
    let ring = ringdown(b);
    let (phase_end, cycles) = if ring.is_some() { (0.0, 10.0) } else { (phase_of(tc), 40.0) };
    let phase_start = phase_of(time_from(20.0, tc)).min(phase_end + cycles * 2.0 * PI);
    let taus = (0..N_INSPIRAL).map(|i| {
        let x = i as f64 / (N_INSPIRAL - 1) as f64;
        5.0 * tc * ((phase_start + (phase_end - phase_start) * x) / 2.0).powf(1.6)
    });

    let Some((f_ring, decay, _)) = ring else {
        // Newtonian only; not trusted far past the last stable orbit.
        let f_max = 1.6 * f_isco(b.total());
        return taus.map(|tau| {
            let f = newton_f(tau).min(f_max);
            [-tau, newton_h(f) * phase_of(tau).cos(), f]
        }).collect();
    };
    // The shapes around the peak agree with SEOBNRv4 to about 15% of the
    // peak (23% at 10:1), with spins up to 0.8.
    let (f_peak, strain) = peak(b, f_ring);
    let h_peak = strain * b.eta() * t_sun(b.total()) * light;
    let excess = 1.0 - h_peak / newton_h(f_peak);
    // Fast aligned spins need a lower power than 2, or the strain would be
    // largest before the peak; this one makes it level off there.
    let power = (2.0 / 3.0 * (1.0 - excess) / excess).min(2.0);
    let before = taus.map(|tau| {
        let f = (newton_f(tau.max(1e-12)).powi(-3) + f_peak.powi(-3)).powf(-1.0 / 3.0);
        [-tau, newton_h(f) * (1.0 - excess * (f / f_peak).powf(power)), f]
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
