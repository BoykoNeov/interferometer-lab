//! HI spectral-line cube: rotating galaxy disk, moment maps,
//! global profile (double-horn), rotation curve recovery.

use crate::Rng;

pub const N: usize = 64; // spatial pixels per side
pub const NV: usize = 48; // velocity channels

#[derive(Clone, Copy)]
pub struct LineInput {
    pub vmax: f64,      // km/s flat rotation speed
    pub incl_deg: f64,  // inclination
    pub vsys: f64,      // systemic velocity km/s
    pub sigma_v: f64,   // velocity dispersion km/s
    pub noise: f64,     // relative noise per voxel
    pub seed: u64,
}
impl Default for LineInput {
    fn default() -> Self {
        LineInput { vmax: 200.0, incl_deg: 60.0, vsys: 1000.0,
                    sigma_v: 10.0, noise: 0.05, seed: 42 }
    }
}

pub struct LineResult {
    pub header: [f64; 32],
    pub mom0: Vec<f64>,
    pub mom1: Vec<f64>, // km/s, NaN-free (0 where no signal)
    pub spectrum: Vec<f64>,
    pub vchan: Vec<f64>,
}

pub fn simulate_line(inp: &LineInput) -> LineResult {
    let incl = inp.incl_deg.clamp(0.0, 89.0).to_radians();
    let (ci, si) = (incl.cos(), incl.sin());
    let vspan = 1.3 * inp.vmax * si + 4.0 * inp.sigma_v;
    let mut vchan = Vec::with_capacity(NV);
    for k in 0..NV {
        vchan.push(inp.vsys - vspan + 2.0 * vspan * k as f64 / (NV - 1) as f64);
    }
    let dv = vchan[1] - vchan[0];
    let mut rng = Rng::new(inp.seed);
    let mut mom0 = vec![0.0; N * N];
    let mut mom1num = vec![0.0; N * N];
    let mut spectrum = vec![0.0; NV];
    // disk: exponential scale length 0.35 (half-size units), flat curve
    // v(r)=vmax*r/sqrt(r^2+0.15^2); line-of-sight v = vsys+v(r) sin i cos phi
    for iy in 0..N {
        for ix in 0..N {
            let x = (ix as f64 / (N - 1) as f64 - 0.5) * 2.0;
            let y = (iy as f64 / (N - 1) as f64 - 0.5) * 2.0;
            let yd = y / ci.max(0.05); // deproject
            let r = (x * x + yd * yd).sqrt();
            if r > 1.0 { continue; }
            let dens = (-r / 0.35).exp();
            let vrot = inp.vmax * r / (r * r + 0.0225).sqrt();
            let vlos = inp.vsys + vrot * si * (x / r.max(1e-6));
            for k in 0..NV {
                let g = dens * (-0.5 * ((vchan[k] - vlos) / inp.sigma_v).powi(2)).exp()
                    + inp.noise * rng.gauss();
                spectrum[k] += g;
                if g > 3.0 * inp.noise {
                    mom0[iy * N + ix] += g * dv;
                    mom1num[iy * N + ix] += g * dv * vchan[k];
                }
            }
        }
    }
    let mut mom1 = vec![0.0; N * N];
    let (mut vmin, mut vmax_obs) = (f64::MAX, f64::MIN);
    for i in 0..N * N {
        if mom0[i] > 0.0 {
            mom1[i] = mom1num[i] / mom0[i];
            vmin = vmin.min(mom1[i]); vmax_obs = vmax_obs.max(mom1[i]);
        }
    }
    // profile width W50: outermost half-peak crossings, approached
    let peak = spectrum.iter().cloned().fold(0.0, f64::max);
    // from each side, interpolated between channels.
    let half = 0.5 * peak;
    let cross = |a: usize, b: usize| { // a below half, b above
        let (sa, sb) = (spectrum[a], spectrum[b]);
        vchan[a] + (vchan[b] - vchan[a]) * (half - sa) / (sb - sa)
    };
    let first = spectrum.iter().position(|s| *s > half);
    let last = spectrum.iter().rposition(|s| *s > half);
    let w50 = match (first, last) {
        (Some(a), Some(b)) if a > 0 && b + 1 < NV => cross(b + 1, b) - cross(a - 1, a),
        _ => 0.0,
    };
    // horns: local maxima in outer thirds vs centre dip
    let third = NV / 3;
    let horn_l = spectrum[..third].iter().cloned().fold(0.0, f64::max);
    let horn_r = spectrum[2*third..].iter().cloned().fold(0.0, f64::max);
    let centre = spectrum[third..2*third].iter().cloned().fold(f64::MAX, f64::min);
    let mut header = [0.0f64; 32];
    header[0] = w50;
    header[1] = 2.0 * inp.vmax * si; // expected full width
    header[2] = vmax_obs - vmin;
    header[3] = horn_l.min(horn_r) / centre.max(1e-9); // horn/dip ratio
    header[4] = peak;
    header[5] = N as f64;
    header[6] = NV as f64;
    header[7] = inp.vsys;
    LineResult { header, mom0, mom1, spectrum, vchan }
}

pub fn flat_line(r: &LineResult) -> Vec<f64> {
    let mut out = Vec::with_capacity(32 + 2 * N * N + 2 * NV);
    out.extend_from_slice(&r.header);
    out.extend_from_slice(&r.mom0);
    out.extend_from_slice(&r.mom1);
    out.extend_from_slice(&r.spectrum);
    out.extend_from_slice(&r.vchan);
    out
}

pub fn validate_line() -> Vec<(String, f64, f64, bool)> {
    let mut out = Vec::new();
    let d = LineInput::default();
    let r = simulate_line(&d);
    out.push(("HI W50 vs 2 vmax sin i (km/s)".into(), r.header[0],
        r.header[1], (r.header[0] / r.header[1] - 1.0).abs() < 0.25));
    out.push(("HI double-horn ratio".into(), r.header[3], 1.5,
        r.header[3] > 1.1));
    let face = simulate_line(&LineInput { incl_deg: 5.0, ..d });
    out.push(("HI face-on W50 (km/s)".into(), face.header[0], 40.0,
        face.header[0] < 0.4 * r.header[0]));
    out
}
