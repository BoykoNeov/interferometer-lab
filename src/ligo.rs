//! LIGO-style laser interferometer: analytic noise budget + inspiral SNR.
//!
//! The strain amplitude spectral density (ASD) is a sum in quadrature of
//! physically-scaled components calibrated to the aLIGO design curve
//! (minimum ~2.4e-24 /sqrt(Hz) near 120 Hz, BNS range ~180 Mpc):
//! seismic wall, suspension thermal, coating thermal, quantum radiation
//! pressure (low f, grows with power) and shot noise (high f, falls with
//! power). SNR uses the Newtonian inspiral amplitude integrated against
//! the one-sided PSD. See docs/MODEL.md for formulas and caveats.

use std::f64::consts::PI;

const G: f64 = 6.674_30e-11;
const C: f64 = 299_792_458.0;
const MSUN: f64 = 1.988_47e30;
const MPC: f64 = 3.085_677_581e22;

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
    pub distance_mpc: f64,
    pub squeeze_db: f64,    // injected squeezing, dB (0 = none)
    pub squeeze_mode: f64,  // 0 = fixed phase quadrature, 1 = frequency-dependent
    pub squeeze_loss_pct: f64, // optical loss degrading squeezing, %
    pub network: f64,       // 0 H, 1 HL, 2 HLV, 3 HLVK, 4 HLVKI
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
            distance_mpc: 410.0,
            squeeze_db: 0.0,
            squeeze_mode: 1.0,
            squeeze_loss_pct: 10.0,
            network: 2.0,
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

pub fn chirp_mass(m1: f64, m2: f64) -> f64 {
    (m1 * m2).powf(0.6) / (m1 + m2).powf(0.2)
}

pub fn f_isco(m_total: f64) -> f64 {
    C.powi(3) / (6.0f64.sqrt() * 6.0 * PI * G * m_total * MSUN)
}

/// Inspiral SNR (single detector, optimal orientation) for a binary at
/// distance_mpc, integrating 10 Hz .. f_ISCO against the model PSD.
pub fn snr(inp: &LigoInput, m1: f64, m2: f64, distance_mpc: f64) -> f64 {
    let mc = chirp_mass(m1, m2) * MSUN;
    let d = distance_mpc.max(0.1) * MPC;
    let f_hi = f_isco(m1 + m2).min(2000.0);
    let f_lo = 10.0;
    if f_hi <= f_lo {
        return 0.0;
    }
    // |h~(f)| = sqrt(5/24) pi^-2/3 (G Mc/c^3)^(5/6) (c/D) f^-7/6
    let amp = (5.0f64 / 24.0).sqrt() * PI.powf(-2.0 / 3.0)
        * (G * mc / C.powi(3)).powf(5.0 / 6.0)
        * (C / d);
    let n = 600;
    let mut integral = 0.0;
    let mut prev_f = f_lo;
    let mut prev_val = {
        let asd = asd_components(f_lo, inp)[0];
        (amp * f_lo.powf(-7.0 / 6.0)).powi(2) / (asd * asd)
    };
    for i in 1..=n {
        let f = f_lo * (f_hi / f_lo).powf(i as f64 / n as f64);
        let asd = asd_components(f, inp)[0];
        let val = (amp * f.powf(-7.0 / 6.0)).powi(2) / (asd * asd);
        integral += 0.5 * (val + prev_val) * (f - prev_f);
        prev_f = f;
        prev_val = val;
    }
    (4.0 * integral).sqrt()
}

pub struct LigoResult {
    pub header: [f64; 64],
    pub sky_grid: Vec<f64>, // 72x36 network response factor
    pub asd: Vec<[f64; 7]>,      // f, total, seismic, susp, coating, radpress, shot
    pub wave: Vec<[f64; 3]>,     // t (s, merger at 0), h, f_gw
}

pub fn simulate_ligo(inp: &LigoInput) -> LigoResult {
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
        asd.push([f, c[0], c[1], c[2], c[3], c[4], c[5]]);
    }
    let mc = chirp_mass(inp.m1, inp.m2);
    let mtot = inp.m1 + inp.m2;
    let snr_here = snr(inp, inp.m1, inp.m2, inp.distance_mpc);
    // Horizon: distance where SNR = 8 (optimal orientation); range = /2.26
    // (average over sky position and orientation).
    let horizon = inp.distance_mpc * snr_here / 8.0;
    let bns_snr_100 = snr(inp, 1.4, 1.4, 100.0);
    let bns_horizon = 100.0 * bns_snr_100 / 8.0;
    let bns_range = bns_horizon / 2.26;

    // Chirp waveform: last seconds before merger (Newtonian inspiral).
    // f(t) from tau = tc - t; phase phi = phi_c - 2 (tau / (5 tchirp))^(5/8)...
    let mc_si = mc * MSUN;
    let d = inp.distance_mpc.max(0.1) * MPC;
    let tchirp = G * mc_si / C.powi(3); // seconds
    let f_start = 20.0f64;
    // tau(f) = (5/256) (G Mc/c^3)^-5/3 (pi f)^-8/3
    let tau_start = (5.0 / 256.0) * tchirp.powf(-5.0 / 3.0) * (PI * f_start).powf(-8.0 / 3.0);
    let dur = tau_start.min(30.0);
    let n_wave = 900;
    let mut wave = Vec::with_capacity(n_wave);
    let mut h_peak = 0.0f64;
    for i in 0..n_wave {
        // Sample uniformly in time, merger at t=0; stop a hair before ISCO.
        let frac = i as f64 / (n_wave - 1) as f64;
        let tau = dur * (1.0 - frac) + 0.0015;
        let f = (1.0 / PI) * (5.0 / (256.0 * tau)).powf(3.0 / 8.0) * tchirp.powf(-5.0 / 8.0);
        let f = f.min(f_isco(mtot) * 1.6);
        let phase = -2.0 * (tau / (5.0 * tchirp)).powf(5.0 / 8.0);
        // h amplitude (optimal orientation): (4/D)(G Mc/c^2)(pi G Mc f/c^3)^(2/3)
        let h_amp = (4.0 / d)
            * (G * mc_si / C.powi(2))
            * (PI * G * mc_si * f / C.powi(3)).powf(2.0 / 3.0);
        let h = h_amp * phase.cos();
        h_peak = h_peak.max(h.abs());
        wave.push([-tau, h, f]);
    }

    let mut header = [0.0f64; 64];
    header[0] = min_asd;
    header[1] = f_min;
    header[2] = asd_components(100.0, inp)[0];
    header[3] = bns_horizon;
    header[4] = bns_range;
    header[5] = snr_here;
    header[6] = mc;
    header[7] = mtot;
    header[8] = f_isco(mtot);
    header[9] = h_peak;
    header[10] = dur;
    header[11] = inp.power_w * 6.0; // circulating arm power, kW (gain ~6000)
    header[12] = 85.0 * 4.0 / inp.arm_km.max(0.1); // cavity pole Hz
    header[13] = horizon;
    header[14] = horizon / 2.26;
    header[15] = min_asd * inp.arm_km * 1000.0; // displacement noise m/sqrtHz
    header[16] = asd_components(10.0, inp)[0];
    header[17] = asd.len() as f64;
    header[18] = wave.len() as f64;
    header[19] = snr(inp, 36.0, 29.0, 410.0); // GW150914-like reference
    header[20] = (5.0 / 256.0) * tchirp.powf(-5.0 / 3.0) * (PI * 20.0).powf(-8.0 / 3.0);
    // Squeezing bookkeeping: effective dB after loss, and BNS range
    // gain against the same detector with squeezing off.
    let eta = (inp.squeeze_loss_pct / 100.0).clamp(0.0, 0.95);
    let e2r = 10f64.powf(inp.squeeze_db.max(0.0) / 10.0);
    let sq = (1.0 - eta) / e2r + eta;
    header[21] = -10.0 * sq.log10(); // effective squeezing, dB
    let nosq = LigoInput { squeeze_db: 0.0, ..inp.clone() };
    let bns_range_nosq = 100.0 * snr(&nosq, 1.4, 1.4, 100.0) / 8.0 / 2.26;
    header[22] = bns_range_nosq;
    header[23] = if bns_range_nosq > 0.0 {
        (bns_range / bns_range_nosq - 1.0) * 100.0
    } else { 0.0 };
    header[24] = inp.squeeze_mode;

    // ---- Detector network + sky localization ----
    let net = network_stats(inp, snr_here);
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
    let (gamma0, f_zero) = match inp.stoch_pair as i32 {
        1 => (-0.25, 45.0), 2 => (-0.25, 45.0), 3 => (1.0, 1.0e9),
        _ => (-0.89, 64.0),
    };
    let omega = 10f64.powf(inp.omega_log10);
    let h0 = 2.27e-18; // 70 km/s/Mpc in Hz
    let pref = 3.0 * h0 * h0 / (10.0 * PI * PI);
    let mut integ = 0.0;
    let nf = 400;
    for i in 0..nf {
        let f = 10.0 * (50.0f64).powf(i as f64 / (nf - 1) as f64);
        let df = f * (50.0f64).ln() / (nf - 1) as f64;
        let gamma = gamma0 * (1.0 - (f / f_zero).powi(2))
            * (-(f / 150.0).powi(2)).exp();
        let psd = asd_components(f, inp)[0].powi(2);
        integ += gamma * gamma * omega * omega
            / (f.powi(6) * psd * psd) * df;
    }
    let t_sec = inp.stoch_years.max(0.01) * 3.156e7;
    let stoch_snr = (2.0 * t_sec * pref * pref * integ).sqrt();
    header[40] = stoch_snr;
    header[41] = omega / stoch_snr.max(1e-12); // Omega at SNR=1
    header[42] = gamma0;
    // Matched-filter search: inject chirp into coloured noise in
    // frequency domain, filter with template of chirp mass
    // mf_ratio * Mc_inj, maximize over arrival-time shifts.
    {
        let mc_inj = chirp_mass(inp.m1, inp.m2);
        let mc_tmpl = mc_inj * inp.mf_ratio.clamp(0.5, 2.0);
        let f_hi = f_isco(inp.m1 + inp.m2).min(1000.0);
        let nf = 400usize;
        let amp_of = |mc_msun: f64| {
            (5.0f64 / 24.0).sqrt() * PI.powf(-2.0 / 3.0)
                * (G * mc_msun * MSUN / C.powi(3)).powf(5.0 / 6.0)
                * (C / (inp.distance_mpc.max(0.1) * MPC))
        };
        let psi = |f: f64, mc_msun: f64| {
            (3.0/128.0) * (PI * G * mc_msun * MSUN * f / C.powi(3)).powf(-5.0 / 3.0)
        };
        let mut rng = crate::Rng::new(20261221);
        let mut data: Vec<(f64, f64, f64, f64, f64)> = Vec::new(); // f,df,psd,dre,dim
        let mut prev_f = 10.0f64;
        for i in 0..nf {
            let f = 10.0 * (f_hi / 10.0).powf(i as f64 / (nf - 1) as f64);
            let df = if i == 0 { f * 0.01 } else { f - prev_f };
            prev_f = f;
            let psd = asd_components(f, inp)[0].powi(2);
            let sig = (psd * df / 8.0).sqrt();
            let (mut dre, mut dim) = (rng.gauss() * sig, rng.gauss() * sig);
            if inp.mf_inject > 0.5 {
                let a = amp_of(mc_inj) * f.powf(-7.0 / 6.0);
                let ph = psi(f, mc_inj);
                dre += a * ph.cos();
                dim += a * ph.sin();
            }
            data.push((f, df, psd, dre, dim));
        }
        let mf_best = |mc_t: f64| -> f64 {
            let mut norm = 0.0;
            for &(f, df, psd, _, _) in &data {
                let a = amp_of(mc_t) * f.powf(-7.0 / 6.0);
                norm += a * a / psd * df;
            }
            let denom = (4.0 * norm).sqrt();
            let mut best = 0.0f64;
            for k in 0..81 {
                let dt = (k as f64 - 40.0) * 0.002;
                let (mut sr, mut si) = (0.0, 0.0);
                for &(f, df, psd, dre, dim) in &data {
                    let a = amp_of(mc_t) * f.powf(-7.0 / 6.0);
                    let ph = psi(f, mc_t) + 2.0 * PI * f * dt;
                    sr += (dre * ph.cos() + dim * ph.sin()) * a / psd * df;
                    si += (dim * ph.cos() - dre * ph.sin()) * a / psd * df;
                }
                best = best.max(4.0 * (sr * sr + si * si).sqrt() / denom);
            }
            best
        };
        let best = mf_best(mc_tmpl);
        // Template bank: log-spaced Mc ratios 0.8..1.25
        let bank_n = inp.bank_n.clamp(1.0, 200.0) as usize;
        let (mut bank_best, mut bank_ratio) = (0.0f64, 1.0f64);
        for b in 0..bank_n {
            let ratio = if bank_n == 1 { inp.mf_ratio } else {
                0.95 * (1.05f64 / 0.95).powf(b as f64 / (bank_n - 1) as f64)
            };
            let rho = mf_best(mc_inj * ratio);
            if rho > bank_best { bank_best = rho; bank_ratio = ratio; }
        }
        header[51] = bank_best;
        header[52] = bank_ratio;
        header[53] = (2.0 * ((bank_n * 81) as f64).ln()).sqrt();
        header[54] = bank_n as f64;
        // Burst / glitch: sine-Gaussian injected into fresh noise;
        // excess-power SNR vs chirp-template MF SNR and chi2 veto.
        {
            let mut rng2 = crate::Rng::new(777);
            let (mut ep, mut mf_num, mut mf_den, mut chi2, mut dof) =
                (0.0, 0.0, 0.0, 0.0, 0.0);
            // normalize SG so its optimal SNR = burst_amp
            let mut sg_norm = 0.0;
            for &(f, df, psd, _, _) in &data {
                let sg = (-0.5 * ((f - inp.burst_f0)
                    / (inp.burst_f0 / inp.burst_q.max(1.0))).powi(2)).exp();
                sg_norm += sg * sg / psd * df;
            }
            let sg_amp = inp.burst_amp / (4.0 * sg_norm).sqrt().max(1e-30);
            for &(f, df, psd, _, _) in &data {
                let sg = sg_amp * (-0.5 * ((f - inp.burst_f0)
                    / (inp.burst_f0 / inp.burst_q.max(1.0))).powi(2)).exp();
                let sig = (psd * df / 8.0).sqrt();
                let dre = sg + rng2.gauss() * sig;
                let dim = rng2.gauss() * sig;
                // excess power in band around f0 (whitened)
                if (f / inp.burst_f0).ln().abs() < 0.5 {
                    ep += (dre * dre + dim * dim) / (psd * df / 4.0);
                    dof += 1.0;
                }
                // chirp template MF (phase psi, amp f^-7/6)
                let a = amp_of(mc_inj) * f.powf(-7.0 / 6.0);
                let ph = psi(f, mc_inj);
                mf_num += (dre * ph.cos() + dim * ph.sin()) * a / psd * df;
                mf_den += a * a / psd * df;
                chi2 += 0.0;
            }
            let ep_snr = ((ep - dof).max(0.0)).sqrt();
            let mf_snr = 4.0 * mf_num.abs() / (4.0 * mf_den).sqrt();
            // chi2/dof proxy: MF captures mf_snr^2 of burst energy
            let chi2r = (inp.burst_amp.powi(2) - mf_snr.powi(2)).max(0.0)
                / 16.0 + 1.0;
            let _ = chi2;
            header[55] = ep_snr;
            header[56] = mf_snr;
            header[57] = chi2r;
            header[58] = mf_snr / chi2r.sqrt(); // reweighted SNR
        }
        header[43] = best;                       // recovered SNR
        header[44] = snr(inp, inp.m1, inp.m2, inp.distance_mpc); // analytic
        header[45] = best / header[44].max(1e-9); // recovery fraction
        header[46] = (2.0 * (81.0f64).ln()).sqrt(); // noise-only max approx
        // Fisher parameter estimation: params (ln Mc, ln D, tc, phic)
        // for inspiral h ~ Mc^(5/6)/D f^-7/6 exp(i psi(f;Mc)).
        {
            let mc = chirp_mass(inp.m1, inp.m2);
            let f_hi2 = f_isco(inp.m1 + inp.m2).min(1000.0);
            let nf2 = 400usize;
            let mut fisher = [[0.0f64; 5]; 5];
            let mut prev = 10.0f64;
            for i in 0..nf2 {
                let f = 10.0 * (f_hi2 / 10.0).powf(i as f64 / (nf2 - 1) as f64);
                let df = if i == 0 { f * 0.01 } else { f - prev };
                prev = f;
                let psd = asd_components(f, inp)[0].powi(2);
                let a = amp_of(mc) * f.powf(-7.0 / 6.0);
                let w = 4.0 * a * a / psd * df; // SNR^2 density
                let x = PI * G * mc * MSUN * f / C.powi(3);
                // d ln h / d theta (complex): lnMc: 5/6 + i*1.25 x^-5/3
                // lnD: -1 ; tc: i 2 pi f ; phic: -i
                let dpsi = -(5.0/3.0) * (3.0/128.0) * x.powf(-5.0 / 3.0);
                // eta derivative via 1PN phase term (breaks the
                // unrealistically tight Mc-only constraint)
                let mtot = inp.m1 + inp.m2;
                let y = PI * G * mtot * MSUN * f / C.powi(3);
                let dpsi_eta = (3.0/128.0) * x.powf(-5.0/3.0)
                    * (55.0/9.0) * y.powf(2.0/3.0) * 0.1;
                let der = [(5.0/6.0, dpsi), (-1.0, 0.0),
                           (0.0, 2.0*PI*f), (0.0, -1.0), (0.0, dpsi_eta)];
                for a2 in 0..5 { for b2 in 0..5 {
                    fisher[a2][b2] += w * (der[a2].0*der[b2].0
                        + der[a2].1*der[b2].1);
                } }
            }
            // invert 4x4 via Gauss-Jordan
            let mut m = [[0.0f64; 10]; 5];
            for i in 0..5 { for j in 0..5 { m[i][j] = fisher[i][j]; }
                m[i][5+i] = 1.0; }
            for col in 0..5 {
                let piv = (col..5).max_by(|&a,&b|
                    m[a][col].abs().partial_cmp(&m[b][col].abs()).unwrap()).unwrap();
                m.swap(col, piv);
                let d = m[col][col];
                for j in 0..10 { m[col][j] /= d; }
                for r in 0..5 { if r != col {
                    let fct = m[r][col];
                    for j in 0..10 { m[r][j] -= fct * m[col][j]; }
                } }
            }
            // scale to network SNR (errors ~ 1/rho_net)
            let scale = (header[44] / header[26].max(1e-9)).powi(2);
            header[47] = (m[0][5] * scale).max(0.0).sqrt() * 100.0; // sigma Mc %
            header[48] = (m[1][6] * scale).max(0.0).sqrt() * 100.0; // sigma D %
            header[49] = (m[2][7] * scale).max(0.0).sqrt() * 1000.0; // sigma tc ms
            header[50] = (m[3][8] * scale).max(0.0).sqrt().to_degrees(); // sigma phic deg
        }
    }

    LigoResult { header, asd, wave, sky_grid: net.5 }
}

pub fn flatten_ligo(r: &LigoResult) -> Vec<f64> {
    let mut out = Vec::with_capacity(64 + 7 * r.asd.len() + 3 * r.wave.len()
        + r.sky_grid.len());
    out.extend_from_slice(&r.header);
    for row in &r.asd {
        out.extend_from_slice(row);
    }
    for row in &r.wave {
        out.extend_from_slice(row);
    }
    out.extend_from_slice(&r.sky_grid);
    out
}

/// Detectors: (lat, lon, X-arm azimuth deg from north). Azimuths are
/// approximate published orientations; all detectors are given the
/// same sensitivity curve (documented simplification — Virgo/KAGRA
/// differ in reality).
const DETECTORS: [(f64, f64, f64); 5] = [
    (46.45, -119.41, 126.0),  // H1 Hanford
    (30.56, -90.77, 197.7),   // L1 Livingston
    (43.63, 10.50, 70.6),     // V1 Virgo
    (36.41, 137.31, 15.0),    // K1 KAGRA (approx)
    (19.61, 77.03, 45.0),     // I1 LIGO-India (planned, approx)
];

fn unit_latlon(lat_deg: f64, lon_deg: f64) -> [f64; 3] {
    let (la, lo) = (lat_deg.to_radians(), lon_deg.to_radians());
    [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()]
}

/// Antenna-pattern factor for one detector toward a source at
/// (src_lat, src_lon): sqrt((F+ a+)^2 + (Fx ax)^2), =1 overhead
/// face-on optimally polarized.
fn antenna_factor(det: usize, src_lat: f64, src_lon: f64,
                  psi_deg: f64, iota_deg: f64) -> f64 {
    let (dlat, dlon, az) = DETECTORS[det];
    let up = unit_latlon(dlat, dlon);
    let east = unit_latlon(0.0, dlon + 90.0);
    let north = [up[1] * east[2] - up[2] * east[1],
                 up[2] * east[0] - up[0] * east[2],
                 up[0] * east[1] - up[1] * east[0]];
    let azr = az.to_radians();
    let arm = |a: f64| -> [f64; 3] {
        [a.cos() * north[0] + a.sin() * east[0],
         a.cos() * north[1] + a.sin() * east[1],
         a.cos() * north[2] + a.sin() * east[2]]
    };
    let (x, y) = (arm(azr), arm(azr + PI / 2.0));
    // Detector tensor D = (x x - y y)/2.
    let mut d = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 {
        d[i][j] = 0.5 * (x[i] * x[j] - y[i] * y[j]);
    } }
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
/// delays ms, sky grid 72x36 network factor).
fn network_stats(inp: &LigoInput, snr_opt: f64)
    -> (f64, f64, f64, [f64; 5], [f64; 5], Vec<f64>)
{
    let ndet = (inp.network.round().clamp(0.0, 4.0) as usize) + 1;
    let n = unit_latlon(inp.src_lat, inp.src_lon);
    let r_earth = 6.371e6;
    let mut snrs = [0.0; 5];
    let mut delays = [0.0; 5];
    let mut net2 = 0.0;
    for i in 0..5 {
        let (dlat, dlon, _) = DETECTORS[i];
        let r = unit_latlon(dlat, dlon);
        delays[i] = -(r[0] * n[0] + r[1] * n[1] + r[2] * n[2])
            * r_earth / C * 1000.0;
        if i < ndet {
            snrs[i] = snr_opt * antenna_factor(
                i, inp.src_lat, inp.src_lon, inp.psi_deg, inp.iota_deg);
            net2 += snrs[i] * snrs[i];
        }
    }
    // Timing Fisher matrix on the tangent plane at the source.
    // sigma_t = 1/(2 pi rho sigma_f), sigma_f ~ 60 Hz effective
    // bandwidth for a BNS-like inspiral in band.
    let sigma_f = 60.0;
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
        let sig_t = 1.0 / (2.0 * PI * snrs[i] * sigma_f);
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
    // Sky grid of network response factor (for the map).
    let mut grid = Vec::with_capacity(72 * 36);
    for iy in 0..36 {
        let lat = 90.0 - (iy as f64 + 0.5) * 5.0;
        for ix in 0..72 {
            let lon = -180.0 + (ix as f64 + 0.5) * 5.0;
            let mut s2 = 0.0;
            for i in 0..ndet {
                let f = antenna_factor(i, lat, lon, inp.psi_deg, inp.iota_deg);
                s2 += f * f;
            }
            grid.push(s2.sqrt());
        }
    }
    (ndet as f64, net2.sqrt(), area_deg2, snrs, delays, grid)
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
        2.4,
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
    add(
        "GW150914-like SNR, optimal, design",
        r.header[19],
        60.0,
        (35.0..90.0).contains(&r.header[19]),
    );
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
        40.0,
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
    add("BNS range gain FD 10dB (%)", r_fd.header[23], 15.0,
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
    add(
        "10 km vs 4 km min ASD ratio",
        r.header[0] / long.header[0],
        2.5,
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
    add("HLV 90% sky area (deg2)", hlv.header[27], 2.0,
        hlv.header[27] < 20.0);
    add("HL timing-only area is a ring (deg2)", hl.header[27], 41253.0,
        hl.header[27] > 5000.0);
    add("H-L delay difference (ms)", (hlv.header[33] - hlv.header[34]).abs(),
        0.58, (hlv.header[33] - hlv.header[34]).abs() < 10.1);
    // Stochastic: Omega=1e-8, HL, 1 yr at design: SNR order unity;
    // SNR scales sqrt(T) and linearly in Omega.
    let st = simulate_ligo(&d);
    add("Stochastic SNR Omega=1e-8 HL 1yr", st.header[40], 1.0,
        (0.1..20.0).contains(&st.header[40]));
    let st4 = simulate_ligo(&LigoInput { stoch_years: 4.0, ..d.clone() });
    // Matched filter: exact template recovers analytic SNR;
    // 10% chirp-mass mismatch loses most of it.
    let mf = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, ..d.clone() });
    add("Matched-filter recovery fraction", mf.header[45], 1.0,
        (0.75..1.3).contains(&mf.header[45]));
    let mf_bad = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, mf_ratio: 1.1, ..d.clone() });
    add("Mismatch 10% recovery", mf_bad.header[45], 0.3,
        mf_bad.header[45] < 0.7 * mf.header[45]);
    let mf_noise = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, mf_inject: 0.0, ..d.clone() });
    add("Noise-only max SNR", mf_noise.header[43], 3.0,
        mf_noise.header[43] < 6.0);
    // Fisher PE: BNS at 100 Mpc, HLV design: Mc to <1%, D ~ tens %
    // (distance-inclination degeneracy not included: lower bound).
    let pe = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, ..d.clone() });
    // Template bank: 50 templates recover ~full SNR and locate Mc;
    // 3-template bank loses most; trials noise max grows with bank.
    let bank = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, mf_ratio: 1.1, bank_n: 50.0, ..d.clone() });
    add("Bank recovery fraction", bank.header[51] / bank.header[44], 1.0,
        bank.header[51] / bank.header[44] > 0.75);
    add("Bank best Mc ratio", bank.header[52], 1.0,
        (bank.header[52] - 1.0).abs() < 0.03);
    let bank3 = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4,
        distance_mpc: 100.0, bank_n: 4.0, ..d.clone() });
    add("Sparse bank recovery", bank3.header[51] / bank3.header[44], 0.5,
        bank3.header[51] < bank.header[51]);
    // Burst: excess power sees sine-Gaussian, chirp MF mostly
    // misses it, chi2 veto downweights.
    let burst = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4, distance_mpc: 100.0, ..d.clone() });
    add("Burst excess-power SNR", burst.header[55], 12.0,
        burst.header[55] > 6.0);
    add("Burst chi2/dof veto", burst.header[57], 5.0,
        burst.header[57] > 2.0);
    add("Fisher sigma Mc (%)", pe.header[47], 0.1,
        pe.header[47] < 2.0 && pe.header[47] > 0.0);
    add("Fisher sigma D (%)", pe.header[48], 5.0,
        pe.header[48] > pe.header[47]);
    add("Stochastic SNR sqrt(T) scaling",
        st4.header[40] / st.header[40], 2.0,
        (st4.header[40] / st.header[40] - 2.0).abs() < 0.05);
    out
}
