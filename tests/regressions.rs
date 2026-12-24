//! One test per physics bug fixed in the 0.26 review, each comparing the
//! model with a number that does not come from the model itself.

use interferometer::binary::{last_stable_orbit, ringdown, waveform, Binary, Signal};
use interferometer::frb::{simulate_frb, FrbInput};
use interferometer::ligo::{detector_snr, f_isco, simulate_ligo, snr, LigoInput};
use interferometer::{simulate_radio, RadioInput, N};

fn quiet() -> RadioInput {
    RadioInput { sefd_jy: 0.0, ..Default::default() }
}

/// The scatter of a source-free residual matches the quoted image noise
/// under both natural and uniform weighting.
#[test]
fn image_noise_matches_prediction() {
    for robust in [2.0, -2.0] {
        let mut ratio = 0.0;
        for seed in 1..=6 {
            let r = simulate_radio(&RadioInput {
                sky: 0, robust, seed: seed as f64, sefd_jy: 3e4, clean_iter: 200.0,
                ..Default::default()
            });
            // Source-free strip along the image edge.
            let v: Vec<f64> = r.dirty_minus_model().collect();
            let rms = (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
            ratio += rms / r.header[17] / 6.0;
        }
        assert!((ratio - 1.0).abs() < 0.15, "robust {robust}: measured/quoted {ratio}");
    }
}

trait Edge { fn dirty_minus_model(&self) -> Box<dyn Iterator<Item = f64> + '_>; }
impl Edge for interferometer::RadioResult {
    fn dirty_minus_model(&self) -> Box<dyn Iterator<Item = f64> + '_> {
        Box::new((8..N / 4).flat_map(move |y| (8..N - 8).map(move |x| self.residual[y * N + x])))
    }
}

/// Two-term imaging solves for flux and slope jointly: no bias from the
/// cross term, and the primary beam (narrower at high frequency) steepens
/// an off-axis source rather than flattening it.
#[test]
fn spectral_index_unbiased_and_beam_steepens() {
    let at = |r: &interferometer::RadioResult, off: i64| {
        r.alpha[(N / 2) * N + (N as i64 / 2 + off) as usize]
    };
    let r = simulate_radio(&RadioInput { nchan: 4.0, bw_frac: 0.8, ..quiet() });
    assert!(at(&r, -10).abs() < 0.06, "flat source {}", at(&r, -10));
    assert!((at(&r, 10) + 1.0).abs() < 0.06, "steep source {}", at(&r, 10));
    let pb = simulate_radio(&RadioInput {
        nchan: 4.0, bw_frac: 0.4, pb_beams: 8.0, ..quiet()
    });
    // Beam slope at 2 beams from the centre of an 8-beam FWHM: -2 * 4 ln2 / 16.
    let expect = -8.0 * 2f64.ln() * (2.0f64 / 8.0).powi(2);
    assert!((at(&pb, -10) - expect).abs() < 0.12, "{} vs {expect}", at(&pb, -10));
}

/// Gain errors differ per pointing, so self-calibration must too.
#[test]
fn mosaic_selfcal_restores_error_free_peak() {
    let base = RadioInput {
        sep_beams: 16.0, pb_beams: 12.0, mosaic_side: 3.0, mosaic_spacing: 0.5, ..quiet()
    };
    let clean = simulate_radio(&base).header[10];
    let fixed = simulate_radio(&RadioInput {
        phase_err_deg: 35.0, selfcal_rounds: 3.0, ..base
    }).header[10];
    assert!((fixed / clean - 1.0).abs() < 0.05, "{fixed} vs {clean}");
}

/// A-projection knows the antenna beams, not the ionosphere.
#[test]
fn aprojection_does_not_remove_the_ionosphere() {
    let base = RadioInput { sep_beams: 10.0, pb_beams: 30.0, iono_deg: 60.0, ..quiet() };
    let raw = simulate_radio(&base).header[16];
    let a = simulate_radio(&RadioInput { a_correct: 1.0, ..base.clone() }).header[16];
    let dd = simulate_radio(&RadioInput { iono_correct: 1.0, ..base }).header[16];
    assert!(a < 1.3 * raw, "A-projection {a} vs uncorrected {raw}");
    assert!(dd > 2.0 * raw, "screen correction {dd} vs uncorrected {raw}");
}

/// Facet calibration on a single channel used to diverge to 1e17 Jy.
#[test]
fn facet_clean_is_bounded() {
    for nchan in [1.0, 4.0] {
        let r = simulate_radio(&RadioInput {
            sep_beams: 10.0, iono_deg: 60.0, iono_correct: 2.0, nchan, ..quiet()
        });
        assert!((r.header[14] / 2.0 - 1.0).abs() < 0.15, "nchan {nchan}: flux {}", r.header[14]);
    }
}

/// Feathering must weight single-dish and interferometer data to unity.
#[test]
fn feathered_halo_flux() {
    let r = simulate_radio(&RadioInput { sky: 5, clean_mode: 1.0, feather: 1.0, ..quiet() });
    assert!((r.header[70] / r.header[15] - 1.0).abs() < 0.05,
        "{} vs {}", r.header[70], r.header[15]);
}

/// The displayed chirp covers the merger without aliasing.
#[test]
fn chirp_waveform_is_resolved() {
    for m in [1.4, 10.0, 50.0] {
        let r = simulate_ligo(&LigoInput { m1: m, m2: m, ..Default::default() });
        for w in r.wave.windows(2) {
            let cycles = (w[1][0] - w[0][0]) * w[0][2];
            assert!(cycles < 0.25, "{m} Msun: {cycles} cycles between samples");
        }
    }
}

/// Peaks above threshold agree with chi-squared statistics: a bank run on
/// pure noise must not produce a detection.
#[test]
fn matched_filter_noise_is_calibrated() {
    let r = simulate_ligo(&LigoInput { mf_inject: 0.0, bank_n: 50.0, ..Default::default() });
    assert!(r.header[43] > 0.5 && r.header[43] < 5.0, "single template {}", r.header[43]);
    assert!(r.header[51] < 6.0, "bank {}", r.header[51]);
}

/// Scattering delays the pulse by its mean time constant.
#[test]
fn scattering_delays_and_broadens() {
    let centroid = |scatter_ms: f64| {
        let r = simulate_frb(&FrbInput {
            dm: 1.0, width_ms: 2.0, scatter_ms, bw_mhz: 100.0, ..Default::default()
        });
        let bin = r.header[6] / r.profile.len() as f64;
        let sum: f64 = r.profile.iter().sum();
        r.profile.iter().enumerate().map(|(i, p)| i as f64 * bin * p).sum::<f64>() / sum
    };
    let delay = centroid(3.0) - centroid(0.001);
    assert!((delay - 3.0).abs() < 0.4, "centroid moved {delay} ms for tau = 3 ms");
}

/// A long sweep smears each channel far more than it is scattered. The
/// scattering tail used to overflow there and turn the pulse into NaN.
#[test]
fn frb_profile_is_finite_at_high_dm() {
    for dm in [50.0, 2000.0, 3000.0] {
        for scatter_ms in [0.0, 0.1, 1.0, 10.0] {
            for freq_ghz in [0.4, 1.4, 4.0] {
                let r = simulate_frb(&FrbInput { dm, scatter_ms, freq_ghz, ..Default::default() });
                assert!(r.waterfall.iter().chain(&r.profile).all(|v| v.is_finite()),
                    "DM {dm}, scattering {scatter_ms} ms, {freq_ghz} GHz");
            }
        }
    }
}

/// Every light-to-heavy binary gives a finite SNR (the confusion fit used
/// to overflow above the band and return NaN), growing with mass here.
#[test]
fn lisa_snr_is_finite_over_the_slider_range() {
    use interferometer::lisa::*;
    for years in [0.5, 1.0, 4.0] {
        for m in [1e3, 1e4, 1e5, 1e6, 1e7] {
            for z in [0.1, 1.0, 10.0, 20.0] {
                let r = simulate_lisa(&LisaInput { m1: m, m2: m, z, years, ..Default::default() });
                assert!(r.header[..9].iter().chain(&r.curve).all(|v| v.is_finite()), "{m} {z} {years}");
                assert!(r.header[2] >= r.header[6]);
            }
        }
    }
}

/// The plotted Faraday spectrum must show its peak where the header says.
#[test]
fn plotted_faraday_peak_matches_reported_rm() {
    let r = simulate_radio(&RadioInput { sky: 4, nchan: 8.0, bw_frac: 1.0, rm_global: 80.0, ..Default::default() });
    let (k, _) = r.faraday.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).unwrap();
    assert!((-1000.0 + 4.0 * k as f64 - r.header[54]).abs() <= 4.0);
    // 80 set plus the lobe's own 50.
    assert!((r.header[54] - 130.0).abs() < 5.0, "{}", r.header[54]);
}

/// SNR including merger and ringdown, against LALSuite's IMRPhenomD (no
/// spin, same noise curve, 10 Hz to 2 kHz, 410 Mpc). Stopping at the last stable
/// orbit gave 68 for 36+29 and 46 for 100+100.
#[test]
fn merger_snr_matches_phenom_d() {
    for (m1, m2, reference) in [
        (5.0, 5.0, 22.9), (10.0, 10.0, 38.5), (10.0, 1.4, 16.0), (20.0, 5.0, 34.2),
        (30.0, 10.0, 52.5), (36.0, 29.0, 96.7), (50.0, 50.0, 141.7),
        (100.0, 50.0, 162.1), (100.0, 100.0, 214.7),
        (60.0, 6.0, 38.51), (100.0, 3.0, 20.46), (100.0, 1.0, 10.70),
    ] {
        let rho = snr(&LigoInput::default(), Binary::new(m1, m2), 410.0);
        assert!((rho / reference - 1.0f64).abs() < 0.01, "{m1}+{m2}: {rho} vs {reference}");
    }
}

/// The same for LISA, at 4 yr.
#[test]
fn lisa_snr_matches_phenom_d() {
    use interferometer::lisa::*;
    for (m1, m2, z, reference) in [
        (1e3, 1e3, 0.2, 159.7), (1e4, 1e4, 10.0, 60.6), (1e5, 1e5, 3.0, 652.6),
        (5e5, 5e5, 1.0, 5373.1), (1e6, 1e6, 1.0, 8560.0), (1e7, 1e7, 1.0, 2295.0),
        (1e6, 3e5, 3.0, 1308.0), (1e5, 2e4, 3.0, 304.3), (1e5, 1e4, 1.0, 520.5),
        (1e6, 2e5, 1.0, 3191.1), (1e6, 1e5, 1.0, 1761.9), (1e7, 1e3, 1.0, 8.6),
    ] {
        let rho = simulate_lisa(&LisaInput { m1, m2, z, ..Default::default() }).header[2];
        assert!((rho / reference - 1.0f64).abs() < 0.01, "{m1}+{m2} z={z}: {rho} vs {reference}");
    }
}

/// |h(f)| point by point against LALSuite's IMRPhenomD, 410 Mpc, no spin,
/// in every part of the model (G M f / c^3 from 0.003 to 0.12).
#[test]
fn amplitude_matches_phenom_d() {
    const X: [f64; 8] = [0.003, 0.010, 0.0139, 0.03, 0.05, 0.07, 0.09, 0.12];
    for (m1, m2, h) in [
        (36.0, 29.0, [2.15572e-22, 4.80803e-23, 3.09826e-23, 1.16768e-23, 7.75066e-24, 6.38491e-24, 3.47334e-24, 1.44372e-25]),
        (30.0, 10.0, [7.06032e-23, 1.54227e-23, 9.75076e-24, 3.46480e-24, 2.27158e-24, 1.74295e-24, 4.45568e-25, 1.95718e-26]),
        (60.0, 6.0, [1.25801e-22, 2.65390e-23, 1.60439e-23, 4.40995e-24, 2.67148e-24, 1.28956e-24, 1.65952e-25, 9.53282e-27]),
        (100.0, 3.0, [1.77745e-22, 3.68599e-23, 2.16267e-23, 4.44580e-24, 2.36650e-24, 7.91816e-25, 9.30914e-26, 5.79891e-27]),
        (100.0, 1.0, [1.00332e-22, 2.06888e-23, 1.20015e-23, 2.11536e-24, 1.02557e-24, 3.02130e-25, 3.50281e-26, 2.22300e-27]),
    ] {
        let signal = Signal::new(Binary::new(m1, m2), 410.0);
        for (x, reference) in X.iter().zip(h) {
            let ratio = signal.h(x / ((m1 + m2) * 4.925_491e-6)) / reference;
            println!("{m1}+{m2} {x}: {ratio:.5}");
            assert!((ratio - 1.0).abs() < 0.005, "{m1}+{m2} at {x}: {ratio}");
        }
    }
}

/// Waveform and ringdown against LALSuite's SEOBNRv4 (no spin, 410 Mpc).
#[test]
fn merger_waveform_matches_seobnr() {
    for (m1, m2, peak, f_peak, f_ring, tau_ms) in [
        (36.0, 29.0, 1.86e-21, 178.0, 273.3, 3.76), (30.0, 30.0, 1.74e-21, 194.0, 297.9, 3.47),
        (40.0, 10.0, 8.85e-22, 208.0, 302.2, 2.81), (50.0, 5.0, 4.90e-22, 176.0, 244.1, 3.07),
    ] {
        let wave = waveform(Binary::new(m1, m2), 410.0);
        let near = |a: f64, b: f64, tol: f64| assert!((a / b - 1.0).abs() < tol, "{m1}+{m2}: {a} vs {b}");
        near(wave.iter().fold(0.0, |m, w| w[1].abs().max(m)), peak, 0.02);
        near(wave.iter().find(|w| w[0] == 0.0).unwrap()[2], f_peak, 0.03);
        let (f, tau, _) = ringdown(Binary::new(m1, m2)).unwrap();
        near(f, f_ring, 0.01);
        near(tau * 1000.0, tau_ms, 0.03);
        // No jumps in time, frequency or strain; it rings down to nothing.
        for w in wave.windows(2) {
            assert!(w[1][0] > w[0][0] && w[1][2] >= w[0][2]);
            assert!((w[1][1] - w[0][1]).abs() < 0.3 * peak);
        }
        assert!(wave.last().unwrap()[1].abs() < 0.01 * peak);
    }
}

/// Two neutron stars are still a plain inspiral.
#[test]
fn neutron_stars_stop_at_the_last_stable_orbit() {
    let r = simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4, ..Default::default() });
    assert!(ringdown(Binary::new(1.4, 1.4)).is_none() && r.wave.last().unwrap()[0] <= 0.0);
    assert!((r.header[5] - r.header[63]).abs() < 1e-9);
    assert!(r.asd.iter().all(|a| (a[7] > 0.0) == (a[0] <= f_isco(2.8))));
}

/// Fixed-phase squeezing costs the inspiral of heavy binaries SNR.
#[test]
fn phase_squeezing_hurts_heavy_inspirals() {
    let run = |m: f64, db: f64| simulate_ligo(&LigoInput {
        m1: m, m2: m, squeeze_db: db, squeeze_mode: 0.0, ..Default::default() }).header;
    for m in [32.5, 50.0, 60.0, 70.0, 80.0, 100.0] {
        let (off, on) = (run(m, 0.0), run(m, 10.0));
        println!("{m}: all {:.1} -> {:.1}, inspiral {:.1} -> {:.1}", off[5], on[5], off[63], on[63]);
        assert!(on[63] < off[63]);
    }
    assert!(run(100.0, 10.0)[5] < run(100.0, 0.0)[5]);
}

/// Virgo and KAGRA against LALSuite: TaylorF2 / IMRPhenomD signals from
/// 10 Hz in the full published curves of LIGO-T1800545.
#[test]
fn virgo_and_kagra_match_published_curves() {
    // (early, detector, 1.4+1.4 at 100 Mpc, 36+29 at 410, 80+80 at 1000)
    for (vk_early, det, bns, bbh, heavy) in [
        (0.0, 2, 23.15, 62.01, 51.38),
        (0.0, 3, 24.30, 66.17, 55.74),
        (1.0, 2, 11.43, 30.81, 28.48),
        (1.0, 3, 4.43, 12.55, 8.63),
    ] {
        let inp = LigoInput { vk_early, ..Default::default() };
        for (m1, m2, d, reference, tol) in [
            (1.4, 1.4, 100.0, bns, 0.01),
            (36.0, 29.0, 410.0, bbh, 0.01),
            (80.0, 80.0, 1000.0, heavy, 0.01),
        ] {
            let ratio = detector_snr(det, &inp, Binary::new(m1, m2), d) / reference;
            assert!((ratio - 1.0).abs() < tol, "{det} {vk_early} {m1}+{m2}: {ratio}");
        }
    }
}

/// The LIGO sliders leave Virgo and KAGRA alone, a weaker third site
/// widens the sky patch, and the map agrees with the network SNR.
#[test]
fn network_uses_each_detectors_own_noise() {
    let base = LigoInput { m1: 1.46, m2: 1.27, distance_mpc: 40.0, network: 3.0,
        src_lat: -22.5, src_lon: 62.5, stoch_pair: 1.0, ..Default::default() };
    let run = |i: LigoInput| simulate_ligo(&i);
    let (a, weak) = (run(base.clone()), run(LigoInput { power_w: 25.0, ..base.clone() }));
    assert!(weak.header[28] < a.header[28] && weak.header[29] < a.header[29]);
    assert_eq!(weak.header[30..32], a.header[30..32]);
    let early = run(LigoInput { vk_early: 1.0, ..base.clone() });
    assert_eq!(early.header[28..30], a.header[28..30]);
    assert!(early.header[27] > 2.0 * a.header[27]);
    assert!(early.header[40] < a.header[40], "Hanford-Virgo background search");
    // Row 22 and column 48 of the 5-degree map are centred on the source.
    assert!((a.sky_grid[22 * 72 + 48] / a.header[26] - 1.0).abs() < 1e-9);
}

/// Spins along the orbit: |h(f)| and LIGO SNR against LALSuite's
/// IMRPhenomD, 410 Mpc, either body the heavier.
#[test]
fn spinning_signals_match_phenom_d() {
    const X: [f64; 8] = [0.003, 0.010, 0.0139, 0.03, 0.05, 0.07, 0.09, 0.12];
    let pair = |m1, m2, s1, s2| Binary::new(m1, m2).spinning(s1, s2);
    for (b, h) in [
        (pair(36.0, 29.0, 0.9, 0.9), [2.21408e-22, 5.38039e-23, 3.66372e-23, 1.54610e-23, 9.47925e-24, 7.34652e-24, 6.19735e-24, 4.55970e-24]),
        (pair(36.0, 29.0, -0.8, -0.8), [2.08894e-22, 4.11948e-23, 2.47451e-23, 9.57695e-24, 7.45640e-24, 5.25098e-24, 9.77776e-25, 5.22664e-26]),
        (pair(29.0, 36.0, 0.7, -0.4), [2.16059e-22, 4.85506e-23, 3.14239e-23, 1.19449e-23, 7.88280e-24, 6.46318e-24, 3.66854e-24, 1.52138e-25]),
        (pair(30.0, 10.0, 0.95, 0.0), [7.22498e-23, 1.72236e-23, 1.15967e-23, 4.59602e-24, 2.66690e-24, 2.08381e-24, 1.81581e-24, 8.60703e-25]),
        (pair(60.0, 6.0, 0.8, -0.5), [1.28998e-22, 3.02605e-23, 2.02365e-23, 7.51472e-24, 3.81472e-24, 2.68162e-24, 2.11638e-24, 1.35539e-25]),
        (pair(60.0, 6.0, -0.9, 0.3), [1.21879e-22, 2.01163e-23, 9.68080e-24, 3.31847e-24, 2.06743e-24, 3.72972e-25, 5.00994e-26, 4.29952e-27]),
        (pair(100.0, 3.0, 0.6, 0.9), [1.81973e-22, 4.18510e-23, 2.76634e-23, 8.85959e-24, 3.55012e-24, 2.35566e-24, 7.18409e-25, 2.22622e-26]),
        (pair(100.0, 1.0, -0.5, 0.0), [9.87404e-23, 1.73078e-23, 8.12929e-24, 1.53932e-24, 7.67083e-25, 1.28193e-25, 1.66742e-26, 1.36504e-27]),
        (pair(50.0, 50.0, 0.99, 0.99), [5.28545e-22, 1.29231e-22, 8.82892e-23, 3.75792e-23, 2.30676e-23, 1.78967e-23, 1.52344e-23, 1.21441e-23]),
    ] {
        let signal = Signal::new(b, 410.0);
        for (x, reference) in X.iter().zip(h) {
            let ratio = signal.h(x / (b.total() * 4.925_491e-6)) / reference;
            println!("{b:?} {x}: {ratio:.5}");
            assert!((ratio - 1.0).abs() < 0.005, "{b:?} at {x}: {ratio}");
        }
    }
    for (b, reference) in [
        (pair(36.0, 29.0, 0.9, 0.9), 122.24), (pair(36.0, 29.0, 0.5, 0.5), 109.93),
        (pair(36.0, 29.0, -0.9, -0.9), 79.69), (pair(10.0, 1.4, 0.9, 0.0), 17.15),
        (pair(60.0, 6.0, 0.8, -0.5), 56.22), (pair(6.0, 60.0, -0.5, 0.8), 56.22),
        (pair(100.0, 100.0, 0.9, 0.9), 329.80), (pair(100.0, 3.0, -0.6, 0.0), 14.13),
    ] {
        let rho = snr(&LigoInput::default(), b, 410.0);
        println!("{b:?}: {rho:.2} {reference}");
        assert!((rho / reference - 1.0f64).abs() < 0.01, "{b:?}: {rho} vs {reference}");
    }
}

/// The signal stays positive and smooth for every spin and mass ratio the
/// sliders allow, far beyond where PhenomD was fitted.
#[test]
fn spinning_signals_behave_over_the_slider_range() {
    for q in [1.0, 1.5, 3.0, 10.0, 18.0, 100.0, 1e3, 1e4] {
        for s1 in [-0.99, -0.9, -0.5, 0.0, 0.5, 0.8, 0.9, 0.95, 0.99] {
            for s2 in [-0.99, -0.5, 0.0, 0.5, 0.99] {
                let b = Binary::new(1e6, 1e6 / q).spinning(s1, s2);
                let signal = Signal::new(b, 1e3);
                let h: Vec<f64> = (0..=4000)
                    .map(|i| signal.h(signal.end * 1e-3f64.powf(1.0 - i as f64 / 4000.0) * 0.999999))
                    .collect();
                assert!(h.iter().all(|h| h.is_finite() && *h > 0.0), "{b:?}");
                for w in h.windows(2) {
                    assert!((0.9..1.1).contains(&(w[1] / w[0])), "{b:?}: jump {}", w[1] / w[0]);
                }
                let (f, tau, spin) = ringdown(b).unwrap();
                // The waveform is nowhere stronger than at the merger.
                let wave = waveform(b, 1e3);
                let top = wave.iter().fold(0.0, |p, w| w[1].abs().max(p));
                let merger = wave.iter().find(|w| w[0] == 0.0).unwrap()[1];
                assert!((top / merger - 1.0f64).abs() < 1e-6, "{b:?}: {top} vs {merger}");
                assert!(f > 0.0 && tau > 0.0 && spin.abs() < 1.0, "{b:?}: {f} {tau} {spin}");
                assert!(last_stable_orbit(b) > 0.0 && last_stable_orbit(b) < f, "{b:?}");
            }
        }
    }
}

/// Spin in LISA, 4 yr, against LALSuite's IMRPhenomD in the same noise.
#[test]
fn spinning_lisa_snr_matches_phenom_d() {
    use interferometer::lisa::*;
    for (m1, m2, z, spin1, spin2, reference) in [
        (1e5, 1e5, 3.0, 0.9, 0.9, 801.84), (1e6, 1e6, 1.0, 0.9, 0.9, 12945.3),
        (1e6, 1e6, 1.0, -0.9, -0.9, 6495.4), (1e6, 1e5, 1.0, 0.8, 0.0, 3045.8),
        (1e4, 1e4, 10.0, 0.5, 0.5, 63.02), (1e7, 1e5, 1.0, 0.9, 0.0, 455.23),
        (1e7, 1e7, 1.0, 0.95, 0.95, 4942.0), (1e7, 1e3, 1.0, 0.5, 0.0, 16.68),
    ] {
        let rho = simulate_lisa(&LisaInput { m1, m2, spin1, spin2, z, years: 4.0 }).header[2];
        assert!((rho / reference - 1.0f64).abs() < 0.01, "{m1}+{m2} {spin1} {spin2}: {rho} vs {reference}");
    }
}

/// Peak and ringdown with spin against SEOBNRv4, in units of the total
/// mass: strain / eta, peak frequency, ringdown frequency, decay time.
#[test]
fn spinning_waveform_matches_seobnr() {
    for (q, s1, s2, strain, f_peak, f_ring, tau) in [
        (1.0, 0.8, 0.8, 1.007, 0.07021, 0.1187, 14.70), (1.0, -0.8, -0.8, 1.000, 0.05022, 0.07343, 11.19),
        (3.0, 0.8, 0.8, 0.9721, 0.06919, 0.1120, 14.86), (5.0, -0.5, -0.5, 0.9245, 0.04457, 0.06268, 11.15),
        (10.0, 0.5, 0.5, 0.9492, 0.05686, 0.08169, 12.19), (5.0, 0.95, 0.95, 0.9667, 0.07863, 0.1263, 21.76),
    ] {
        let b = Binary::new(65.0 * q / (1.0 + q), 65.0 / (1.0 + q)).spinning(s1, s2);
        let m = 65.0 * 4.925_491e-6;
        let near = |a: f64, r: f64, tol: f64| assert!((a / r - 1.0).abs() < tol, "{b:?}: {a} vs {r}");
        let wave = waveform(b, 410.0);
        let scale = b.eta() * m * 299_792_458.0 / (410.0 * 3.085_677_581e22);
        near(wave.iter().fold(0.0, |p, w| w[1].abs().max(p)) / scale, strain, 0.03);
        near(wave.iter().find(|w| w[0] == 0.0).unwrap()[2] * m, f_peak, 0.05);
        let (f, t, _) = ringdown(b).unwrap();
        near(f * m, f_ring, 0.01);
        // The two models leave slightly different spins, and near the maximum
        // the decay time depends steeply on it.
        near(t / m, tau, if s1 > 0.9 { 0.2 } else { 0.04 });
        for w in wave.windows(2) { assert!(w[1][0] > w[0][0] && w[1][2] >= w[0][2]); }
    }
}

/// Known values: Kerr orbit at spin 0.5 (radius 4.233 G M / c^2), the 0.686
/// left by equal holes without spin; louder and later merger when aligned.
#[test]
fn spin_moves_the_last_orbit_and_the_remnant() {
    let run = |spin: f64| simulate_ligo(&LigoInput { spin1: spin, spin2: spin, ..Default::default() }).header;
    let (down, none, up) = (run(-0.8), run(0.0), run(0.8));
    for k in [5, 8, 20, 26, 63, 66] { assert!(down[k] < none[k] && none[k] < up[k], "header {k}"); }
    assert!((none[8] - f_isco(65.0)).abs() < 1e-9 && (none[66] - 0.685).abs() < 0.005);
    let half = last_stable_orbit(Binary::new(36.0, 29.0).spinning(0.5, 0.5)) / f_isco(65.0);
    assert!((half / 1.5959 - 1.0).abs() < 1e-3, "{half}");
    // Neutron-star pairs and the reference ranges ignore the spins.
    let stars = |spin: f64| simulate_ligo(&LigoInput { m1: 1.4, m2: 1.4, spin1: spin, spin2: spin,
        ..Default::default() });
    let (still, fast) = (stars(0.0), stars(0.9));
    assert_eq!(still.header, fast.header);
    assert_eq!(still.wave, fast.wave);
    for k in [4, 19, 64, 65] { assert_eq!(none[k], up[k]); }
}
