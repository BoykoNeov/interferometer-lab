//! One test per physics bug fixed in the 0.26 review, each comparing the
//! model with a number that does not come from the model itself.

use interferometer::frb::{simulate_frb, FrbInput};
use interferometer::ligo::{simulate_ligo, LigoInput};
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
                let r = simulate_lisa(&LisaInput { m1: m, m2: m, z, years });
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
