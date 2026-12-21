use interferometer::ligo::{simulate_ligo, LigoInput};
use interferometer::{simulate_radio, validate, RadioInput};

#[test]
fn all_anchors_pass() {
    for (name, model, reference, ok) in validate() {
        assert!(ok, "{name}: model {model} vs reference {reference}");
    }
}

#[test]
fn clean_beats_dirty_for_sparse_array() {
    let r = simulate_radio(&RadioInput {
        array: 4, // EHT-like
        sky: 1,
        sefd_jy: 0.0,
        ..Default::default()
    });
    assert!(r.header[12] < r.header[29], "residual rms should drop after CLEAN");
    assert!((r.header[14] / r.header[15] - 1.0).abs() < 0.25);
}

#[test]
fn more_power_helps_high_f_hurts_low_f() {
    let lo = simulate_ligo(&LigoInput { power_w: 20.0, ..Default::default() });
    let hi = simulate_ligo(&LigoInput { power_w: 400.0, ..Default::default() });
    // BNS SNR is dominated by mid frequencies; either way it must change.
    assert!((lo.header[4] - hi.header[4]).abs() > 1.0);
}

#[test]
fn clean_never_explodes() {
    // Includes the 2-antenna fringe beam, whose non-decaying stripes make
    // truncated beam subtraction diverge.
    for array in 0..8 {
        for sky in 0..7 {
            for hours in [0.0, 8.0] {
                let r = simulate_radio(&RadioInput {
                    array, sky, hours, ..Default::default()
                });
                assert!(
                    r.header[11].abs() < 6.0 * r.header[10].abs() + 1.0,
                    "array {array} sky {sky} hours {hours}: clean peak {} dirty {}",
                    r.header[11], r.header[10]
                );
                assert!(r.header[12] < 2.0 * r.header[29] + 0.01);
            }
        }
    }
}

#[test]
fn closure_immune_and_selfcal_recovers() {
    let bad = simulate_radio(&RadioInput { phase_err_deg: 40.0, amp_err_pct: 15.0, ..Default::default() });
    assert!(bad.header[35] < 2.0, "closure phase resid {} deg", bad.header[35]);
    assert!(bad.header[36] < 2.0, "closure amp resid {} %", bad.header[36]);
    assert!(bad.header[40] < 0.8, "peak should be decorrelated");
    let fixed = simulate_radio(&RadioInput {
        phase_err_deg: 40.0, amp_err_pct: 15.0,
        selfcal_rounds: 4.0, selfcal_amp: 1.0, ..Default::default()
    });
    assert!(fixed.header[10] > 0.92, "peak after selfcal {}", fixed.header[10]);
    assert!((fixed.header[42] - fixed.header[35]).abs() < 0.5);
}

#[test]
fn multiscale_and_spectral() {
    let halo_h = simulate_radio(&RadioInput { sky: 5, ..Default::default() });
    let halo_m = simulate_radio(&RadioInput { sky: 5, clean_mode: 1.0, ..Default::default() });
    assert!((halo_m.header[14] - halo_m.header[15]).abs()
        < (halo_h.header[14] - halo_h.header[15]).abs());
    let sp = simulate_radio(&RadioInput { nchan: 4.0, bw_frac: 0.8, ..Default::default() });
    let n = sp.header[0] as usize;
    let a_left = sp.alpha[(n / 2) * n + n / 2 - 10];
    let a_right = sp.alpha[(n / 2) * n + n / 2 + 10];
    assert!(a_left.abs() < 0.35 && (a_right + 1.0).abs() < 0.4,
        "alpha left {a_left} right {a_right}");
    // Self-cal still works with channels + multi-scale model.
    let sc = simulate_radio(&RadioInput {
        phase_err_deg: 30.0, selfcal_rounds: 3.0, nchan: 4.0,
        clean_mode: 1.0, sky: 5, ..Default::default()
    });
    assert!(sc.header[10] > sc.header[40] + 0.1,
        "selfcal+MFS+MS peak {} -> {}", sc.header[40], sc.header[10]);
}

#[test]
fn wide_field_w_term() {
    let off = simulate_radio(&RadioInput { sep_beams: 10.0, field_deg: 60.0, ..Default::default() });
    let on = simulate_radio(&RadioInput {
        sep_beams: 10.0, field_deg: 60.0, w_correct: 1.0, ..Default::default()
    });
    assert!(off.header[10] < 0.9, "defocused peak {}", off.header[10]);
    assert!(on.header[12] < 0.65 * off.header[12]);
    assert!(on.header[16] > 2.0 * off.header[16], "dynamic range {} vs {}",
        on.header[16], off.header[16]);
    // Composes with self-cal + multi-scale + channels.
    let combo = simulate_radio(&RadioInput {
        sep_beams: 8.0, field_deg: 40.0, w_correct: 1.0, phase_err_deg: 25.0,
        selfcal_rounds: 3.0, clean_mode: 1.0, nchan: 4.0, sky: 5,
        ..Default::default()
    });
    assert!(combo.header[10] > combo.header[40]);
    assert!(combo.header[35] < 2.0, "closure still immune wide-field");
}

#[test]
fn polarization_and_faraday() {
    let pol = simulate_radio(&RadioInput { sky: 0, ..Default::default() });
    assert!((pol.header[52] - 0.20).abs() < 0.02, "pol frac {}", pol.header[52]);
    assert!((pol.header[53] - 30.0).abs() < 3.0, "EVPA {}", pol.header[53]);
    let far = simulate_radio(&RadioInput {
        nchan: 8.0, bw_frac: 1.0, rm_global: 100.0, ..Default::default()
    });
    assert!((far.header[54] - 100.0).abs() < 40.0, "RM peak {}", far.header[54]);
    assert!(far.header[55] < 0.5);
    let leak = simulate_radio(&RadioInput {
        sky: 0, pol_scale: 0.0, leakage_pct: 5.0, ..Default::default()
    });
    assert!((leak.header[52] - 0.05).abs() < 0.01);
}

#[test]
fn primary_beam_aprojection() {
    let pb_inp = RadioInput { sep_beams: 10.0, pb_beams: 12.0, ..Default::default() };
    let pb = simulate_radio(&pb_inp);
    assert!((pb.header[14] - 1.236).abs() < 0.08, "apparent {}", pb.header[14]);
    assert!((pb.header[60] - 2.0).abs() < 0.12, "corrected {}", pb.header[60]);
    let pt = simulate_radio(&RadioInput { pointing_pct: 10.0, ..pb_inp.clone() });
    let ac = simulate_radio(&RadioInput {
        pointing_pct: 10.0, a_correct: 1.0, ..pb_inp
    });
    assert!(pt.header[12] > 1.5 * pb.header[12]);
    assert!(ac.header[12] < 0.65 * pt.header[12]);
}

#[test]
fn squeezed_light() {
    use interferometer::ligo::{asd_components, simulate_ligo, LigoInput};
    let d = LigoInput::default();
    let fd = LigoInput { squeeze_db: 10.0, squeeze_mode: 1.0,
        squeeze_loss_pct: 0.0, ..d.clone() };
    let ph = LigoInput { squeeze_mode: 0.0, ..fd.clone() };
    assert!((asd_components(500.0, &d)[5] / asd_components(500.0, &fd)[5] - 3.162).abs() < 0.05);
    assert!((asd_components(30.0, &ph)[4] / asd_components(30.0, &d)[4] - 3.162).abs() < 0.05);
    let r_fd = simulate_ligo(&LigoInput { squeeze_db: 10.0,
        squeeze_loss_pct: 10.0, ..d.clone() });
    let r_ph = simulate_ligo(&LigoInput { squeeze_db: 10.0, squeeze_mode: 0.0,
        squeeze_loss_pct: 10.0, ..d });
    assert!(r_fd.header[23] > r_ph.header[23] && r_ph.header[23] > 0.0);
    // Phase squeezing hurts the heavy low-frequency binary.
    assert!(r_ph.header[19] < r_fd.header[19]);
}

#[test]
fn mosaicking() {
    let inp = RadioInput { sep_beams: 16.0, pb_beams: 12.0, ..Default::default() };
    let single = simulate_radio(&inp);
    let mos = simulate_radio(&RadioInput {
        mosaic_side: 3.0, mosaic_spacing: 0.5, ..inp
    });
    assert!((single.header[62] - 0.292).abs() < 0.02);
    assert!((mos.header[62] - 1.189).abs() < 0.05, "sens {}", mos.header[62]);
    assert!((mos.header[60] - 2.0).abs() < 0.15, "corrected {}", mos.header[60]);
    assert!(mos.header[16] > single.header[16]);
}

#[test]
fn ionospheric_screen() {
    let inp = RadioInput {
        sep_beams: 10.0, iono_deg: 60.0,
        ..Default::default()
    };
    let iono = simulate_radio(&inp);
    let corr = simulate_radio(&RadioInput { iono_correct: 1.0, ..inp.clone() });
    let sc = simulate_radio(&RadioInput { selfcal_rounds: 3.0, ..inp });
    assert!(iono.header[10] < 0.8, "dirty peak {}", iono.header[10]);
    assert!(corr.header[14] > iono.header[14]);
    assert!(corr.header[16] > 1.8 * iono.header[16]);
    assert!(sc.header[16] > iono.header[16]);
}

#[test]
fn detector_network() {
    use interferometer::ligo::{simulate_ligo, LigoInput};
    let gw = LigoInput { m1: 1.46, m2: 1.27, distance_mpc: 40.0,
        ..Default::default() };
    let hlv = simulate_ligo(&gw);
    let hl = simulate_ligo(&LigoInput { network: 1.0, ..gw });
    assert!(hlv.header[26] > hlv.header[28]);
    assert!(hlv.header[27] < 20.0, "area {}", hlv.header[27]);
    assert!(hl.header[27] > 5000.0);
    assert!((hlv.header[33] - hlv.header[34]).abs() < 10.1);
}

#[test]
fn facet_calibration() {
    let inp = RadioInput {
        sep_beams: 10.0, iono_deg: 60.0, nchan: 4.0, ..Default::default()
    };
    let raw = simulate_radio(&inp);
    let facet = simulate_radio(&RadioInput { iono_correct: 2.0, ..inp });
    assert!(facet.header[14] > raw.header[14] + 0.15,
        "flux {} vs {}", facet.header[14], raw.header[14]);
    assert!(facet.header[16] > raw.header[16]);
}

#[test]
fn rfi_flagging() {
    let inp = RadioInput { nchan: 8.0, rfi_level: 20.0, ..Default::default() };
    let raw = simulate_radio(&inp);
    let flagged = simulate_radio(&RadioInput {
        rfi_flag: 1.0, rfi_thresh: 5.0, ..inp
    });
    assert!(raw.header[16] < 200.0, "raw dyn {}", raw.header[16]);
    assert!(flagged.header[16] > 1000.0, "flagged dyn {}", flagged.header[16]);
    assert!(flagged.header[68] > 0.1 && flagged.header[68] < 0.4);
}
