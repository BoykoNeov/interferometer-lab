//! Hand-written WASM exports: zero imports, no wasm-bindgen.
//! Call `interf_radio(...)` / `interf_ligo(...)`, then read `interf_len()`
//! f64 values from the returned pointer (layouts: flatten_radio/flatten_ligo).

use crate::ligo::{flatten_ligo, simulate_ligo, LigoInput};
use crate::pulsar::{flatten_pulsar, simulate_pulsar, PulsarInput};
use crate::eor::{flatten_eor, simulate_eor, EorInput};
use crate::vlbi::{flatten_vlbi, simulate_vlbi, VlbiInput};
use crate::{flatten_radio, simulate_radio, RadioInput};

static mut BUFFER: [f64; 262144] = [0.0; 262144];
static mut LEN: usize = 0;

fn store(flat: Vec<f64>) -> *const f64 {
    unsafe {
        let buf = std::ptr::addr_of_mut!(BUFFER);
        let n = flat.len().min((*buf).len());
        std::ptr::copy_nonoverlapping(flat.as_ptr(), (*buf).as_mut_ptr(), n);
        *std::ptr::addr_of_mut!(LEN) = n;
        (*buf).as_ptr()
    }
}

/// # Safety
/// Single-threaded WASM; pointer valid until the next call.
#[no_mangle]
pub extern "C" fn interf_radio(
    array: f64, sky: f64, sep: f64, hours: f64, dec: f64, lat: f64,
    freq_ghz: f64, baseline_km: f64, robust: f64, taper: f64,
    clean_iter: f64, clean_gain: f64, phase_err: f64, amp_err: f64,
    sefd: f64, bw_mhz: f64, missing: f64, dl: f64, seed: f64,
    selfcal_rounds: f64, selfcal_amp: f64, solint_steps: f64,
    clean_mode: f64, nchan: f64, bw_frac: f64, field_deg: f64, w_correct: f64,
    rm_global: f64, pol_scale: f64, leakage_pct: f64,
    pb_beams: f64, pointing_pct: f64, a_correct: f64, pb_correct: f64,
    mosaic_side: f64, mosaic_spacing: f64, iono_deg: f64, iono_correct: f64,
    rfi_level: f64, rfi_flag: f64, rfi_thresh: f64,
    feather: f64, tp_beam: f64,
    bp_pct: f64, delay_ns: f64, bp_cal: f64,
) -> *const f64 {
    let inp = RadioInput {
        array: array as usize,
        sky: sky as usize,
        sep_beams: sep,
        hours,
        dec_deg: dec,
        lat_deg: lat,
        freq_ghz,
        baseline_km,
        robust,
        taper,
        clean_iter,
        clean_gain,
        phase_err_deg: phase_err,
        amp_err_pct: amp_err,
        sefd_jy: sefd,
        bw_mhz,
        missing_frac: missing,
        dl_beams: dl,
        seed,
        selfcal_rounds,
        selfcal_amp,
        solint_steps,
        clean_mode,
        nchan,
        bw_frac,
        field_deg,
        w_correct,
        rm_global,
        pol_scale,
        leakage_pct,
        pb_beams,
        pointing_pct,
        a_correct,
        pb_correct,
        mosaic_side,
        mosaic_spacing,
        iono_deg,
        iono_correct,
        rfi_level,
        rfi_flag,
        rfi_thresh,
        feather,
        tp_beam,
        bp_pct,
        delay_ns,
        bp_cal,
    };
    store(flatten_radio(&simulate_radio(&inp)))
}

/// # Safety
/// Single-threaded WASM; pointer valid until the next call.
#[no_mangle]
pub extern "C" fn interf_ligo(
    arm_km: f64, power_w: f64, mirror_kg: f64, temp_k: f64,
    coating_loss: f64, seismic_iso: f64, m1: f64, m2: f64, distance_mpc: f64,
    squeeze_db: f64, squeeze_mode: f64, squeeze_loss_pct: f64,
    network: f64, src_lat: f64, src_lon: f64, psi_deg: f64, iota_deg: f64,
    omega_log10: f64, stoch_years: f64, stoch_pair: f64,
    mf_ratio: f64, mf_inject: f64, bank_n: f64,
    burst_amp: f64, burst_f0: f64, burst_q: f64, vk_early: f64,
    spin1: f64, spin2: f64,
) -> *const f64 {
    let inp = LigoInput {
        arm_km,
        power_w,
        mirror_kg,
        temp_k,
        coating_loss,
        seismic_iso,
        m1,
        m2,
        spin1,
        spin2,
        distance_mpc,
        squeeze_db,
        squeeze_mode,
        squeeze_loss_pct,
        network,
        vk_early,
        src_lat,
        src_lon,
        psi_deg,
        iota_deg,
        omega_log10,
        stoch_years,
        stoch_pair,
        mf_ratio,
        mf_inject,
        bank_n,
        burst_amp,
        burst_f0,
        burst_q,
    };
    store(flatten_ligo(&simulate_ligo(&inp)))
}

#[no_mangle]
pub extern "C" fn interf_len() -> usize {
    unsafe { *std::ptr::addr_of!(LEN) }
}

#[no_mangle]
pub extern "C" fn interf_pulsar(
    period_ms: f64, dm: f64, duty_pct: f64, freq_ghz: f64,
    bw_mhz: f64, gate: f64, dedisperse: f64, seed: f64,
) -> *const f64 {
    let inp = PulsarInput {
        period_ms, dm, duty_pct, freq_ghz, bw_mhz, gate, dedisperse,
        seed: seed as u64,
    };
    store(flatten_pulsar(&simulate_pulsar(&inp)))
}

#[no_mangle]
pub extern "C" fn interf_eor(
    redshift: f64, bw_mhz: f64, hours: f64, fg_level: f64,
    buffer: f64, subtract: f64, eor_amp: f64,
) -> *const f64 {
    let inp = EorInput { redshift, bw_mhz, hours, fg_level, buffer, subtract, eor_amp };
    store(flatten_eor(&simulate_eor(&inp)))
}

#[no_mangle]
pub extern "C" fn interf_vlbi(
    snr_vis: f64, delay_ns: f64, rate_mhz: f64, bw_mhz: f64,
    tint_s: f64, target_ratio: f64, cycle_min: f64, coh_min: f64,
) -> *const f64 {
    let inp = VlbiInput { snr_vis, delay_ns, rate_mhz, bw_mhz, tint_s,
        target_ratio, cycle_min, coh_min, seed: 42 };
    store(flatten_vlbi(&simulate_vlbi(&inp)))
}

#[no_mangle]
pub extern "C" fn interf_line(
    vmax: f64, incl_deg: f64, vsys: f64, sigma_v: f64, noise: f64,
) -> *const f64 {
    let inp = crate::line::LineInput { vmax, incl_deg, vsys, sigma_v,
        noise, seed: 42 };
    store(crate::line::flat_line(&crate::line::simulate_line(&inp)))
}

#[no_mangle]
pub extern "C" fn interf_solar(
    shock_kms: f64, start_r: f64, harmonic: f64, noise: f64,
) -> *const f64 {
    let inp = crate::solar::SolarInput { shock_kms, start_r, harmonic,
        noise, seed: 42 };
    store(crate::solar::flat_solar(&crate::solar::simulate_solar(&inp)))
}

#[no_mangle]
pub extern "C" fn interf_frb(dm: f64, width_ms: f64, scatter_ms: f64,
    freq_ghz: f64, bw_mhz: f64, dedisperse: f64) -> *const f64 {
    let inp = crate::frb::FrbInput { dm, width_ms, scatter_ms, freq_ghz,
        bw_mhz, dedisperse, seed: 42 };
    store(crate::frb::flat_frb(&crate::frb::simulate_frb(&inp)))
}
#[no_mangle]
pub extern "C" fn interf_cmb(y: f64, te_kev: f64, omega_b: f64) -> *const f64 {
    let inp = crate::cmb::CmbInput { y, te_kev, omega_b };
    store(crate::cmb::flat_cmb(&crate::cmb::simulate_cmb(&inp)))
}
#[no_mangle]
pub extern "C" fn interf_pta(n_pulsar: f64, a_gwb: f64, years: f64,
    noise_ns: f64) -> *const f64 {
    let inp = crate::pta::PtaInput { n_pulsar, a_gwb, years, noise_ns, seed: 42 };
    store(crate::pta::flat_pta(&crate::pta::simulate_pta(&inp)))
}

#[no_mangle]
pub extern "C" fn interf_maser(tau: f64, b_mg: f64, v_sys: f64) -> *const f64 {
    store(crate::maser::flat_maser(&crate::maser::simulate_maser(
        &crate::maser::MaserInput { tau, b_mg, v_sys })))
}
#[no_mangle]
pub extern "C" fn interf_shower(log_e: f64, zenith_deg: f64, xmax: f64,
    b_angle_deg: f64) -> *const f64 {
    store(crate::shower::flat_shower(&crate::shower::simulate_shower(
        &crate::shower::ShowerInput { log_e, zenith_deg, xmax, b_angle_deg })))
}
#[no_mangle]
pub extern "C" fn interf_lisa(m1: f64, m2: f64, z: f64, years: f64,
    spin1: f64, spin2: f64) -> *const f64 {
    store(crate::lisa::flat_lisa(&crate::lisa::simulate_lisa(
        &crate::lisa::LisaInput { m1, m2, spin1, spin2, z, years })))
}
