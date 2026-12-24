//! CLI: `interf validate`, `interf radio [array] [sky] [hours]`,
//! `interf ligo [m1] [m2] [distance_mpc]`.

use interferometer::ligo::{simulate_ligo, LigoInput};
use interferometer::{simulate_radio, validate, RadioInput};

fn arg(i: usize, default: f64) -> f64 {
    std::env::args()
        .nth(i)
        .and_then(|s| s.parse().ok())
        .unwrap_or(default)
}

fn main() {
    let cmd = std::env::args().nth(1).unwrap_or_else(|| "validate".into());
    match cmd.as_str() {
        "validate" => {
            let rows = validate();
            let mut pass = 0;
            for (name, model, reference, ok) in &rows {
                println!(
                    "{} {:<42} model {:>12.4}   reference {:>12.4}",
                    if *ok { "PASS" } else { "FAIL" },
                    name,
                    model,
                    reference
                );
                if *ok {
                    pass += 1;
                }
            }
            println!("{pass}/{} anchors pass", rows.len());
            if pass != rows.len() {
                std::process::exit(1);
            }
        }
        "radio" => {
            let inp = RadioInput {
                array: arg(2, 2.0) as usize,
                sky: arg(3, 1.0) as usize,
                hours: arg(4, 8.0),
                phase_err_deg: arg(5, 0.0),
                selfcal_rounds: arg(6, 0.0),
                amp_err_pct: arg(7, 0.0),
                selfcal_amp: arg(8, 0.0),
                clean_mode: arg(9, 0.0),
                nchan: arg(10, 1.0),
                bw_frac: arg(11, 0.8),
                field_deg: arg(12, 0.0),
                w_correct: arg(13, 0.0),
                sep_beams: arg(14, 4.0),
                rm_global: arg(15, 0.0),
                pol_scale: arg(16, 1.0),
                leakage_pct: arg(17, 0.0),
                pb_beams: arg(18, 0.0),
                pointing_pct: arg(19, 0.0),
                a_correct: arg(20, 0.0),
                pb_correct: arg(21, 0.0),
                mosaic_side: arg(22, 1.0),
                mosaic_spacing: arg(23, 0.5),
                iono_deg: arg(24, 0.0),
                iono_correct: arg(25, 0.0),
                rfi_level: arg(26, 0.0),
                rfi_flag: arg(27, 0.0),
                rfi_thresh: arg(28, 5.0),
                feather: arg(29, 0.0),
                tp_beam: arg(30, 8.0),
                bp_pct: arg(31, 0.0),
                delay_ns: arg(32, 0.0),
                bp_cal: arg(33, 0.0),
                ..Default::default()
            };
            let r = simulate_radio(&inp);
            let h = &r.header;
            println!("antennas {}  baselines {}  visibilities {}", h[1], h[2], h[3]);
            println!("umax {:.1} k_lambda   theta {:.4} arcsec   beam FWHM {:.3} arcsec ({:.1}x{:.1} px)",
                h[4], h[5], h[8], h[6], h[7]);
            println!("sidelobe {:.1}%   uv fill {:.1}%   coherence {:.3}",
                h[9] * 100.0, h[27] * 100.0, h[19]);
            println!("dirty peak {:.3} Jy/beam   clean peak {:.3}   residual rms {:.5}",
                h[10], h[11], h[12]);
            println!("recovered flux {:.3} / true {:.3} Jy   dynamic range {:.0}   CLEAN iters {}",
                h[14], h[15], h[16], h[22]);
            println!("sigma_img {:.3e} Jy/beam (radiometer)", h[17]);
            if h[48] > 0.1 {
                println!("wide field {:.0} deg, beam {:.1} arcmin, max w-term phase {:.2} cycles, w-correction {}",
                    h[48], h[50], h[49], if h[51] > 0.5 { "on" } else { "off" });
            }
            println!("pol frac at I peak {:.1}%, EVPA {:.0} deg, Faraday RM peak {}, depol factor {:.2}",
                h[52] * 100.0, h[53],
                if h[54] > 9000.0 { "n/a (1 chan)".to_string() } else { format!("{:.0} rad/m2", h[54]) },
                h[55]);
            println!("PB {:.0} beams, pointing {:.0}%, A-corr {}, recovered PB-corrected {:.3} Jy",
                h[56], h[57], h[58], h[60]);
            println!("mosaic {:.0} pointings, sensitivity at sep/2 {:.3}, centre {:.3}",
                h[61], h[62], h[63]);
            println!("iono rms {:.0} deg, coherence {:.3}, DD correction {}, facet est err {:.1} deg",
                h[64], h[65], h[66], h[67]);
            println!("RFI {:.1} Jy, flagged {:.1}%", h[69], h[68] * 100.0);
            println!("alpha median {} (true flux-weighted {:.2}), channels {}",
                if h[45] > 900.0 { "n/a".to_string() } else { format!("{:.2}", h[45]) },
                h[46], h[47]);
            println!("closure phase resid {:.2} deg, closure amp resid {:.2}% ({} triangles)",
                h[35], h[36], h[44]);
            if h[39] > 0.0 {
                println!("selfcal {} rounds: dirty peak {:.3} -> {:.3}, residual rms {:.5} -> {:.5}, last-round gain phase rms {:.1} deg, amp rms {:.1}%",
                    h[39], h[40], h[10], h[41], h[12], h[37], h[38]);
            }
        }
        "ligo" => {
            let inp = LigoInput {
                m1: arg(2, 36.0),
                m2: arg(3, 29.0),
                distance_mpc: arg(4, 410.0),
                squeeze_db: arg(5, 0.0),
                squeeze_mode: arg(6, 1.0),
                squeeze_loss_pct: arg(7, 10.0),
                network: arg(8, 2.0),
                src_lat: arg(9, -23.0),
                src_lon: arg(10, 60.0),
                psi_deg: arg(11, 0.0),
                iota_deg: arg(12, 30.0),
                ..Default::default()
            };
            let r = simulate_ligo(&inp);
            let h = &r.header;
            println!("min ASD {:.2e} /sqrtHz at {:.0} Hz   ASD(100Hz) {:.2e}",
                h[0], h[1], h[2]);
            println!("squeeze effective {:.1} dB, BNS range gain {:+.1}% vs unsqueezed ({:.0} Mpc)",
                h[21], h[23], h[22]);
            println!("BNS horizon {:.0} Mpc   range {:.0} Mpc", h[3], h[4]);
            println!("binary {}+{} Msun at {} Mpc: Mc {:.1}  fISCO {:.0} Hz  SNR {:.1} (1 detector), {:.1} from the inspiral",
                inp.m1, inp.m2, inp.distance_mpc, h[6], h[8], h[5], h[63]);
            println!("peak strain {:.2e}   inspiral from 20 Hz: {:.2} s   arm power {:.0} kW",
                h[9], h[10], h[11]);
            println!("network {:.0} det: SNR H {:.1} L {:.1} V {:.1} K {:.1} I {:.1} -> net {:.1}, 90% area {:.0} deg2",
                h[25], h[28], h[29], h[30], h[31], h[32], h[26], h[27]);
            println!("delays ms vs geocentre: H {:.2} L {:.2} V {:.2} K {:.2} I {:.2}",
                h[33], h[34], h[35], h[36], h[37]);
            println!("stochastic SNR {:.2} (Omega sens {:.1e}); MF recovered {:.1} vs analytic {:.1}; Fisher sigma Mc {:.5}% D {:.1}% tc {:.2} ms",
                h[40], h[41], h[43], h[44], h[47], h[48], h[49]); println!("bank {:.1} ratio {:.3} trials {:.1}", h[51], h[52], h[53]);
        }
        _ => {
            eprintln!("usage: interf validate | radio [array] [sky] [hours] [phase_deg] [selfcal_rounds] [amp_pct] [amp_selfcal] | ligo [m1] [m2] [Mpc]");
            std::process::exit(2);
        }
    }
}
