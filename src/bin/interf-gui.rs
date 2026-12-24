//! Desktop GUI: serves the embedded interactive UI on 127.0.0.1 and answers
//! /api/<experiment> with the native Rust core. Fully offline, zero
//! crates. Closing this console window stops the simulator.

use interferometer::ligo::{flatten_ligo, simulate_ligo, LigoInput};
use interferometer::pulsar::{flatten_pulsar, simulate_pulsar, PulsarInput};
use interferometer::eor::{flatten_eor, simulate_eor, EorInput};
use interferometer::vlbi::{flatten_vlbi, simulate_vlbi, VlbiInput};
use interferometer::{flat_to_json, flatten_radio, simulate_radio, RadioInput};
use std::io::{Read, Write};
use std::net::TcpListener;

const UI: &str = include_str!("../ui.html");

fn query_param(query: &str, key: &str) -> Option<f64> {
    for pair in query.split('&') {
        let mut it = pair.splitn(2, '=');
        if it.next() == Some(key) {
            return it.next().and_then(|v| v.parse().ok());
        }
    }
    None
}

fn handle(mut stream: std::net::TcpStream) {
    let mut buf = [0u8; 8192];
    let n = match stream.read(&mut buf) {
        Ok(n) => n,
        Err(_) => return,
    };
    let req = String::from_utf8_lossy(&buf[..n]);
    let path = req
        .lines()
        .next()
        .and_then(|l| l.split_whitespace().nth(1))
        .unwrap_or("/")
        .to_string();
    let (content_type, body) = if let Some(q) = path.strip_prefix("/api/radio?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = RadioInput::default();
        let inp = RadioInput {
            array: g("array", d.array as f64) as usize,
            sky: g("sky", d.sky as f64) as usize,
            sep_beams: g("sep", d.sep_beams),
            hours: g("hours", d.hours),
            dec_deg: g("dec", d.dec_deg),
            lat_deg: g("lat", d.lat_deg),
            freq_ghz: g("freq", d.freq_ghz),
            baseline_km: g("base", d.baseline_km),
            robust: g("robust", d.robust),
            taper: g("taper", d.taper),
            clean_iter: g("iter", d.clean_iter),
            clean_gain: g("gain", d.clean_gain),
            phase_err_deg: g("phase", d.phase_err_deg),
            amp_err_pct: g("amp", d.amp_err_pct),
            sefd_jy: g("sefd", d.sefd_jy),
            bw_mhz: g("bw", d.bw_mhz),
            missing_frac: g("missing", d.missing_frac),
            dl_beams: g("dl", d.dl_beams),
            seed: g("seed", d.seed),
            selfcal_rounds: g("selfcal", d.selfcal_rounds),
            selfcal_amp: g("scamp", d.selfcal_amp),
            solint_steps: g("solint", d.solint_steps),
            clean_mode: g("msclean", d.clean_mode),
            nchan: g("nchan", d.nchan),
            bw_frac: g("bwfrac", d.bw_frac),
            field_deg: g("field", d.field_deg),
            w_correct: g("wcorr", d.w_correct),
            rm_global: g("rm", d.rm_global),
            pol_scale: g("polscale", d.pol_scale),
            leakage_pct: g("leak", d.leakage_pct),
            pb_beams: g("pb", d.pb_beams),
            pointing_pct: g("pointing", d.pointing_pct),
            a_correct: g("acorr", d.a_correct),
            pb_correct: g("pbcorr", d.pb_correct),
            mosaic_side: g("moside", d.mosaic_side),
            mosaic_spacing: g("mospacing", d.mosaic_spacing),
            iono_deg: g("iono", d.iono_deg),
            iono_correct: g("ionocorr", d.iono_correct),
            rfi_level: g("rfi", d.rfi_level),
            rfi_flag: g("rfiflag", d.rfi_flag),
            rfi_thresh: g("rfithresh", d.rfi_thresh),
            feather: g("feather", d.feather),
            tp_beam: g("tpbeam", d.tp_beam),
            bp_pct: g("bp", d.bp_pct),
            delay_ns: g("delay", d.delay_ns),
            bp_cal: g("bpcal", d.bp_cal),
        };
        ("application/json", flat_to_json(&flatten_radio(&simulate_radio(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/ligo?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = LigoInput::default();
        let inp = LigoInput {
            arm_km: g("arm", d.arm_km),
            power_w: g("power", d.power_w),
            mirror_kg: g("mass", d.mirror_kg),
            temp_k: g("temp", d.temp_k),
            coating_loss: g("coat", d.coating_loss),
            seismic_iso: g("seis", d.seismic_iso),
            m1: g("m1", d.m1),
            m2: g("m2", d.m2),
            spin1: g("spin1", d.spin1),
            spin2: g("spin2", d.spin2),
            distance_mpc: g("dist", d.distance_mpc),
            squeeze_db: g("sqdb", d.squeeze_db),
            squeeze_mode: g("sqmode", d.squeeze_mode),
            squeeze_loss_pct: g("sqloss", d.squeeze_loss_pct),
            network: g("net", d.network),
            vk_early: g("vk", d.vk_early),
            src_lat: g("srclat", d.src_lat),
            src_lon: g("srclon", d.src_lon),
            psi_deg: g("psi", d.psi_deg),
            iota_deg: g("iota", d.iota_deg),
            omega_log10: g("omega", d.omega_log10),
            stoch_years: g("stochy", d.stoch_years),
            stoch_pair: g("pair", d.stoch_pair),
            mf_ratio: g("mfratio", d.mf_ratio),
            mf_inject: g("mfinject", d.mf_inject),
            bank_n: g("bank", d.bank_n),
            burst_amp: g("burstamp", d.burst_amp),
            burst_f0: g("burstf0", d.burst_f0),
            burst_q: g("burstq", d.burst_q),
        };
        ("application/json", flat_to_json(&flatten_ligo(&simulate_ligo(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/pulsar?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = PulsarInput::default();
        let inp = PulsarInput {
            period_ms: g("period", d.period_ms), dm: g("dm", d.dm),
            duty_pct: g("duty", d.duty_pct), freq_ghz: g("freq", d.freq_ghz),
            bw_mhz: g("bw", d.bw_mhz), gate: g("gate", d.gate),
            dedisperse: g("dedisp", d.dedisperse), seed: 42,
        };
        ("application/json", flat_to_json(&flatten_pulsar(&simulate_pulsar(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/eor?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = EorInput::default();
        let inp = EorInput {
            redshift: g("z", d.redshift), bw_mhz: g("bw", d.bw_mhz),
            hours: g("hours", d.hours), fg_level: g("fg", d.fg_level),
            buffer: g("buffer", d.buffer), subtract: g("subtract", d.subtract),
            eor_amp: g("amp", d.eor_amp),
        };
        ("application/json", flat_to_json(&flatten_eor(&simulate_eor(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/vlbi?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = VlbiInput::default();
        let inp = VlbiInput {
            snr_vis: g("snr", d.snr_vis), delay_ns: g("delay", d.delay_ns),
            rate_mhz: g("rate", d.rate_mhz), bw_mhz: g("bw", d.bw_mhz),
            tint_s: g("tint", d.tint_s), target_ratio: g("ratio", d.target_ratio),
            cycle_min: g("cycle", d.cycle_min), coh_min: g("coh", d.coh_min),
            seed: 42,
        };
        ("application/json", flat_to_json(&flatten_vlbi(&simulate_vlbi(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/line?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::line::LineInput::default();
        let inp = interferometer::line::LineInput {
            vmax: g("vmax", d.vmax), incl_deg: g("incl", d.incl_deg),
            vsys: g("vsys", d.vsys), sigma_v: g("sigmav", d.sigma_v),
            noise: g("noise", d.noise), seed: 42,
        };
        ("application/json", flat_to_json(&interferometer::line::flat_line(
            &interferometer::line::simulate_line(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/solar?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::solar::SolarInput::default();
        let inp = interferometer::solar::SolarInput {
            shock_kms: g("shock", d.shock_kms), start_r: g("startr", d.start_r),
            harmonic: g("harmonic", d.harmonic), noise: g("noise", d.noise),
            seed: 42,
        };
        ("application/json", flat_to_json(&interferometer::solar::flat_solar(
            &interferometer::solar::simulate_solar(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/frb?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::frb::FrbInput::default();
        let inp = interferometer::frb::FrbInput {
            dm: g("dm", d.dm), width_ms: g("width", d.width_ms),
            scatter_ms: g("scatter", d.scatter_ms),
            freq_ghz: g("freq", d.freq_ghz), bw_mhz: g("bw", d.bw_mhz),
            dedisperse: g("dedisp", d.dedisperse), seed: 42 };
        ("application/json", flat_to_json(&interferometer::frb::flat_frb(
            &interferometer::frb::simulate_frb(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/cmb?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::cmb::CmbInput::default();
        let inp = interferometer::cmb::CmbInput {
            y: g("y", d.y), te_kev: g("te", d.te_kev),
            omega_b: g("omegab", d.omega_b) };
        ("application/json", flat_to_json(&interferometer::cmb::flat_cmb(
            &interferometer::cmb::simulate_cmb(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/pta?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::pta::PtaInput::default();
        let inp = interferometer::pta::PtaInput {
            n_pulsar: g("n", d.n_pulsar), a_gwb: g("a", d.a_gwb),
            years: g("years", d.years), noise_ns: g("noise", d.noise_ns),
            seed: 42 };
        ("application/json", flat_to_json(&interferometer::pta::flat_pta(
            &interferometer::pta::simulate_pta(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/maser?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::maser::MaserInput::default();
        let inp = interferometer::maser::MaserInput {
            tau: g("tau", d.tau), b_mg: g("b", d.b_mg), v_sys: g("vsys", d.v_sys) };
        ("application/json", flat_to_json(&interferometer::maser::flat_maser(
            &interferometer::maser::simulate_maser(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/shower?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::shower::ShowerInput::default();
        let inp = interferometer::shower::ShowerInput {
            log_e: g("loge", d.log_e), zenith_deg: g("zenith", d.zenith_deg),
            xmax: g("xmax", d.xmax), b_angle_deg: g("bangle", d.b_angle_deg) };
        ("application/json", flat_to_json(&interferometer::shower::flat_shower(
            &interferometer::shower::simulate_shower(&inp))))
    } else if let Some(q) = path.strip_prefix("/api/lisa?") {
        let g = |k: &str, d: f64| query_param(q, k).unwrap_or(d);
        let d = interferometer::lisa::LisaInput::default();
        let inp = interferometer::lisa::LisaInput {
            m1: g("m1", d.m1), m2: g("m2", d.m2), z: g("z", d.z),
            years: g("years", d.years),
            spin1: g("spin1", d.spin1), spin2: g("spin2", d.spin2) };
        ("application/json", flat_to_json(&interferometer::lisa::flat_lisa(
            &interferometer::lisa::simulate_lisa(&inp))))
    } else if path == "/" || path.starts_with("/index") {
        ("text/html; charset=utf-8", UI.to_string())
    } else {
        ("text/plain", "not found".to_string())
    };
    let status = if body == "not found" { "404 Not Found" } else { "200 OK" };
    let resp = format!(
        "HTTP/1.1 {status}\r\nContent-Type: {content_type}\r\nContent-Length: {}\r\nCache-Control: no-store\r\nConnection: close\r\n\r\n{}",
        body.len(),
        body
    );
    let _ = stream.write_all(resp.as_bytes());
}

fn open_browser(url: &str) {
    #[cfg(target_os = "windows")]
    {
        let _ = std::process::Command::new("cmd")
            .args(["/C", "start", "", url])
            .spawn();
    }
    #[cfg(target_os = "macos")]
    {
        let _ = std::process::Command::new("open").arg(url).spawn();
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        let _ = std::process::Command::new("xdg-open").arg(url).spawn();
    }
}

fn main() {
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind 127.0.0.1");
    let port = listener.local_addr().unwrap().port();
    let url = format!("http://127.0.0.1:{port}/");
    println!("Interferometer lab running at {url}");
    println!("Close this window to stop it.");
    open_browser(&url);
    for stream in listener.incoming() {
        if let Ok(s) = stream {
            std::thread::spawn(move || handle(s));
        }
    }
}
