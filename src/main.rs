// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]
#![deny(unsafe_code)]

use std::fs;
use std::path::PathBuf;

use clap::Parser;
use pelagic_globe::air_sea::{compute_air_sea_ekman_report, evaluate_point_air_sea};
use pelagic_globe::app::{render_headless_screenshot, PelagicGlobeApp};
use pelagic_globe::coastlines::WorldLandMask;
use pelagic_globe::currents::{
    compute_current_enso_budget, compute_lagrangian_ensemble_report, trace_lagrangian_drifter,
    MAJOR_CURRENTS,
};
use pelagic_globe::enso::{
    build_enso_comparative_digest, compute_enso_basin_diagnostic,
    equatorial_20c_isotherm_depth_historical_m, export_oni_csv, EnsoPhase, ENSO_PRESETS, SEASONS,
};
use pelagic_globe::globe_wgsl::build_spilhaus_globe_mesh;
use pelagic_globe::icon::app_egui_icon;
use pelagic_globe::kinematics::{compute_surface_kinematics_report, evaluate_point_kinematics};
use pelagic_globe::thermodynamics::{
    compute_basin_thermodynamics_report, evaluate_point_thermodynamics,
};
use pelagic_globe::raster::{
    fetch_live_noaa_erddap, load_raster_from_path, FieldSource, SatelliteRasterGrid,
};
use pelagic_globe::spectral::compute_enso_climatology_report;
use pelagic_globe::spilhaus::{
    lonlat_to_spilhaus_norm, sample_boundary_seam, spilhaus_norm_to_lonlat, SPILHAUS_LAT0_DEG,
    SPILHAUS_LON0_DEG,
};
use pelagic_globe::{export_spilhaus_svg, SimulationSnapshot};

#[cfg(windows)]
#[allow(unsafe_code)]
fn attach_parent_console_if_cli_args() {
    if std::env::args_os().len() > 1 {
        unsafe {
            let _ = windows_sys::Win32::System::Console::AttachConsole(u32::MAX);
        }
    }
}

#[derive(Parser, Debug)]
#[command(name = "pelagic-globe", version, about = "3D Ocean Currents, Spilhaus World Ocean Layer & NOAA ENSO Workstation")]
struct Cli {
    /// Select an ENSO historical episode slug (e.g., super-2026, super-2015, super-1997, lanina-1973)
    #[arg(long)]
    episode: Option<String>,

    /// Override Oceanic Niño Index (ONI) value in degrees Celsius
    #[arg(long, allow_hyphen_values = true)]
    oni: Option<f64>,

    /// Run headless mathematical & simulation self-tests and exit
    #[arg(long)]
    self_test: bool,

    /// Project a single `lon,lat` coordinate into Spilhaus normalized & raw space
    #[arg(long, allow_hyphen_values = true)]
    project_coord: Option<String>,

    /// Export embedded 1950–2026 NOAA CPC ERSSTv6 ONI table to CSV and exit
    #[arg(long)]
    dump_oni_csv: Option<PathBuf>,

    /// Export Niño-3.4 / thermocline comparative digest across historical ENSO events to CSV and exit
    #[arg(long)]
    dump_enso_digest_csv: Option<PathBuf>,

    /// Export Niño-3.4 / thermocline comparative digest across historical ENSO events to JSON and exit
    #[arg(long)]
    dump_enso_digest_json: Option<PathBuf>,

    /// Export 14-current ENSO velocity modulation & specific EKE budget to CSV and exit
    #[arg(long)]
    dump_currents_csv: Option<PathBuf>,

    /// Export 14-current ENSO velocity modulation & specific EKE budget to JSON and exit
    #[arg(long)]
    dump_currents_json: Option<PathBuf>,

    /// Export Niño 1+2/3/3.4/4, Trans-Niño Index (TNI) & thermocline slope JSON and exit
    #[arg(long)]
    dump_basin_diagnostic_json: Option<PathBuf>,

    /// Trace a spherical RK4 Lagrangian surface drifter from `lon,lat` and print JSON summary
    #[arg(long, allow_hyphen_values = true)]
    trace_drifter: Option<String>,

    /// Drift integration duration in days for --trace-drifter / --dump-drifter-* (default: 60.0)
    #[arg(long, default_value_t = 60.0)]
    drift_days: f64,

    /// Export 13-surface-current RK4 Lagrangian ENSO dispersion ensemble to CSV and exit
    #[arg(long)]
    dump_drifter_csv: Option<PathBuf>,

    /// Export 13-surface-current RK4 Lagrangian ENSO dispersion ensemble to JSON and exit
    #[arg(long)]
    dump_drifter_json: Option<PathBuf>,

    /// Export 1950–2026 NOAA CPC ONI spectral periodogram, AR(1) red-noise ratio & climatology JSON and exit
    #[arg(long)]
    dump_enso_climatology_json: Option<PathBuf>,

    /// Export 1950–2026 NOAA CPC official El Niño / La Niña episode catalog CSV and exit
    #[arg(long)]
    dump_enso_episodes_csv: Option<PathBuf>,

    /// Evaluate spherical relative vorticity, divergence, Okubo–Weiss W & Rossby number at `lon,lat`
    #[arg(long, allow_hyphen_values = true)]
    kinematics_at: Option<String>,

    /// Export 13-surface-current Okubo–Weiss vorticity/strain & Equatorial Pacific divergence JSON and exit
    #[arg(long)]
    dump_kinematics_json: Option<PathBuf>,

    /// Export 13-surface-current Okubo–Weiss vorticity/strain kinematics audit CSV and exit
    #[arg(long)]
    dump_kinematics_csv: Option<PathBuf>,

    /// Evaluate point upper-ocean heat content (0-300 m OHC), TCHP (>26°C) & baroclinic c1 at `lon,lat`
    #[arg(long, allow_hyphen_values = true)]
    ohc_at: Option<String>,

    /// Export Tropical Pacific WWV, OHC_300, Kelvin/Rossby wave transit & Bjerknes coupling JSON and exit
    #[arg(long)]
    dump_thermodynamics_json: Option<PathBuf>,

    /// Export Tropical Pacific WWV, OHC_300, Kelvin/Rossby wave transit & Bjerknes coupling CSV and exit
    #[arg(long)]
    dump_thermodynamics_csv: Option<PathBuf>,

    /// Evaluate surface wind stress, Ekman pumping/depth & COARE bulk air-sea heat fluxes at `lon,lat`
    #[arg(long, allow_hyphen_values = true)]
    air_sea_at: Option<String>,

    /// Export global EBUS Bakun Upwelling Index, Equatorial Ekman pumping, Sverdrup gyres & air-sea heat flux JSON and exit
    #[arg(long)]
    dump_air_sea_json: Option<PathBuf>,

    /// Export global EBUS Bakun Upwelling Index, Equatorial Ekman pumping & air-sea heat flux CSV and exit
    #[arg(long)]
    dump_air_sea_csv: Option<PathBuf>,

    /// Export a standalone conformal Spilhaus World Ocean SVG layer for the active ONI state
    #[arg(long)]
    export_spilhaus_svg: Option<PathBuf>,

    /// Fetch live NOAA CoastWatch ERDDAP OISST v2.1 + NESDIS currents for YYYY-MM-DD or 'last'
    #[arg(long)]
    fetch_erddap: Option<String>,

    /// Grid stride for ERDDAP requests (4 = 1.0 deg, 8 = 2.0 deg)
    #[arg(long, default_value_t = 8)]
    erddap_stride: usize,

    /// Import a local ERDDAP .json, .csv, or equirectangular .png/.jpg satellite raster
    #[arg(long)]
    import_raster: Option<PathBuf>,

    /// Render an offscreen 1600x1000 RGBA PNG screenshot without opening a GUI window
    #[arg(long)]
    headless_screenshot: Option<PathBuf>,

    /// Select view mode (1=3D Globe 1997 El Nino, 2=2D World Map 2015 El Nino, 3=Spilhaus 1973 La Nina)
    #[arg(long, default_value_t = 1)]
    screenshot_view: u8,
}

fn main() -> eframe::Result<()> {
    #[cfg(windows)]
    attach_parent_console_if_cli_args();

    let cli = Cli::parse();

    if let Some(out_path) = &cli.headless_screenshot {
        if let Err(err) = render_headless_screenshot(out_path, cli.screenshot_view) {
            eprintln!("Headless screenshot error: {err}");
            std::process::exit(1);
        }
        println!(
            "Rendered offscreen 1600x1000 screenshot (view {}) -> {}",
            cli.screenshot_view,
            out_path.display()
        );
        return Ok(());
    }

    let mut snapshot = SimulationSnapshot::default();
    let mut loaded_raster: Option<SatelliteRasterGrid> = None;

    if let Some(slug) = &cli.episode {
        if let Some(preset) = ENSO_PRESETS.iter().find(|p| p.slug == slug) {
            snapshot.year = preset.year;
            snapshot.season_index = preset.season_index;
            snapshot.oni_celsius = preset.oni;
        }
    }
    if let Some(oni) = cli.oni {
        snapshot.oni_celsius = oni;
    }

    if let Some(coord) = &cli.project_coord {
        let parts: Vec<&str> = coord.split(',').collect();
        if parts.len() == 2 {
            let lon: f64 = parts[0].trim().parse().unwrap_or(0.0);
            let lat: f64 = parts[1].trim().parse().unwrap_or(0.0);
            let (u, v) = lonlat_to_spilhaus_norm(lon, lat);
            let (rlon, rlat) = spilhaus_norm_to_lonlat(u, v);
            println!(
                "Input ({lon:.4}°, {lat:.4}°) -> Spilhaus norm ({u:+.6}, {v:+.6}) -> Inverse ({rlon:.4}°, {rlat:.4}°)"
            );
        }
        return Ok(());
    }

    if let Some(path) = &cli.dump_oni_csv {
        if let Err(err) = fs::write(path, export_oni_csv()) {
            eprintln!("Failed to write ONI CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!("Wrote 1950-2026 NOAA CPC ONI CSV to {}", path.display());
        return Ok(());
    }

    if let Some(path) = &cli.dump_enso_digest_csv {
        let digest = build_enso_comparative_digest();
        if let Err(err) = fs::write(path, digest.to_csv()) {
            eprintln!("Failed to write ENSO digest CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!("Wrote ENSO comparative digest CSV to {}", path.display());
        return Ok(());
    }

    if let Some(path) = &cli.dump_enso_digest_json {
        let digest = build_enso_comparative_digest();
        match digest.to_json_pretty() {
            Ok(json) => {
                if let Err(err) = fs::write(path, json) {
                    eprintln!("Failed to write ENSO digest JSON {}: {err}", path.display());
                    std::process::exit(1);
                }
            }
            Err(err) => {
                eprintln!("Failed to serialize ENSO digest JSON: {err}");
                std::process::exit(1);
            }
        }
        println!("Wrote ENSO comparative digest JSON to {}", path.display());
        return Ok(());
    }

    if let Some(path) = &cli.dump_currents_csv {
        let budget = compute_current_enso_budget(snapshot.oni_celsius);
        if let Err(err) = fs::write(path, budget.to_csv()) {
            eprintln!("Failed to write currents budget CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!("Wrote 14-current ENSO & EKE budget CSV to {}", path.display());
        return Ok(());
    }

    if let Some(path) = &cli.dump_currents_json {
        let budget = compute_current_enso_budget(snapshot.oni_celsius);
        match budget.to_json_pretty() {
            Ok(json) => {
                if let Err(err) = fs::write(path, json) {
                    eprintln!("Failed to write currents budget JSON {}: {err}", path.display());
                    std::process::exit(1);
                }
            }
            Err(err) => {
                eprintln!("Failed to serialize currents budget JSON: {err}");
                std::process::exit(1);
            }
        }
        println!("Wrote 14-current ENSO & EKE budget JSON to {}", path.display());
        return Ok(());
    }

    if let Some(path) = &cli.dump_basin_diagnostic_json {
        let diag = compute_enso_basin_diagnostic(
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
        );
        match serde_json::to_string_pretty(&diag) {
            Ok(json) => {
                if let Err(err) = fs::write(path, json) {
                    eprintln!("Failed to write basin diagnostic JSON {}: {err}", path.display());
                    std::process::exit(1);
                }
            }
            Err(err) => {
                eprintln!("Failed to serialize basin diagnostic JSON: {err}");
                std::process::exit(1);
            }
        }
        println!("Wrote Niño 1+2/3/3.4/4 & TNI diagnostic JSON to {}", path.display());
        return Ok(());
    }

    if let Some(coord) = &cli.trace_drifter {
        let parts: Vec<&str> = coord.split(',').collect();
        if parts.len() != 2 {
            eprintln!("Invalid --trace-drifter '{coord}' (expected lon,lat)");
            std::process::exit(1);
        }
        let lon: f64 = parts[0].trim().parse().unwrap_or(0.0);
        let lat: f64 = parts[1].trim().parse().unwrap_or(0.0);
        let mask = WorldLandMask::build();
        let rep = trace_lagrangian_drifter(
            "cli_drifter",
            lon,
            lat,
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
            cli.drift_days,
            6.0,
            &mask,
        );
        match serde_json::to_string_pretty(&rep) {
            Ok(json) => println!("{json}"),
            Err(err) => {
                eprintln!("Failed to serialize drifter report: {err}");
                std::process::exit(1);
            }
        }
        return Ok(());
    }

    if let Some(path) = &cli.dump_drifter_csv {
        let rep = compute_lagrangian_ensemble_report(
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
            cli.drift_days,
            6.0,
        );
        if let Err(err) = fs::write(path, rep.to_csv()) {
            eprintln!("Failed to write drifter ensemble CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote {}-day Lagrangian drifter ensemble CSV to {}",
            rep.requested_days,
            path.display()
        );
        return Ok(());
    }

    if let Some(path) = &cli.dump_drifter_json {
        let rep = compute_lagrangian_ensemble_report(
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
            cli.drift_days,
            6.0,
        );
        match rep.to_json_pretty() {
            Ok(json) => {
                if let Err(err) = fs::write(path, json) {
                    eprintln!("Failed to write drifter ensemble JSON {}: {err}", path.display());
                    std::process::exit(1);
                }
            }
            Err(err) => {
                eprintln!("Failed to serialize drifter ensemble JSON: {err}");
                std::process::exit(1);
            }
        }
        println!(
            "Wrote {}-day Lagrangian drifter ensemble JSON to {}",
            rep.requested_days,
            path.display()
        );
        return Ok(());
    }

    if let Some(path) = &cli.dump_enso_climatology_json {
        let rep = compute_enso_climatology_report();
        match rep.to_json_pretty() {
            Ok(json) => {
                if let Err(err) = fs::write(path, json) {
                    eprintln!("Failed to write ENSO climatology JSON {}: {err}", path.display());
                    std::process::exit(1);
                }
            }
            Err(err) => {
                eprintln!("Failed to serialize ENSO climatology JSON: {err}");
                std::process::exit(1);
            }
        }
        println!(
            "Wrote 1950-2026 ENSO spectral climatology JSON (T_peak={:.2} yr, {} episodes) to {}",
            rep.dominant_period_years,
            rep.episodes.len(),
            path.display()
        );
        return Ok(());
    }

    if let Some(path) = &cli.dump_enso_episodes_csv {
        let rep = compute_enso_climatology_report();
        if let Err(err) = fs::write(path, rep.episodes_to_csv()) {
            eprintln!("Failed to write ENSO episodes CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote 1950-2026 NOAA CPC ENSO episode catalog CSV ({} episodes) to {}",
            rep.episodes.len(),
            path.display()
        );
        return Ok(());
    }

    if let Some(coord_str) = &cli.kinematics_at {
        let parts: Vec<&str> = coord_str.split(',').collect();
        if parts.len() != 2 {
            eprintln!("Invalid --kinematics-at '{coord_str}'; expected 'lon,lat'");
            std::process::exit(1);
        }
        let lon: f64 = parts[0].trim().parse().unwrap_or(0.0);
        let lat: f64 = parts[1].trim().parse().unwrap_or(0.0);
        let pt = evaluate_point_kinematics(lon, lat, snapshot.oni_celsius);
        match serde_json::to_string_pretty(&pt) {
            Ok(json) => println!("{json}"),
            Err(err) => {
                eprintln!("Failed to serialize point kinematics JSON: {err}");
                std::process::exit(1);
            }
        }
        return Ok(());
    }

    if let Some(path) = &cli.dump_kinematics_json {
        let rep = compute_surface_kinematics_report(snapshot.oni_celsius);
        let json = match serde_json::to_string_pretty(&rep) {
            Ok(j) => j,
            Err(err) => {
                eprintln!("Failed to serialize kinematics JSON: {err}");
                std::process::exit(1);
            }
        };
        if let Err(err) = fs::write(path, json) {
            eprintln!("Failed to write kinematics JSON {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote 13-current Okubo-Weiss kinematics JSON (ONI {:+.1} C, vort={}, strain={}) to {}",
            rep.oni_celsius,
            rep.vorticity_dominated_count,
            rep.strain_dominated_count,
            path.display()
        );
        return Ok(());
    }

    if let Some(path) = &cli.dump_kinematics_csv {
        let rep = compute_surface_kinematics_report(snapshot.oni_celsius);
        if let Err(err) = fs::write(path, rep.to_csv()) {
            eprintln!("Failed to write kinematics CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote 13-current Okubo-Weiss kinematics CSV (ONI {:+.1} C) to {}",
            rep.oni_celsius,
            path.display()
        );
        return Ok(());
    }

    if let Some(coord_str) = &cli.ohc_at {
        let parts: Vec<&str> = coord_str.split(',').collect();
        if parts.len() != 2 {
            eprintln!("Invalid --ohc-at '{coord_str}'; expected 'lon,lat'");
            std::process::exit(1);
        }
        let lon: f64 = parts[0].trim().parse().unwrap_or(0.0);
        let lat: f64 = parts[1].trim().parse().unwrap_or(0.0);
        let pt = evaluate_point_thermodynamics(
            lon,
            lat,
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
        );
        match serde_json::to_string_pretty(&pt) {
            Ok(json) => println!("{json}"),
            Err(err) => {
                eprintln!("Failed to serialize point thermodynamics JSON: {err}");
                std::process::exit(1);
            }
        }
        return Ok(());
    }

    if let Some(path) = &cli.dump_thermodynamics_json {
        let rep = compute_basin_thermodynamics_report(
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
        );
        let json = match serde_json::to_string_pretty(&rep) {
            Ok(j) => j,
            Err(err) => {
                eprintln!("Failed to serialize thermodynamics JSON: {err}");
                std::process::exit(1);
            }
        };
        if let Err(err) = fs::write(path, json) {
            eprintln!("Failed to write thermodynamics JSON {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote Tropical Pacific WWV/OHC & Kelvin-wave thermodynamics JSON (WWV={:.2}e14 m^3, c1={:.2} m/s) to {}",
            rep.active_state.wwv_total_1e14_m3,
            rep.active_state.baroclinic_c1_m_s,
            path.display()
        );
        return Ok(());
    }

    if let Some(path) = &cli.dump_thermodynamics_csv {
        let rep = compute_basin_thermodynamics_report(
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
        );
        if let Err(err) = fs::write(path, rep.to_csv()) {
            eprintln!("Failed to write thermodynamics CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote Tropical Pacific WWV/OHC & Kelvin-wave thermodynamics CSV (ONI {:+.1} C) to {}",
            rep.active_state.oni_celsius,
            path.display()
        );
        return Ok(());
    }

    if let Some(coord_str) = &cli.air_sea_at {
        let parts: Vec<&str> = coord_str.split(',').collect();
        if parts.len() != 2 {
            eprintln!("Invalid --air-sea-at '{coord_str}'; expected 'lon,lat'");
            std::process::exit(1);
        }
        let lon: f64 = parts[0].trim().parse().unwrap_or(0.0);
        let lat: f64 = parts[1].trim().parse().unwrap_or(0.0);
        let pt = evaluate_point_air_sea(
            lon,
            lat,
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
        );
        match serde_json::to_string_pretty(&pt) {
            Ok(json) => println!("{json}"),
            Err(err) => {
                eprintln!("Failed to serialize air-sea JSON: {err}");
                std::process::exit(1);
            }
        }
        return Ok(());
    }

    if let Some(path) = &cli.dump_air_sea_json {
        let rep = compute_air_sea_ekman_report(
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
        );
        let json = match serde_json::to_string_pretty(&rep) {
            Ok(j) => j,
            Err(err) => {
                eprintln!("Failed to serialize air-sea JSON: {err}");
                std::process::exit(1);
            }
        };
        if let Err(err) = fs::write(path, json) {
            eprintln!("Failed to write air-sea JSON {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote EBUS Ekman/Bakun & Sverdrup Air-Sea JSON (EBUS CUI={:.1}, Eq w_E={:+.3} m/d) to {}",
            rep.ebus_mean_cui_m3_s_100m,
            rep.cold_tongue_ekman_pumping_m_day,
            path.display()
        );
        return Ok(());
    }

    if let Some(path) = &cli.dump_air_sea_csv {
        let rep = compute_air_sea_ekman_report(
            snapshot.year,
            snapshot.season_index,
            snapshot.oni_celsius,
        );
        if let Err(err) = fs::write(path, rep.to_csv()) {
            eprintln!("Failed to write air-sea CSV {}: {err}", path.display());
            std::process::exit(1);
        }
        println!(
            "Wrote EBUS Ekman/Bakun & Air-Sea CSV (ONI {:+.1} C) to {}",
            rep.oni_celsius,
            path.display()
        );
        return Ok(());
    }

    if let Some(path) = &cli.export_spilhaus_svg {
        if let Err(err) = fs::write(
            path,
            export_spilhaus_svg(snapshot.year, snapshot.season_index, snapshot.oni_celsius),
        ) {
            eprintln!("Failed to write Spilhaus SVG {}: {err}", path.display());
            std::process::exit(1);
        }
        println!("Wrote conformal Spilhaus SVG layer to {}", path.display());
        return Ok(());
    }

    if let Some(date_str) = &cli.fetch_erddap {
        let grid = match fetch_live_noaa_erddap(date_str, cli.erddap_stride) {
            Ok(g) => g,
            Err(err) => {
                eprintln!("NOAA ERDDAP fetch failed: {err}");
                std::process::exit(1);
            }
        };
        println!(
            "Fetched {} ({}x{}, {} valid ocean cells, timestamp={})",
            grid.source_label,
            grid.width,
            grid.height,
            grid.valid_cell_count(),
            grid.timestamp_utc
        );
        snapshot.field_source = FieldSource::SatelliteRaster;
        snapshot.erddap_stride = cli.erddap_stride;
        loaded_raster = Some(grid);
    }

    if let Some(raster_path) = &cli.import_raster {
        let grid = match load_raster_from_path(raster_path) {
            Ok(g) => g,
            Err(err) => {
                eprintln!("Failed to load local raster {}: {err}", raster_path.display());
                std::process::exit(1);
            }
        };
        println!(
            "Imported local raster {} ({}x{}, {} valid cells)",
            grid.source_label,
            grid.width,
            grid.height,
            grid.valid_cell_count()
        );
        snapshot.field_source = FieldSource::SatelliteRaster;
        loaded_raster = Some(grid);
    }

    if cli.self_test {
        let (u0, v0) = lonlat_to_spilhaus_norm(SPILHAUS_LON0_DEG, SPILHAUS_LAT0_DEG);
        let seam = sample_boundary_seam(32);
        let (verts, idx) = build_spilhaus_globe_mesh(64, snapshot.oni_celsius);
        let d_east = equatorial_20c_isotherm_depth_historical_m(275.0, snapshot.year, snapshot.oni_celsius);
        println!("=== PelagicGlobe v1.1.0 Self-Test ===");
        println!("Origin (66.95E, 49.56S) -> Spilhaus ({u0:+.8}, {v0:+.8})");
        println!("Seam vertices: {}, 3D morph mesh: {} verts / {} tris", seam.len(), verts.len(), idx.len() / 3);
        println!(
            "Episode {} {} | Active ONI: {:+.1} C ({}) | Eastern Pacific 20C isotherm: {d_east:.1} m",
            snapshot.year,
            SEASONS[snapshot.season_index.min(11)],
            snapshot.oni_celsius,
            EnsoPhase::from_oni(snapshot.oni_celsius).label()
        );
        println!("Verified currents loaded: {}", MAJOR_CURRENTS.len());
        return Ok(());
    }

    let native_options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_inner_size([1360.0, 840.0])
            .with_icon(app_egui_icon())
            .with_title("PelagicGlobe v1.1.0 — 3D Ocean Currents, Spilhaus Layer & NOAA ENSO Workstation"),
        ..Default::default()
    };

    eframe::run_native(
        "PelagicGlobe",
        native_options,
        Box::new(move |_cc| Ok(Box::new(PelagicGlobeApp::new_with_raster(snapshot, loaded_raster)))),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cli_parses_headless_screenshot_and_view() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--headless-screenshot",
            "validation/headless_screenshot_3.png",
            "--screenshot-view",
            "3",
        ])
        .expect("clap parses headless screenshot arguments");
        assert_eq!(
            parsed.headless_screenshot,
            Some(PathBuf::from("validation/headless_screenshot_3.png"))
        );
        assert_eq!(parsed.screenshot_view, 3);
    }

    #[test]
    fn cli_parses_enso_digest_export_flags() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--dump-enso-digest-csv",
            "exports/enso_digest.csv",
            "--dump-enso-digest-json",
            "exports/enso_digest.json",
        ])
        .expect("clap parses ENSO digest flags");
        assert_eq!(
            parsed.dump_enso_digest_csv,
            Some(PathBuf::from("exports/enso_digest.csv"))
        );
        assert_eq!(
            parsed.dump_enso_digest_json,
            Some(PathBuf::from("exports/enso_digest.json"))
        );
    }

    #[test]
    fn cli_parses_episode_and_negative_oni() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--episode",
            "lanina-1973",
            "--oni=-2.0",
        ])
        .expect("clap parses episode and negative ONI");
        assert_eq!(parsed.episode.as_deref(), Some("lanina-1973"));
        assert_eq!(parsed.oni, Some(-2.0));
    }

    #[test]
    fn cli_parses_currents_and_basin_diagnostic_export_flags() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--episode",
            "modoki-2009",
            "--dump-currents-csv",
            "exports/currents.csv",
            "--dump-currents-json",
            "exports/currents.json",
            "--dump-basin-diagnostic-json",
            "exports/basin.json",
        ])
        .expect("clap parses current & basin diagnostic export flags");
        assert_eq!(
            parsed.dump_currents_csv,
            Some(PathBuf::from("exports/currents.csv"))
        );
        assert_eq!(
            parsed.dump_currents_json,
            Some(PathBuf::from("exports/currents.json"))
        );
        assert_eq!(
            parsed.dump_basin_diagnostic_json,
            Some(PathBuf::from("exports/basin.json"))
        );
    }

    #[test]
    fn cli_parses_lagrangian_drifter_flags() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--episode",
            "super-1997",
            "--trace-drifter=-145.0,-2.5",
            "--drift-days",
            "45",
            "--dump-drifter-csv",
            "exports/drifters.csv",
            "--dump-drifter-json",
            "exports/drifters.json",
        ])
        .expect("clap parses drifter flags");
        assert_eq!(parsed.trace_drifter.as_deref(), Some("-145.0,-2.5"));
        assert!((parsed.drift_days - 45.0).abs() < 1e-6);
        assert_eq!(parsed.dump_drifter_csv, Some(PathBuf::from("exports/drifters.csv")));
        assert_eq!(parsed.dump_drifter_json, Some(PathBuf::from("exports/drifters.json")));
    }

    #[test]
    fn cli_parses_enso_climatology_and_episode_flags() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--dump-enso-climatology-json",
            "exports/enso_clim.json",
            "--dump-enso-episodes-csv",
            "exports/enso_episodes.csv",
        ])
        .expect("clap parses enso climatology flags");
        assert_eq!(
            parsed.dump_enso_climatology_json,
            Some(PathBuf::from("exports/enso_clim.json"))
        );
        assert_eq!(
            parsed.dump_enso_episodes_csv,
            Some(PathBuf::from("exports/enso_episodes.csv"))
        );
    }

    #[test]
    fn cli_parses_surface_kinematics_flags() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--kinematics-at=-72.0,35.5",
            "--dump-kinematics-json",
            "exports/kinematics.json",
            "--dump-kinematics-csv",
            "exports/kinematics.csv",
        ])
        .expect("clap parses kinematics flags");
        assert_eq!(parsed.kinematics_at.as_deref(), Some("-72.0,35.5"));
        assert_eq!(
            parsed.dump_kinematics_json,
            Some(PathBuf::from("exports/kinematics.json"))
        );
        assert_eq!(
            parsed.dump_kinematics_csv,
            Some(PathBuf::from("exports/kinematics.csv"))
        );
    }

    #[test]
    fn cli_parses_thermodynamics_flags() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--ohc-at=150.0,0.0",
            "--dump-thermodynamics-json",
            "exports/thermo.json",
            "--dump-thermodynamics-csv",
            "exports/thermo.csv",
        ])
        .expect("clap parses thermodynamics flags");
        assert_eq!(parsed.ohc_at.as_deref(), Some("150.0,0.0"));
        assert_eq!(
            parsed.dump_thermodynamics_json,
            Some(PathBuf::from("exports/thermo.json"))
        );
        assert_eq!(
            parsed.dump_thermodynamics_csv,
            Some(PathBuf::from("exports/thermo.csv"))
        );
    }

    #[test]
    fn cli_parses_air_sea_ekman_flags() {
        let parsed = Cli::try_parse_from([
            "pelagic-globe",
            "--air-sea-at=-77.5,-12.5",
            "--dump-air-sea-json",
            "exports/air_sea.json",
            "--dump-air-sea-csv",
            "exports/air_sea.csv",
        ])
        .expect("clap parses air-sea ekman flags");
        assert_eq!(parsed.air_sea_at.as_deref(), Some("-77.5,-12.5"));
        assert_eq!(
            parsed.dump_air_sea_json,
            Some(PathBuf::from("exports/air_sea.json"))
        );
        assert_eq!(
            parsed.dump_air_sea_csv,
            Some(PathBuf::from("exports/air_sea.csv"))
        );
    }
}
