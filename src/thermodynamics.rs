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

//! Tropical Pacific Upper-Ocean Heat Content (`OHC`, `0–300 m`), Leipper–Volgenau
//! Tropical Cyclone Heat Potential (`TCHP` above `26°C`), Meinen–McPhaden (2000)
//! Equatorial Warm Water Volume (`WWV`, `120°E–80°W, 5°S–5°N`), 1st-Baroclinic
//! Equatorial Kelvin/Rossby Wave Phase Speed & Transit Times, and Bjerknes
//! Coupled Air-Sea Feedback Diagnostics in 100% safe Rust.

use crate::coastlines::WorldLandMask;
use crate::currents::sample_velocity_ms;
use crate::enso::{
    climatological_sst_c, equatorial_20c_isotherm_depth_m, spatial_sst_anomaly_historical,
    EnsoPhase, ENSO_PRESETS, SEASONS,
};
use serde::{Deserialize, Serialize};

const RHO0_KG_M3: f64 = 1025.0;
const CP_J_KG_K: f64 = 3985.0;
const RHO_CP: f64 = RHO0_KG_M3 * CP_J_KG_K; // 4.084625e6 J / (m^3 K)
const GRAVITY_M_S2: f64 = 9.80665;
const THERMAL_EXPANSION_K: f64 = 2.6e-4;
const EARTH_RADIUS_M: f64 = 6_371_000.0;
const EARTH_OMEGA_RAD_S: f64 = 7.292_115_9e-5;
const EQUATORIAL_BETA_M_S: f64 = (2.0 * EARTH_OMEGA_RAD_S) / EARTH_RADIUS_M; // ~2.289e-11 m^-1 s^-1
const EQ_PACIFIC_WIDTH_M: f64 = (160.0_f64 * std::f64::consts::PI / 180.0) * EARTH_RADIUS_M;
const SECONDS_PER_DAY: f64 = 86_400.0;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PointThermodynamicsDiagnostic {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub year: i32,
    pub season_label: String,
    pub oni_celsius: f64,
    pub sst_celsius: f64,
    pub sst_anomaly_celsius: f64,
    pub deep_300m_temp_celsius: f64,
    pub isotherm_20c_depth_m: f64,
    pub ohc_300m_gj_m2: f64,
    pub tchp_26c_kj_cm2: f64,
    pub reduced_gravity_m_s2: f64,
    pub baroclinic_c1_m_s: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BasinThermodynamicsRow {
    pub slug: String,
    pub title: String,
    pub year: i32,
    pub season_label: String,
    pub oni_celsius: f64,
    pub phase_label: String,
    pub wwv_total_1e14_m3: f64,
    pub wwv_west_1e14_m3: f64,
    pub wwv_east_1e14_m3: f64,
    pub wwv_anomaly_1e14_m3: f64,
    pub ohc_300m_zj: f64,
    pub ohc_anomaly_zj: f64,
    pub mean_eq_z20_m: f64,
    pub zonal_z20_tilt_we_m: f64,
    pub zonal_sst_grad_we_c: f64,
    pub mean_eq_zonal_u_ms: f64,
    pub baroclinic_c1_m_s: f64,
    pub rossby_radius_eq_km: f64,
    pub kelvin_transit_days: f64,
    pub rossby_transit_days: f64,
    pub recharge_oscillator_months: f64,
    pub bjerknes_regime: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BasinThermodynamicsReport {
    pub schema_version: String,
    pub active_state: BasinThermodynamicsRow,
    pub neutral_baseline_wwv_1e14_m3: f64,
    pub neutral_baseline_ohc_300m_zj: f64,
    pub episode_rows: Vec<BasinThermodynamicsRow>,
}

fn wrap_lon(lon: f64) -> f64 {
    let mut x = (lon + 180.0).rem_euclid(360.0) - 180.0;
    if x < -180.0 {
        x += 360.0;
    }
    x
}

fn local_z20_depth_m(lon_deg: f64, lat_deg: f64, sst_c: f64, oni_celsius: f64) -> f64 {
    let lon360 = lon_deg.rem_euclid(360.0);
    if (120.0..=280.0).contains(&lon360) && lat_deg.abs() <= 20.0 {
        let eq_d = equatorial_20c_isotherm_depth_m(lon360, oni_celsius);
        // Gentle off-equatorial subtropical gyre deepening away from equatorial upwelling ridge
        let lat_factor = 1.0 + 0.14 * ((lat_deg.abs() / 15.0).min(1.0)).powi(2);
        (eq_d * lat_factor).clamp(15.0, 260.0)
    } else if sst_c > 20.0 {
        ((sst_c - 20.0) * 16.0).clamp(10.0, 240.0)
    } else {
        0.0
    }
}

/// Integrates the upper-300 m vertical temperature profile anchored to `sst_c`, `t_deep_c`, and `z20_m`
/// returning `(ohc_300m_gj_m2, tchp_26c_kj_cm2)`.
fn integrate_column_heat(sst_c: f64, t_deep_c: f64, z20_m: f64) -> (f64, f64) {
    let n_layers = 60_usize;
    let dz = 300.0 / (n_layers as f64); // 5 m vertical grid
    let h_scale = 48.0_f64;

    // Solve z_mid so T(z20_m) = 20°C exactly whenever sst_c > 20 > t_deep_c
    let z_mid = if sst_c > 20.2 && t_deep_c < 19.8 && z20_m > 1.0 {
        let frac = ((20.0 - t_deep_c) / (sst_c - t_deep_c)).clamp(0.02, 0.98);
        let y = (1.0 - 2.0 * frac).clamp(-0.98, 0.98);
        z20_m - h_scale * y.atanh()
    } else {
        z20_m
    };

    let mut int_t_dz = 0.0_f64;
    let mut int_t26_dz = 0.0_f64;
    for k in 0..n_layers {
        let z = (k as f64 + 0.5) * dz;
        let t_z = if sst_c > 20.2 && t_deep_c < 19.8 && z20_m > 1.0 {
            let s = 0.5 * (1.0 - ((z - z_mid) / h_scale).tanh());
            t_deep_c + (sst_c - t_deep_c) * s
        } else {
            t_deep_c + (sst_c - t_deep_c) * (-z / 120.0).exp()
        };
        int_t_dz += t_z * dz;
        if t_z > 26.0 {
            int_t26_dz += (t_z - 26.0) * dz;
        }
    }

    let ohc_gj_m2 = (RHO_CP * int_t_dz) * 1e-9; // J/m^2 -> GJ/m^2
    let tchp_kj_cm2 = (RHO_CP * int_t26_dz) * 1e-7; // 1 kJ/cm^2 = 1e7 J/m^2
    (ohc_gj_m2, tchp_kj_cm2)
}

/// Evaluates point upper-ocean heat content (`0–300 m`), Leipper–Volgenau TCHP (`> 26°C`),
/// reduced gravity `g'`, and 1st-baroclinic gravity wave phase speed `c_1` at `(lon, lat)`.
pub fn evaluate_point_thermodynamics(
    lon_deg: f64,
    lat_deg: f64,
    year: i32,
    season_index: usize,
    oni_celsius: f64,
) -> PointThermodynamicsDiagnostic {
    let lon_w = wrap_lon(lon_deg);
    let lat_c = lat_deg.clamp(-85.0, 85.0);
    let s_idx = season_index.min(11);
    let clim = climatological_sst_c(lon_w, lat_c, s_idx);
    let anom = spatial_sst_anomaly_historical(lon_w, lat_c, year, s_idx, oni_celsius);
    let sst = (clim + anom).clamp(-1.9, 34.5);
    let t_deep = (8.0 + 3.0 * (-(lat_c / 35.0).powi(2)).exp()).min(sst);
    let z20 = local_z20_depth_m(lon_w, lat_c, sst, oni_celsius);

    let (ohc_gj, tchp_kj) = integrate_column_heat(sst, t_deep, z20);
    let delta_t = (sst - t_deep).max(1.0);
    let g_prime = GRAVITY_M_S2 * THERMAL_EXPANSION_K * delta_t;
    let h_eff = z20.clamp(25.0, 220.0);
    let c1 = (g_prime * h_eff).sqrt();

    PointThermodynamicsDiagnostic {
        lon_deg: lon_w,
        lat_deg: lat_c,
        year,
        season_label: SEASONS[s_idx].to_string(),
        oni_celsius,
        sst_celsius: sst,
        sst_anomaly_celsius: anom,
        deep_300m_temp_celsius: t_deep,
        isotherm_20c_depth_m: z20,
        ohc_300m_gj_m2: ohc_gj,
        tchp_26c_kj_cm2: tchp_kj,
        reduced_gravity_m_s2: g_prime,
        baroclinic_c1_m_s: c1,
    }
}

struct RawBasinIntegral {
    wwv_total_1e14_m3: f64,
    wwv_west_1e14_m3: f64,
    wwv_east_1e14_m3: f64,
    ohc_300m_zj: f64,
    mean_eq_z20_m: f64,
    zonal_z20_tilt_we_m: f64,
    zonal_sst_grad_we_c: f64,
    mean_eq_zonal_u_ms: f64,
    baroclinic_c1_m_s: f64,
}

fn integrate_eq_pacific_basin(
    mask: &WorldLandMask,
    year: i32,
    season_index: usize,
    oni_celsius: f64,
) -> RawBasinIntegral {
    let dlon_deg = 2.0_f64;
    let dlat_deg = 1.0_f64;
    let dlon_rad = dlon_deg.to_radians();
    let dlat_rad = dlat_deg.to_radians();
    let s_idx = season_index.min(11);

    let mut wwv_west_m3 = 0.0_f64;
    let mut wwv_east_m3 = 0.0_f64;
    let mut ohc_total_j = 0.0_f64;
    let mut area_total_m2 = 0.0_f64;
    let mut z20_area_sum = 0.0_f64;
    let mut sst_area_sum = 0.0_f64;
    let mut tdeep_area_sum = 0.0_f64;

    let mut wp_sst_sum = 0.0_f64;
    let mut wp_z20_sum = 0.0_f64;
    let mut wp_area = 0.0_f64;

    let mut ep_sst_sum = 0.0_f64;
    let mut ep_z20_sum = 0.0_f64;
    let mut ep_area = 0.0_f64;

    let mut u_eq_sum = 0.0_f64;
    let mut u_eq_count = 0_usize;

    // Equatorial Pacific Warm Water Volume box: 120°E–80°W (lon360 120..280), 5°S–5°N
    for ilat in 0..10 {
        let lat = -4.5 + (ilat as f64) * dlat_deg;
        let cos_lat = lat.to_radians().cos();
        let cell_area = EARTH_RADIUS_M * EARTH_RADIUS_M * cos_lat * dlon_rad * dlat_rad;
        for ilon in 0..80 {
            let lon360 = 121.0 + (ilon as f64) * dlon_deg;
            let lon = wrap_lon(lon360);
            if mask.is_land(lon, lat) {
                continue;
            }
            let clim = climatological_sst_c(lon, lat, s_idx);
            let anom = spatial_sst_anomaly_historical(lon, lat, year, s_idx, oni_celsius);
            let sst = (clim + anom).clamp(-1.9, 34.5);
            let t_deep = (8.0 + 3.0 * (-(lat / 35.0).powi(2)).exp()).min(sst);
            let z20 = local_z20_depth_m(lon, lat, sst, oni_celsius);
            let (ohc_gj_m2, _) = integrate_column_heat(sst, t_deep, z20);

            let vol_m3 = z20 * cell_area;
            if lon360 < 205.0 {
                // Western Pacific WWV: 120°E–155°W
                wwv_west_m3 += vol_m3;
            } else {
                // Eastern Pacific WWV: 155°W–80°W
                wwv_east_m3 += vol_m3;
            }
            ohc_total_j += (ohc_gj_m2 * 1e9) * cell_area;
            area_total_m2 += cell_area;
            z20_area_sum += z20 * cell_area;
            sst_area_sum += sst * cell_area;
            tdeep_area_sum += t_deep * cell_area;

            if (130.0..=170.0).contains(&lon360) {
                wp_sst_sum += sst * cell_area;
                wp_z20_sum += z20 * cell_area;
                wp_area += cell_area;
            } else if (220.0..=275.0).contains(&lon360) {
                ep_sst_sum += sst * cell_area;
                ep_z20_sum += z20 * cell_area;
                ep_area += cell_area;
            }

            if (160.0..=240.0).contains(&lon360) && lat.abs() <= 2.5 {
                let (u, _) = sample_velocity_ms(lon, lat, oni_celsius);
                u_eq_sum += u;
                u_eq_count += 1;
            }
        }
    }

    let area_safe = area_total_m2.max(1.0);
    let mean_z20 = z20_area_sum / area_safe;
    let mean_sst = sst_area_sum / area_safe;
    let mean_tdeep = tdeep_area_sum / area_safe;
    let wp_sst = wp_sst_sum / wp_area.max(1.0);
    let ep_sst = ep_sst_sum / ep_area.max(1.0);
    let wp_z20 = wp_z20_sum / wp_area.max(1.0);
    let ep_z20 = ep_z20_sum / ep_area.max(1.0);
    let mean_u = if u_eq_count > 0 {
        u_eq_sum / (u_eq_count as f64)
    } else {
        0.0
    };

    let delta_t = (mean_sst - mean_tdeep).max(2.0);
    let g_prime = GRAVITY_M_S2 * THERMAL_EXPANSION_K * delta_t;
    let c1 = (g_prime * mean_z20.clamp(40.0, 220.0)).sqrt();

    let wwv_w = wwv_west_m3 * 1e-14;
    let wwv_e = wwv_east_m3 * 1e-14;
    RawBasinIntegral {
        wwv_total_1e14_m3: wwv_w + wwv_e,
        wwv_west_1e14_m3: wwv_w,
        wwv_east_1e14_m3: wwv_e,
        ohc_300m_zj: ohc_total_j * 1e-21,
        mean_eq_z20_m: mean_z20,
        zonal_z20_tilt_we_m: wp_z20 - ep_z20,
        zonal_sst_grad_we_c: wp_sst - ep_sst,
        mean_eq_zonal_u_ms: mean_u,
        baroclinic_c1_m_s: c1,
    }
}

fn build_basin_row(
    slug: &str,
    title: &str,
    year: i32,
    season_index: usize,
    oni_celsius: f64,
    raw: &RawBasinIntegral,
    neutral: &RawBasinIntegral,
) -> BasinThermodynamicsRow {
    let s_idx = season_index.min(11);
    let c1 = raw.baroclinic_c1_m_s.max(0.5);
    let rossby_radius_eq_km = (c1 / (2.0 * EQUATORIAL_BETA_M_S)).sqrt() / 1000.0;
    let kelvin_transit_days = (EQ_PACIFIC_WIDTH_M / c1) / SECONDS_PER_DAY;
    let rossby_transit_days = 3.0 * kelvin_transit_days;
    // Jin (1997) delayed/recharge-oscillator cycle (~2 * (T_kelvin + T_rossby) scaled by coupling)
    let recharge_oscillator_months = (2.0 * (kelvin_transit_days + rossby_transit_days)) / 30.4375;

    let bjerknes_regime = if raw.zonal_z20_tilt_we_m <= 15.0 || oni_celsius >= 2.0 {
        "Bjerknes Collapse (Super El Niño)"
    } else if oni_celsius >= 0.5 {
        "Weakened Walker Trades (El Niño)"
    } else if oni_celsius <= -1.0 {
        "Hyper-Active Walker Trades (La Niña)"
    } else {
        "Balanced Walker Circulation"
    };

    BasinThermodynamicsRow {
        slug: slug.to_string(),
        title: title.to_string(),
        year,
        season_label: SEASONS[s_idx].to_string(),
        oni_celsius,
        phase_label: EnsoPhase::from_oni(oni_celsius).label().to_string(),
        wwv_total_1e14_m3: raw.wwv_total_1e14_m3,
        wwv_west_1e14_m3: raw.wwv_west_1e14_m3,
        wwv_east_1e14_m3: raw.wwv_east_1e14_m3,
        wwv_anomaly_1e14_m3: raw.wwv_total_1e14_m3 - neutral.wwv_total_1e14_m3,
        ohc_300m_zj: raw.ohc_300m_zj,
        ohc_anomaly_zj: raw.ohc_300m_zj - neutral.ohc_300m_zj,
        mean_eq_z20_m: raw.mean_eq_z20_m,
        zonal_z20_tilt_we_m: raw.zonal_z20_tilt_we_m,
        zonal_sst_grad_we_c: raw.zonal_sst_grad_we_c,
        mean_eq_zonal_u_ms: raw.mean_eq_zonal_u_ms,
        baroclinic_c1_m_s: c1,
        rossby_radius_eq_km,
        kelvin_transit_days,
        rossby_transit_days,
        recharge_oscillator_months,
        bjerknes_regime: bjerknes_regime.to_string(),
    }
}

/// Computes the complete Equatorial Pacific Warm Water Volume (`WWV`), Upper-Ocean Heat Content
/// (`OHC_300`), 1st-baroclinic Kelvin/Rossby wave transit, and Bjerknes feedback report for the
/// active `(year, season_index, oni_celsius)` state alongside all 11 historical ENSO presets.
pub fn compute_basin_thermodynamics_report(
    year: i32,
    season_index: usize,
    oni_celsius: f64,
) -> BasinThermodynamicsReport {
    let mask = WorldLandMask::build();
    let neutral = integrate_eq_pacific_basin(&mask, 1990, 0, 0.0);
    let active_raw = integrate_eq_pacific_basin(&mask, year, season_index, oni_celsius);
    let active_state = build_basin_row(
        "active",
        &format!("Active State ({year} {})", SEASONS[season_index.min(11)]),
        year,
        season_index,
        oni_celsius,
        &active_raw,
        &neutral,
    );

    let mut episode_rows = Vec::with_capacity(ENSO_PRESETS.len());
    for preset in ENSO_PRESETS {
        let raw = integrate_eq_pacific_basin(&mask, preset.year, preset.season_index, preset.oni);
        episode_rows.push(build_basin_row(
            preset.slug,
            preset.title,
            preset.year,
            preset.season_index,
            preset.oni,
            &raw,
            &neutral,
        ));
    }

    BasinThermodynamicsReport {
        schema_version: "pelagic_basin_thermodynamics_v1".to_string(),
        active_state,
        neutral_baseline_wwv_1e14_m3: neutral.wwv_total_1e14_m3,
        neutral_baseline_ohc_300m_zj: neutral.ohc_300m_zj,
        episode_rows,
    }
}

fn csv_escape(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

impl BasinThermodynamicsReport {
    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "slug,title,year,season,oni_c,phase,wwv_total_1e14_m3,wwv_west_1e14_m3,wwv_east_1e14_m3,wwv_anom_1e14_m3,ohc_300m_zj,ohc_anom_zj,mean_eq_z20_m,zonal_z20_tilt_we_m,zonal_sst_grad_we_c,mean_eq_zonal_u_ms,baroclinic_c1_m_s,rossby_radius_eq_km,kelvin_transit_days,rossby_transit_days,recharge_oscillator_months,bjerknes_regime\n",
        );
        let all_rows = std::iter::once(&self.active_state).chain(self.episode_rows.iter());
        for r in all_rows {
            out.push_str(&format!(
                "{},{},{},{},{:.2},{},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.2},{:.2},{:.3},{:.4},{:.4},{:.2},{:.2},{:.2},{:.2},{}\n",
                csv_escape(&r.slug),
                csv_escape(&r.title),
                r.year,
                csv_escape(&r.season_label),
                r.oni_celsius,
                csv_escape(&r.phase_label),
                r.wwv_total_1e14_m3,
                r.wwv_west_1e14_m3,
                r.wwv_east_1e14_m3,
                r.wwv_anomaly_1e14_m3,
                r.ohc_300m_zj,
                r.ohc_anomaly_zj,
                r.mean_eq_z20_m,
                r.zonal_z20_tilt_we_m,
                r.zonal_sst_grad_we_c,
                r.mean_eq_zonal_u_ms,
                r.baroclinic_c1_m_s,
                r.rossby_radius_eq_km,
                r.kelvin_transit_days,
                r.rossby_transit_days,
                r.recharge_oscillator_months,
                csv_escape(&r.bjerknes_regime),
            ));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn point_thermodynamics_shows_warm_pool_tchp_and_realistic_kelvin_speed() {
        let wp = evaluate_point_thermodynamics(150.0, 0.0, 1990, 0, 0.0);
        let ep = evaluate_point_thermodynamics(-95.0, 0.0, 1990, 0, 0.0);
        assert!(wp.sst_celsius > ep.sst_celsius + 2.0);
        assert!(wp.isotherm_20c_depth_m > ep.isotherm_20c_depth_m + 50.0);
        assert!(wp.ohc_300m_gj_m2 > ep.ohc_300m_gj_m2);
        assert!(wp.tchp_26c_kj_cm2 > ep.tchp_26c_kj_cm2);
        assert!(
            (1.5..=4.0).contains(&wp.baroclinic_c1_m_s),
            "c1 outside physical range: {}",
            wp.baroclinic_c1_m_s
        );
    }

    #[test]
    fn basin_thermodynamics_captures_super_el_nino_tilt_collapse_and_csv() {
        let rep = compute_basin_thermodynamics_report(2026, 8, 2.5);
        assert_eq!(rep.episode_rows.len(), ENSO_PRESETS.len());
        assert!(rep.neutral_baseline_wwv_1e14_m3 > 10.0);
        assert!(rep.neutral_baseline_ohc_300m_zj > 100.0);

        let super97 = rep
            .episode_rows
            .iter()
            .find(|r| r.slug == "super-1997")
            .expect("super-1997 present");
        let lanina73 = rep
            .episode_rows
            .iter()
            .find(|r| r.slug == "lanina-1973")
            .expect("lanina-1973 present");
        // Super El Niño flattens the W-E thermocline slope & weakens W-E SST gradient compared to strong La Niña
        assert!(super97.zonal_z20_tilt_we_m < lanina73.zonal_z20_tilt_we_m - 100.0);
        assert!(super97.zonal_sst_grad_we_c < lanina73.zonal_sst_grad_we_c - 2.0);
        assert!(super97.wwv_east_1e14_m3 > lanina73.wwv_east_1e14_m3);
        assert!((50.0..=120.0).contains(&super97.kelvin_transit_days));
        assert!((180.0..=340.0).contains(&super97.rossby_radius_eq_km));

        let csv = rep.to_csv();
        assert_eq!(csv.lines().count(), ENSO_PRESETS.len() + 2);
    }
}
